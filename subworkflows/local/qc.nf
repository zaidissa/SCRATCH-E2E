/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    QC — ambient RNA removal, per-sample filtering, merge, doublet detection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    Changed on merge: the standalone version computed SCDBLFINDER but then set
    `ch_final_object = ch_merge_object`, discarding the doublet-filtered result,
    so every downstream stage silently analysed the un-deduplicated object.

    That was not arbitrary: the pre-BPCells notebook saved TWO objects that both
    matched the module's `data/<project>_qc_*.RDS` output glob —

        <project>_qc_dbl_sample_object.RDS    doublets called per sample
        <project>_qc_dbl_cluster_object.RDS   doublets called per cluster

    so `emit: seurat_rds` was a two-element list and chaining it directly would
    hand two objects to a single downstream task; `--qc_doublet_filter` picked one.

    The BPCells port (from SCRATCH-QC `multi-mode`) detects per sample ONLY and
    saves exactly ONE object, `<project>_qc_dbl_singlet_object.RDS`. The selector
    param is therefore gone, and the single object is asserted rather than chosen.
    Selection by filename survived the port only in the stub, which is why 56/56
    stub tasks passed while a real run would have died at SCDBLFINDER.
----------------------------------------------------------------------------------------
*/

include { asBool } from '../../lib/booleans.nf'
include { CELLBENDER       } from '../../modules/local/cellbender/main.nf'
include { CELLBENDER_TO_CELLRANGER } from '../../modules/local/cellbender/to_cellranger.nf'
include { DECONTX          } from '../../modules/local/decontx/main.nf'
include { SEURAT_QUALITY   } from '../../modules/local/seurat/quality/main.nf'
include { HELPER_SUMMARIZE } from '../../modules/local/helper/summarize/main.nf'
include { SEURAT_MERGE     } from '../../modules/local/seurat/merge/main.nf'
include { SCDBLFINDER      } from '../../modules/local/scdblfinder/main.nf'

workflow QC {

    take:
        ch_gex_matrices  // channel: cellranger output files
        ch_exp_table     // channel: per-sample metadata table
        ch_page_config   // channel: quarto assets

    main:

        ch_notebook_quality     = Channel.fromPath(params.notebook_quality,     checkIfExists: true)
        ch_notebook_summarize   = Channel.fromPath(params.notebook_summarize,   checkIfExists: true)
        ch_notebook_merge       = Channel.fromPath(params.notebook_merge,       checkIfExists: true)
        ch_notebook_scdblfinder = Channel.fromPath(params.notebook_scdblfinder, checkIfExists: true)

        // Group cellranger outputs by sample, then pin file order so the process
        // receives (sample, metrics_summary.csv, filtered_..._matrix.h5).
        //
        // Defensive by necessity: a real cellranger directory holds GEX and VDJ
        // runs side by side, so a natural glob such as `*/outs/*` also matches
        // VDJ output that has neither of these two files. Previously those
        // samples produced a (sample, null, null) tuple and the run died with
        // "Path value cannot be null", naming nothing. Incomplete samples are
        // now dropped with a message that says which and why.
        ch_grouped = ch_gex_matrices
            .map { f -> [ f.parent.parent.name, f ] }
            .groupTuple()
            .map { sample, files ->
                [ sample,
                  files.find { it.toString().endsWith('metrics_summary.csv') },
                  files.find { it.toString().endsWith('filtered_feature_bc_matrix.h5') },
                  // The RAW matrix is carried alongside because CellBender needs
                  // it. Ambient RNA is ESTIMATED FROM THE EMPTY DROPLETS, which
                  // exist only here — the filtered matrix is, by definition, the
                  // barcodes cellranger already called as cells. Handing
                  // CellBender the filtered matrix asks it to infer a background
                  // profile from data with the background removed.
                  files.find { it.toString().endsWith('raw_feature_bc_matrix.h5') } ]
            }

        ch_grouped
            .filter { sample, csv, h5, raw -> csv == null || h5 == null }
            .subscribe { sample, csv, h5, raw ->
                def missing = []
                if (csv == null) missing << 'metrics_summary.csv'
                if (h5  == null) missing << 'filtered_feature_bc_matrix.h5'
                log.warn "QC: skipping '${sample}' — no ${missing.join(' or ')} " +
                         "(a VDJ or incomplete cellranger run will look like this)"
            }

        ch_cell_matrices = ch_grouped.filter { sample, csv, h5, raw -> csv != null && h5 != null }

        ch_cell_matrices
            .ifEmpty {
                // Two different causes reach this point, and the old message
                // named only the second — so a TCR-only ALIGN run was told to fix
                // a glob it had never set. Name both, with the values in force.
                error "No GEX count matrices reached QC: no sample has BOTH " +
                      "metrics_summary.csv and filtered_feature_bc_matrix.h5.\n" +
                      "  If ALIGN ran   : --modality is '${params.modality}' — it must include " +
                      "GEX, and the samplesheet must have rows with modality 'GEX'.\n" +
                      "  If starting from counts: --input_gex_matrices_path is " +
                      "'${params.input_gex_matrices_path ?: 'unset'}'; expected layout " +
                      "<sample>/outs/<those files>, typically '/path/to/cellranger/*/outs/*'."
            }

        // Which ambient-RNA method runs. --skip_cellbender stays the historical
        // off switch and OUTRANKS the method: a run that set it asked for no
        // correction at all, whichever method is configured.
        def amb_method = asBool(params.skip_cellbender) ? 'none'
                             : (params.ambient_method ?: 'cellbender').toString().toLowerCase()

        if (amb_method != 'none') {

            // Samples named in --cellbender_skip_samples bypass ambient correction
            // and are analysed from cellranger's filtered matrix. It exists because
            // the first GBM run spent four days retrying one 4-lane library on CPU
            // while six finished samples waited: every step after this one needs
            // all samples, so one library the method cannot finish holds them all.
            def cb_skip = (params.cellbender_skip_samples ?: '').toString()
                              .split('[,;]').collect { it.trim() }.findAll { it }

            if (cb_skip) {
                // A misspelt name would quietly correct the very sample the user
                // meant to skip — days of compute for a typo. Name it.
                ch_cell_matrices
                    .map { it[0] }
                    .collect()
                    .subscribe { names ->
                        def unknown = cb_skip.findAll { !(it in names) }
                        if (unknown)
                            log.warn "--cellbender_skip_samples names no sample called " +
                                     "${unknown.join(', ')}. Samples in this run: ${names.join(', ')}"
                    }
            }

            ch_amb_branch = ch_cell_matrices.branch {
                skip: it[0] in cb_skip
                run:  true
            }

            if (amb_method == 'cellbender') {

                // Fail loudly on a missing raw matrix rather than silently denoising
                // the filtered one. A cellranger `outs` directory always contains
                // raw_feature_bc_matrix.h5; its absence means the input glob is too
                // narrow (a common one, `*/outs/filtered*`, excludes it) or the
                // directory was pruned to save space.
                ch_cb_input = ch_amb_branch.run
                    .map { sample, csv, filtered, raw ->
                        if (raw == null)
                            error "CellBender is enabled but '${sample}' has no " +
                                  "raw_feature_bc_matrix.h5.\n" +
                                  "  CellBender learns the ambient profile from EMPTY droplets, " +
                                  "which exist only in the raw matrix.\n" +
                                  "  Widen --input_gex_matrices_path (e.g. '<path>/*/outs/*'), " +
                                  "switch to --ambient_method decontx, which does not need empty " +
                                  "droplets, or set --skip_cellbender true to leave ambient RNA " +
                                  "uncorrected."
                        tuple(sample, csv, raw)
                    }

                // CellBender's own h5 carries extra root groups that Read10X_h5
                // cannot parse; reformat before handing it to the QC notebook.
                ch_amb_done = CELLBENDER_TO_CELLRANGER(CELLBENDER(ch_cb_input).corrected).corrected
                    .map { sample, csv, h5 -> tuple(sample, h5) }

            } else {

                // DecontX reads the FILTERED matrix and uses the raw one only to
                // sharpen the ambient profile, so a sample without a raw matrix is
                // not an error here. A `path` input cannot be null, hence the
                // placeholder the script recognises by name.
                def no_file = file("${projectDir}/assets/NO_FILE")
                ch_dx_input = ch_amb_branch.run
                    .map { sample, csv, filtered, raw ->
                        tuple(sample, csv, filtered,
                              (raw && asBool(params.decontx_use_background)) ? raw : no_file)
                    }

                ch_amb_done = DECONTX(ch_dx_input).corrected
                    .map { sample, csv, h5 -> tuple(sample, h5) }
            }

            // Per-sample fallback. Whichever method ran, its final attempt is
            // `ignore` (conf/base.config), so a sample it cannot finish emits
            // nothing here instead of terminating the run; this left join then
            // hands that sample its cellranger filtered matrix. Before, one
            // unfinished library took every other sample's completed work down
            // with it. The status travels with the sample into its QC report, so
            // the fallback is never silent: a run that mixes corrected and
            // uncorrected samples says so, and says which method was used.
            ch_amb_resolved = ch_amb_branch.run
                .map { sample, csv, filtered, raw -> tuple(sample, csv, filtered) }
                .join(ch_amb_done, remainder: true)
                .map { sample, csv, filtered, h5 ->
                    h5 ? tuple(sample, csv, h5, amb_method)
                       : tuple(sample, csv, filtered, "${amb_method}_failed")
                }

            ch_amb_skipped = ch_amb_branch.skip
                .map { sample, csv, filtered, raw -> tuple(sample, csv, filtered, 'skipped_by_request') }

            ch_cell_matrices = ch_amb_resolved.mix(ch_amb_skipped)

        } else {
            ch_cell_matrices = ch_cell_matrices
                .map { sample, csv, filtered, raw -> tuple(sample, csv, filtered, 'disabled') }
        }

        SEURAT_QUALITY(ch_cell_matrices, ch_notebook_quality.collect(), ch_page_config)

        HELPER_SUMMARIZE(
            SEURAT_QUALITY.out.metrics.collect(),
            SEURAT_QUALITY.out.qc_cells.collect().ifEmpty([]),
            ch_exp_table.ifEmpty(file("${projectDir}/assets/NO_FILE")),
            ch_notebook_summarize,
            ch_page_config
        )

        // Keep SUCCESS, and FIXABLE unless --qc_keep_fixable false.
        //
        // FIXABLE means the LIBRARY is under-sequenced (a sample-level metric such
        // as mean reads per cell is below its qc_thr_*, with saturation <= 70%),
        // not that its cells are bad: the cells have passed the same per-cell
        // filters as everyone else. Dropping it threw away GBM1-DFCI1
        // S4-70-S4 whole -- 27,849 cells at 1,566 genes / 3,363 UMIs per cell,
        // 44% of that patient -- because it averaged 12,564 reads per cell
        // against a 25,000 cutoff. Its cells are kept and the run says so.
        def keep_fixable = asBool(params.qc_keep_fixable)
        ch_qc_approved = SEURAT_QUALITY.out.status
            .filter { sample, object, status ->
                def s = status.toString()
                if (s.endsWith('FIXABLE.txt')) {
                    if (keep_fixable)
                        log.warn "QC: ${sample} is FIXABLE (under-sequenced library: a sample-level depth metric is below its qc_thr_* cutoff). Its cells passed the per-cell filters and are KEPT; see its QC report. --qc_keep_fixable false drops such libraries."
                    else
                        log.warn "QC: ${sample} is FIXABLE and is DROPPED (--qc_keep_fixable false)."
                    return keep_fixable
                }
                if (s.endsWith('SUCCESS.txt')) return true
                // Anything else is DROPPED. This used to happen in silence: a
                // 106-library GBM run lost 7 libraries at QC and the only trace
                // was Numbat later reporting "No post-QC cells" for their BAMs.
                // The file's content says which rule failed (the notebook
                // writes it); reading it costs nothing and keeps QC cached.
                def why = ''
                try { why = status.text.trim() } catch (ignored) { }
                def reason = why == 'CELL:FAILURE'
                    ? "fewer than ${params.qc_thr_n_observed_cells} cells passed the per-cell filters (qc_thr_n_observed_cells)"
                    : why == 'SAMPLE:FAILURE'
                    ? "a cellranger library metric (cells, reads, genes or UMIs per cell) is below its qc_thr_* cutoff while sequencing saturation is above 70%, so more sequencing would not fix it -- or the metric is missing from metrics_summary.csv"
                    : "status '${why ?: status.name}'"
                log.warn "QC: ${sample} FAILED and is DROPPED: ${reason}. Its cells are not in any later stage. See its QC report and the QC summary table."
                return false
            }
            .map    { sample, object, status -> object }
            .collect()

        ch_qc_approved.ifEmpty { error 'No samples matched QC expectations. Loosen the qc_thr_* parameters or inspect the QC summary report.' }

        SEURAT_MERGE(ch_qc_approved, ch_notebook_merge, ch_exp_table, ch_page_config)
        ch_merged = SEURAT_MERGE.out.seurat_rds

        // Propagate the doublet-filtered object, not the pre-filter merge.
        // Select exactly one of the two saved variants by filename.
        if (!asBool(params.skip_scdblfinder)) {
            SCDBLFINDER(ch_merged, SEURAT_MERGE.out.bpcells_store,
                        ch_notebook_scdblfinder, ch_page_config)

            // The notebook saves exactly one object. Flatten + assert rather than
            // assume, so a notebook that starts saving a second one fails loudly
            // here instead of silently handing two objects to one downstream task.
            ch_final = SCDBLFINDER.out.seurat_rds
                .flatten()
                .filter { it.name.endsWith('_qc_dbl_singlet_object.RDS') }
                .ifEmpty { error "SCDBLFINDER produced no '<project>_qc_dbl_singlet_object.RDS'. Its notebook's object_dump chunk is the contract for this name." }
            ch_store = SCDBLFINDER.out.bpcells_store
        } else {
            ch_final = ch_merged
            ch_store = SEURAT_MERGE.out.bpcells_store
        }

    emit:
        seurat_rds  = ch_final
        // Downstream stages must stage this at data/bpcells_counts.
        bpcells_store = ch_store
        merged_rds  = ch_merged
        qc_metrics  = SEURAT_QUALITY.out.metrics
}
