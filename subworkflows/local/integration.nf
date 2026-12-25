/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    INTEGRATION — cross-stage synthesis and the master report
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    Runs last. Every input is `.collect().ifEmpty([])` at the call site, so a
    stage that was skipped contributes an empty list rather than stalling the
    DAG — the report simply records that stage as not run.
----------------------------------------------------------------------------------------
*/

include { INTEGRATE_OBJECTS } from '../../modules/local/integration/main.nf'
include { CROSS_ANALYSIS    } from '../../modules/local/integration/main.nf'
include { RUN_MANIFEST      } from '../../modules/local/integration/main.nf'
include { MASTER_REPORT     } from '../../modules/local/integration/main.nf'

workflow INTEGRATION {

    take:
        ch_seurat_object
        ch_annotated_object
        ch_cnv_infercnv
        ch_metaprog
        ch_trajectory
        ch_liana
        ch_cellchat
        ch_tcr
        ch_compartment   // stratification assignment + TME tables
        ch_annotation    // per-cell annotator labels (concordance table)
        ch_page_config
        ch_stages_json   // which stages this run enabled (main.nf resolveStages)

    main:

        ch_nb_integrate = Channel.fromPath("${projectDir}/modules/local/integration/integrate_objects.qmd", checkIfExists: true)
        ch_nb_cross     = Channel.fromPath("${projectDir}/modules/local/integration/cross_analysis.qmd",    checkIfExists: true)
        ch_nb_master    = Channel.fromPath("${projectDir}/modules/local/integration/master_report.qmd",     checkIfExists: true)

        // ---- 1. Join every stage's per-cell annotation onto one object ----
        INTEGRATE_OBJECTS(
            ch_seurat_object.first(),
            ch_nb_integrate,
            ch_page_config,
            ch_cnv_infercnv,
            ch_metaprog,
            ch_trajectory,
            ch_tcr,
            ch_compartment,
            ch_annotation
        )

        // ---- 2. Analyses that need two or more stages at once -------------
        // Cell-communication outputs are read directly by the notebook, so they
        // are staged in alongside the other stage artefacts.
        ch_cross_inputs = ch_liana
            .mix(ch_cellchat)
            .mix(ch_metaprog)
            .mix(ch_compartment)
            .collect()
            .ifEmpty([])

        CROSS_ANALYSIS(
            INTEGRATE_OBJECTS.out.cell_table,
            ch_nb_cross,
            ch_page_config,
            ch_cross_inputs
        )

        // ---- 3. Provenance -------------------------------------------------
        // Serialise the resolved parameters so the report shows what actually
        // ran rather than the defaults.
        ch_params_json = Channel.of(groovy.json.JsonOutput.prettyPrint(
                                        groovy.json.JsonOutput.toJson(params.findAll { k, v ->
                                            !(k.toString().startsWith('genomes'))
                                        })))
            .collectFile(name: 'resolved_params.json')

        // `ready` is an ordering barrier only: the manifest is written after the
        // cross analysis so the trace file it copies is as complete as possible.
        RUN_MANIFEST(
            CROSS_ANALYSIS.out.report.map { 'ready' }.ifEmpty('ready').first(),
            ch_params_json
        )

        // ---- 4. One navigable site over everything -------------------------
        ch_all_reports = INTEGRATE_OBJECTS.out.report
            .mix(CROSS_ANALYSIS.out.report)
            .flatten()
            .filter { !it.toString().contains('_figlibs') }
            .collect()
            .ifEmpty([])

        // MASTER_REPORT stages these with `stageAs: 'inputs/figures/*'`, which
        // FLATTENS the tree. The interactive figures write a `_figlibs/` beside
        // every figure directory (plotly.js, crosstalk.js, jquery.js ...), and
        // those collide on identical names. Same defect as INTEGRATE_OBJECTS --
        // filtered there but not here, because this channel is built separately.
        // The widget runtime is not an analysis figure; the report does not need it.
        ch_all_figures = INTEGRATE_OBJECTS.out.figures
            .mix(CROSS_ANALYSIS.out.figures)
            .flatten()
            .filter { !it.toString().contains('_figlibs') }
            .collect()
            .ifEmpty([])

        // The front page summarises the cohort from the per-cell table and the
        // join status, so it needs those two files (not the master RDS).
        ch_master_cells = INTEGRATE_OBJECTS.out.data
            .flatten()
            .filter { it.name.endsWith('_cell_table.csv') || it.name == 'stage_join_status.csv' }
            .collect()
            .ifEmpty([])

        MASTER_REPORT(
            ch_nb_master,
            ch_page_config,
            RUN_MANIFEST.out.manifest.mix(RUN_MANIFEST.out.tables)
                .mix(RUN_MANIFEST.out.params_json).mix(ch_stages_json).collect().ifEmpty([]),
            ch_all_reports,
            ch_all_figures,
            CROSS_ANALYSIS.out.data.flatten().collect().ifEmpty([]),
            ch_master_cells
        )

    emit:
        master_rds = INTEGRATE_OBJECTS.out.master_rds
        cell_table = INTEGRATE_OBJECTS.out.cell_table
        report     = MASTER_REPORT.out.report
}
