process INFERCNV {

    tag { patient ? "inferCNV: ${patient}" : "inferCNV: whole cohort" }
    label 'process_high'
    label 'process_high_memory'


    input:
        // patient: the individual this run covers (--cnv_infercnv_scope patient),
        // or '' for one whole-cohort run.
        tuple val(patient), path(seurat_object)
        // On-disk counts (BPCells), staged where scratch_read_object() looks first.
        // The NO_FILE_bpcells placeholder when the object holds its counts in memory.
        path(bpcells_store, stageAs: 'data/bpcells_counts')
        // path(reference_table)
        path(notebook)
        path(config)


    output:


        // Figures were written by the notebook but never declared as an


        // output, so publishDir had nothing to copy and figures/ stayed empty.


        path("figures/**"), emit: figures, optional: true
        // data/infercnv, renamed data/infercnv_<patient> in a per-patient run so
        // the folders of different patients never collide downstream.
        path("data/infercnv*", type: 'dir', emit: results)
        path("data/*_infercnv_meta_object.RDS")            , emit: meta_object, optional: true
        path("report/*")
        path("_freeze/${notebook.baseName}")              , emit: cache

    when:
        task.ext.when == null || task.ext.when

    script:
        def param_file = task.ext.args ? "-P seurat_object:${seurat_object}  -P ${task.ext.args}" : ""
        // def param_file = task.ext.args ? "-P seurat_object:${seurat_object} -P reference_table:${reference_table} -P ${task.ext.args}" : ""
        def rename = patient ? "mv data/infercnv data/infercnv_${patient}" : ''
        """
        cp "\$(command -v scratch_bpcells.R)" ./scratch_bpcells.R
        quarto render ${notebook} ${param_file}
        ${rename}
        """
    stub:
        def param_file = task.ext.args ? "-P seurat_object:${seurat_object}  -P ${task.ext.args}" : ""
        def dir = patient ? "data/infercnv_${patient}" : 'data/infercnv'
        def prefix = patient ? "${params.project_name}_${patient}" : params.project_name
        """
        mkdir -p ${dir} _freeze/${notebook.baseName}
        mkdir -p _freeze/DUMMY/figure-html

        touch _freeze/DUMMY/figure-html/FILE.png

        touch ${dir}/map_metadata_from_infercnv.txt
        touch data/${prefix}_infercnv_meta_object.RDS
        touch _freeze/${notebook.baseName}/${notebook.baseName}.html

        mkdir -p report
        touch report/${notebook.baseName}.html

        echo ${param_file} > _freeze/${notebook.baseName}/params.yml
        """

}


// One small inferCNV input per patient (--cnv_infercnv_scope patient).
// Loads the cohort object once, so the per-patient runs never have to.
process INFERCNV_SPLIT {

    tag "inferCNV: one input per patient"
    label 'process_medium'

    input:
        path(seurat_object)
        path(bpcells_store, stageAs: 'data/bpcells_counts')
        path(helpers)

    output:
        path("split/*.RDS")                     , emit: objects
        path("split/infercnv_split_report.tsv") , emit: report

    when:
        task.ext.when == null || task.ext.when

    script:
        """
        cp "\$(command -v scratch_bpcells.R)" ./scratch_bpcells.R
        infercnv_split.R ${seurat_object} \
            ${params.cnv_infercnv_patient_col} \
            ${params.celltype_col} \
            '${params.stratify_reference_labels}' \
            ${task.ext.cap} \
            ${params.cnv_infercnv_min_ref_cells} \
            ${helpers} \
            split
        """
    stub:
        """
        mkdir -p split
        touch split/PT1.RDS split/PT2.RDS
        printf 'patient\tfile\nPT1\tPT1.RDS\nPT2\tPT2.RDS\n' > split/infercnv_split_report.tsv
        """
}

// The per-patient calls as ONE table, so CNV_CONCORDANCE, STRATIFY and
// INTEGRATION read a per-patient run exactly as they read a cohort run.
process INFERCNV_MERGE {

    tag "inferCNV: merge per-patient calls"
    label 'process_medium'

    input:
        path(meta_objects, stageAs: 'meta/*')
        path(results, stageAs: 'runs/*')
        path(split_report)

    output:
        path("data/${params.project_name}_infercnv_meta_object.RDS"), emit: meta_object
        path("data/infercnv_merged", type: 'dir', emit: results)

    when:
        task.ext.when == null || task.ext.when

    script:
        """
        infercnv_merge.R ${params.project_name} meta runs ${split_report} data
        """
    stub:
        """
        mkdir -p data/infercnv_merged
        touch data/${params.project_name}_infercnv_meta_object.RDS
        touch data/infercnv_merged/map_metadata_from_infercnv.txt
        """
}

process CNV_COHORT_SUMMARY {

    // inferCNV runs per patient against that patient's own baseline, so the
    // per-patient heatmaps cannot be stacked. This summarises the per-cell,
    // per-chromosome calls into one cohort picture: patient x chromosome, how
    // often each change recurs, CNV burden, and patient x timepoint.
    tag "inferCNV: cohort summary"
    label 'process_medium'

    input:
        path(meta_object, stageAs: 'meta/*')
        path(assignment,  stageAs: 'assign/*')    // stratify's assignment, or NO_FILE

    output:
        path("figures/cnv_cohort/*.png"), emit: figures, optional: true
        path("data/cnv_cohort/*.tsv"),    emit: data,    optional: true

    when:
        task.ext.when == null || task.ext.when

    script:
        def asg = assignment.name.startsWith('NO_FILE') ? 'NONE' : assignment
        """
        cnv_cohort_summary.R ${meta_object} ${asg} . '${params.stratify_reference_labels ?: ''}' ${params.cnv_cohort_recurrence_pct}
        """
    stub:
        """
        mkdir -p figures/cnv_cohort data/cnv_cohort
        touch figures/cnv_cohort/cnv_cohort_heatmap.png data/cnv_cohort/cnv_cohort_patient_by_chromosome.tsv
        """
}
