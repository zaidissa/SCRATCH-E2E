process HELPER_SUMMARIZE {

    tag "Rendering QC Table"
    label 'process_single'


    input:
        path(project_metrics)
        // Per-cell QC tables (one per library); empty for a run whose QC step
        // predates them, in which case the per-cell sections are skipped.
        path(qc_cells, stageAs: 'cells/*')
        // Sample metadata, for grouping libraries by individual. NO_FILE when absent.
        path(exp_table)
        path(notebook_summarize)
        path(page_config)

    output:
        path("figures/**"), emit: figures, optional: true
        path("report/${notebook_summarize.baseName}.html")        , emit: html
        path("data/*_qc_library_summary.csv")                     , emit: summary, optional: true

    when:
        task.ext.when == null || task.ext.when

    script:
        def cells = (qc_cells instanceof List ? qc_cells : [qc_cells]).findAll { it }.join(';')
        def meta  = exp_table.name.startsWith('NO_FILE') ? '' : exp_table
        def param_file = task.ext.args ? "-P input_metrics_report:\'${project_metrics.join(';')}\' -P input_qc_cells:\'${cells}\' -P input_exp_table:\'${meta}\' -P ${task.ext.args}" : ""
        """
        quarto render ${notebook_summarize} ${param_file}
        """
    stub:
        def param_file = task.ext.args ? "-P input_metrics_report:\'${project_metrics.join(';')}\' -P ${task.ext.args}" : ""
        """
        mkdir -p report data
        touch report/${notebook_summarize.baseName}.html
        touch data/${params.project_name}_qc_library_summary.csv
        echo "${param_file}" > report/param_file.yml
        """

}
