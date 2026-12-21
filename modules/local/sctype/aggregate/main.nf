process SCYTPE_AGGREGATE_ANNOTATION {

    tag "Running scType aggregation"
    label 'process_medium'

    

    input:
        path(notebook_aggregate)
        path(seurat_object)
        // On-disk counts (BPCells), staged where scratch_read_object() looks first.
        // The NO_FILE_bpcells placeholder when the object holds its counts in memory.
        path(bpcells_store, stageAs: 'data/bpcells_counts')
        path(cell_annotation_files)
        path(config)

    output:
        path("_freeze/${notebook_aggregate.baseName}")                          , emit: cache
        path("data/${params.project_name}_sctype_agg_annotation_object.RDS")   , emit: seurat_rds
        path("report/${notebook_aggregate.baseName}.html")                      , emit: html
        path("figures/**")                                                      , emit: figures, optional: true
        path("data/${params.project_name}_sctype_final_annotation.csv")       , emit: final_csv, optional: true

    when:
        task.ext.when == null || task.ext.when

    script:
        def param_file = task.ext.args ? "-P seurat_object:${seurat_object} -P cell_annotation_files:'${cell_annotation_files.join(';')}' -P ${task.ext.args}" : ""
        """
        cp "\$(command -v scratch_bpcells.R)" ./scratch_bpcells.R
        quarto render ${notebook_aggregate} ${param_file}
        """
    stub:
        def param_file = task.ext.args ? "-P seurat_object:${seurat_object} -P cell_annotation_files:'${cell_annotation_files.join(';')}' -P ${task.ext.args}" : ""
        """
        mkdir -p _freeze/${notebook_aggregate.baseName}
        
        mkdir -p data
        touch data/${params.project_name}_sctype_agg_annotation_object.RDS

        mkdir -p report
        touch report/${notebook_aggregate.baseName}.html

        echo ${param_file} > _freeze/param_file.yml
        mkdir -p figures
        touch figures/sctype_aggregate_stub.png
        """

}

