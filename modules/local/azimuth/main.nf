process AZIMUTH_ANNOTATION {

    tag "Running Azimuth annotation"
    label 'process_medium'

    

    input:
        path(notebook)
        path(seurat_object)
        // On-disk counts (BPCells), staged where scratch_read_object() looks first.
        // The NO_FILE_bpcells placeholder when the object holds its counts in memory.
        path(bpcells_store, stageAs: 'data/bpcells_counts')
        path(reference_object)
        path(config)

    output:

        // Figures were written by the notebook but never declared as an

        // output, so publishDir had nothing to copy and figures/ stayed empty.

        path("figures/**"), emit: figure_files, optional: true
        path("_freeze/${notebook.baseName}")                          , emit: cache
        path("data/${params.project_name}_Azimuth_annotation_object.RDS")   , emit: seurat_rds
        path("report/${notebook.baseName}.html")                      , emit: html
        path ("figures/**")                                              , emit: figures

    when:
        task.ext.when == null || task.ext.when

    script:
        def param_file = task.ext.args ? "-P seurat_object:${seurat_object} -P reference_object:'${reference_object}' -P ${task.ext.args}" : ""
        """
        cp "\$(command -v scratch_bpcells.R)" ./scratch_bpcells.R
        quarto render ${notebook} ${param_file}
        """
    stub:
        def param_file = task.ext.args ? "-P seurat_object:${seurat_object} -P reference_object:'${reference_object}' -P ${task.ext.args}" : ""
        """
        mkdir -p _freeze/${notebook.baseName}
        
        mkdir -p data
        touch data/${params.project_name}_Azimuth_annotation_object.RDS

        mkdir -p report
        touch report/${notebook.baseName}.html

        echo ${param_file} > _freeze/param_file.yml
        mkdir -p figures
        touch figures/azimuth_stub.png
        """

}

