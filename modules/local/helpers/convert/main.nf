process HELPER_SCEASY_CONVERTER {

    tag "Converting ${seurat_object.baseName} to AnnData"
    label 'process_medium'

    

    input:
        path(seurat_object)

    output:
        // optional: with --optional the script writes nothing for an object whose
        // counts are on disk (too large to convert); see sceasy_converter.R.
        path("${seurat_object.baseName}.h5ad") ,  emit: project_rds, optional: true

    when:
        task.ext.when == null || task.ext.when

    script:
        """
        sceasy_converter.R -f ${seurat_object} ${task.ext.args ?: ''}
        """
    stub:
        """
        touch ${seurat_object.baseName}.h5ad
        """

}
