#!/usr/bin/env Rscript

library(Seurat)
library(dplyr)
library(sceasy)
library(optparse)
library(SingleCellExperiment)
# library(reticulate)
use_python("/opt/venv/bin/python", required = TRUE)
# use_python("python3", required = TRUE)
# use_python("/usr/bin/python3", required = TRUE)
# reticulate::use_python("~/scratch_pyenv/bin/python", required = TRUE)
#Sys.setenv(KMP_DUPLICATE_LIB_OK = "TRUE")

#

#Sys.setenv(KMP_DUPLICATE_LIB_OK = "TRUE")

#

option_list <- list(
  make_option(c("-f", "--file"), type = "character", default = NULL,
              help = "Input dump name", metavar = "character"),
  make_option(c("-t", "--type"), type = "character", default = "Seurat",
              help = "Dump type", metavar = "character"),
  make_option(c("-o", "--outdir"), type = "character", default = './',
              help = "Output directory path", metavar = "character"),
  make_option("--optional", action = "store_true", default = FALSE,
              help = "Write nothing (exit 0) when the object keeps its counts on disk")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

#

if (is.null(opt$file)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call. = FALSE)
}

print(opt)

#

if(opt$type == "Seurat") {
  
  seurat_object <- readRDS(file = opt$file)

  # A large cohort keeps its counts on disk (BPCells) because they exceed the
  # 2^31-1 non-zeros an in-memory sparse matrix can index. as.SingleCellExperiment()
  # would have to realise them in memory, which is exactly what cannot be done.
  .on_disk <- any(vapply(SeuratObject::Layers(seurat_object), function(l)
    methods::is(SeuratObject::LayerData(seurat_object, layer = l), "IterableMatrix"), logical(1)))
  if (.on_disk) {
    msg <- paste("This object keeps its counts on disk (BPCells): the cohort is too large",
                 "for an in-memory matrix, so it cannot be converted to .h5ad here.",
                 "Use the .RDS with its bpcells_counts folder (see bin/scratch_bpcells.R).")
    if (isTRUE(opt$optional)) { message("[skip] ", msg); quit(save = "no", status = 0) }
    stop(msg, " CellTypist needs the .h5ad; run it on a subset, or set --skip_celltypist true.", call. = FALSE)
  }
  sce_object <- as.SingleCellExperiment(
    seurat_object)
  
  output <- file.path(opt$outdir, gsub(".RDS", ".h5ad", basename(opt$file),
                                       ignore.case = TRUE))
  
  convertFormat(sce_object, from = "sce", to = "anndata",
                outFile = output)
  
}