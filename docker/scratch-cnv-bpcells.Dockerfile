# ---------------------------------------------------------------------------
# scratch-cnv with BPCells and a current Seurat 5 (inferCNV, Numbat prep, stratify, CNV concordance).
#
# Why: a cohort whose count matrix has more than 2^31-1 non-zero entries
# cannot be held as a dgCMatrix, so the clustering stage keeps its layers as
# BPCells matrices. Every image that opens that object needs BPCells, and
# Seurat 5.0.0 (what scratch-cnv:latest carries; it also lacks BPCells, though its Dockerfile lists it) handles BPCells layers
# badly: AverageExpression() errors and FindAllMarkers() p-values diverge from
# the dgCMatrix result. Both were measured in the real images, 2026-12-18.
#
# Versions:
#   Seurat 5.6.0      last 5.x release; 6.0 is a new major version (2026-11)
#                     and has not been verified against these notebooks.
#   SeuratObject 5.4.0
#   BPCells 0.3.1     SAME as syedsazaidi/scratch-cluster:latest, so an object
#                     serialised by clustering deserialises identically here.
#
#   docker build --platform=linux/amd64 \
#       -f docker/scratch-cnv-bpcells.Dockerfile \
#       -t syedsazaidi/scratch-cnv:bpcells-seurat5.6 .
# ---------------------------------------------------------------------------
FROM --platform=linux/x86_64 syedsazaidi/scratch-cnv:latest

# BPCells links against HDF5; the base image has no HDF5 headers.
RUN apt-get update \
 && apt-get install -y --no-install-recommends libhdf5-dev \
 && rm -rf /var/lib/apt/lists/*

# upgrade = "never": only install what is missing, do not churn the packages
# the notebooks were verified against. The one exception is uwot: this image
# carries 0.2.3 and Seurat 5.6 requires >= 0.2.4 (its install fails otherwise).
RUN Rscript -e "options(repos = c(CRAN = 'https://cloud.r-project.org'), Ncpus = 8L); \
      remotes::install_version('SeuratObject', version = '5.4.0', upgrade = 'never'); \
      install.packages('uwot'); \
      remotes::install_version('Seurat',       version = '5.6.0', upgrade = 'never'); \
      remotes::install_github('bnprks/BPCells/r@v0.3.1', upgrade = 'never')"

# Fail the build rather than ship an image with the wrong versions.
RUN Rscript -e "want <- c(Seurat = '5.6.0', SeuratObject = '5.4.0', BPCells = '0.3.1'); \
      got <- vapply(names(want), function(p) as.character(packageVersion(p)), ''); \
      print(got); stopifnot(identical(unname(got), unname(want))); \
      suppressMessages({library(Seurat); library(BPCells); library(infercnv)})"
