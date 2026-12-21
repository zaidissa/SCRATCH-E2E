#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# infercnv_split.R -- one small inferCNV input object per patient.
#
# Copy-number changes belong to a tumour, so they are inferred per individual
# (Tirosh 2016, Neftel 2019), the way NUMBAT already groups by patient. Pooling
# every patient into one "Malignant" group averages different genomes into one
# profile and can hide changes specific to one patient.
#
# For each patient this writes that patient's cells only:
#   * groups over `cap` cells are sampled to `cap`, spread evenly across the
#     patient's samples (scratch_sample_even), so each task stays a size
#     inferCNV handles and every library is represented;
#   * reference lineages come from the patient's own cells. A patient with
#     fewer than `min_ref` reference cells borrows reference cells from the
#     other patients (evenly across them), flagged in `infercnv_ref_borrowed`,
#     because inferCNV with almost no baseline is noise. Borrowed cells are
#     dropped again when the per-patient calls are merged.
#   * counts are brought into memory and the object is slimmed to what the
#     notebook reads (counts, metadata, UMAP), so each task needs neither the
#     on-disk store nor the cohort-sized object.
#
# Usage:
#   infercnv_split.R <object.rds> <patient_col> <celltype_col> <reference_labels>
#                    <cap> <min_ref> <helpers.R> <outdir>
# Writes <outdir>/<patient>.RDS and <outdir>/infercnv_split_report.tsv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(data.table)
})

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 8) stop("usage: infercnv_split.R <rds> <patient_col> <celltype_col> <reference_labels> <cap> <min_ref> <helpers.R> <outdir>")
rds <- a[1]; patient_col <- a[2]; celltype_col <- a[3]; ref_in <- a[4]
cap <- as.integer(a[5]); if (is.na(cap) || cap <= 0L) cap <- .Machine$integer.max; min_ref <- as.integer(a[6]); helpers <- a[7]; outdir <- a[8]

source(if (file.exists("scratch_bpcells.R")) "scratch_bpcells.R" else Sys.which("scratch_bpcells.R"))
source(helpers)   # scratch_match_labels(): the matcher STRATIFY and NUMBAT use
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

obj <- scratch_read_object(rds)
md  <- obj@meta.data

# Same annotation-column order as the inferCNV notebook.
ct_cand <- c(celltype_col, "azimuth_labels", "celltype", "cell_type", "annotation",
             "sctype", "sctype_agg", "sctype_labels", "cell_label")
ct_col <- ct_cand[ct_cand %in% names(md)][1]
if (is.na(ct_col)) stop("No annotation column found. Tried: ", paste(ct_cand, collapse = ", "))
lab <- as.character(md[[ct_col]]); lab[is.na(lab) | !nzchar(lab)] <- "Unassigned"

ref_labels <- trimws(unlist(strsplit(ref_in, "[;,|]"))); ref_labels <- ref_labels[nzchar(ref_labels)]
present <- unique(lab)
is_ref  <- lab %in% present[scratch_match_labels(present, ref_labels)]

if (!patient_col %in% names(md))
  stop(sprintf(paste("--cnv_infercnv_scope patient needs the patient column '%s', which the object",
                     "does not have. Add patient_id to --input_exp_table, set",
                     "--cnv_infercnv_patient_col, or run --cnv_infercnv_scope cohort."), patient_col))
pat <- as.character(md[[patient_col]]); pat[!nzchar(trimws(pat))] <- NA
smp_col <- c("sample_id", "orig.ident", "sample")[c("sample_id", "orig.ident", "sample") %in% names(md)][1]
smp <- if (is.na(smp_col)) NULL else as.character(md[[smp_col]])

cells <- colnames(obj)
n_na  <- sum(is.na(pat))
if (n_na) message(sprintf("[warn] %s cells have no %s and get no inferCNV call.",
                          format(n_na, big.mark = ","), patient_col))
patients <- sort(unique(pat[!is.na(pat)]))
if (!length(patients)) stop(sprintf("Column '%s' is empty for every cell.", patient_col))

# Keep the RNA counts, the metadata and a UMAP; drop the rest before realising.
red_keep <- intersect(c("umap", "umap.harmony", "umap_harmony", "wnn.umap", "umap_rna"), Reductions(obj))
obj <- DietSeurat(obj, assays = "RNA", layers = "counts", dimreducs = red_keep)

safe <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)
report <- list()
for (p in patients) {
  own <- cells[!is.na(pat) & pat == p]
  set.seed(022003)   # same draw on a retry or a resumed run
  keep <- unlist(lapply(split(own, lab[match(own, cells)]), function(bc)
            scratch_sample_even(bc, if (is.null(smp)) NULL else smp[match(bc, cells)], cap)),
          use.names = FALSE)
  .sz <- table(lab[match(own, cells)])
  capped <- names(.sz)[.sz > cap]

  n_ref_own <- sum(is_ref[match(keep, cells)])
  borrowed  <- character(0)
  if (n_ref_own < min_ref) {
    pool <- cells[is_ref & !is.na(pat) & pat != p]
    want <- min(length(pool), max(min_ref, 1000L) - n_ref_own)
    if (want > 0) borrowed <- scratch_sample_even(pool, pat[match(pool, cells)], want)
    message(sprintf("[warn] %s: %d own reference cells (< %d); borrowing %d from other patients.",
                    p, n_ref_own, min_ref, length(borrowed)))
  }

  sub <- obj[, c(keep, borrowed)]
  sub$infercnv_patient      <- p
  sub$infercnv_ref_borrowed <- colnames(sub) %in% borrowed
  sub <- scratch_bring_into_memory(sub, verbose = FALSE)
  sub@misc$scratch_infercnv <- list(
    patient = p, n_patient = length(own), n_kept = length(keep), cap = cap,
    capped_groups = capped, n_ref_own = n_ref_own, n_ref_borrowed = length(borrowed),
    min_ref = min_ref)
  saveRDS(sub, file.path(outdir, paste0(safe(p), ".RDS")))
  report[[p]] <- data.table(patient = p, file = paste0(safe(p), ".RDS"),
                            n_patient_cells = length(own), n_cells_used = length(keep),
                            capped_groups = paste(capped, collapse = ";"),
                            n_reference_own = n_ref_own, n_reference_borrowed = length(borrowed))
  message(sprintf("%s: %s of %s cells, %d own + %d borrowed reference cells",
                  p, format(length(keep), big.mark = ","), format(length(own), big.mark = ","),
                  n_ref_own, length(borrowed)))
  rm(sub); invisible(gc())
}
fwrite(rbindlist(report), file.path(outdir, "infercnv_split_report.tsv"), sep = "\t")
