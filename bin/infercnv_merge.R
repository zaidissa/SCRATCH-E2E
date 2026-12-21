#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# infercnv_merge.R -- the per-patient inferCNV runs as one cohort result.
#
# CNV_CONCORDANCE and STRATIFY read ONE <project>_infercnv_meta_object.RDS and
# INTEGRATION reads ONE map_metadata_from_infercnv.txt. A per-patient run makes
# one of each per patient; this stacks them so every consumer reads a
# per-patient run exactly as it reads a whole-cohort run.
#
# Reference cells a patient BORROWED from other patients (too few of its own)
# were scored against that patient's baseline, not their own, and are scored
# again in their own patient's run. Their borrowed copies are dropped here, so
# every cell appears once, with the score from its own patient.
#
# Usage: infercnv_merge.R <project> <meta_dir> <runs_dir> <split_report.tsv> <outdir>
# Writes <outdir>/<project>_infercnv_meta_object.RDS (a data.frame, rownames =
#        cell ids) and <outdir>/infercnv_merged/{map_metadata_from_infercnv.txt,
#        infercnv_patient_summary.tsv}
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(SeuratObject) })

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 5) stop("usage: infercnv_merge.R <project> <meta_dir> <runs_dir> <split_report.tsv> <outdir>")
project <- a[1]; meta_dir <- a[2]; runs_dir <- a[3]; split_report <- a[4]; outdir <- a[5]
merged_dir <- file.path(outdir, "infercnv_merged")
dir.create(merged_dir, showWarnings = FALSE, recursive = TRUE)

# ---- per-cell metadata, one object per patient ----------------------------
metas <- list.files(meta_dir, pattern = "_infercnv_meta_object\\.RDS$", full.names = TRUE)
if (!length(metas)) stop("No per-patient inferCNV results to merge: every patient's run failed.")
borrowed_ids <- character(0)
parts <- lapply(metas, function(f) {
  o <- readRDS(f)
  m <- if (inherits(o, "Seurat")) o@meta.data else as.data.frame(o)
  m$cell_id <- rownames(m)
  b <- if ("infercnv_ref_borrowed" %in% names(m)) m$infercnv_ref_borrowed %in% TRUE else rep(FALSE, nrow(m))
  borrowed_ids <<- c(borrowed_ids, m$cell_id[b])
  as.data.table(m[!b, , drop = FALSE])
})
md <- rbindlist(parts, fill = TRUE)
dup <- md[duplicated(cell_id), unique(cell_id)]
if (length(dup))
  stop(sprintf("%d cells appear in more than one patient's run (e.g. %s); the patient column is not one value per cell.",
               length(dup), paste(head(dup, 3), collapse = ", ")))
md_df <- as.data.frame(md); rownames(md_df) <- md_df$cell_id; md_df$cell_id <- NULL
saveRDS(md_df, file.path(outdir, paste0(project, "_infercnv_meta_object.RDS")))

# ---- inferCNV's own per-cell table, for INTEGRATION ------------------------
maps <- list.files(runs_dir, pattern = "^map_metadata_from_infercnv\\.txt$", recursive = TRUE, full.names = TRUE)
if (length(maps)) {
  mp <- rbindlist(lapply(maps, function(f) {
    t <- tryCatch(utils::read.table(f, header = TRUE, sep = "\t", check.names = FALSE,
                                    stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(t) || !nrow(t)) return(NULL)
    t <- data.table(cell_id = rownames(t), t)
    t[!cell_id %in% borrowed_ids]
  }), fill = TRUE)
  fwrite(mp, file.path(merged_dir, "map_metadata_from_infercnv.txt"), sep = "\t")
}

# ---- what each patient's run covered ----------------------------------------
rep <- tryCatch(fread(split_report), error = function(e) NULL)
got <- md[, .(n_cells_scored = .N), by = .(patient = infercnv_patient)]
summ <- if (!is.null(rep) && nrow(rep)) merge(rep, got, by = "patient", all.x = TRUE) else got
if ("n_cells_scored" %in% names(summ)) summ[is.na(n_cells_scored), n_cells_scored := 0L]
fwrite(summ, file.path(merged_dir, "infercnv_patient_summary.tsv"), sep = "\t")
failed <- summ[n_cells_scored == 0, patient]
if (length(failed))
  message(sprintf("[warn] No inferCNV result for %d patient(s): %s. Their cells carry no inferCNV score.",
                  length(failed), paste(failed, collapse = ", ")))
message(sprintf("Merged %d patient run(s): %s cells, %d borrowed reference copies dropped.",
                length(metas), format(nrow(md), big.mark = ","), length(unique(borrowed_ids))))
