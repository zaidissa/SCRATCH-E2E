#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# cnv_cohort_summary.R -- one picture of copy number across the whole cohort.
#
# inferCNV runs per patient, each against that patient's own normal cells, so
# the per-patient heatmaps are on different scales and cannot be stacked. This
# summarises the per-cell, per-chromosome CALLS instead (inferCNV's
# has_dupli_chrN / has_loss_chrN from add_to_seurat): for each patient, the
# share of its tumour cells with each chromosome gained or lost.
#
# Usage:
#   cnv_cohort_summary.R <infercnv_meta_object.RDS> <assignment.csv|NONE> <outdir> \
#                        [reference_labels] [recurrence_pct]
#     infercnv_meta_object.RDS  the merged per-cell table (a data.frame or a
#                               Seurat object), cnv/data/<project>_infercnv_meta_object.RDS
#     assignment.csv            stratify's <project>_malignancy_assignment.csv; NONE =
#                               no stratify verdict, use every observation cell
#     reference_labels          ;-separated normal labels (used only without an assignment)
#     recurrence_pct            a patient "carries" an event when at least this % of its
#                               tumour cells have it (default 20)
#
# Writes <outdir>/figures/cnv_cohort/*.png and <outdir>/data/cnv_cohort/*.tsv:
#   1 patient x chromosome heatmap (% tumour cells with gain / loss)
#   2 recurrence: patients carrying each gain / loss
#   3 CNV burden per cell, by patient, tumour vs other cells
#   4 the heatmap of 1 split by timepoint (when there is more than one)
# Whole-chromosome resolution: that is what the per-cell table holds.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 3) stop("usage: cnv_cohort_summary.R <meta.RDS> <assignment.csv|NONE> <outdir> [reference_labels] [recurrence_pct]")
meta_f <- a[1]; assign_f <- a[2]; outdir <- a[3]
ref_labels <- if (length(a) >= 4 && nzchar(a[4])) trimws(strsplit(a[4], ";")[[1]]) else character(0)
rec_pct <- if (length(a) >= 5) as.numeric(a[5]) else 20
fig_dir <- file.path(outdir, "figures", "cnv_cohort"); dat_dir <- file.path(outdir, "data", "cnv_cohort")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE); dir.create(dat_dir, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message("[cnv_cohort] ", sprintf(...))

# ---- per-cell table -----------------------------------------------------------
o <- readRDS(meta_f)
md <- if (inherits(o, "Seurat")) o@meta.data else as.data.frame(o)
rm(o); invisible(gc())
md <- as.data.table(md, keep.rownames = "cell_id")
first_col <- function(cands) { h <- cands[cands %in% names(md)]; if (length(h)) h[1] else NA_character_ }
pat_cands <- c("infercnv_patient", "patient_id", "patient")[c("infercnv_patient", "patient_id", "patient") %in% names(md)]
col_pat <- if (length(pat_cands)) pat_cands[1] else NA_character_
col_tp  <- first_col(c("timepoint", "time_point"))
col_ct  <- first_col(c("celltype", "sctype_agg", "sctype", "azimuth_labels", "cell_type", "annotation"))
if (is.na(col_pat)) { say("no patient column; treating the cohort as one patient"); md[, .patient := "all"] } else {
  # A patient whose inferCNV run failed has no infercnv_patient: fall back per cell.
  md[, .patient := NA_character_]
  for (pc in pat_cands) md[is.na(.patient) | .patient == "", .patient := as.character(get(pc))]
}
md[is.na(.patient) | .patient == "", .patient := "unknown"]

chr_levels <- as.character(1:22)
gain_cols <- paste0("has_dupli_chr", chr_levels); loss_cols <- paste0("has_loss_chr", chr_levels)
have <- gain_cols %in% names(md) & loss_cols %in% names(md)
if (!any(have)) stop("No has_dupli_chrN / has_loss_chrN columns: was inferCNV run with HMM and add_to_seurat?")
chr_levels <- chr_levels[have]; gain_cols <- gain_cols[have]; loss_cols <- loss_cols[have]
# Cells inferCNV did not score (e.g. a patient whose run failed) carry NA throughout.
md[, .scored := rowSums(!is.na(md[, gain_cols, with = FALSE])) > 0]

# ---- which cells are tumour -----------------------------------------------------
basis <- NULL
if (!identical(toupper(assign_f), "NONE") && file.exists(assign_f) && file.info(assign_f)$size > 0) {
  asg <- fread(assign_f, select = c("cell_id", "malignant_status"))
  md <- merge(md, asg, by = "cell_id", all.x = TRUE)
  md[, .tumour := malignant_status %in% "malignant"]
  basis <- "cells stratify called malignant"
} else if (!is.na(col_ct) && length(ref_labels)) {
  md[, .tumour := !(as.character(get(col_ct)) %in% ref_labels)]
  basis <- "all cells outside the reference cell types (no stratify verdict)"
} else {
  md[, .tumour := TRUE]
  basis <- "all scored cells (no stratify verdict, no reference labels)"
}
say("tumour cells = %s: %d of %d scored cells", basis, md[.scored & .tumour, .N], md[.scored == TRUE, .N])

# ---- 1. patient x chromosome -----------------------------------------------------
tum <- md[.scored & .tumour]
long_events <- function(dt, by) {
  g <- melt(dt[, c(by, gain_cols), with = FALSE], id.vars = by, variable.name = "chr", value.name = "v")
  g[, `:=`(event = "Gain", chr = sub("has_dupli_chr", "", chr))]
  l <- melt(dt[, c(by, loss_cols), with = FALSE], id.vars = by, variable.name = "chr", value.name = "v")
  l[, `:=`(event = "Loss", chr = sub("has_loss_chr", "", chr))]
  x <- rbind(g, l)
  x[, .(n_cells = .N, pct = 100 * mean(as.numeric(v) > 0, na.rm = TRUE)), by = c(by, "chr", "event")]
}
all_pat <- sort(unique(md$.patient))
by_pat <- long_events(tum, ".patient")
# Patients with no scored tumour cells stay as an empty row, never as zero.
grid <- CJ(.patient = all_pat, chr = chr_levels, event = c("Gain", "Loss"))
by_pat <- merge(grid, by_pat, by = c(".patient", "chr", "event"), all.x = TRUE)
by_pat[is.na(n_cells), n_cells := 0L]
setnames(by_pat, ".patient", "patient")
by_pat[, chr := factor(chr, levels = chr_levels)]
wide <- dcast(by_pat, patient + chr ~ event, value.var = "pct")
wide <- merge(wide, by_pat[event == "Gain", .(patient, chr, n_tumour_cells = n_cells)], by = c("patient", "chr"))
setnames(wide, c("Gain", "Loss"), c("pct_gain", "pct_loss"))
fwrite(wide[order(patient, chr)], file.path(dat_dir, "cnv_cohort_patient_by_chromosome.tsv"), sep = "\t")

n_by_pat <- tum[, .N, by = .patient]
lab_pat <- function(p) { n <- n_by_pat[match(p, .patient), N]; paste0(p, "  (n=", ifelse(is.na(n), 0, n), ")") }
# Order patients by how much of the genome they alter, most first.
ord <- by_pat[, .(s = sum(pct, na.rm = TRUE)), by = patient][order(-s), patient]
by_pat[, plabel := factor(lab_pat(patient), levels = rev(lab_pat(ord)))]
by_pat[, signed := fifelse(event == "Gain", pct, -pct)]

heat <- function(d, ylab, title, subtitle) {
  ggplot(d, aes(chr, plabel, fill = signed)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(. ~ event) +
    scale_fill_gradient2(low = "#2b59c3", mid = "white", high = "#c0392b", midpoint = 0,
                         limits = c(-100, 100), na.value = "grey85",
                         labels = function(x) paste0(abs(x), "%"),
                         name = "% tumour cells\n(loss  |  gain)") +
    labs(x = "Chromosome", y = ylab, title = title, subtitle = subtitle) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(size = 8),
          strip.text = element_text(face = "bold", size = 12), plot.title = element_text(face = "bold"))
}
h1 <- heat(by_pat, NULL, "Copy-number changes across the cohort",
           sprintf("Share of each patient's tumour cells with the chromosome gained / lost (inferCNV HMM, per-patient baseline).\nTumour cells = %s. Grey = no scored tumour cells.", basis))
ggsave(file.path(fig_dir, "cnv_cohort_heatmap.png"), h1, width = 13, height = 1.6 + 0.32 * length(all_pat), dpi = 150, limitsize = FALSE)

# ---- 2. recurrence ------------------------------------------------------------------
rec <- by_pat[n_cells > 0, .(n_patients = sum(pct >= rec_pct, na.rm = TRUE),
                             patients = paste(sort(patient[pct >= rec_pct]), collapse = ",")), by = .(chr, event)]
n_scored_pat <- by_pat[n_cells > 0, uniqueN(patient)]
fwrite(rec[order(event, chr)], file.path(dat_dir, "cnv_cohort_recurrence.tsv"), sep = "\t")
rec[, y := fifelse(event == "Gain", n_patients, -n_patients)]
p2 <- ggplot(rec, aes(chr, y, fill = event)) +
  geom_col(width = 0.8) + geom_hline(yintercept = 0, colour = "grey30") +
  scale_fill_manual(values = c(Gain = "#c0392b", Loss = "#2b59c3"), name = NULL) +
  scale_y_continuous(labels = abs, limits = c(-n_scored_pat, n_scored_pat),
                     breaks = function(l) unique(round(pretty(l)))) +
  labs(x = "Chromosome", y = "Patients (loss below, gain above)",
       title = "How often each change recurs",
       subtitle = sprintf("A patient counts when at least %g%% of its tumour cells carry the change. %d patients with scored tumour cells.", rec_pct, n_scored_pat)) +
  theme_minimal(base_size = 11) + theme(panel.grid.major.x = element_blank(), plot.title = element_text(face = "bold"))
ggsave(file.path(fig_dir, "cnv_cohort_recurrence.png"), p2, width = 11, height = 5, dpi = 150)

# ---- 3. burden ------------------------------------------------------------------------
# Share of chromosomes with any call, per cell; unweighted by chromosome length.
sc <- md[.scored == TRUE]
sc[, burden := 100 * (rowSums(sc[, gain_cols, with = FALSE] > 0, na.rm = TRUE) + rowSums(sc[, loss_cols, with = FALSE] > 0, na.rm = TRUE)) / (2 * length(chr_levels))]
sc[, group := fifelse(.tumour, "Tumour", "Other")]
burden_sum <- sc[, .(n_cells = .N, median_burden_pct = median(burden), mean_burden_pct = mean(burden)), by = .(patient = .patient, group)]
fwrite(burden_sum[order(patient, group)], file.path(dat_dir, "cnv_cohort_burden.tsv"), sep = "\t")
sc[, patient := factor(.patient, levels = ord)]
p3 <- ggplot(sc, aes(patient, burden, fill = group)) +
  geom_violin(scale = "width", position = position_dodge(0.85), colour = NA, alpha = 0.8) +
  geom_boxplot(aes(group = interaction(group, patient)), width = 0.15, position = position_dodge(0.85), outlier.shape = NA, fill = "white", colour = "grey20") +
  scale_fill_manual(values = c(Tumour = "#8e44ad", Other = "#95a5a6"), name = NULL) +
  labs(x = NULL, y = "Chromosome gains + losses called (% of 2 x 22)",
       title = "Copy-number burden per cell",
       subtitle = sprintf("Tumour = %s.", basis)) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(), plot.title = element_text(face = "bold"))
ggsave(file.path(fig_dir, "cnv_cohort_burden.png"), p3, width = max(7, 0.6 * length(ord) + 3), height = 5, dpi = 150)

# ---- 4. by timepoint ---------------------------------------------------------------------
if (!is.na(col_tp) && uniqueN(na.omit(tum[[col_tp]])) > 1) {
  tum[, .tp := as.character(get(col_tp))]
  by_tp <- long_events(tum[!is.na(.tp)], c(".patient", ".tp"))
  setnames(by_tp, c(".patient", ".tp"), c("patient", "timepoint"))
  by_tp[, chr := factor(chr, levels = chr_levels)]
  fwrite(dcast(by_tp, patient + timepoint + chr ~ event, value.var = "pct")[order(patient, timepoint, chr)],
         file.path(dat_dir, "cnv_cohort_patient_timepoint_by_chromosome.tsv"), sep = "\t")
  n_tp <- by_tp[event == "Gain" & chr == chr_levels[1], .(patient, timepoint, n_cells)]
  by_tp <- merge(by_tp, n_tp[, .(patient, timepoint, n = n_cells)], by = c("patient", "timepoint"))
  by_tp[, plabel := paste0(patient, " ", timepoint, "  (n=", n, ")")]
  lv <- unique(by_tp[order(match(patient, ord), timepoint), plabel])
  by_tp[, plabel := factor(plabel, levels = rev(lv))]
  by_tp[, signed := fifelse(event == "Gain", pct, -pct)]
  h4 <- heat(by_tp, NULL, "Copy-number changes by patient and timepoint",
             sprintf("Share of tumour cells per patient and timepoint with each chromosome gained / lost. Tumour cells = %s.\nFew-cell rows (small n) are noisy.", basis))
  ggsave(file.path(fig_dir, "cnv_cohort_heatmap_by_timepoint.png"), h4, width = 13, height = 1.6 + 0.26 * length(lv), dpi = 150, limitsize = FALSE)
} else say("one or no timepoint: skipping the per-timepoint heatmap")

say("wrote %s and %s", fig_dir, dat_dir)
