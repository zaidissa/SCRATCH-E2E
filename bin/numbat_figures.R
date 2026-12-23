#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Numbat's own diagnostic figures, drawn after the fact from a finished
# run_numbat output directory.
#
# Why a separate script rather than a few lines inside numbat_run.R:
#   run_numbat() is called with plot = FALSE, so the pipeline has never drawn
#   any of Numbat's figures -- the CNV report carried exactly one Numbat plot
#   (segment size by chromosome), which the concordance notebook builds itself
#   from segs_consensus. Everything in the Numbat vignette was missing.
#   The obvious fix is plot = TRUE, and it is the wrong one twice over: it
#   produces only 5 of the figures (no phylogeny heatmap, no single-cell tree,
#   no mutation history, no consensus plot), and Nextflow hashes a process's
#   script text, so changing NUMBAT_RUN re-runs the model fit for every sample.
#   On GBM-DFCI3 that fit cost 957 CPU-hours over 15 libraries.
#
#   Every figure below is derivable from files run_numbat has ALREADY written,
#   so they are drawn here instead: a separate, minutes-long task reading the
#   cached output directory. Nothing upstream is re-computed.
#
# What is on disk to draw from. run_numbat writes these OUTSIDE its `if (plot)`
# branch, so plot = FALSE costs no data -- only the pictures:
#   joint_post_<i>.tsv   exp_post_<i>.tsv    allele_post_<i>.tsv
#   clone_post_<i>.tsv   segs_consensus_<i>.tsv   geno_<i>.tsv
#   treeML_<i>.rds       tree_final_<i>.rds  mut_graph_<i>.rds
#   bulk_clones_final.tsv.gz   gexp_roll_wide.tsv.gz   hc.rds
# (gexp_roll_wide and hc exist only on the init_k > 1 path, which is the
#  default; bulk_subtrees is absent when segs_consensus_fix was supplied.)
#
# Every figure is drawn independently and a failure is RECORDED, not fatal.
# A sample whose phylogeny is degenerate must still yield its segment plots,
# and a reader must be able to tell "not drawn" from "nothing to draw": the
# manifest names each figure, its status, and the reason when there is one.
#
# Usage: numbat_figures.R <out_dir> <sample_id> <figdir> <datadir>
#                         [genome] [n_cut_max] [min_clone_cells] [min_llr]
#                         [exp_roll_k] [max_vector_cells] [max_draw_cells]
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(numbat)
  library(ggplot2)
  library(data.table)
  library(dplyr)
  library(patchwork)
})

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 4L) {
  stop("usage: numbat_figures.R <out_dir> <sample_id> <figdir> <datadir> [genome] [n_cut_max] [min_clone_cells] [min_llr] [exp_roll_k] [max_vector_cells] [max_draw_cells]")
}

out_dir    <- a[[1]]
sample_id  <- a[[2]]
figdir     <- a[[3]]
datadir    <- a[[4]]
genome     <- if (length(a) >= 5)  a[[5]]            else "hg38"
n_cut_max  <- if (length(a) >= 6)  as.integer(a[[6]])  else 4L
min_cells  <- if (length(a) >= 7)  as.integer(a[[7]])  else 50L
min_llr    <- if (length(a) >= 8)  as.numeric(a[[8]])  else 10
exp_roll_k <- if (length(a) >= 9)  as.integer(a[[9]])  else 3L
# Above this many cells no PDF is written for the dense heatmaps: one tile per
# cell per segment, so 10,000 cells x 60 segments is 600,000 vector rectangles
# -- a PDF no viewer will open. The PNG is still drawn at full size.
max_vec    <- if (length(a) >= 10) as.integer(a[[10]]) else 3000L
# The per-cell heatmaps draw one segment per cell per CNV segment. At 140k
# cells that is ~8M segments per heatmap, and the by-n_cut figure draws it
# four more times: DFCI3 and DFCI5 ran into the 10 h limit (Cirro, 2026-12-20)
# and lost their figures. Above this many cells both heatmaps are drawn from
# a sample of cells, spread over the clones (every clone keeps at least 50
# cells, or all of them), on Numbat's own tree pruned to those cells. The CNV
# calls, tables and every other figure use all cells.
max_draw   <- if (length(a) >= 11) as.integer(a[[11]]) else 20000L

dir.create(figdir,  recursive = TRUE, showWarnings = FALSE)
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)

# The transcript annotation the plotting functions place segments against. An
# hg19 gtf against hg38 coordinates does not error, it draws the wrong picture.
gtf_use <- switch(genome, hg38 = numbat::gtf_hg38, hg19 = numbat::gtf_hg19,
                  stop(sprintf("unsupported genome '%s' (expected hg38 or hg19)", genome)))

# ---- what is actually in the directory ------------------------------------
# Numbat suffixes most files with the iteration it converged on. numbat_run.R
# already takes the HIGHEST clone_post index rather than assuming 2; do the
# same here so the two always describe the same iteration.
files <- list.files(out_dir)
iters <- as.integer(sub("^joint_post_(\\d+)\\.tsv$", "\\1",
                        grep("^joint_post_\\d+\\.tsv$", files, value = TRUE)))
if (!length(iters)) {
  message(sprintf("[%s] no joint_post_<i>.tsv in %s -- Numbat produced no posterior, so there is nothing to draw.",
                  sample_id, out_dir))
  fwrite(data.table(sample = sample_id, figure = NA_character_, status = "no_input",
                    reason = "no joint_post_<i>.tsv in the Numbat output directory"),
         file.path(datadir, paste0(sample_id, "_numbat_figure_manifest.tsv")), sep = "\t")
  quit(save = "no", status = 0)
}
i <- max(iters)
message(sprintf("[%s] %d file(s) in %s; drawing iteration %d", sample_id, length(files), out_dir, i))

p <- function(...) file.path(out_dir, paste0(...))
rd_tsv <- function(f) if (file.exists(f)) tryCatch(fread(f), error = function(e) NULL) else NULL
rd_rds <- function(f) if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL) else NULL

# `Numbat$new()` is the documented entry point and does two things worth having:
# it relevels CHROM to 1:22 (ggplot would otherwise order chromosomes
# lexically -- 1, 10, 11, ... 2) and it lazily loads gexp_roll_wide. It also
# dies outright on a missing geno_<i>.tsv, because that read is piped straight
# into column_to_rownames(). So: try it, and fall back to reading the files
# directly. The fallback is not dead code -- a sample whose fit stopped before
# genotyping reaches it.
nb <- tryCatch(numbat::Numbat$new(out_dir = out_dir, i = i, gtf = gtf_use, verbose = FALSE),
               error = function(e) { message(sprintf("[%s] Numbat$new() failed (%s); reading files directly.",
                                                     sample_id, conditionMessage(e))); NULL })

relevel_chrom <- function(d) {
  if (!is.null(d) && "CHROM" %in% names(d)) d[, CHROM := factor(as.character(CHROM), levels = as.character(1:22))]
  d
}

if (!is.null(nb)) {
  joint_post     <- nb$joint_post
  segs_consensus <- nb$segs_consensus
  clone_post     <- nb$clone_post
  bulk_clones    <- nb$bulk_clones
  gtree          <- nb$gtree
  mut_graph      <- nb$mut_graph
  hc             <- nb$hc
} else {
  joint_post     <- relevel_chrom(rd_tsv(p("joint_post_", i, ".tsv")))
  segs_consensus <- relevel_chrom(rd_tsv(p("segs_consensus_", i, ".tsv")))
  clone_post     <- rd_tsv(p("clone_post_", i, ".tsv"))
  bulk_clones    <- relevel_chrom(rd_tsv(p("bulk_clones_final.tsv.gz")))
  gtree          <- rd_rds(p("tree_final_", i, ".rds"))
  mut_graph      <- rd_rds(p("mut_graph_", i, ".rds"))
  hc             <- rd_rds(p("hc.rds"))
}

# No final clones on a no-call sample, but Numbat still wrote the pseudobulk
# profiles of its iteration-<i> expression groups. They are the same kind of
# figure -- expression log-ratio over phased allele frequency per group -- and
# on a sample with no call they are where a sub-threshold event would show.
bulk_from_iter <- FALSE
if (is.null(bulk_clones) && file.exists(p("bulk_clones_", i, ".tsv.gz"))) {
  bulk_clones <- relevel_chrom(rd_tsv(p("bulk_clones_", i, ".tsv.gz")))
  bulk_from_iter <- !is.null(bulk_clones)
}

n_cells <- if (!is.null(joint_post) && "cell" %in% names(joint_post)) uniqueN(joint_post$cell) else NA_integer_
n_segs  <- if (!is.null(segs_consensus)) nrow(segs_consensus) else 0L
message(sprintf("[%s] %s cell(s), %d consensus segment(s)",
                sample_id, if (is.na(n_cells)) "?" else format(n_cells, big.mark = ","), n_segs))

# ---- cell sample for the per-cell heatmaps --------------------------------
# Numbat's single-cell tree restricted to `keep` cells, for drawing only.
# Every node with no kept leaf below it is dropped; every remaining unary node
# without a mutation is spliced out (parent and child joined, branch lengths
# summed), so the tree stays binary as ape/ggtree expect. Mutation-bearing
# nodes (`site` set) are kept, since mark_tumor_lineage() places the tumour
# root on them. One top-down pass, O(nodes).
prune_gtree <- function(g, keep) {
  N  <- as.data.frame(tidygraph::activate(g, "nodes"))
  E  <- as.data.frame(tidygraph::activate(g, "edges"))
  n  <- nrow(N)
  par <- rep(NA_integer_, n); par[E$to] <- E$from
  len <- rep(0, n);           len[E$to] <- E$length
  ig  <- igraph::graph_from_edgelist(cbind(E$from, E$to), directed = TRUE)
  topo <- as.integer(igraph::topo_sort(ig, mode = "out"))
  has <- N$leaf & N$name %in% keep
  for (v in rev(topo)) if (!is.na(par[v]) && has[v]) has[par[v]] <- TRUE
  nkid <- tabulate(par[has & !is.na(par)], nbins = n)      # kept children per node
  site_ok <- if ("site" %in% names(N)) !is.na(N$site) else rep(FALSE, n)
  stay <- has & (N$leaf | nkid >= 2 | (nkid == 1 & site_ok))
  # nearest kept ancestor, and the summed branch length to it
  anc <- rep(NA_integer_, n); dist <- rep(0, n)
  for (v in topo) {
    p <- par[v]; if (is.na(p)) next
    if (stay[p]) { anc[v] <- p; dist[v] <- len[v] } else { anc[v] <- anc[p]; dist[v] <- dist[p] + len[v] }
  }
  ids  <- which(stay)
  root <- ids[is.na(anc[ids])]
  if (length(root) != 1) stop("pruned tree has ", length(root), " roots")
  new  <- match(seq_len(n), ids)
  ch   <- setdiff(ids, root)
  E2 <- data.frame(from = new[anc[ch]], to = new[ch], leaf = N$leaf[ch], length = dist[ch])
  if ("compartment" %in% names(N)) E2$compartment <- N$compartment[ch]
  N2 <- N[ids, , drop = FALSE]
  # carry mutations of a dropped root path onto the new root's root edge
  if (!is.na(par[root]) && "n_mut" %in% names(N)) {
    a <- par[root]; while (!is.na(a)) { N2$n_mut[new[root]] <- N2$n_mut[new[root]] + N$n_mut[a]; a <- par[a] }
  }
  # scistreer::to_phylo numbers internal nodes in sorted-name order and ape
  # needs the root first; numbat's root is "Node1", which sorts first. Rename
  # so the (possibly new) root is Node1.
  inner <- which(!N2$leaf); r2 <- new[root]
  N2$name[inner] <- paste0("Node", match(inner, c(r2, setdiff(inner, r2))))
  if ("root" %in% names(N2)) N2$root <- seq_len(nrow(N2)) == r2
  if ("id" %in% names(N2)) N2$id <- seq_len(nrow(N2))
  rownames(N2) <- NULL
  tidygraph::tbl_graph(nodes = N2, edges = E2, directed = TRUE)
}

draw_cells <- NULL
if (!is.na(n_cells) && n_cells > max_draw && max_draw > 0) {
  set.seed(1)
  cl <- if (!is.null(clone_post) && nrow(clone_post) > 0 && "clone_opt" %in% names(clone_post))
          setNames(as.character(clone_post$clone_opt), clone_post$cell) else NULL
  all_cells <- unique(joint_post$cell)
  grp <- if (!is.null(cl)) cl[all_cells] else rep("all", length(all_cells))
  grp[is.na(grp)] <- "none"
  per <- split(all_cells, grp)
  want <- vapply(per, function(x) min(length(x), max(50L, round(max_draw * length(x) / length(all_cells)))), numeric(1))
  draw_cells <- unlist(Map(function(x, k) if (length(x) <= k) x else sample(x, k), per, want), use.names = FALSE)
  message(sprintf("[%s] per-cell heatmaps drawn from %s of %s cells (per clone: %s)", sample_id,
                  format(length(draw_cells), big.mark = ","), format(n_cells, big.mark = ","),
                  paste(sprintf("%s %d/%d", names(per), as.integer(want), lengths(per)), collapse = ", ")))
}
# The tree, posteriors and clone table restricted to draw_cells (unchanged
# when no sample is needed). A pruning failure falls back to all cells.
draw_set <- function(g, jp, cp) {
  if (is.null(draw_cells)) return(list(g = g, jp = jp, cp = cp))
  g2 <- tryCatch(prune_gtree(g, draw_cells), error = function(e) {
    message(sprintf("[%s] tree pruning failed (%s); drawing all cells", sample_id, conditionMessage(e))); NULL })
  if (is.null(g2)) return(list(g = g, jp = jp, cp = cp))
  list(g = g2, jp = jp[jp$cell %in% draw_cells, ],
       cp = if (is.null(cp)) NULL else cp[cp$cell %in% draw_cells, ])
}
drawn_note <- if (is.null(draw_cells)) NA_character_ else
  sprintf("drawn from %d of %d cells (sampled across clones)", length(draw_cells), n_cells)

# ---- figure harness -------------------------------------------------------
manifest <- list()

have <- function(x) !is.null(x) && (!is.data.frame(x) || nrow(x) > 0)

# A sample above max_vec cells gets PNG only. The tempting alternative --
# numbat's own `raster = TRUE`, which rasterises just the heatmap layer -- is
# NOT available: it calls ggrastr::rasterize(), and ggrastr is a Suggests of
# numbat that pkharchenkolab/numbat-rbase does not install (verified in the
# image). Passing raster = TRUE would therefore fail on exactly the large
# samples it exists for, so the PNG is drawn unrasterised and only the vector
# copy is dropped.
dense <- !is.na(n_cells) && n_cells > max_vec

save_fig <- function(name, plt, width, height, vector = TRUE, dpi = 300) {
  png_path <- file.path(figdir, sprintf("%s_%s.png", sample_id, name))
  dev_png  <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggsave(png_path, plt, width = width, height = height, dpi = dpi,
         device = dev_png, limitsize = FALSE)
  if (vector) {
    # A PDF that fails to write must not discard the PNG that already did.
    tryCatch(ggsave(file.path(figdir, sprintf("%s_%s.pdf", sample_id, name)),
                    plt, width = width, height = height, device = "pdf", limitsize = FALSE),
             error = function(e) message(sprintf("[%s] %s: PDF skipped (%s)",
                                                 sample_id, name, conditionMessage(e))))
  }
  invisible(png_path)
}

fig <- function(name, need, width, height, expr, vector = TRUE, dpi = 300) {
  missing <- names(need)[!vapply(need, have, logical(1))]
  if (length(missing)) {
    why <- paste("missing:", paste(missing, collapse = ", "))
    # The tree-based figures are skipped on a no-call sample BY DESIGN: Numbat
    # builds the clone tree only from CNVs that pass its LLR / entropy filters,
    # so with none there is no tree, no clones and no mutation history to draw.
    # Say that, rather than leave "missing: gtree" for the reader to decode.
    if (is.null(clone_post) && any(missing %in% c("gtree", "bulk_clones", "mut_graph", "numbat_object")))
      why <- paste0(why, " -- Numbat kept no CNV after its filters, so it built no clone tree;",
                    " this figure needs one (see the expression_rolling figure instead)")
    manifest[[name]] <<- data.table(sample = sample_id, figure = name, status = "skipped",
                                    reason = why)
    message(sprintf("[%s] %-24s SKIPPED (missing %s)", sample_id, name, paste(missing, collapse = ", ")))
    return(invisible(NULL))
  }
  res <- try(expr, silent = TRUE)
  if (inherits(res, "try-error")) {
    manifest[[name]] <<- data.table(sample = sample_id, figure = name, status = "failed",
                                    reason = trimws(gsub("\\s+", " ", as.character(res))))
    message(sprintf("[%s] %-24s FAILED: %s", sample_id, name,
                    trimws(gsub("\\s+", " ", as.character(res)))))
    return(invisible(NULL))
  }
  ok <- try(save_fig(name, res, width, height, vector = vector, dpi = dpi), silent = TRUE)
  if (inherits(ok, "try-error")) {
    manifest[[name]] <<- data.table(sample = sample_id, figure = name, status = "failed",
                                    reason = trimws(gsub("\\s+", " ", as.character(ok))))
    message(sprintf("[%s] %-24s FAILED on write: %s", sample_id, name,
                    trimws(gsub("\\s+", " ", as.character(ok)))))
  } else {
    manifest[[name]] <<- data.table(sample = sample_id, figure = name, status = "drawn",
                                    reason = if (name %in% c("phylo_heatmap", "phylo_heatmap_by_ncut")) drawn_note else NA_character_)
    message(sprintf("[%s] %-24s drawn", sample_id, name))
  }
  invisible(NULL)
}

# The clone colour bar is drawn as a STACKED bar of per-clone probabilities,
# which plot_stack_bar() reads from clone_post's p_1, p_2, ... columns. Those
# come from get_clone_post(); a clone_post written by a different numbat
# version, or one carrying only the hard assignment, has none, and
# plot_phylo_heatmap then dies in str_remove() with "object 'clone' not
# found" -- losing the whole figure over its narrowest strip. Measured against
# a clone_post holding clone_opt but no p_<k>. Fall back to the hard
# assignment instead of failing.
clone_stack <- !is.null(clone_post) &&
               any(grepl("^p_[0-9]+$", names(clone_post)))

# 1. The signature figure: single-cell phylogeny beside the per-cell CNV calls,
#    with a clone colour bar and the tumour/normal divide marked. This is the
#    one plot that shows the CLONAL STRUCTURE -- whether the malignant cells
#    are one population or several, and which CNV separates them.
fig("phylo_heatmap",
    list(gtree = gtree, joint_post = joint_post, segs_consensus = segs_consensus),
    width = 12, height = max(5, min(12, 4 + n_segs / 15)),
    vector = !dense,
    {
      ds <- draw_set(gtree, joint_post, clone_post)
      plot_phylo_heatmap(gtree = ds$g, joint_post = ds$jp,
                         segs_consensus = segs_consensus, clone_post = ds$cp,
                         clone_bar = TRUE, clone_stack = clone_stack,
                         p_min = 0.9)
    })

# 2. The same heatmap re-cut at 1..n clones. Numbat's clone count is a CHOICE,
#    not a measurement: this is the figure that shows what that choice costs.
#    Needs the class -- cutree() recomputes the tree from treeML and the
#    genotype matrix, which the file-reading fallback does not carry.
if (n_cut_max >= 2L) {
  fig("phylo_heatmap_by_ncut",
      list(numbat_object = nb, joint_post = joint_post, segs_consensus = segs_consensus),
      width = 7 * min(2, n_cut_max), height = 5 * ceiling(n_cut_max / 2),
      vector = FALSE,
      {
        # nb$cutree(k) = get_gtree(treeML, P, n_cut = k), and get_gtree first
        # recomputes the posterior over the WHOLE single-cell tree
        # (get_tree_post), which does not depend on k -- only
        # simplify_history() does. Four cuts paid for it four times; at
        # 100k+ cells that alone ran this figure into the 10 h limit. Compute
        # it once and run the k-specific steps per cut, with the same
        # functions in the same order, so each tree is the one cutree() would
        # build. Clone posteriors are needed only for the cells drawn.
        # Falls back to cutree() if this numbat build lacks the internals.
        ns <- asNamespace("numbat"); nf <- function(x) get(x, envir = ns)
        ep <- nb$exp_post; ap <- nb$allele_post
        if (!is.null(draw_cells)) { ep <- ep[ep$cell %in% draw_cells, ]; ap <- ap[ap$cell %in% draw_cells, ] }
        cut_tree <- tryCatch({
          tp <- nf("get_tree_post")(nb$treeML, nb$P)
          function(k) {
            G_m <- nf("simplify_history")(nf("get_mut_graph")(tp$gtree), tp$l_matrix, max_cost = 0, n_cut = k)
            G_m <- nf("label_genotype")(G_m)
            mut_nodes <- igraph::as_data_frame(G_m, "vertices") %>%
              dplyr::select(name = node, site = label, clone = clone, GT = GT)
            gk <- nf("mark_tumor_lineage")(nf("mut_to_tree")(tp$gtree, mut_nodes))
            list(g = gk, cp = nf("get_clone_post")(gk, ep, ap))
          }
        }, error = function(e) {
          message(sprintf("[%s] shared tree posterior unavailable (%s); using cutree() per cut",
                          sample_id, conditionMessage(e)))
          function(k) { nb$cutree(n_cut = k); out <- list(g = nb$gtree, cp = nb$clone_post); nb$cutree(n_cut = 0); out }
        })
        plots <- lapply(seq_len(n_cut_max), function(k) {
          ck <- cut_tree(k)
          ds <- draw_set(ck$g, nb$joint_post, ck$cp)
          plot_phylo_heatmap(gtree = ds$g, joint_post = ds$jp,
                             segs_consensus = nb$segs_consensus, clone_post = ds$cp) +
            ggtitle(paste0("n_cut = ", k))
        })
        wrap_plots(plots, ncol = min(2, n_cut_max))
      })
}

# 3. Consensus segments along the genome: the EVENTS Numbat resolved, as
#    opposed to the cells carrying them.
# Numbat draws copy-neutral as grey and adds no legend or title, so a genome
# with no CNV (GBM1-DFCI1) looked like an empty figure. Wider, so chr19-22 are
# not cut off at the right edge, and captioned with what grey means.
.n_changed <- if (have(segs_consensus) && "cnv_state" %in% names(segs_consensus))
                sum(segs_consensus[["cnv_state"]] != "neu", na.rm = TRUE) else NA
fig("consensus_segments", list(segs_consensus = segs_consensus),
    width = 15, height = 2.6,
    plot_consensus(segs = segs_consensus) +
      labs(title = sprintf("%s: Numbat consensus segments", sample_id),
           caption = paste0(
             "Grey = copy-neutral. Red = gain, blue = loss, green = copy-neutral LOH. ",
             if (!is.na(.n_changed))
               sprintf("%d segment(s) called as changed; the rest of the genome is neutral.",
                       .n_changed) else "")) +
      theme(plot.title = element_text(size = 11, face = "bold"),
            plot.caption = element_text(size = 9, hjust = 0)))

# 4. The same segments as a genome-wide heatmap, one row per group, which is
#    how a reader compares two clones' profiles side by side.
# cnv_heatmap() draws one row per `group`, and segs_consensus has no such
# column -- it is Numbat's consensus across ALL cells, so it is one group. The
# figure failed on every sample with "object 'group' not found".
fig("segment_heatmap", list(segs_consensus = segs_consensus),
    width = 11, height = 2.5,
    {
      .sh <- data.table::copy(data.table::as.data.table(segs_consensus))
      if (!"group" %in% names(.sh)) .sh[, group := sample_id]
      cnv_heatmap(segs = .sh, genome = genome)
    })

# 5. Pseudobulk profiles per clone: expression log-ratio on top, phased allele
#    frequency underneath. This is where the ALLELIC evidence is visible, and
#    it is the only figure that shows why Numbat can call copy-neutral LOH
#    when the expression-only callers cannot.
fig("bulk_clone_profiles", list(bulk_clones = bulk_clones),
    width = 12,
    height = {
      k <- if ("sample" %in% names(bulk_clones)) uniqueN(bulk_clones$sample) else 1L
      max(3, 2.6 * max(1L, k))
    },
    vector = FALSE,
    {
      b <- bulk_clones
      if ("n_cells" %in% names(b)) b <- b %>% filter(n_cells > min_cells)
      if (!nrow(b)) stop(sprintf("no clone has more than %d cells", min_cells))
      pl <- plot_bulks(b, min_LLR = min_llr, legend = TRUE)
      if (bulk_from_iter)
        pl <- pl + patchwork::plot_annotation(
          title = sprintf("%s: pseudobulk profiles of Numbat's iteration-%d expression groups", sample_id, i),
          subtitle = "No final clones (no CNV passed the filters); these are the groups Numbat tested, not clones.")
      pl
    })

# 6. The single-cell phylogeny on its own, with each CNV placed on the branch
#    where it was acquired -- the ORDER of events, which the heatmap cannot show.
fig("sc_phylogeny", list(gtree = gtree),
    width = 9, height = 7,
    plot_sc_tree(gtree = gtree, label_size = 3, branch_width = 0.5, tip_length = 0.5, tip = TRUE))

# 7. The same history with cells of one genotype collapsed to a single node:
#    the clone tree, sized by how many cells each clone holds.
fig("mutation_history", list(mut_graph = mut_graph),
    width = 9, height = 5,
    plot_mut_history(G = mut_graph, clone_post = clone_post))

# 8. Window-smoothed expression, clustered. This is the EXPRESSION channel on
#    its own, so a reader can see how much of the call it carried -- and,
#    where it disagrees with the allelic channel, which one Numbat followed.
#
#    Drawn from the files when the Numbat object cannot be built. That is
#    exactly the no-call case (GBM1-DFCI1: Numbat stopped before the clone
#    tree), and there this is the MOST useful figure -- it shows whether any
#    group of cells carries an expression-level arm change (+7/-10 in GBM) that
#    the later filters threw away. gexp_roll_wide and hc are written on the
#    init_k > 1 path regardless of how the fit ends.
# The file is cells x genes and large (2.4 GB gzipped for 35k cells). Every
# cell is used: the file is streamed once in chunks, cells are ordered by
# Numbat's own expression tree (hc), and neighbouring cells are averaged into
# `n_rows` rows. n_rows is the figure's pixel height: below that every cell is
# its own row (true single-cell resolution); above it, rows finer than a pixel
# would not be visible anyway, so neighbouring cells share one. Neighbours in
# hc are transcriptionally similar, so a rare population of ~N/n_rows cells or
# more keeps rows of its own -- numbat's plot_exp_roll() instead draws 300
# random cells per cluster (<3% of DFCI1) and can miss a small clone. Cost is
# one streaming pass: measured 1.5 min / 9.6 GB peak at 35k cells and 5,000
# rows, and it does not grow with the row count. Genes are
# averaged in blocks of `gene_block` within a chromosome; the values are
# already smoothed over 101-gene windows, so that loses no resolution.
exp_roll_binned <- function(path, hc, k, gtf, n_rows = 1500L, gene_block = 5L, chunk = 2000L) {
  cells <- hc$labels[hc$order]
  cl    <- stats::cutree(hc, k = k)[cells]
  N     <- length(cells)
  # rows per cluster in proportion to its size, at least 3, never more than its cells
  per   <- vapply(split(cells, factor(cl, levels = unique(cl))), function(x)
             as.integer(min(length(x), max(3L, round(n_rows * length(x) / N)))), integer(1))
  bin_of <- integer(N); names(bin_of) <- cells; offset <- 0L; bin_cl <- integer(0)
  for (c in names(per)) {
    x <- cells[cl == as.integer(c)]
    b <- offset + ceiling(seq_along(x) * per[[c]] / length(x))
    bin_of[x] <- b; bin_cl <- c(bin_cl, rep(as.integer(c), per[[c]])); offset <- offset + per[[c]]
  }
  con <- gzfile(path, "r"); on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1L)
  genes  <- strsplit(header, "\t", fixed = TRUE)[[1]][-1]
  pos <- as.data.table(gtf)[, .(gene, CHROM = as.integer(as.character(CHROM)), gene_start)]
  pos <- pos[gene %in% genes & !duplicated(gene)][order(CHROM, gene_start)]
  pos[, block := paste(CHROM, (seq_len(.N) - 1L) %/% gene_block, sep = "_"), by = CHROM]
  keep_idx <- match(pos$gene, genes)
  S <- matrix(0, offset, length(keep_idx)); n <- numeric(offset)
  repeat {
    ln <- readLines(con, n = chunk)
    if (!length(ln)) break
    m  <- fread(text = c(header, ln), header = TRUE, showProgress = FALSE)
    b  <- bin_of[m$cell]; ok <- !is.na(b)
    if (any(ok)) {
      X <- as.matrix(m[ok, -1, with = FALSE])[, keep_idx, drop = FALSE]
      X[!is.finite(X)] <- 0
      r <- rowsum(X, b[ok]); idx <- as.integer(rownames(r))
      S[idx, ] <- S[idx, ] + r; n[idx] <- n[idx] + tabulate(b[ok], offset)[idx]
    }
  }
  M  <- S / pmax(n, 1)
  MB <- t(rowsum(t(M), factor(pos$block, levels = unique(pos$block))))
  bl <- unique(pos[, .(block, CHROM)])
  long <- data.table(row = rep(seq_len(offset), ncol(MB)),
                     block = rep(colnames(MB), each = offset), lfc = as.vector(MB) / 
                       rep(as.vector(table(factor(pos$block, levels = colnames(MB)))), each = offset))
  long <- merge(long, bl, by = "block")
  long[, block := factor(block, levels = colnames(MB))]
  long[, cluster := factor(bin_cl[row])]
  list(long = long, n_cells = N, n_rows = offset, cells_per_row = round(N / offset, 1))
}
plot_exp_roll_files <- function(path, hc, k, gtf, n_rows = 1500L) {
  r <- exp_roll_binned(path, hc, k, gtf, n_rows = n_rows)
  lim <- 0.8
  ggplot(r$long, aes(x = block, y = row, fill = pmax(pmin(lfc, lim), -lim))) +
    geom_raster() +
    scale_y_reverse(expand = c(0, 0)) +
    facet_grid(cluster ~ CHROM, scales = "free", space = "free", switch = "y") +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                         limits = c(-lim, lim), name = "smoothed\nlog-ratio") +
    labs(title = sprintf("%s: window-smoothed expression, all %s cells", sample_id,
                         format(r$n_cells, big.mark = ",")),
         subtitle = sprintf(paste("Cells ordered by Numbat's expression tree, %s;",
                                  "clusters = tree cut at k = %d.",
                                  "Red = higher than the reference, blue = lower."),
                            if (r$cells_per_row <= 1) "one row per cell"
                            else sprintf("%d rows of ~%s neighbouring cells each", r$n_rows, r$cells_per_row),
                            k),
         x = NULL, y = "expression cluster") +
    theme_minimal(base_size = 9) +
    theme(axis.text = element_blank(), panel.spacing = grid::unit(0.5, "pt"),
          panel.grid = element_blank(), strip.text.y.left = element_text(angle = 0),
          # theme_minimal() draws no background; the PNG came out transparent
          # and showed black in viewers that do not assume white.
          plot.background = element_rect(fill = "white", colour = NA))
}
# Always drawn from the files, with or without the Numbat object, so every
# sample gets the all-cells figure rather than numbat's 300-per-cluster one.
.roll_h <- 14; .roll_dpi <- 300                     # 4,200 pixel rows
plot_exp_roll_files_n <- function(path, hc, k, gtf) {
  N <- length(hc$order)
  plot_exp_roll_files(path, hc, k, gtf, n_rows = min(N, as.integer(.roll_h * .roll_dpi)))
}
fig("expression_rolling",
    list(gexp_roll = if (file.exists(p("gexp_roll_wide.tsv.gz"))) TRUE else NULL, hc = hc),
    width = 14, height = .roll_h, dpi = .roll_dpi,
    vector = FALSE,
    plot_exp_roll_files_n(p("gexp_roll_wide.tsv.gz"), hc, exp_roll_k, gtf_use))


# ---- summary tables + publication summary figures -------------------------
# Numbat's own plots above are diagnostic. The tables below are what a reader
# (and the CNV stage report, which loads every CSV the stage publishes) needs to
# compare groups: which segments were called, how many cells carry each, and
# what the clones are. They are written NEXT TO the figures, into figdir, which
# NUMBAT_REPORT already publishes as figures/numbat/* -- no main.nf change.
# No column is called `status`: the stage report reads such a column as a
# pass/fail verdict.
state_cols <- c(neu = "grey80", amp = "#b2182b", bamp = "#d6604d",
                del = "#2166ac", bdel = "#4393c3", loh = "#1b7837")
state_labs <- c(neu = "neutral", amp = "gain", bamp = "balanced gain",
                del = "loss", bdel = "balanced loss", loh = "copy-neutral LOH")
pub_theme <- theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        plot.caption = element_text(size = 8, colour = "grey30", hjust = 0),
        plot.background = element_rect(fill = "white", colour = NA),
        legend.key.size = grid::unit(10, "pt"))

write_tab <- function(name, d) {
  f <- file.path(figdir, sprintf("%s_numbat_%s.csv", sample_id, name))
  ok <- tryCatch({ fwrite(as.data.table(d), f); TRUE }, error = function(e) {
    message(sprintf("[%s] table %s FAILED: %s", sample_id, name, conditionMessage(e))); FALSE })
  manifest[[paste0("table_", name)]] <<- data.table(
    sample = sample_id, figure = paste0("table_", name),
    status = if (ok) "written" else "failed", reason = if (ok) NA_character_ else "write error")
  if (ok) message(sprintf("[%s] %-24s written (%d rows)", sample_id, paste0("table_", name), NROW(d)))
  invisible(ok)
}

seg_tab <- NULL
if (have(segs_consensus)) {
  seg_tab <- tryCatch({
    s <- as.data.table(segs_consensus)
    s[, state := as.character(if ("cnv_state_post" %in% names(s)) cnv_state_post else cnv_state)]
    keep <- intersect(c("CHROM", "seg", "seg_cons", "state", "cnv_state", "seg_start", "seg_end",
                        "LLR", "LLR_x", "LLR_y", "n_genes", "n_snps",
                        "p_amp", "p_del", "p_loh", "p_bamp", "p_bdel", "theta_mle", "phi_mle"), names(s))
    s <- s[, ..keep]
    s[, size_Mb := round((seg_end - seg_start) / 1e6, 3)]
    # Cells carrying each segment, from the per-cell posterior already loaded.
    # summarise() rather than as.data.table(): joint_post is one row per cell x
    # segment and runs to GBs on a large group, so it is not copied.
    if (have(joint_post) && all(c("seg", "p_cnv") %in% names(joint_post))) {
      prev <- joint_post %>% group_by(seg) %>%
        summarise(cells_scored = n(), cells_p_gt_0.5 = sum(p_cnv > 0.5, na.rm = TRUE),
                  mean_p_cnv = mean(p_cnv, na.rm = TRUE), .groups = "drop") %>%
        as.data.table()
      prev[, seg := as.character(seg)]
      s[, seg := as.character(seg)]
      s <- merge(s, prev, by = "seg", all.x = TRUE, sort = FALSE)
      s[, pct_cells_carrying := round(100 * cells_p_gt_0.5 / cells_scored, 2)]
    }
    s[, CHROM := factor(as.character(CHROM), levels = as.character(1:22))]
    setorder(s, CHROM, seg_start)
    s[, group := sample_id]
    setcolorder(s, "group")
    s
  }, error = function(e) { message(sprintf("[%s] segment table FAILED: %s", sample_id, conditionMessage(e))); NULL })
  if (!is.null(seg_tab)) write_tab("segments", seg_tab)
}

# Clone genotypes: GT_opt is the comma-separated list of segments a clone
# carries; the normal clone has an empty genotype.
clone_tab <- NULL; clone_seg <- NULL
if (have(clone_post) && "clone_opt" %in% names(clone_post)) {
  clone_tab <- tryCatch({
    cp <- as.data.table(clone_post)
    if (!"GT_opt" %in% names(cp)) cp[, GT_opt := NA_character_]
    if (!"compartment_opt" %in% names(cp)) cp[, compartment_opt := NA_character_]
    ct <- cp[, .(cells = .N,
                 genotype = { g <- unique(as.character(GT_opt)); g <- g[!is.na(g)]; if (length(g)) g[1] else "" },
                 compartment = { x <- table(compartment_opt); if (length(x)) names(x)[which.max(x)] else NA_character_ },
                 mean_p_opt = if ("p_opt" %in% names(cp)) round(mean(p_opt, na.rm = TRUE), 4) else NA_real_,
                 median_p_cnv = if ("p_cnv" %in% names(cp)) round(as.numeric(median(p_cnv, na.rm = TRUE)), 4) else NA_real_),
             by = .(clone = clone_opt)]
    ct[, pct_cells := round(100 * cells / sum(cells), 2)]
    ct[, n_segments := vapply(strsplit(genotype, ","), function(x) sum(nzchar(trimws(x))), integer(1))]
    setorder(ct, clone)
    ct[, group := sample_id]
    setcolorder(ct, "group")
    ct
  }, error = function(e) { message(sprintf("[%s] clone table FAILED: %s", sample_id, conditionMessage(e))); NULL })
  if (!is.null(clone_tab)) {
    write_tab("clones", clone_tab)
    clone_seg <- tryCatch(rbindlist(lapply(seq_len(nrow(clone_tab)), function(k) {
      g <- trimws(strsplit(clone_tab$genotype[k], ",")[[1]]); g <- g[nzchar(g)]
      if (!length(g)) return(NULL)
      data.table(group = sample_id, clone = clone_tab$clone[k], seg = g)
    })), error = function(e) NULL)
    if (have(clone_seg)) write_tab("clone_segments", clone_seg)
  }
}

# One-row group summary, so groups can be stacked into a cohort table.
tryCatch({
  st <- if (!is.null(seg_tab)) seg_tab$state else character(0)
  mb <- function(x) if (!is.null(seg_tab)) round(sum(seg_tab$size_Mb[seg_tab$state %in% x], na.rm = TRUE), 1) else NA_real_
  write_tab("summary", data.table(
    group = sample_id, iteration = i, cells = n_cells,
    segments = length(st), segments_changed = sum(st != "neu"),
    gain_segments = sum(st %in% c("amp", "bamp")), loss_segments = sum(st %in% c("del", "bdel")),
    loh_segments = sum(st == "loh"),
    Mb_gain = mb(c("amp", "bamp")), Mb_loss = mb(c("del", "bdel")), Mb_loh = mb("loh"),
    clones = if (!is.null(clone_tab)) nrow(clone_tab) else 0L,
    tumour_cells = if (!is.null(clone_tab)) sum(clone_tab$cells[clone_tab$compartment %in% "tumor"]) else NA_integer_,
    normal_cells = if (!is.null(clone_tab)) sum(clone_tab$cells[clone_tab$compartment %in% "normal"]) else NA_integer_))
}, error = function(e) message(sprintf("[%s] summary table FAILED: %s", sample_id, conditionMessage(e))))

# 9. Clone composition: how many cells each clone holds, and what it carries.
fig("clone_composition", list(clone_tab = clone_tab),
    width = 7.5, height = max(2.8, 0.45 * NROW(clone_tab) + 1.6), dpi = 300,
    {
      d <- copy(clone_tab)
      short_gt <- vapply(strsplit(d$genotype, ","), function(x) {
        x <- trimws(x[nzchar(trimws(x))])
        if (!length(x)) "no CNV (normal)" else if (length(x) <= 6) paste(x, collapse = ", ")
        else paste0(paste(x[1:6], collapse = ", "), sprintf(" +%d", length(x) - 6))
      }, character(1))
      d[, lab := factor(sprintf("clone %s: %s", clone, short_gt),
                        levels = rev(sprintf("clone %s: %s", clone, short_gt)))]
      d[, compartment := ifelse(is.na(compartment), "unassigned", compartment)]
      ggplot(d, aes(x = cells, y = lab, fill = compartment)) +
        geom_col(width = 0.7) +
        geom_text(aes(label = sprintf("%s (%.1f%%)", format(cells, big.mark = ","), pct_cells)),
                  hjust = -0.08, size = 3) +
        scale_x_continuous(expand = expansion(mult = c(0, 0.25)), labels = scales::comma) +
        scale_fill_manual(values = c(tumor = "#b32020", normal = "#4a7fb5", unassigned = "grey60"),
                          name = NULL) +
        labs(title = sprintf("%s: Numbat clone composition", sample_id),
             subtitle = sprintf("%s cells in %d clone(s); label = segments the clone carries",
                                format(sum(d$cells), big.mark = ","), nrow(d)),
             x = "cells", y = NULL) +
        pub_theme
    })

# 10. Genome-wide segment map: the consensus on top, then one row per clone
#     showing which consensus segments it carries. The same events as figure 3,
#     but on a true genomic axis (chromosomes proportional to their length) and
#     resolved by clone -- the figure a manuscript panel is usually built from.
fig("genome_segments_by_clone", list(seg_tab = seg_tab),
    width = 12, height = 1.6 + 0.42 * (1 + NROW(clone_tab)), dpi = 300,
    {
      g <- as.data.table(gtf_use)[, .(len = max(as.numeric(gene_end), na.rm = TRUE)),
                                  by = .(CHROM = as.character(CHROM))]
      g <- g[CHROM %in% as.character(1:22)]
      sl <- seg_tab[, .(len2 = max(seg_end)), by = .(CHROM = as.character(CHROM))]
      g <- merge(g, sl, by = "CHROM", all = TRUE)
      g[, len := pmax(len, len2, na.rm = TRUE)][, len2 := NULL]
      g <- g[order(as.integer(CHROM))]
      g[, offset := c(0, cumsum(as.numeric(len))[-.N])]
      g[, mid := offset + len / 2][, shade := seq_len(.N) %% 2 == 0]
      s <- merge(copy(seg_tab)[, CHROM := as.character(CHROM)], g[, .(CHROM, offset)], by = "CHROM")
      s[, `:=`(x0 = offset + seg_start, x1 = offset + seg_end)]
      rows <- list(s[, .(row = "consensus", x0, x1, state)])
      if (have(clone_tab) && have(clone_seg)) {
        key <- if (any(clone_seg$seg %in% s$seg)) "seg" else if ("seg_cons" %in% names(s)) "seg_cons" else "seg"
        for (k in clone_tab$clone) {
          carried <- clone_seg[clone == k, seg]
          sk <- s[get(key) %in% carried & state != "neu"]
          rows[[length(rows) + 1L]] <- if (nrow(sk)) sk[, .(row = paste("clone", k), x0, x1, state)]
                                       else data.table(row = paste("clone", k), x0 = NA_real_, x1 = NA_real_, state = NA_character_)
        }
      }
      r <- rbindlist(rows)
      lv <- unique(r$row)
      r[, row := factor(row, levels = rev(lv))]
      r[, y := as.integer(row)]
      r <- r[!is.na(state) & state != "neu" | row == "consensus"]
      ny <- length(lv)
      ggplot() +
        geom_rect(data = g[shade == TRUE], aes(xmin = offset, xmax = offset + len, ymin = 0.5, ymax = ny + 0.5),
                  fill = "grey95") +
        geom_rect(data = r[!is.na(x0)], aes(xmin = x0, xmax = x1, ymin = y - 0.38, ymax = y + 0.38, fill = state)) +
        geom_vline(xintercept = g$offset, colour = "grey80", linewidth = 0.2) +
        scale_fill_manual(values = state_cols, labels = state_labs, name = NULL, drop = TRUE) +
        scale_x_continuous(breaks = g$mid, labels = g$CHROM, expand = c(0, 0)) +
        scale_y_continuous(breaks = seq_len(ny), labels = rev(lv), expand = c(0, 0)) +
        labs(title = sprintf("%s: Numbat copy-number segments across the genome", sample_id),
             subtitle = paste("Top row: consensus across all cells (grey = copy-neutral).",
                              "Clone rows: segments in that clone's final genotype",
                              "(Numbat keeps only segments that pass its LLR filters)."),
             x = "chromosome", y = NULL) +
        pub_theme +
        theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
              legend.position = "bottom")
    })

# 11. How widely each called segment is carried: % of cells with posterior > 0.5.
fig("segment_prevalence",
    list(seg_prev = if (!is.null(seg_tab) && "pct_cells_carrying" %in% names(seg_tab) &&
                        any(seg_tab$state != "neu")) TRUE else NULL),
    width = 9, height = 4.2, dpi = 300,
    {
      d <- seg_tab[state != "neu" & !is.na(pct_cells_carrying)]
      # Numbat's segment ids already start with the chromosome ("7c").
      d[, lab := factor(as.character(seg), levels = unique(as.character(seg)))]
      ggplot(d, aes(x = lab, y = pct_cells_carrying, colour = state)) +
        geom_segment(aes(xend = lab, y = 0, yend = pct_cells_carrying), linewidth = 0.6) +
        geom_point(aes(size = size_Mb)) +
        scale_colour_manual(values = state_cols, labels = state_labs, name = NULL, drop = TRUE) +
        scale_size_area(max_size = 5, name = "segment (Mb)") +
        scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
        labs(title = sprintf("%s: cells carrying each called segment", sample_id),
             subtitle = sprintf("%d changed segment(s) with a per-cell posterior, in genome order; %s cells scored",
                                nrow(d), if (is.na(n_cells)) "?" else format(n_cells, big.mark = ",")),
             x = "segment", y = "% cells with posterior > 0.5") +
        pub_theme +
        theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
    })

# ---- manifest -------------------------------------------------------------
man <- rbindlist(manifest, fill = TRUE)
if (!nrow(man)) man <- data.table(sample = sample_id, figure = NA_character_,
                                  status = "none", reason = "no figure attempted")
man[, cells := n_cells][, segments := n_segs][, iteration := i]
fwrite(man, file.path(datadir, paste0(sample_id, "_numbat_figure_manifest.tsv")), sep = "\t")

message(sprintf("[%s] %d drawn, %d table(s) written, %d skipped, %d failed", sample_id,
                man[status == "drawn", .N], man[status == "written", .N],
                man[status == "skipped", .N], man[status == "failed", .N]))

# A sample that drew nothing is a RESULT, not a task failure: it means Numbat
# found no clonal structure in it. Exiting non-zero here would take the whole
# cohort's figures down with it.
quit(save = "no", status = 0)
