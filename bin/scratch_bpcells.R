#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# scratch_bpcells.R -- open a SCRATCH Seurat object whose counts live on disk.
#
# WHY THIS EXISTS
# A cohort with more than 2^31-1 non-zero counts cannot be held as an ordinary
# in-memory sparse matrix (dgCMatrix), so the pipeline keeps its RNA layers as
# BPCells matrices backed by ONE on-disk folder, `bpcells_counts/`, written at
# QC. The .RDS then holds everything else (metadata, clusters, reductions,
# annotations) plus a POINTER to that folder -- and BPCells records the pointer
# as an ABSOLUTE path. Move the folder (a new Nextflow task, a download from
# Cirro, a different computer) and the pointer is stale: the object loads, and
# the first operation that touches counts fails with "Missing directory".
#
# scratch_read_object() loads the object and re-points every BPCells layer at
# the folder where it actually is now. Values are unchanged; only the recorded
# path is rewritten. Objects small enough to be held in memory contain no
# BPCells layers, and for them this is exactly readRDS().
#
# FOR RESEARCHERS
#   source("scratch_bpcells.R")
#   obj <- scratch_read_object("annotation/data/scratch_annotated_object.RDS")
# The folder is found automatically when the pipeline's output layout is kept
# (it is published at <project>/qc/data/bpcells_counts). Otherwise pass it:
#   obj <- scratch_read_object("my.RDS", store = "/path/to/bpcells_counts")
# Requires the BPCells R package (only when the object has on-disk layers):
#   remotes::install_github("bnprks/BPCells/r@v0.3.1")
#
# INSIDE THE PIPELINE
# Each process that opens the object stages the folder at data/bpcells_counts,
# which is the first place searched.
# ---------------------------------------------------------------------------

.scratch_bp_dirs <- function(m) {
  if (methods::is(m, "MatrixDir")) return(m@dir)
  out <- character(0)
  if (methods::.hasSlot(m, "matrix"))      out <- c(out, .scratch_bp_dirs(m@matrix))
  if (methods::.hasSlot(m, "matrix_list")) out <- c(out, unlist(lapply(m@matrix_list, .scratch_bp_dirs)))
  out
}

.scratch_bp_reroot <- function(m, new_dir) {
  if (methods::is(m, "MatrixDir")) { m@dir <- new_dir; return(m) }
  if (methods::.hasSlot(m, "matrix"))      m@matrix      <- .scratch_bp_reroot(m@matrix, new_dir)
  if (methods::.hasSlot(m, "matrix_list")) m@matrix_list <- lapply(m@matrix_list, .scratch_bp_reroot, new_dir = new_dir)
  m
}

# Shape recorded for the on-disk matrix at the bottom of a lazy chain.
.scratch_bp_leaf_dim <- function(m) {
  if (methods::is(m, "MatrixDir")) return(m@dim)
  if (methods::.hasSlot(m, "matrix")) return(.scratch_bp_leaf_dim(m@matrix))
  if (methods::.hasSlot(m, "matrix_list") && length(m@matrix_list)) return(.scratch_bp_leaf_dim(m@matrix_list[[1]]))
  NULL
}

# Every (assay, layer) whose matrix is a BPCells IterableMatrix.
.scratch_bp_layers <- function(obj) {
  out <- list()
  for (a in SeuratObject::Assays(obj)) {
    for (ln in SeuratObject::Layers(obj, assay = a)) {
      m <- SeuratObject::LayerData(obj, assay = a, layer = ln)
      if (methods::is(m, "IterableMatrix")) out[[length(out) + 1L]] <- list(assay = a, layer = ln)
    }
  }
  out
}

#' TRUE when any layer of `obj` is an on-disk BPCells matrix.
scratch_has_bpcells <- function(obj) length(.scratch_bp_layers(obj)) > 0L

# A folder is a BPCells matrix dir when it holds the files write_matrix_dir()
# writes. NO_FILE placeholders (a plain file) and empty dirs are rejected.
.scratch_is_store <- function(d) {
  dir.exists(d) && (file.exists(file.path(d, "shape")) || file.exists(file.path(d, "idxptr")) ||
                    file.exists(file.path(d, "version")))
}

# Where to look, in order: the task-staged path, next to the RDS, then the
# pipeline's published layout walking up from the RDS (<project>/qc/data/...).
.scratch_store_candidates <- function(rds) {
  here <- dirname(normalizePath(rds, mustWork = FALSE))
  ups  <- Reduce(function(p, i) dirname(p), seq_len(4), accumulate = TRUE, init = here)
  unique(c(file.path("data", "bpcells_counts"),
           file.path(here, "bpcells_counts"),
           file.path(ups, "qc", "data", "bpcells_counts"),
           file.path(ups, "data", "bpcells_counts")))
}

#' Re-point every BPCells layer of `obj` at `store`. Values are not touched.
scratch_bpcells_reroot <- function(obj, store, verbose = TRUE) {
  store <- normalizePath(store, mustWork = TRUE)
  for (al in .scratch_bp_layers(obj)) {
    m    <- SeuratObject::LayerData(obj, assay = al$assay, layer = al$layer)
    dirs <- unique(.scratch_bp_dirs(m))
    if (!length(dirs) || identical(dirs, store)) next
    # This pipeline writes ONE store per object. Several roots folded onto one
    # folder would silently return wrong counts, so refuse instead.
    if (length(dirs) > 1L)
      stop(sprintf("Layer %s/%s is backed by %d different BPCells folders (%s); refusing to point them all at %s.",
                   al$assay, al$layer, length(dirs), paste(dirs, collapse = ", "), store), call. = FALSE)
    SeuratObject::LayerData(obj, assay = al$assay, layer = al$layer) <- .scratch_bp_reroot(m, store)
    if (verbose) message(sprintf("BPCells layer %s/%s: %s -> %s", al$assay, al$layer, dirs, store))
  }
  obj
}

#' Load a SCRATCH Seurat object, re-pointing on-disk layers at their folder.
#' @param rds   path to the .RDS
#' @param store the bpcells_counts folder; found automatically when NULL
scratch_read_object <- function(rds, store = NULL, verbose = TRUE) {
  obj <- tryCatch(readRDS(rds), error = function(e) {
    if (grepl("BPCells", conditionMessage(e)))
      stop(paste0("This object keeps its counts on disk with BPCells, which is not installed.\n",
                  "  Install it with: remotes::install_github('bnprks/BPCells/r@v0.3.1')\n",
                  "  Original error: ", conditionMessage(e)), call. = FALSE)
    stop(e)
  })
  if (!inherits(obj, "Seurat") || !scratch_has_bpcells(obj)) return(obj)

  suppressPackageStartupMessages(requireNamespace("BPCells", quietly = TRUE))
  if (is.null(store)) {
    cand  <- .scratch_store_candidates(rds)
    store <- Find(.scratch_is_store, cand)
    if (is.null(store))
      stop(paste0("This object keeps its counts on disk (BPCells), but the bpcells_counts folder was not found.\n",
                  "  Looked in:\n    ", paste(cand, collapse = "\n    "), "\n",
                  "  Pass it explicitly: scratch_read_object(rds, store = '/path/to/bpcells_counts').\n",
                  "  In the pipeline's output it is <project>/qc/data/bpcells_counts."), call. = FALSE)
  } else if (!.scratch_is_store(store)) {
    stop(sprintf("'%s' is not a BPCells matrix folder.", store), call. = FALSE)
  }
  obj <- scratch_bpcells_reroot(obj, store, verbose = verbose)

  # Touch one small block so a wrong or incomplete folder fails HERE, naming
  # the folder, rather than hours later inside an unrelated function.
  al <- .scratch_bp_layers(obj)[[1]]
  m  <- SeuratObject::LayerData(obj, assay = al$assay, layer = al$layer)
  ok <- tryCatch({ invisible(as.matrix(m[seq_len(min(3L, nrow(m))), seq_len(min(3L, ncol(m)))])); TRUE },
                 error = function(e) conditionMessage(e))
  if (!isTRUE(ok))
    stop(sprintf("Re-pointed the counts at '%s' but could not read them: %s", store, ok), call. = FALSE)
  # The folder must be the one this object was built on: same shape as the
  # matrix recorded inside the object. A folder from another run would
  # otherwise be read silently with the wrong cells.
  rec <- .scratch_bp_leaf_dim(m)
  got <- dim(BPCells::open_matrix_dir(store))
  if (!is.null(rec) && !identical(as.integer(rec), as.integer(got)))
    stop(sprintf("The folder '%s' holds a %d x %d matrix but this object was built on %d x %d; is it from another run?",
                 store, got[1], got[2], rec[1], rec[2]), call. = FALSE)
  obj
}

#' Per-group mean expression; Seurat::AverageExpression() for any object.
#'
#' Seurat (5.0 through 5.6) cannot average a BPCells layer: PseudobulkExpression
#' compares the matrix with Inf and errors ("comparison (==) is possible only for
#' atomic and list types"). For an in-memory layer this simply calls
#' AverageExpression() and returns its $RNA-style matrix. For an on-disk layer it
#' computes the same quantity with BPCells, using Seurat's own convention:
#' the `data` layer is averaged in non-log space (mean of expm1) and reported
#' that way, `counts` and `scale.data` are averaged as stored.
#' @return a dense genes x groups matrix, columns in factor-level order
scratch_average_expression <- function(obj, group.by, layer = "data", assay = "RNA", features = NULL) {
  m <- SeuratObject::LayerData(obj, assay = assay, layer = layer)
  if (!methods::is(m, "IterableMatrix")) {
    res <- Seurat::AverageExpression(obj, assay = assay, layer = layer, group.by = group.by,
                                     features = features, return.seurat = FALSE)[[assay]]
    return(as.matrix(res))
  }
  if (!is.null(features)) m <- m[intersect(features, rownames(m)), , drop = FALSE]
  g <- obj[[group.by, drop = TRUE]]
  g <- if (is.factor(g)) droplevels(g) else factor(g)
  keep <- !is.na(g)
  m <- m[, keep, drop = FALSE]; g <- g[keep]
  if (layer == "data") m <- expm1(m)
  # cells x groups indicator, scaled so the product is a per-group MEAN
  ind <- Matrix::sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1 / as.numeric(table(g))[as.integer(g)],
                              dims = c(length(g), nlevels(g)), dimnames = list(colnames(m), levels(g)))
  res <- as.matrix(m %*% as.matrix(ind))
  dimnames(res) <- list(rownames(m), levels(g))
  res
}

#' Bring on-disk layers into memory when they fit.
#'
#' A subset of a large cohort (one cell population, one patient) is usually far
#' below the 2^31-1 non-zero limit. Realising it makes every later step identical
#' to the in-memory pipeline: BPCells keeps normalised values as 32-bit floats,
#' and on a re-clustered subset that is enough to move borderline cells
#' (measured: 2.2% of T-cell state labels changed, 2026-12-18). Counts are
#' integers, so realising them is exact. Layers stay on disk when they do not fit.
#' @return the object, with BPCells layers as dgCMatrix (scale.data: dense)
scratch_bring_into_memory <- function(obj, ceiling = 2^31 - 1, verbose = TRUE) {
  layers <- .scratch_bp_layers(obj)
  if (!length(layers)) return(obj)
  for (al in layers) {
    m <- SeuratObject::LayerData(obj, assay = al$assay, layer = al$layer)
    nnz <- if (startsWith(al$layer, "scale.data")) 0 else
      sum(as.numeric(BPCells::matrix_stats(m, row_stats = "nonzero")$row_stats["nonzero", ]))
    if (nnz > ceiling) {
      if (verbose) message(sprintf("%s/%s: %s non-zeros, kept on disk", al$assay, al$layer, format(nnz, big.mark = ",")))
      next
    }
    SeuratObject::LayerData(obj, assay = al$assay, layer = al$layer) <-
      if (startsWith(al$layer, "scale.data")) as.matrix(m) else methods::as(m, "dgCMatrix")
    if (verbose) message(sprintf("%s/%s: brought into memory (%s non-zeros)", al$assay, al$layer, format(nnz, big.mark = ",")))
  }
  obj
}

#' Sample at most `cap` of the cells `bc`, spread evenly over the groups `by`.
#'
#' Each group (sample, patient) gets an equal share; what a small group cannot
#' use is handed to the others, so a capped population still represents every
#' group instead of mostly the largest. With `by = NULL` it is a plain random
#' sample. Call set.seed() first for a reproducible draw.
#' @return the kept cell names (all of `bc` when it is not over `cap`)
scratch_sample_even <- function(bc, by = NULL, cap) {
  if (length(bc) <= cap) return(bc)
  if (is.null(by)) return(sample(bc, cap))
  grp  <- split(bc, by)
  left <- vapply(grp, length, integer(1))
  take <- integer(length(grp)); rem <- as.integer(cap)
  while (rem > 0L && any(left > 0L)) {
    idx <- which(left > 0L)
    # Fewer cells left to hand out than groups: one more each to `rem` of them.
    if (rem < length(idx)) idx <- idx[sample.int(length(idx), rem)]
    add <- pmin(left[idx], max(1L, rem %/% length(idx)))
    take[idx] <- take[idx] + add; left[idx] <- left[idx] - add; rem <- rem - sum(add)
  }
  unlist(Map(function(x, k) if (k > 0L) sample(x, k) else character(0), grp, take), use.names = FALSE)
}
