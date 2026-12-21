# =============================================================================
# scratch_pub.R -- the SCRATCH report design system
# =============================================================================
# One look and one structure for every SCRATCH report, ported from the
# TCRtoolkit master summary (bin/tcrtk_figures.R, MASTER_SUMMARY/_ms_setup.qmd)
# so the two pipelines read as one product.
#
# Structure of a step (what every report section is built from):
#   pub_step()      **What this step did.** / **How to read it.**
#   pub_tiles()     the headline numbers, before any figure
#   pub_fig()       an interactive figure with a numbered caption that says
#                   what to look for ("Figure 3. Title. Read it like this.")
#   pub_table()     a searchable, sortable, exportable table, numbered
#   pub_note()      a callout computed from the data (note / caution / ...)
#   pub_outputs()   collapsible "Where to find this step's output"
#
# Figures are NATIVE plotly (plot_ly), not ggplotly(): ggplot2 4.x with plotly
# 4.10/4.11 makes ggplotly() fail on several geoms ("subscript out of bounds"),
# and native traces give full control of hover text. Every builder returns a
# plotly object with the house layout applied; pub_fig() adds the caption.
# Point clouds use WebGL (scattergl) and are downsampled above `max_points`,
# with the caption saying so.
#
# Needs: plotly, htmltools, htmlwidgets, DT (all in every SCRATCH image).
# =============================================================================

suppressPackageStartupMessages({
  library(plotly); library(htmltools)
})

# ---- palette and type --------------------------------------------------------
# Colour-blind-checked categorical palette shared with TCRtoolkit.
PUB_PAL   <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
               "#008300", "#6250d6", "#e34948")
PUB_INK   <- "#1a1a1a"
PUB_MUTED <- "#6b6b6b"
PUB_GRID  <- "#ebebeb"
PUB_FONT  <- "Inter, 'Helvetica Neue', Arial, sans-serif"
# Status colours, always paired with a word or glyph (never colour alone).
PUB_STATE <- c(good = "#1baf7a", warning = "#eda100", critical = "#e34948",
               info = "#2a78d6", neutral = "#9a9a9a")
# Sequential (low -> high) and diverging ramps for heatmaps / continuous colour.
PUB_SEQ <- c("#f2f6fc", "#c6dbf3", "#8fb7e6", "#4f8fd6", "#2a6bb8", "#174a87", "#0b2c55")
PUB_DIV <- c("#2a6bb8", "#8fb7e6", "#f4f4f4", "#f3a77f", "#c4412c")

pub_cols <- function(n) {
  if (n <= length(PUB_PAL)) return(PUB_PAL[seq_len(n)])
  grDevices::colorRampPalette(c(PUB_PAL, "#4d4d4d", "#b15928", "#6a3d9a", "#ff7f00"))(n)
}

# ---- numbering ---------------------------------------------------------------
.pub <- new.env()
.pub$fig <- 0L; .pub$tab <- 0L
pub_reset <- function() { .pub$fig <- 0L; .pub$tab <- 0L; invisible() }

pub_fmt <- function(x, digits = 0) {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) return("–")
  if (is.numeric(x)) {
    d <- ifelse(!is.na(x) & abs(x - round(x)) < 1e-9, 0, digits)
    vapply(seq_along(x), function(i) {
      if (is.na(x[i])) return("–")
      # Small non-zero values keep 3 significant figures: rounding 7.9e-04 to
      # 2 decimals printed "0.00", which reads as no signal at all.
      if (x[i] != 0 && abs(x[i]) < 10^-digits) return(formatC(signif(x[i], 3), format = "g", digits = 3))
      formatC(round(x[i], d[i]), format = "f", digits = d[i], big.mark = ",")
    }, character(1))
  }
  else as.character(x)
}
pub_pct <- function(x, digits = 1) if (is.na(x)) "–" else sprintf(paste0("%.", digits, "f%%"), x)

# ---- text blocks -------------------------------------------------------------
#' "What this step did" / "How to read it" paragraphs. Call from a chunk with
#' `results: asis`.
pub_step <- function(what = NULL, how = NULL) {
  out <- character(0)
  if (!is.null(what)) out <- c(out, paste0("**What this step did.** ", what))
  if (!is.null(how))  out <- c(out, paste0("**How to read it.** ", how))
  cat("\n\n", paste(out, collapse = "\n\n"), "\n\n", sep = "")
}

#' A callout. `results: asis`.
pub_note <- function(text, type = c("note", "tip", "important", "warning", "caution"),
                     title = NULL) {
  type <- match.arg(type)
  hdr <- if (!is.null(title)) paste0("\n## ", title, "\n") else ""
  cat(sprintf('\n\n::: {.callout-%s appearance="%s"}%s\n%s\n:::\n\n',
              type, if (is.null(title)) "simple" else "default", hdr, text))
}

# ---- headline tiles ----------------------------------------------------------
#' @param items list of list(value=, label=, sub=, state=) ; state one of
#'   good / warning / critical / info / neutral (adds a coloured edge + glyph)
pub_tiles_html <- function(items) {
  items <- Filter(function(i) !is.null(i$value) && !all(is.na(i$value)), items)
  if (!length(items)) return("")
  glyph <- c(good = "✓", warning = "!", critical = "✕", info = "", neutral = "")
  tiles <- vapply(items, function(i) {
    st  <- if (is.null(i$state)) "info" else i$state
    col <- PUB_STATE[[st]]
    g   <- glyph[[st]]
    sprintf(paste0('<div class="pub-tile" style="border-left-color:%s">',
                   '<div class="pub-tile-v">%s%s</div><div class="pub-tile-l">%s</div>%s</div>'),
            col, htmlEscape(as.character(i$value)),
            if (nzchar(g)) sprintf(' <span class="pub-glyph" style="color:%s">%s</span>', col, g) else "",
            htmlEscape(i$label),
            if (!is.null(i$sub) && nzchar(i$sub)) sprintf('<div class="pub-tile-s">%s</div>', i$sub) else "")
  }, character(1))
  paste0('<div class="pub-tiles">', paste(tiles, collapse = ""), '</div>')
}
pub_tiles <- function(items) cat("\n\n```{=html}\n", pub_tiles_html(items), "\n```\n\n", sep = "")

# ---- "where to find this step's output" -------------------------------------
#' @param ... list("relative/path", "what it holds (markdown-free HTML ok)")
pub_outputs <- function(..., title = "Where to find this step’s output") {
  rows <- list(...)
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(invisible())
  tr <- vapply(rows, function(r) sprintf("<tr><td><code>%s</code></td><td>%s</td></tr>",
                                         htmlEscape(r[[1]]), r[[2]]), character(1))
  cat(sprintf(paste0('\n\n```{=html}\n<details class="pub-outputs"><summary>%s</summary>',
                     '<table><thead><tr><th>File</th><th>What it holds</th></tr></thead>',
                     '<tbody>%s</tbody></table></details>\n```\n\n'), title, paste(tr, collapse = "")))
}

# ---- figures -----------------------------------------------------------------
#' House layout for a plotly figure. Values a figure sets itself win.
pub_layout <- function(p, title = NULL, xlab = NULL, ylab = NULL, height = NULL,
                       legend = TRUE, ...) {
  ax <- function(lbl) list(title = list(text = lbl, font = list(size = 13, color = PUB_INK)),
                           showline = TRUE, linecolor = "#9a9a9a", linewidth = 1,
                           ticks = "outside", tickcolor = "#9a9a9a", ticklen = 4,
                           gridcolor = PUB_GRID, zeroline = FALSE,
                           tickfont = list(size = 11, color = "#333333"))
  extra <- list(...)
  # Merge rather than pass twice: a second `yaxis =` was silently dropped, which
  # is how log axes came out linear.
  base <- list(
    title = if (!is.null(title)) list(text = sprintf("<b>%s</b>", title), x = 0, xanchor = "left",
                                      font = list(size = 15, color = PUB_INK)) else NULL,
    font = list(family = PUB_FONT, color = PUB_INK, size = 12),
    paper_bgcolor = "white", plot_bgcolor = "white",
    xaxis = ax(xlab), yaxis = ax(ylab),
    showlegend = !isFALSE(legend),
    legend = if (is.list(legend)) legend else list(orientation = "h", x = 0, y = -0.18, font = list(size = 11)),
    hoverlabel = list(bgcolor = "white", bordercolor = "#cccccc", font = list(family = PUB_FONT, size = 12)),
    margin = list(l = 70, r = 20, t = if (is.null(title)) 20 else 50, b = 60))
  for (k in names(extra)) {
    base[[k]] <- if (is.list(base[[k]]) && is.list(extra[[k]])) utils::modifyList(base[[k]], extra[[k]]) else extra[[k]]
  }
  p <- do.call(plotly::layout, c(list(p), base))
  # The WIDGET height (the div), not only the layout height: plotly draws at
  # the layout height but the page reserves the widget's (400px default), so a
  # taller figure overflowed into its caption and a shorter one left a gap.
  if (!is.null(height)) { p$x$layout$height <- height; p$height <- height }
  p$sizingPolicy$browser$fill <- FALSE
  p$sizingPolicy$knitr$figure <- FALSE
  plotly::config(p, displaylogo = FALSE,
                 modeBarButtonsToRemove = c("select2d", "lasso2d", "autoScale2d", "toggleSpikelines"),
                 toImageButtonOptions = list(format = "svg", filename = "scratch_figure", scale = 1))
}

#' Interactive figure + numbered caption. Returns a tagList (print it).
#' @param prefix letter before the number ("Figure Q3."), e.g. the stage code.
pub_fig <- function(widget, title, text = "", prefix = "") {
  .pub$fig <- .pub$fig + 1L
  cap <- sprintf('<p class="pub-caption"><strong>Figure %s%d. %s.</strong> %s</p>',
                 prefix, .pub$fig, title, text)
  htmltools::tagList(htmltools::div(class = "pub-figbox", widget), htmltools::HTML(cap))
}

#' Caption for a STATIC figure drawn by the chunk itself (results: asis).
pub_caption <- function(title, text = "", prefix = "") {
  .pub$fig <- .pub$fig + 1L
  cat(sprintf('\n\n<p class="pub-caption"><strong>Figure %s%d. %s.</strong> %s</p>\n\n',
              prefix, .pub$fig, title, text))
}

# ---- tables ------------------------------------------------------------------
#' Searchable, sortable, exportable table with a numbered caption.
pub_table <- function(df, title = NULL, text = "", page = 10, digits = 2,
                      prefix = "", rownames = FALSE, scroll_x = NULL) {
  df <- as.data.frame(df)
  if (is.null(scroll_x)) scroll_x <- ncol(df) > 9
  num <- vapply(df, is.numeric, logical(1))
  .pub$tab <- .pub$tab + 1L
  cap <- if (!is.null(title))
    htmltools::HTML(sprintf('<p class="pub-caption pub-tabcap"><strong>Table %s%d. %s.</strong> %s</p>',
                            prefix, .pub$tab, title, text)) else NULL
  if (!requireNamespace("DT", quietly = TRUE))
    return(htmltools::tagList(cap, pub_table_html(df, page = page, digits = digits)))
  small <- nrow(df) <= max(page, 15)
  if (small) page <- max(page, nrow(df))
  w <- DT::datatable(df, rownames = rownames, class = "compact stripe hover",
         extensions = "Buttons", filter = if (small) "none" else "top",
         options = list(pageLength = page, dom = if (small) "Bt" else "Bfrtip", scrollX = scroll_x,
                        buttons = list(list(extend = "csv", text = "CSV"), list(extend = "copy", text = "Copy")),
                        # Sideways scrolling splits the header into its own table, which
                        # misaligns when the page font loads after the table is drawn;
                        # only wide tables need it.
                        autoWidth = FALSE, columnDefs = list(list(className = "dt-right", targets = which(num) - !rownames))))
  if (any(num)) {
    ints <- names(df)[num][vapply(df[num], function(v) all(is.na(v) | v == round(v)), logical(1))]
    dbls <- setdiff(names(df)[num], ints)
    if (length(ints)) w <- DT::formatRound(w, ints, digits = 0, mark = ",")
    if (length(dbls)) {
      # Columns of small values (scores, p-values) get significant figures, not
      # decimals, or they display as 0.00.
      small <- dbls[vapply(df[dbls], function(v) { v <- abs(v[is.finite(v) & v != 0]); length(v) && stats::median(v) < 10^-digits }, logical(1))]
      big <- setdiff(dbls, small)
      if (length(big)) w <- DT::formatRound(w, big, digits = digits, mark = ",")
      if (length(small)) w <- DT::formatSignif(w, small, digits = 3)
    }
  }
  htmltools::tagList(cap, w)
}


# Interactive table WITHOUT the DT package (absent from the cnv,
# celltrajectory, cellcommunication, tumorheterogenity and batchcorr images):
# filter box, numeric-aware click-to-sort, CSV download; self-contained HTML.
pub_table_html <- function(df, page = 10, digits = 2) {
  df <- as.data.frame(df)
  num <- vapply(df, is.numeric, logical(1))
  shown <- df
  for (j in which(num)) shown[[j]] <- pub_fmt(df[[j]], digits)
  esc <- function(x) { x <- as.character(x); x[is.na(x)] <- ""; htmltools::htmlEscape(x) }
  id <- paste0("pt", paste(sample(c(letters, 0:9), 10, TRUE), collapse = ""))
  head <- paste0(sprintf("<th data-c='%d' class='%s'>%s</th>", seq_along(df) - 1L, ifelse(num, "num", ""), esc(names(df))), collapse = "")
  body <- paste0(apply(shown, 1, function(r) paste0("<tr>", paste0(sprintf("<td class='%s'>%s</td>", ifelse(num, "num", ""), esc(r)), collapse = ""), "</tr>")), collapse = "")
  q <- function(v) { v <- as.character(v); v[is.na(v)] <- ""; ifelse(grepl('[,"\n]', v), paste0('"', gsub('"', '""', v), '"'), v) }
  csv <- paste(c(paste(q(names(df)), collapse = ","), apply(df, 1, function(r) paste(q(r), collapse = ","))), collapse = "\n")
  htmltools::HTML(paste0(
    "<div class='pt-wrap' id='", id, "'><div class='pt-bar'><input class='pt-q' placeholder='Filter rows…'>",
    "<span class='pt-n'></span><a class='pt-dl' download='table.csv' href='data:text/csv;charset=utf-8,",
    utils::URLencode(csv, reserved = TRUE), "'>CSV</a></div>",
    "<div class='pt-scroll' style='max-height:", 32 * max(page, 6) + 40, "px'><table class='pt'><thead><tr>", head,
    "</tr></thead><tbody>", body, "</tbody></table></div></div>",
    "<script>(function(){var w=document.getElementById('", id, "');if(!w)return;var tb=w.querySelector('tbody'),",
    "rows=[].slice.call(tb.rows),n=w.querySelector('.pt-n');function c(k){n.textContent=k+' of ", nrow(df), " rows';}c(rows.length);",
    "w.querySelector('.pt-q').addEventListener('input',function(e){var q=e.target.value.toLowerCase(),k=0;",
    "rows.forEach(function(r){var h=r.textContent.toLowerCase().indexOf(q)>-1;r.style.display=h?'':'none';if(h)k++;});c(k);});",
    "var d={};w.querySelectorAll('th').forEach(function(th){th.addEventListener('click',function(){var i=+th.dataset.c;d[i]=!d[i];",
    "var s=d[i]?1:-1;rows.sort(function(a,b){var x=a.cells[i].textContent,y=b.cells[i].textContent,",
    "nx=parseFloat(x.replace(/[,%\u00d7 ]/g,'')),ny=parseFloat(y.replace(/[,%\u00d7 ]/g,''));",
    "if(!isNaN(nx)&&!isNaN(ny))return(nx-ny)*s;return x.localeCompare(y)*s;});rows.forEach(function(r){tb.appendChild(r);});});});})();</script>"))
}

# ---- figure builders ---------------------------------------------------------
# Each returns a plotly object with pub_layout() applied. Height in px.

#' Bullet chart: each metric's value against its threshold, coloured by
#' pass / fail. df: metric, value, threshold, direction ("min" = must be >=,
#' "max" = must be <), unit, label (optional formatted value).
pub_bullet <- function(df, title = NULL, height = NULL) {
  df <- as.data.frame(df)
  df$ratio <- ifelse(is.na(df$value) | is.na(df$threshold) | df$threshold == 0, NA,
                     df$value / df$threshold)
  df$pass  <- ifelse(df$direction == "min", df$value >= df$threshold, df$value < df$threshold)
  df$col   <- ifelse(is.na(df$pass), PUB_STATE[["neutral"]],
                     ifelse(df$pass, PUB_STATE[["good"]], PUB_STATE[["critical"]]))
  df$word  <- ifelse(is.na(df$pass), "not reported", ifelse(df$pass, "pass", "below cutoff"))
  df$word[df$direction == "max" & df$pass %in% FALSE] <- "above cutoff"
  lab <- if (!is.null(df$label)) df$label else pub_fmt(df$value)
  df$hover <- sprintf("<b>%s</b><br>value: %s %s<br>cutoff: %s %s %s<br>%s",
                      df$metric, lab, df$unit, ifelse(df$direction == "min", "≥", "<"),
                      pub_fmt(df$threshold), df$unit, df$word)
  df$x <- pmin(df$ratio, 3)
  df$metric <- factor(df$metric, levels = rev(df$metric))
  p <- plot_ly(df, y = ~metric, x = ~x, type = "bar", orientation = "h",
               marker = list(color = ~col), text = sprintf("%s %s · %s", lab, df$unit, df$word),
               textposition = "outside", cliponaxis = FALSE, textfont = list(size = 11),
               hovertext = ~hover, hoverinfo = "text")
  p <- plotly::layout(p, shapes = list(list(type = "line", x0 = 1, x1 = 1, yref = "paper", y0 = 0, y1 = 1,
                                            line = list(color = PUB_INK, width = 1.5, dash = "dash"))),
                      annotations = list(list(x = 1, y = 1.02, yref = "paper", text = "cutoff",
                                              showarrow = FALSE, font = list(size = 10, color = PUB_MUTED))))
  pub_layout(p, title = title, xlab = "value relative to its cutoff (1 = cutoff)",
             height = if (is.null(height)) max(220, 46 * nrow(df) + 90) else height, legend = FALSE,
             xaxis = list(range = c(0, max(1.6, min(3, max(df$x, na.rm = TRUE) * 1.35))),
                          tickformat = ".1f", title = list(text = "value relative to its cutoff (1 = cutoff)")),
             margin = list(l = 190, r = 170, t = if (is.null(title)) 20 else 50, b = 50))
}

#' Distribution panel: violin + box per group, optional threshold lines and a
#' log axis. df: group, value. thresholds: named numeric (label -> value).
pub_violin <- function(df, ylab, title = NULL, thresholds = NULL, log = FALSE,
                       colours = NULL, height = 420, max_points = 20000) {
  df <- as.data.frame(df)
  df <- df[is.finite(df$value), ]
  groups <- unique(as.character(df$group))
  cols <- if (is.null(colours)) setNames(pub_cols(length(groups)), groups) else colours
  if (nrow(df) > max_points) df <- df[sample.int(nrow(df), max_points), ]
  p <- plot_ly()
  for (g in groups) {
    d <- df[df$group == g, ]
    p <- add_trace(p, data = d, x = ~group, y = ~value, type = "violin", name = g,
                   box = list(visible = TRUE, width = 0.12, fillcolor = "white", line = list(color = PUB_INK)),
                   meanline = list(visible = FALSE), points = FALSE, spanmode = "hard",
                   fillcolor = cols[[g]], opacity = 0.55, line = list(color = cols[[g]], width = 1),
                   hoverinfo = "y", scalemode = "width")
  }
  shapes <- list(); ann <- list()
  if (length(thresholds)) {
    k <- 0
    for (nm in names(thresholds)) {
      v <- thresholds[[nm]]; if (is.na(v)) next; k <- k + 1
      dash <- if (grepl("MAD", nm)) "dot" else "dash"
      colr <- if (grepl("MAD", nm)) "#6250d6" else "#c4412c"
      shapes[[k]] <- list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = v, y1 = v,
                          line = list(color = colr, width = 1.4, dash = dash))
      ann[[k]] <- list(xref = "paper", x = 1, xanchor = "right", y = if (log) log10(v) else v,
                       text = sprintf("%s: %s", nm, pub_fmt(v, if (v < 100) 1 else 0)), showarrow = FALSE,
                       yshift = 8, font = list(size = 10, color = colr))
    }
  }
  p <- plotly::layout(p, shapes = shapes, annotations = ann)
  pub_layout(p, title = title, ylab = ylab, height = height, legend = FALSE,
             yaxis = c(list(type = if (log) "log" else "linear", title = list(text = ylab)),
                       if (log) list(dtick = 1, tickformat = "~s", minor = list(showgrid = TRUE, gridcolor = "#f5f5f5")) else list()))
}

#' Joint QC scatter (WebGL), coloured by a continuous variable, with
#' threshold lines. df: x, y, colour, kept (logical), hover (optional).
pub_scatter_qc <- function(df, xlab, ylab, colour_lab, title = NULL, logx = TRUE, logy = TRUE,
                           hlines = NULL, vlines = NULL, max_points = 30000, height = 480,
                           cmax = NULL) {
  df <- as.data.frame(df)
  n_all <- nrow(df)
  if (n_all > max_points) df <- df[sample.int(n_all, max_points), ]
  df$sym <- ifelse(df$kept, "circle", "x")
  hov <- if (!is.null(df$hover)) df$hover else
    sprintf("%s: %s<br>%s: %s<br>%s: %.1f<br>%s", xlab, pub_fmt(df$x), ylab, pub_fmt(df$y),
            colour_lab, df$colour, ifelse(df$kept, "kept", "removed"))
  p <- plot_ly(df, x = ~x, y = ~y, type = "scattergl", mode = "markers",
               marker = list(size = 4, color = ~colour, symbol = ~sym, opacity = 0.75,
                             colorscale = list(c(0, "#2a6bb8"), c(0.5, "#eda100"), c(1, "#c4412c")),
                             cmin = 0, cmax = if (is.null(cmax)) max(df$colour, na.rm = TRUE) else cmax,
                             colorbar = list(title = list(text = colour_lab, font = list(size = 11)),
                                             thickness = 12, len = 0.75)),
               text = hov, hoverinfo = "text")
  shapes <- c(
    lapply(hlines, function(v) list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = v, y1 = v,
                                    line = list(color = PUB_INK, dash = "dash", width = 1.2))),
    lapply(vlines, function(v) list(type = "line", yref = "paper", y0 = 0, y1 = 1, x0 = v, x1 = v,
                                    line = list(color = PUB_INK, dash = "dash", width = 1.2))))
  p <- plotly::layout(p, shapes = shapes)
  pub_layout(p, title = title, xlab = xlab, ylab = ylab, height = height, legend = FALSE,
             xaxis = c(list(type = if (logx) "log" else "linear", title = list(text = xlab)),
                       if (logx) list(dtick = 1, tickformat = "~s") else list()),
             yaxis = c(list(type = if (logy) "log" else "linear", title = list(text = ylab)),
                       if (logy) list(dtick = 1, tickformat = "~s") else list()))
}

#' Barcode-rank ("knee") plot: UMIs per barcode, ranked, log-log; called cells
#' highlighted. umis: named vector of UMI totals; called: logical, same order.
pub_knee <- function(umis, called, title = NULL, height = 420, max_points = 6000) {
  o <- order(umis, decreasing = TRUE)
  d <- data.frame(rank = seq_along(o), umi = as.numeric(umis[o]), called = called[o])
  d <- d[d$umi > 0, ]
  # Thin evenly on the LOG rank axis: dense near the knee, sparse in the tail.
  keep <- unique(round(exp(seq(0, log(nrow(d)), length.out = max_points))))
  keep <- sort(unique(c(keep, which(diff(d$called) != 0))))
  d <- d[keep[keep <= nrow(d)], ]
  p <- plot_ly()
  for (st in c(TRUE, FALSE)) {
    dd <- d[d$called == st, ]
    if (!nrow(dd)) next
    p <- add_trace(p, data = dd, x = ~rank, y = ~umi, type = "scattergl", mode = "markers",
                   name = if (st) "called as cells" else "background",
                   marker = list(size = 4, color = if (st) "#2a78d6" else "#b5b5b5"),
                   text = sprintf("rank %s<br>%s UMIs<br>%s", pub_fmt(dd$rank), pub_fmt(dd$umi),
                                  if (st) "cell" else "background"), hoverinfo = "text")
  }
  pub_layout(p, title = title, xlab = "barcode rank", ylab = "UMIs per barcode", height = height,
             xaxis = list(type = "log", title = list(text = "barcode rank")),
             yaxis = list(type = "log", title = list(text = "UMIs per barcode")),
             legend = list(orientation = "h", x = 0, y = -0.2))
}

#' Attrition: a horizontal waterfall from input to kept, one bar per filter.
#' steps: data.frame(step, removed) in order; n_in: starting count.
pub_attrition <- function(n_in, steps, title = NULL, height = NULL) {
  lab <- c("input barcodes", as.character(steps$step), "kept")
  rem <- c(0, steps$removed, 0)
  left <- n_in - cumsum(rem)
  base <- c(0, left[-1][seq_len(nrow(steps))], 0)
  val  <- c(n_in, steps$removed, left[length(left)])
  col  <- c("#2a6bb8", rep("#e34948", nrow(steps)), "#1baf7a")
  txt  <- c(pub_fmt(n_in), sprintf("−%s (%.1f%%)", pub_fmt(steps$removed), 100 * steps$removed / max(1, n_in)),
            sprintf("%s (%.1f%%)", pub_fmt(left[length(left)]), 100 * left[length(left)] / max(1, n_in)))
  d <- data.frame(lab = factor(lab, levels = rev(lab)), base = base, val = val, col = col, txt = txt)
  p <- plot_ly(d, y = ~lab, x = ~base, type = "bar", orientation = "h", marker = list(color = "rgba(0,0,0,0)"),
               hoverinfo = "skip", showlegend = FALSE)
  p <- add_trace(p, x = ~val, marker = list(color = ~col), text = ~txt, textposition = "outside",
                 cliponaxis = FALSE, hovertext = ~sprintf("%s: %s", lab, txt), hoverinfo = "text")
  p <- plotly::layout(p, barmode = "stack")
  pub_layout(p, title = title, xlab = "cells", height = if (is.null(height)) 70 + 44 * nrow(d) else height,
             legend = FALSE, margin = list(l = 200, r = 90, t = if (is.null(title)) 20 else 50, b = 50))
}

#' Which filters each removed cell failed, as intersections (an UpSet in
#' miniature). flags: data.frame of logicals, one column per filter, TRUE = failed.
pub_fail_overlap <- function(flags, title = NULL, height = 360) {
  flags <- as.data.frame(flags)
  any_fail <- rowSums(flags) > 0
  if (!any(any_fail)) return(NULL)
  key <- apply(flags[any_fail, , drop = FALSE], 1, function(r) paste(names(flags)[r], collapse = " + "))
  tb <- sort(table(key), decreasing = TRUE)
  d <- data.frame(combo = factor(names(tb), levels = rev(names(tb))), n = as.integer(tb))
  p <- plot_ly(d, y = ~combo, x = ~n, type = "bar", orientation = "h", marker = list(color = "#e34948"),
               text = ~pub_fmt(n), textposition = "outside", cliponaxis = FALSE,
               hovertext = ~sprintf("failed: %s<br>%s cells", combo, pub_fmt(n)), hoverinfo = "text")
  p <- plotly::layout(p, bargap = 0.45)
  pub_layout(p, title = title, xlab = "removed cells", height = max(220, 90 + 34 * nrow(d)), legend = FALSE,
             margin = list(l = 260, r = 60, t = if (is.null(title)) 20 else 50, b = 50))
}

#' Horizontal bar of named values (e.g. top genes). df: label, value, colour (opt), hover (opt)
pub_hbar <- function(df, xlab, title = NULL, colour = "#2a78d6", height = NULL, suffix = "") {
  df <- as.data.frame(df)
  df$label <- factor(df$label, levels = rev(df$label))
  cols <- if (!is.null(df$colour)) df$colour else colour
  hov <- if (!is.null(df$hover)) df$hover else sprintf("%s: %s%s", df$label, pub_fmt(df$value, 2), suffix)
  p <- plot_ly(df, y = ~label, x = ~value, type = "bar", orientation = "h", marker = list(color = cols),
               text = sprintf("%s%s", pub_fmt(df$value, if (max(df$value, na.rm = TRUE) < 10) 2 else 0), suffix),
               textposition = "outside", cliponaxis = FALSE, hovertext = hov, hoverinfo = "text")
  pub_layout(p, title = title, xlab = xlab, height = if (is.null(height)) max(260, 26 * nrow(df) + 100) else height,
             legend = FALSE, margin = list(l = 150, r = 60, t = if (is.null(title)) 20 else 50, b = 50))
}

#' Stacked horizontal bars of shares. df: cat (row), grp (stack), val (fraction 0-1).
pub_sbar <- function(df, xlab = "share", title = NULL, colours = NULL, height = NULL, order = NULL) {
  df <- as.data.frame(df)
  lev <- if (is.null(order)) unique(df$cat) else order
  df$cat <- factor(df$cat, levels = rev(lev))
  grps <- unique(as.character(df$grp))
  cols <- if (is.null(colours)) setNames(pub_cols(length(grps)), grps) else colours
  p <- plot_ly()
  for (g in grps) {
    d <- df[df$grp == g, ]
    p <- add_trace(p, data = d, y = ~cat, x = ~val, type = "bar", orientation = "h", name = g,
                   marker = list(color = cols[[g]]),
                   hovertext = sprintf("%s<br>%s: %.1f%%", d$cat, g, 100 * d$val), hoverinfo = "text")
  }
  p <- plotly::layout(p, barmode = "stack")
  pub_layout(p, title = title, xlab = xlab, height = if (is.null(height)) max(280, 24 * length(lev) + 150) else height,
             xaxis = list(tickformat = ".0%", title = list(text = xlab)),
             legend = list(orientation = "h", x = 0, y = 1.02, yanchor = "bottom", font = list(size = 11)),
             margin = list(l = 210, r = 20, t = if (is.null(title)) 50 else 80, b = 55))
}

#' Heatmap with values in hover; z can be scaled per column for colour while
#' the hover shows the raw value. m: matrix rows x cols; raw: same shape (hover).
pub_heatmap <- function(m, raw = m, title = NULL, colourbar = "", diverging = FALSE,
                        height = NULL, text_fmt = function(v) pub_fmt(v, 1), zmid = NULL,
                        reverse = FALSE) {
  if (is.null(dim(m))) stop("pub_heatmap: `m` must be a matrix (did pmax() drop its dim?)")
  hov <- matrix(sprintf("%s<br>%s<br>%s", rep(rownames(m), ncol(m)), rep(colnames(m), each = nrow(m)),
                        text_fmt(as.numeric(raw))), nrow(m))
  cs <- if (diverging) list(c(0, PUB_DIV[1]), c(0.25, PUB_DIV[2]), c(0.5, PUB_DIV[3]), c(0.75, PUB_DIV[4]), c(1, PUB_DIV[5]))
        else lapply(seq_along(PUB_SEQ), function(i) list((i - 1) / (length(PUB_SEQ) - 1), PUB_SEQ[i]))
  if (reverse) cs <- lapply(seq_along(cs), function(i) list(cs[[i]][[1]], cs[[length(cs) + 1 - i]][[2]]))
  p <- plot_ly(x = colnames(m), y = rownames(m), z = m, type = "heatmap", colorscale = cs,
               zmid = zmid, text = hov, hoverinfo = "text", xgap = 1, ygap = 1,
               colorbar = list(title = list(text = colourbar, font = list(size = 11)), thickness = 12, len = 0.8))
  pub_layout(p, title = title, height = if (is.null(height)) max(320, 18 * nrow(m) + 160) else height, legend = FALSE,
             xaxis = list(tickangle = -40, showgrid = FALSE, title = list(text = "")),
             yaxis = list(showgrid = FALSE, autorange = "reversed", title = list(text = "")),
             margin = list(l = 220, r = 20, t = if (is.null(title)) 20 else 50, b = 120))
}

#' Write a value into every cell of a heatmap, white on dark cells and ink on
#' light ones. (plotly ignores a vector of font colours in add_annotations, so
#' each label is its own annotation.)
pub_heat_labels <- function(w, M, labels = M, size = 12) {
  hi <- max(M, na.rm = TRUE); lo <- min(M, na.rm = TRUE); mid <- lo + (hi - lo) / 2
  ann <- list()
  for (i in seq_len(nrow(M))) for (j in seq_len(ncol(M))) {
    lab <- if (is.matrix(labels)) labels[i, j] else labels
    if (is.na(lab) || !nzchar(lab)) next
    ann[[length(ann) + 1L]] <- list(x = colnames(M)[j], y = rownames(M)[i], text = lab, showarrow = FALSE,
                                    font = list(size = size, color = if (!is.na(M[i, j]) && M[i, j] > mid) "white" else PUB_INK))
  }
  plotly::layout(w, annotations = ann)
}

#' Ridgeline-style overlapping distributions per group (one violin per row,
#' horizontal). df: group, value. Good for 10-120 libraries.
pub_ridges <- function(df, xlab, title = NULL, log = FALSE, vlines = NULL, colour_by = NULL,
                       height = NULL, max_per_group = 3000) {
  df <- as.data.frame(df); df <- df[is.finite(df$value), ]
  if (log) df <- df[df$value > 0, ]
  groups <- if (is.factor(df$group)) levels(droplevels(df$group)) else unique(df$group)
  df <- do.call(rbind, lapply(split(df, df$group), function(d)
    if (nrow(d) > max_per_group) d[sample.int(nrow(d), max_per_group), ] else d))
  cols <- if (is.null(colour_by)) setNames(rep("#2a78d6", length(groups)), groups) else colour_by
  p <- plot_ly()
  for (g in groups) {
    d <- df[df$group == g, ]
    if (nrow(d) < 3) next
    p <- add_trace(p, data = d, x = ~value, y = ~group, type = "violin", orientation = "h", side = "positive",
                   width = 1.8, points = FALSE, spanmode = "hard", name = g, showlegend = FALSE,
                   fillcolor = cols[[g]], opacity = 0.6, line = list(color = cols[[g]], width = 0.8),
                   meanline = list(visible = TRUE, color = PUB_INK, width = 1), hoverinfo = "x+y")
  }
  shapes <- lapply(vlines, function(v) list(type = "line", yref = "paper", y0 = 0, y1 = 1, x0 = v, x1 = v,
                                           line = list(color = "#c4412c", dash = "dash", width = 1.2)))
  p <- plotly::layout(p, shapes = shapes, violingap = 0, violinmode = "overlay")
  pub_layout(p, title = title, xlab = xlab, legend = FALSE,
             height = if (is.null(height)) max(360, 22 * length(groups) + 140) else height,
             xaxis = list(type = if (log) "log" else "linear", title = list(text = xlab)),
             yaxis = list(categoryorder = "array", categoryarray = rev(groups), title = list(text = ""),
                          tickfont = list(size = 10)),
             margin = list(l = 230, r = 20, t = if (is.null(title)) 20 else 50, b = 60))
}

# ---- page furniture ----------------------------------------------------------
#' The report's CSS and the figure "Expand" control. Emit ONCE per report,
#' from a `results: asis` chunk near the top.
pub_page_assets <- function() {
  .pub$assets_done <- TRUE
  cat('\n\n```{=html}\n<!--pub-assets--><style>
:root { --pub-accent:#2a78d6; --pub-ink:#1a1a1a; --pub-muted:#6b6b6b; }
body, p, li, td, th, .callout, #TOC, .sidebar, h1, h2, h3, h4, h5, .title, .subtitle {
  font-family: Inter, "Helvetica Neue", Helvetica, Arial, sans-serif !important; }
body { color: var(--pub-ink); font-size: 15.5px; line-height: 1.55; }
h1, h2, h3 { letter-spacing: -0.01em; font-weight: 650; }
h1 { margin-top: 2.4rem; padding-bottom: .3rem; border-bottom: 1px solid #ececec; }
main.content { max-width: 1180px; }
h1.title { font-weight: 700; }
.pub-tiles { display:flex; flex-wrap:wrap; gap:.6rem; margin: .8rem 0 1.2rem; }
.pub-tile { flex: 1 1 150px; max-width: 230px; border:1px solid #e3e3e0; border-left:4px solid var(--pub-accent);
            background:#fcfcfb; border-radius:6px; padding:.55rem .75rem; }
.pub-tile-v { font-size:1.45rem; font-weight:650; line-height:1.2; font-variant-numeric: tabular-nums; }
.pub-tile-l { font-size:.8rem; color:#555; margin-top:.1rem; }
.pub-tile-s { font-size:.72rem; color:#888; margin-top:.15rem; }
.pub-glyph { font-size:1rem; font-weight:700; }
.pub-caption { font-size:.88rem; color:#444; max-width:66em; margin:.35rem 0 1.4rem; line-height:1.45; }
.pub-tabcap { margin-bottom:.4rem; }
.pub-figbox { position:relative; border:1px solid #efefef; border-radius:6px; padding:6px 6px 2px; background:#fff; }
.pub-figbox:fullscreen { padding:24px; overflow:auto; }
.pub-expand { position:absolute; top:6px; right:44px; z-index:5; font-size:.75rem; padding:2px 8px;
              border:1px solid #d6d6d6; border-radius:4px; background:#fff; color:#444; cursor:pointer; }
.pub-expand:hover { background:#f2f6fc; border-color: var(--pub-accent); color: var(--pub-accent); }
.pub-figfail { padding:1rem; color:#8a5a00; background:#fff8e8; border-radius:6px; height:auto !important; }
details.pub-outputs { margin:.4rem 0 1.6rem; }
details.pub-outputs summary { color: var(--pub-accent); font-weight:600; cursor:pointer; }
details.pub-outputs table { font-size:.85rem; margin-top:.5rem; }
.pt-wrap { margin:.2rem 0 1.2rem; font-size:.85rem; }
.pt-bar { display:flex; gap:.6rem; align-items:center; margin-bottom:.35rem; }
.pt-q { flex:0 1 240px; padding:4px 8px; border:1px solid #d6d6d6; border-radius:6px; font:inherit; }
.pt-n { color:#888; font-size:.8rem; }
.pt-dl { margin-left:auto; font-size:.8rem; text-decoration:none; border:1px solid #d6d6d6; padding:2px 10px; border-radius:4px; color:#444; }
.pt-scroll { overflow:auto; border:1px solid #eee; border-radius:6px; }
table.pt { border-collapse:collapse; width:100%; }
table.pt th { position:sticky; top:0; background:#f7f7f8; font-weight:600; text-align:left; padding:6px 9px; cursor:pointer; white-space:nowrap; border-bottom:1px solid #e3e3e3; }
table.pt td { padding:5px 9px; border-bottom:1px solid #f0f0f0; white-space:nowrap; }
table.pt .num { text-align:right; font-variant-numeric: tabular-nums; }
table.pt tbody tr:nth-child(even) td { background:#fafafa; }
details.pub-outputs td, details.pub-outputs th { padding:.25rem .6rem; border-bottom:1px solid #eee; vertical-align:top; }
table.dataTable thead th { background:#f7f7f8; font-weight:600; font-size:.85rem; }
table.dataTable tbody td { font-size:.85rem; }
.pub-verdict { display:flex; align-items:center; gap:1rem; padding:.9rem 1.1rem; border-radius:8px;
               margin:.6rem 0 1rem; border:1px solid; }
.pub-verdict .pv-badge { font-weight:700; font-size:1.05rem; padding:.2rem .7rem; border-radius:999px; color:#fff; white-space:nowrap; }
.pub-verdict .pv-text { font-size:.95rem; }
@media print { .pub-expand { display:none; } }
</style>
<script>
(function(){
  // One figure that throws while drawing (plotly does, e.g. on a zero-width
  // colour range) must not stop every later figure on the page from drawing:
  // htmlwidgets renders them in one loop. Isolate each one.
  try {
    (window.HTMLWidgets && HTMLWidgets.widgets || []).forEach(function(b){
      if (b.__pubSafe) return; var rv = b.renderValue;
      b.renderValue = function(el, x, inst){ try { return rv.call(this, el, x, inst); }
        catch(e){ console.error("[report] figure failed to draw:", e);
          el.textContent = "This figure could not be drawn in this browser."; el.classList.add("pub-figfail"); } };
      b.__pubSafe = true;
    });
  } catch(e) {}
  function wrap(el){
    var box = el.closest(".pub-figbox"); if(!box || box.querySelector(".pub-expand")) return;
    var b = document.createElement("button"); b.className="pub-expand"; b.textContent="⤢ Expand";
    b.onclick=function(){ if(document.fullscreenElement){document.exitFullscreen();} else {box.requestFullscreen();} };
    box.appendChild(b);
  }
  function scan(){ document.querySelectorAll(".pub-figbox .js-plotly-plot, .pub-figbox .html-widget").forEach(wrap); }
  document.addEventListener("fullscreenchange", function(){
    setTimeout(function(){ window.dispatchEvent(new Event("resize")); }, 120); });
  function adjust(){ try { if (window.jQuery && jQuery.fn.dataTable) jQuery.fn.dataTable.tables({visible:true, api:true}).columns.adjust(); } catch(e){} }
  window.addEventListener("load", function(){ adjust(); if (document.fonts) document.fonts.ready.then(adjust); });
  document.addEventListener("shown.bs.tab", adjust);
  document.addEventListener("DOMContentLoaded", function(){ scan();
    new MutationObserver(scan).observe(document.body, {childList:true, subtree:true}); });
})();
</script>\n```\n\n')
}

#' The same assets as an HTML object, for helpers that return widgets.
pub_assets_tag <- function() {
  if (isTRUE(.pub$assets_done)) return(NULL)
  html <- paste(utils::capture.output(pub_page_assets()), collapse = "\n")
  html <- sub("^\\s*```\\{=html\\}\\s*", "", html); html <- sub("```\\s*$", "", html)
  htmltools::HTML(html)
}

#' A coloured verdict banner: status word + one-sentence reason.
pub_verdict <- function(state = c("good", "warning", "critical"), word, text) {
  state <- match.arg(state)
  col <- PUB_STATE[[state]]
  bg  <- c(good = "#effaf5", warning = "#fff8e8", critical = "#fdf0ef")[[state]]
  cat(sprintf(paste0('\n\n```{=html}\n<div class="pub-verdict" style="border-color:%s;background:%s">',
                     '<span class="pv-badge" style="background:%s">%s</span><span class="pv-text">%s</span></div>\n```\n\n'),
              col, bg, col, htmlEscape(word), text))
}


# Reports not yet rebuilt on this system still get its look: when this file is
# sourced inside a knitr render, the page CSS and the figure Expand control are
# added to the document once, unless the notebook already emitted them.
if (isTRUE(getOption("knitr.in.progress")) && requireNamespace("knitr", quietly = TRUE)) {
  local({
    prev <- knitr::knit_hooks$get("document")
    knitr::knit_hooks$set(document = function(x) {
      if (!any(grepl("<!--pub-assets-->", x, fixed = TRUE))) {
        assets <- paste(utils::capture.output(pub_page_assets()), collapse = "\n")
        x <- c(assets, x)
      }
      if (is.function(prev)) prev(x) else x
    })
  })
}
