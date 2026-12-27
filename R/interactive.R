# =============================================================================
# interactive.R -- zoomable versions of the volcano, MA, scatter and PCA plots
#
# Hover shows the gene and its numbers, dragging zooms, a double-click resets,
# and a click selects a gene for the line under the plot. Exports still come
# from the ggplot figures.
# =============================================================================

HAS_PLOTLY <- has_pkg("plotly")

#' Switch between the export figure and the interactive one, with both plot areas.
plot_with_views <- function(p, plot_id, height) {
  if (!HAS_PLOTLY) return(plotOutput(plot_id, height = height))
  v <- paste0(p, "_view")
  tagList(
    div(class = "view-switch", radioButtons(v, NULL, inline = TRUE, choices = c("Figure" = "static", "Interactive" = "live"))),
    conditionalPanel(sprintf("input.%s != 'live'", v), plotOutput(plot_id, height = height)),
    conditionalPanel(sprintf("input.%s == 'live'", v), plotly::plotlyOutput(paste0(p, "_live"), height = height),
                     uiOutput(paste0(p, "_clicked"))))
}

.live_layout <- function(p, title, xlab, ylab, shapes = list(), style = default_style()) {
  st <- resolve_style(style)
  ax <- list(zeroline = FALSE, gridcolor = if (isTRUE(st$grid)) "#ebebeb" else "rgba(0,0,0,0)", linecolor = "#444", mirror = TRUE, ticks = "outside")
  p <- plotly::layout(p, title = list(text = title, font = list(size = st$title_size + 1)),
    xaxis = c(list(title = list(text = xlab)), ax), yaxis = c(list(title = list(text = ylab)), ax), shapes = shapes,
    legend = list(orientation = "v"), margin = list(t = 60), plot_bgcolor = "white", hoverlabel = list(align = "left"))
  plotly::config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("autoScale2d", "hoverCompareCartesian", "hoverClosestCartesian"),
                 toImageButtonOptions = list(format = "svg"))
}

.vline <- function(x) list(type = "line", x0 = x, x1 = x, y0 = 0, y1 = 1, yref = "paper", line = list(dash = "dash", width = 1, color = "#888"))
.hline <- function(y) list(type = "line", y0 = y, y1 = y, x0 = 0, x1 = 1, xref = "paper", line = list(dash = "dash", width = 1, color = "#888"))
.html <- function(x) htmltools::htmlEscape(ifelse(is.na(x), "", as.character(x)))

#' Points coloured by Up / Down / NS with gene hover text and optional name tags. Only the
#' many non-significant points use WebGL, so the significant genes show in any browser.
.live_points <- function(d, x, y, colours, source, label_ids = character(0), extra = NULL, style = default_style()) {
  st <- resolve_style(style)
  d$.x <- d[[x]]; d$.y <- d[[y]]
  num <- function(v, f) ifelse(is.na(v), "NA", sprintf(f, v))
  d$.tip <- paste0("<b>", .html(d$display_gene), "</b><br>", .html(d$gene_id), "<br>log2 FC ", num(d$log2FoldChange, "%.2f"),
                   "<br>adj. P ", ifelse(is.na(d$padj), "NA", formatC(d$padj, format = "g", digits = 2)),
                   "<br>mean expression ", num(d$baseMean, "%.1f"),
                   ifelse(has_no_reads(d), paste0("<br><b>no reads in ", .html(d$no_reads_in), ": size of the change not measurable</b>"), ""), if (!is.null(extra)) paste0("<br>", extra) else "")
  p <- plotly::plot_ly(source = source)
  lab <- c(NS = "Not significant", Down = "Down", Up = "Up")
  for (s in names(lab)) {
    q <- d[d$status == s, , drop = FALSE]
    if (!nrow(q)) next
    p <- plotly::add_trace(p, x = q$.x, y = q$.y, type = if (s == "NS" && nrow(q) > 2000) "scattergl" else "scatter", mode = "markers", text = q$.tip, hoverinfo = "text", key = q$gene_id,
      marker = list(color = colours[[tolower(s)]], size = 4 * st$point_size * if (s == "NS") 0.9 else 1.1, opacity = st$point_alpha * if (s == "NS") 0.6 else 1),
      name = if (s == "NS") lab[[s]] else sprintf("%s (%s)", lab[[s]], format(nrow(q), big.mark = ",")))
  }
  q <- d[d$gene_id %in% label_ids & is.finite(d$.x) & is.finite(d$.y), , drop = FALSE]
  if (nrow(q)) p <- plotly::add_annotations(p, x = q$.x, y = q$.y, text = .html(q$display_gene), showarrow = TRUE, arrowhead = 0, arrowwidth = 0.6,
                                            ax = 12, ay = -14, font = list(size = 3.4 * st$label_size, color = st$label_colour))
  plotly::event_register(p, "plotly_click")
}

live_volcano <- function(d, padj_cutoff, lfc_cutoff, colours, label_ids, style, title = "Volcano plot", show_cutoffs = TRUE, xlab = NULL) {
  d <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), , drop = FALSE]
  d$.neg <- -log10(pmax(d$padj, 1e-300))
  p <- .live_points(d, "log2FoldChange", ".neg", colours, "v_live", label_ids, style = style)
  .live_layout(p, title, if (is.null(xlab)) "log<sub>2</sub> fold change" else .html(xlab), "\u2212log<sub>10</sub> adjusted P",
               if (show_cutoffs) list(.vline(lfc_cutoff), .vline(-lfc_cutoff), .hline(-log10(padj_cutoff))) else list(), style)
}

live_ma <- function(d, lfc_cutoff, colours, label_ids, style, title = "MA plot", show_cutoffs = TRUE, ylab = NULL) {
  if (all(is.na(d$baseMean))) stop("This results table has no mean-expression column, so an MA plot cannot be drawn.")
  d <- d[!is.na(d$baseMean) & !is.na(d$log2FoldChange), , drop = FALSE]
  d$.m <- log10(d$baseMean + 1)
  p <- .live_points(d, ".m", "log2FoldChange", colours, "m_live", label_ids, style = style)
  .live_layout(p, title, "log<sub>10</sub>(mean expression + 1)", if (is.null(ylab)) "log<sub>2</sub> fold change" else .html(ylab),
               if (show_cutoffs) list(.hline(lfc_cutoff), .hline(-lfc_cutoff)) else list(), style)
}

live_scatter <- function(sdf, d, colours, label_ids, style, group_x, group_y, value_label, title = NULL) {
  i <- match(sdf$gene_id, d$gene_id)
  q <- data.frame(gene_id = sdf$gene_id, x = sdf$x, y = sdf$y, display_gene = ifelse(is.na(i), sdf$gene_id, d$display_gene[i]),
                  log2FoldChange = d$log2FoldChange[i], padj = d$padj[i], baseMean = d$baseMean[i],
                  status = ifelse(is.na(i), "NS", as.character(d$status[i])), stringsAsFactors = FALSE)
  q <- q[is.finite(q$x) & is.finite(q$y), ]
  p <- .live_points(q, "x", "y", colours, "s_live", label_ids, sprintf("%s: %.2f<br>%s: %.2f", .html(group_x), q$x, .html(group_y), q$y), style)
  r <- range(c(q$x, q$y))
  .live_layout(p, title %||% sprintf("%s versus %s", group_y, group_x), sprintf("%s, %s", value_label, group_x), sprintf("%s, %s", value_label, group_y),
               list(list(type = "line", x0 = r[1], y0 = r[1], x1 = r[2], y1 = r[2], line = list(color = "#2E7D32", width = 1.2))), style)
}

live_pca <- function(pca_res, meta, colour_by, shape_by = NULL, pc_x = 1, pc_y = 2, style = default_style(), title = NULL) {
  st <- resolve_style(style); s <- pca_res$scores
  if (max(pc_x, pc_y) > ncol(s)) stop(sprintf("Only %d principal component(s) are available.", ncol(s)))
  i <- match(rownames(s), meta$sample)
  g <- as.character(meta[[colour_by]][i]); lv <- natural_sort(unique(g)); pal <- stats::setNames(group_palette(length(lv)), lv)
  vars <- setdiff(colnames(meta), "sample")
  tip <- paste0("<b>", .html(rownames(s)), "</b>", Reduce(paste0, lapply(vars, function(v) paste0("<br>", .html(v), ": ", .html(meta[[v]][i])))))
  d <- data.frame(x = s[[paste0("PC", pc_x)]], y = s[[paste0("PC", pc_y)]], g = factor(g, levels = lv), tip = tip, stringsAsFactors = FALSE)
  has_shape <- !is.null(shape_by) && shape_by %in% vars
  if (has_shape) d$sh <- factor(as.character(meta[[shape_by]][i]), levels = natural_sort(unique(as.character(meta[[shape_by]][i]))))
  shapes <- c("circle", "square", "diamond", "triangle-up", "cross", "x", "triangle-down", "star", "pentagon", "hexagon")
  if (!has_shape) d$sh <- factor("")
  p <- plotly::plot_ly()
  for (k in seq_len(nrow(u <- unique(d[order(d$g, d$sh), c("g", "sh")])))) {
    q <- d[d$g == u$g[k] & d$sh == u$sh[k], ]
    p <- plotly::add_trace(p, x = q$x, y = q$y, type = "scatter", mode = "markers", text = q$tip, hoverinfo = "text",
      name = if (has_shape) paste(u$g[k], u$sh[k], sep = ", ") else as.character(u$g[k]),
      marker = list(size = 7 * st$point_size, color = pal[[as.character(u$g[k])]], symbol = shapes[(as.integer(u$sh[k]) - 1) %% length(shapes) + 1]))
  }
  .live_layout(p, title %||% "Principal component analysis", sprintf("PC%d (%.1f%% variance)", pc_x, pca_res$percent[pc_x]),
               sprintf("PC%d (%.1f%% variance)", pc_y, pca_res$percent[pc_y]), style = style)
}

#' The line under an interactive plot after a click: the gene, its numbers and where to go next.
clicked_gene_ui <- function(ev, d, prefix) {
  if (is.null(ev) || is.null(ev$key)) return(helpText("Hover for details, drag to zoom, double-click to reset. Click a gene to select it."))
  i <- match(as.character(ev$key[[1]])[1], d$gene_id)
  if (is.na(i)) return(NULL)
  r <- d[i, ]
  div(class = "note-ok", strong(r$display_gene), sprintf(" (%s): log2 FC %.2f, adjusted P %s, %s. ", r$gene_id, r$log2FoldChange,
      if (is.na(r$padj)) "NA" else formatC(r$padj, format = "g", digits = 2), c(Up = "up-regulated", Down = "down-regulated", NS = "not significant")[[as.character(r$status)]]),
      actionLink(paste0(prefix, "_goto_gene"), "Show its expression in the Gene explorer"))
}
