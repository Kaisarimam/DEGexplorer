# =============================================================================
# clusters.R -- batch-corrected views, and groups of genes with similar profiles
#
#   batch correction   limma::removeBatchEffect or ComBat-seq, for figures only
#   k-means            genes grouped by the shape of their expression profile
#   WGCNA              co-expression modules (Langfelder & Horvath 2008)
#
# None of this feeds the differential expression test, which always uses the
# original counts with the batch in the model.
# =============================================================================

# ---- batch correction for figures ------------------------------------------------------

BATCH_METHODS <- c("limma removeBatchEffect (log values)" = "limma", "ComBat-seq (counts)" = "combat")

#' Can the batch be separated from the groups? Returns an explanation when it cannot.
batch_problem <- function(batch, group) {
  batch <- factor(batch); group <- factor(group)
  if (nlevels(batch) < 2) return("The batch variable has only one level.")
  if (any(table(batch) < 2)) return("Every batch needs at least two samples.")
  m <- if (nlevels(group) > 1) stats::model.matrix(~ group + batch) else stats::model.matrix(~ batch)
  if (qr(m)$rank < ncol(m)) return(paste("The batch and the groups are confounded: they cannot be told apart,",
    "so removing the batch would also remove real differences."))
  NULL
}

#' Remove a batch effect from a log-scale matrix while protecting the group differences.
remove_batch_log <- function(expr, batch, group) {
  p <- batch_problem(batch, group); if (!is.null(p)) stop(p)
  group <- factor(group)
  design <- if (nlevels(group) > 1) stats::model.matrix(~ group) else matrix(1, ncol(expr), 1)
  limma::removeBatchEffect(expr, batch = factor(batch), design = design)
}

#' ComBat-seq adjusted counts (needs sva).
remove_batch_counts <- function(counts, batch, group) {
  if (!requireNamespace("sva", quietly = TRUE)) stop('ComBat-seq needs the sva package. Run: BiocManager::install("sva")')
  p <- batch_problem(batch, group); if (!is.null(p)) stop(p)
  group <- factor(group)
  x <- round(as.matrix(counts)); x[!is.finite(x)] <- 0; storage.mode(x) <- "integer"
  keep <- rowSums(x) > 0
  out <- x
  utils::capture.output(adj <- suppressMessages(sva::ComBat_seq(
    x[keep, , drop = FALSE], batch = as.character(batch), group = if (nlevels(group) > 1) as.integer(group) else NULL)))
  out[keep, ] <- adj
  out
}

# ---- profiles ---------------------------------------------------------------------------

#' Mean expression per group (or per group and second variable) for the chosen genes,
#' as z-scores per gene. Genes that do not vary are dropped.
#'
#' @param x_var     sample variable on the x axis of the profiles
#' @param split_var optional second variable (for example genotype in a time course)
cluster_profiles <- function(expr, meta, genes = NULL, x_var = "condition", split_var = NULL) {
  smp <- intersect(meta$sample, colnames(expr)); meta <- meta[match(smp, meta$sample), , drop = FALSE]
  if (!is.null(genes)) expr <- expr[intersect(genes, rownames(expr)), , drop = FALSE]
  xv <- as.character(meta[[x_var]]); xv[is.na(xv) | !nzchar(xv)] <- "(none)"
  sv <- if (is.null(split_var) || split_var == x_var) rep("", length(smp)) else as.character(meta[[split_var]])
  xl <- natural_sort(unique(xv)); sl <- natural_sort(unique(sv))
  key <- expand.grid(x = xl, split = sl, stringsAsFactors = FALSE)
  key <- key[paste(key$x, key$split, sep = "\r") %in% paste(xv, sv, sep = "\r"), , drop = FALSE]
  m <- vapply(seq_len(nrow(key)), function(i) rowMeans(expr[, smp[xv == key$x[i] & sv == key$split[i]], drop = FALSE], na.rm = TRUE),
              numeric(nrow(expr)))
  m <- matrix(m, nrow = nrow(expr), dimnames = list(rownames(expr), ifelse(nzchar(key$split), paste(key$split, key$x, sep = " / "), key$x)))
  by_sample <- ncol(m) < 3
  if (by_sample) {   # two group means only say "up" or "down", so the samples themselves are the profile
    if (length(smp) < 3) stop("At least three samples are needed to compare profiles.")
    o <- order(match(xv, xl), match(sv, sl), smp)
    m <- as.matrix(expr[, smp[o], drop = FALSE]); key <- data.frame(x = smp[o], split = xv[o], stringsAsFactors = FALSE)
  }
  s <- matrixStats::rowSds(m); ok <- is.finite(s) & s > 1e-8
  if (sum(ok) < 4) stop("Fewer than 4 of these genes vary between the groups.")
  z <- (m[ok, , drop = FALSE] - rowMeans(m[ok, , drop = FALSE])) / s[ok]
  list(z = z, key = key, x_var = if (by_sample) "sample" else x_var, by_sample = by_sample,
       split_var = if (by_sample) x_var else if (any(nzchar(sv))) split_var else NULL)
}

#' Within-cluster sum of squares and mean silhouette width for a range of k.
suggest_k <- function(z, ks = 2:12, seed = 42, max_genes = 1500) {
  ks <- ks[ks < nrow(unique(z))]
  set.seed(seed)
  sub <- if (nrow(z) > max_genes) sample(nrow(z), max_genes) else seq_len(nrow(z))
  d <- if (requireNamespace("cluster", quietly = TRUE)) stats::dist(z[sub, ]) else NULL
  out <- do.call(rbind, lapply(ks, function(k) {
    set.seed(seed); km <- suppressWarnings(stats::kmeans(z, k, nstart = 10, iter.max = 50))
    data.frame(k = k, wss = km$tot.withinss,
               silhouette = if (is.null(d)) NA_real_ else mean(cluster::silhouette(km$cluster[sub], d)[, "sil_width"]))
  }))
  attr(out, "best") <- if (all(is.na(out$silhouette))) NA else out$k[which.max(out$silhouette)]
  out
}

#' k-means on the z-scored profiles. Clusters are numbered from the largest to the smallest.
run_kmeans <- function(profiles, k, seed = 42) {
  z <- profiles$z
  if (k < 2) stop("Choose at least 2 clusters.")
  if (k >= nrow(z)) stop("There are more clusters than genes.")
  set.seed(seed)
  km <- suppressWarnings(stats::kmeans(z, k, nstart = 25, iter.max = 100))
  o <- order(-km$size); new <- match(km$cluster, o)
  names(new) <- rownames(z)
  cen <- km$centers[o, , drop = FALSE]; rownames(cen) <- seq_len(k)
  r <- vapply(seq_along(new), function(i) stats::cor(z[i, ], cen[new[i], ]), 0)
  list(method = "kmeans", cluster = new, membership = stats::setNames(r, rownames(z)), centers = cen, profiles = profiles,
       labels = stats::setNames(paste("Cluster", seq_len(k)), seq_len(k)),
       explained = 100 * km$betweenss / km$totss,
       settings = list(k = k, seed = seed, nstart = 25))
}

# ---- WGCNA -------------------------------------------------------------------------------

#' Co-expression modules with WGCNA.
#'
#' The soft-thresholding power is the lowest one whose network is close to scale-free
#' (signed R^2 >= 0.8); when none is, the value the WGCNA authors suggest for the
#' sample size is used and a note says so.
run_wgcna <- function(expr, meta, n_genes = 5000, power = NULL, min_module = 30, merge_height = 0.25,
                      network = "signed", seed = 42, progress = NULL) {
  if (!requireNamespace("WGCNA", quietly = TRUE)) stop('WGCNA is not installed. Run: BiocManager::install("WGCNA")')
  tick <- function(f, d) if (is.function(progress)) progress(f, d)
  smp <- intersect(meta$sample, colnames(expr))
  if (length(smp) < 8) stop(sprintf("WGCNA needs at least 8 samples (15 or more is recommended); there are %d. Use k-means instead.", length(smp)))
  notes <- if (length(smp) < 15) sprintf("Only %d samples: the WGCNA authors recommend at least 15, so treat these modules as exploratory.", length(smp)) else character(0)
  x <- as.matrix(expr[, smp, drop = FALSE])
  v <- matrixStats::rowVars(x); x <- x[is.finite(v) & v > 1e-8, , drop = FALSE]
  v <- matrixStats::rowVars(x)
  x <- x[order(-v)[seq_len(min(n_genes, nrow(x)))], , drop = FALSE]
  if (nrow(x) < 2 * min_module) stop("Too few varying genes for modules of this size.")
  dat <- t(x)
  quiet <- function(e) { utils::capture.output(r <- suppressWarnings(suppressMessages(e))); r }
  tick(0.1, "Choosing the soft-thresholding power")
  powers <- c(1:10, seq(12, 30, 2))
  sft <- quiet(WGCNA::pickSoftThreshold(dat, powerVector = powers, networkType = network, verbose = 0))$fitIndices
  fit <- data.frame(power = sft$Power, r2 = -sign(sft$slope) * sft$SFT.R.sq, mean_k = sft$mean.k.)
  if (is.null(power) || is.na(power) || power <= 0) {
    ok <- fit$power[fit$r2 >= 0.8]
    if (length(ok)) power <- ok[1] else {
      n <- length(smp); i <- if (n < 20) 1 else if (n <= 30) 2 else if (n <= 40) 3 else 4
      power <- if (network == "signed") c(18, 16, 14, 12)[i] else c(9, 8, 7, 6)[i]
      notes <- c(notes, sprintf("No power up to %d gave a scale-free network (R\u00b2 \u2265 0.8), so the authors' value for %d samples was used: %d. This is usual when the groups differ strongly.",
                                max(powers), n, power))
    }
  }
  tick(0.35, sprintf("Building the network of %d genes (power %d)", nrow(x), power))
  # Without library(WGCNA), parts of blockwiseModules() find stats::cor instead of WGCNA's
  # own cor() and stop; it is put on the search path for this call only.
  had <- if (exists("cor", envir = globalenv(), inherits = FALSE)) get("cor", envir = globalenv()) else NULL
  assign("cor", WGCNA::cor, envir = globalenv())
  on.exit(if (is.null(had)) rm("cor", envir = globalenv()) else assign("cor", had, envir = globalenv()), add = TRUE)
  net <- quiet(WGCNA::blockwiseModules(dat, power = power, networkType = network, TOMType = network,
    minModuleSize = min_module, mergeCutHeight = merge_height, numericLabels = TRUE, pamRespectsDendro = FALSE,
    maxBlockSize = max(5000, nrow(x)), saveTOMs = FALSE, randomSeed = seed, verbose = 0))
  tick(0.9, "Module eigengenes")
  cl <- stats::setNames(as.integer(net$colors), rownames(x))
  me <- net$MEs; colnames(me) <- sub("^ME", "", colnames(me))
  me <- me[, order(as.integer(colnames(me))), drop = FALSE]; rownames(me) <- smp
  if (all(cl == 0)) stop("WGCNA found no modules with these settings. Try a smaller minimum module size.")
  km <- vapply(names(cl), function(g) stats::cor(dat[, g], me[[as.character(cl[g])]]), 0)
  lab <- sort(unique(cl))
  list(method = "wgcna", cluster = cl, membership = km, eigengenes = me, soft_threshold = fit, power = power,
       labels = stats::setNames(ifelse(lab == 0, "Unassigned", paste("Module", lab)), lab), notes = notes,
       settings = list(n_genes = nrow(x), power = power, min_module = min_module, merge_height = merge_height, network = network,
                       seed = seed, WGCNA = as.character(utils::packageVersion("WGCNA"))))
}

#' Correlation of each module's eigengene with each sample variable (every level of a
#' factor as 0/1), with Student p-values as in the WGCNA tutorials.
module_traits <- function(cl, meta, vars) {
  me <- cl$eigengenes; me <- me[, colnames(me) != "0", drop = FALSE]
  meta <- meta[match(rownames(me), meta$sample), , drop = FALSE]
  tr <- list()
  for (v in vars) {
    x <- as.character(meta[[v]]); num <- parse_time_values(x)
    if (!is.null(num) && length(unique(num)) > 2 && !anyNA(num)) tr[[v]] <- num
    else { l <- natural_sort(unique(x[!is.na(x) & nzchar(x)])); if (length(l) == 2) l <- l[2]
      if (length(l) <= 20) for (k in l) tr[[paste0(v, ": ", k)]] <- as.numeric(x == k) }
  }
  tr <- tr[vapply(tr, function(x) stats::sd(x, na.rm = TRUE) > 0, NA)]
  if (!length(tr)) stop("No sample variable varies among these samples.")
  n <- nrow(me)
  do.call(rbind, lapply(names(tr), function(t) do.call(rbind, lapply(colnames(me), function(m) {
    r <- stats::cor(me[[m]], tr[[t]], use = "pairwise.complete.obs")
    data.frame(module = cl$labels[[m]], trait = t, r = r, p = 2 * stats::pt(-abs(r) * sqrt((n - 2) / (1 - r^2)), n - 2), stringsAsFactors = FALSE)
  }))))
}

# ---- tables and sets ------------------------------------------------------------------------

cluster_sizes <- function(cl) {
  n <- table(factor(cl$cluster, levels = names(cl$labels)))
  data.frame(cluster = names(cl$labels), label = unname(cl$labels), genes = as.integer(n), stringsAsFactors = FALSE)
}

cluster_table <- function(cl, de = NULL) {
  id <- names(cl$cluster)
  out <- data.frame(`Gene ID` = id, Cluster = unname(cl$labels[as.character(cl$cluster)]),
                    Membership = round(unname(cl$membership[id]), 3), check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(de)) {
    i <- match(id, de$gene_id)
    out <- cbind(Gene = ifelse(is.na(i), id, de$display_gene[i]), out, `log2 FC` = round(de$log2FoldChange[i], 3), `adj. P` = signif(de$padj[i], 3))
  }
  o <- order(cl$cluster == 0, cl$cluster, -out$Membership); out <- out[o, ]; rownames(out) <- NULL
  out
}

cluster_gene_sets <- function(cl) {
  s <- split(names(cl$cluster), cl$cluster); s <- s[names(cl$labels)]
  names(s) <- sprintf("[Clusters] %s (%d genes)", cl$labels, lengths(s))
  s[names(cl$labels) != "0"]
}

#' Over-representation in every cluster, against the same background.
cluster_enrichment <- function(cl, universe, database, map_ids = identity, progress = NULL, ...) {
  lab <- setdiff(names(cl$labels), "0")
  out <- lapply(seq_along(lab), function(i) {
    if (is.function(progress)) progress((i - 1) / length(lab), cl$labels[[lab[i]]])
    r <- tryCatch(run_enrichment(map_ids(names(cl$cluster)[cl$cluster == lab[i]]), universe, database, 1, 1, ...), error = function(e) e)
    if (inherits(r, "error")) { if (i == length(lab)) attr(r, "msg") <- conditionMessage(r); return(r) }
    d <- as.data.frame(r); if (!nrow(d)) return(NULL)
    cbind(Cluster = cl$labels[[lab[i]]], d, stringsAsFactors = FALSE)
  })
  bad <- vapply(out, inherits, NA, "error")
  if (length(out) && all(bad)) stop(conditionMessage(out[[1]]))
  do.call(rbind, out[!bad])
}

# ---- figures ---------------------------------------------------------------------------------

#' Profile of every cluster: one faint line per gene, the cluster mean on top.
make_cluster_profiles <- function(cl, profiles = cl$profiles, style = default_style(), max_lines = 250, title = NULL, xlab = NULL, ylab = NULL) {
  st <- resolve_style(style); z <- profiles$z; key <- profiles$key
  g <- intersect(names(cl$cluster), rownames(z)); k <- cl$cluster[g]
  g <- g[k != 0]; k <- cl$cluster[g]
  if (!length(g)) stop("None of the clustered genes vary between these groups.")
  sz <- cluster_sizes(cl); facet <- stats::setNames(sprintf("%s (%s genes)", sz$label, format(sz$genes, big.mark = ",", trim = TRUE)), sz$cluster)
  xl <- unique(key$x); sp <- !is.null(profiles$split_var) && !isTRUE(profiles$by_sample)
  long <- function(m, id) data.frame(id = rep(id, ncol(m)), x = factor(rep(key$x, each = nrow(m)), levels = xl),
                                     split = rep(key$split, each = nrow(m)), value = as.numeric(m), stringsAsFactors = FALSE)
  set.seed(1)
  show <- unlist(lapply(split(g, k), function(x) if (length(x) > max_lines) sample(x, max_lines) else x), use.names = FALSE)
  d <- long(z[show, , drop = FALSE], show); d$facet <- factor(facet[as.character(cl$cluster[d$id])], levels = facet)
  cen <- rowsum(z[g, , drop = FALSE], k); cen <- cen / as.integer(table(k)[rownames(cen)])
  m <- long(cen, rownames(cen)); m$facet <- factor(facet[m$id], levels = facet)
  d$facet <- droplevels(d$facet); m$facet <- droplevels(m$facet)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = value))
  if (sp) {
    pal <- stats::setNames(group_palette(length(unique(key$split))), unique(key$split))
    p <- p + ggplot2::geom_line(ggplot2::aes(group = interaction(id, split), colour = split), alpha = 0.08, linewidth = 0.25) +
      ggplot2::geom_line(data = m, ggplot2::aes(group = split, colour = split), linewidth = 1.1) +
      ggplot2::geom_point(data = m, ggplot2::aes(colour = split), size = 1.8) +
      ggplot2::scale_colour_manual(values = pal, name = profiles$split_var)
  } else {
    p <- p + ggplot2::geom_line(ggplot2::aes(group = id), colour = "grey55", alpha = 0.15, linewidth = 0.25) +
      ggplot2::geom_line(data = m, ggplot2::aes(group = id), colour = "#B2182B", linewidth = 1.1)
    p <- if (isTRUE(profiles$by_sample)) p + ggplot2::geom_point(data = m, ggplot2::aes(fill = split), shape = 21, colour = "white", size = 3) +
      ggplot2::scale_fill_manual(values = stats::setNames(group_palette(length(unique(key$split))), unique(key$split)), name = profiles$split_var)
    else p + ggplot2::geom_point(data = m, colour = "#B2182B", size = 1.8)
  }
  p <- p + ggplot2::facet_wrap(~facet) + deg_theme(st)
  if (max(nchar(xl)) * length(xl) > 24) p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  apply_labels(p, title, NULL, xlab, ylab, default_title = if (cl$method == "wgcna") "Module profiles" else "Expression profiles by cluster",
               default_x = profiles$x_var, default_y = if (isTRUE(profiles$by_sample)) "Expression (z-score)" else "Mean expression (z-score)")
}

#' Heatmap of all clustered genes, rows grouped by cluster.
make_cluster_heatmap <- function(cl, expr, meta, group_cols = "condition", max_genes = 3000, palette = "RdBu", style = default_style(), title = NULL) {
  st <- resolve_style(style)
  g <- names(cl$cluster)[cl$cluster != 0]; g <- intersect(g, rownames(expr))
  if (length(g) > max_genes) { f <- max_genes / length(g); set.seed(1)
    g <- unlist(lapply(split(g, cl$cluster[g]), function(x) sample(x, max(2, floor(length(x) * f)))), use.names = FALSE) }
  g <- g[order(cl$cluster[g], -cl$membership[g])]
  smp <- intersect(meta$sample, colnames(expr)); mt <- meta[match(smp, meta$sample), , drop = FALSE]
  group_cols <- intersect(group_cols, colnames(meta))
  if (length(group_cols)) smp <- smp[do.call(order, lapply(group_cols, function(v) { x <- as.character(mt[[v]]); match(x, natural_sort(unique(x))) }))]
  m <- expr[g, smp, drop = FALSE]; s <- matrixStats::rowSds(m); m <- (m - rowMeans(m)) / ifelse(s > 0, s, 1)
  m[] <- pmin(pmax(m, -2.5), 2.5)
  lab <- factor(cl$labels[as.character(cl$cluster[g])], levels = unname(cl$labels[names(cl$labels) != "0"]))
  ann <- as.data.frame(lapply(meta[match(smp, meta$sample), group_cols, drop = FALSE], function(x) factor(x, levels = natural_sort(unique(as.character(x))))), row.names = smp)
  pal <- stats::setNames(group_palette(nlevels(lab)), levels(lab))
  pheatmap::pheatmap(m, cluster_rows = FALSE, cluster_cols = FALSE, show_rownames = FALSE, gaps_row = utils::head(cumsum(rle(as.integer(lab))$lengths), -1),
    annotation_row = data.frame(Cluster = lab, row.names = g), annotation_col = if (length(group_cols)) ann else NULL,
    annotation_colors = list(Cluster = pal), annotation_names_row = FALSE, color = heatmap_palette(palette), border_color = NA,
    fontsize = st$base_size, main = if (nzchar(title %||% "")) title else "Clustered genes (row z-score)", silent = TRUE)
}

make_k_plot <- function(ks, chosen = NULL, style = default_style()) {
  st <- resolve_style(style)
  d <- rbind(data.frame(k = ks$k, v = ks$wss, what = "Within-cluster sum of squares"),
             if (!all(is.na(ks$silhouette))) data.frame(k = ks$k, v = ks$silhouette, what = "Mean silhouette width"))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = k, y = v)) + ggplot2::geom_line(colour = "#4393C3") + ggplot2::geom_point(colour = "#4393C3", size = 2) +
    ggplot2::facet_wrap(~what, scales = "free_y") + ggplot2::scale_x_continuous(breaks = ks$k) + deg_theme(st) + ggplot2::labs(x = "Number of clusters (k)", y = NULL)
  if (!is.null(chosen)) p <- p + ggplot2::geom_vline(xintercept = chosen, linetype = "dashed", colour = "grey40")
  p
}

make_power_plot <- function(cl, style = default_style()) {
  st <- resolve_style(style); f <- cl$soft_threshold
  d <- rbind(data.frame(power = f$power, v = f$r2, what = "Scale-free fit (signed R\u00b2)"), data.frame(power = f$power, v = f$mean_k, what = "Mean connectivity"))
  d$what <- factor(d$what, levels = unique(d$what))
  ggplot2::ggplot(d, ggplot2::aes(x = power, y = v)) + ggplot2::geom_line(colour = "#4393C3") + ggplot2::geom_point(colour = "#4393C3", size = 2) +
    ggplot2::geom_hline(data = data.frame(what = factor(levels(d$what)[1], levels = levels(d$what)), y = 0.8), ggplot2::aes(yintercept = y), linetype = "dotted", colour = "#B2182B") +
    ggplot2::geom_vline(xintercept = cl$power, linetype = "dashed", colour = "grey40") + ggplot2::facet_wrap(~what, scales = "free_y") + deg_theme(st) +
    ggplot2::labs(x = "Soft-thresholding power", y = NULL)
}

make_module_trait_plot <- function(cl, meta, vars, style = default_style(), title = NULL) {
  st <- resolve_style(style); d <- module_traits(cl, meta, vars)
  d$module <- factor(d$module, levels = rev(unname(cl$labels))); d$trait <- factor(d$trait, levels = unique(d$trait))
  d$lab <- sprintf("%.2f\n(%s)", d$r, formatC(d$p, format = "g", digits = 2))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = trait, y = module, fill = r)) + ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = lab, colour = abs(r) > 0.65), size = st$label_size * 1.05, lineheight = 0.9, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Correlation") +
    deg_theme(st) + ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  apply_labels(p, title, "correlation of module eigengenes with sample variables (p-value)", NULL, NULL, default_title = "Modules and sample variables",
               default_x = NULL, default_y = NULL)
}

make_cluster_enrichment_plot <- function(tab, top_n = 5, cutoff = 0.05, style = default_style(), title = NULL) {
  st <- resolve_style(style)
  s <- tab[tab$p.adjust <= cutoff, , drop = FALSE]
  if (!nrow(s)) stop(sprintf("No term reaches adjusted p \u2264 %g in any cluster.", cutoff))
  top <- unique(unlist(lapply(split(s, s$Cluster), function(d) utils::head(d$ID[order(d$pvalue)], top_n))))
  d <- s[s$ID %in% top, ]; lv <- natural_sort(unique(tab$Cluster)); d$Cluster <- factor(d$Cluster, levels = lv)
  d$ratio <- vapply(strsplit(d$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]), 0)
  first <- tapply(as.integer(d$Cluster), d$ID, min); o <- names(sort(first)); nm <- .trunc_label(d$Description[match(o, d$ID)], 55)
  d$term <- factor(d$ID, levels = rev(o), labels = rev(.unique_labels(nm)))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = Cluster, y = term, size = ratio, colour = -log10(p.adjust))) + ggplot2::geom_point() +
    ggplot2::scale_colour_gradient(low = "#9ecae1", high = "#08306b", name = expression(-log[10] ~ "adj. P")) +
    ggplot2::scale_size_area(max_size = 7, name = "Gene ratio") + ggplot2::scale_x_discrete(drop = FALSE) + deg_theme(st) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  apply_labels(p, title, NULL, NULL, NULL, default_title = "Enriched terms in each cluster", default_x = NULL, default_y = NULL)
}

# ---- export ---------------------------------------------------------------------------------

#' Zip with the cluster table, the matrix that was clustered, and a script that repeats it.
write_cluster_bundle <- function(cl, expr, meta, de, file, source_label = "") {
  dir <- tempfile("clusters_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  utils::write.csv(cluster_table(cl, de), file.path(dir, "clusters.csv"), row.names = FALSE)
  s <- cl$settings
  if (cl$method == "kmeans") {
    .write_tsv_exact(.matrix_df(cl$profiles$z), file.path(dir, "profiles_zscore.tsv"))
    code <- c("z <- as.matrix(read.delim(\"profiles_zscore.tsv\", row.names = 1, check.names = FALSE))",
      sprintf("set.seed(%d)", s$seed), sprintf("km <- kmeans(z, %d, nstart = 25, iter.max = 100)", s$k),
      "cluster <- match(km$cluster, order(-km$size))   # numbered from the largest cluster",
      "write.csv(data.frame(gene_id = rownames(z), cluster), \"clusters_reproduced.csv\", row.names = FALSE)")
  } else {
    .write_tsv_exact(.matrix_df(expr[names(cl$cluster), rownames(cl$eigengenes), drop = FALSE]), file.path(dir, "expression_log.tsv"))
    utils::write.csv(meta, file.path(dir, "samplesheet.csv"), row.names = FALSE)
    utils::write.csv(data.frame(sample = rownames(cl$eigengenes), cl$eigengenes, check.names = FALSE), file.path(dir, "module_eigengenes.csv"), row.names = FALSE)
    code <- c("library(WGCNA)", "x <- t(as.matrix(read.delim(\"expression_log.tsv\", row.names = 1, check.names = FALSE)))",
      sprintf("net <- blockwiseModules(x, power = %s, networkType = \"%s\", TOMType = \"%s\", minModuleSize = %s,", s$power, s$network, s$network, s$min_module),
      sprintf("  mergeCutHeight = %s, numericLabels = TRUE, pamRespectsDendro = FALSE, maxBlockSize = %d, randomSeed = %d)", s$merge_height, max(5000, s$n_genes), s$seed),
      "write.csv(data.frame(gene_id = colnames(x), cluster = net$colors), \"clusters_reproduced.csv\", row.names = FALSE)")
  }
  writeLines(c("# Repeats the DEGexplorer clustering from the files in this folder.", paste("# Source:", source_label), code), file.path(dir, "reproduce_clusters.R"))
  zip_directory(dir, file)
}
