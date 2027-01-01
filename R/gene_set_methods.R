# =============================================================================
# gene_set_methods.R -- enrichment methods beyond ORA and preranked GSEA
#
#   goseq                      ORA that corrects for gene length (Young et al. 2010)
#   CAMERA, ROAST/MROAST, FRY  tests on the counts that respect the correlation
#                              between genes of a set (limma)
#   GSVA, ssGSEA, z-score, PLAGE   one score per gene set and sample, then limma
#   SPIA                       pathway topology: over-representation + signal flow
#   several comparisons        ORA or GSEA on every contrast, side by side
#   STRING                     protein network of the significant genes
#   gene ids                   conversion through the OrgDb, orthologs through babelgene
#
# Every method returns list(table, notes, settings, ...); `table` has the columns
# ID, Description, pvalue and p.adjust, so figures and exports treat them alike.
# =============================================================================

P_ADJUST_METHODS <- c("Benjamini-Hochberg (FDR)" = "BH", "Benjamini-Yekutieli (FDR, any dependence)" = "BY",
                      "Holm (family-wise)" = "holm", "Bonferroni (family-wise)" = "bonferroni", "None" = "none")

BACKGROUND_CHOICES <- c("Genes that were tested (recommended)" = "tested", "Every gene in the count matrix" = "matrix",
                        "My own list" = "custom", "Every annotated gene (not advised)" = "database")

#' Background ("universe") for ORA.
#'
#' "tested" uses the unfiltered results when a filtered table was loaded with them, otherwise
#' every gene with an adjusted p-value. A gene without one (never tested, or left out by DESeq2's
#' independent filtering) could not have been significant, so counting it in the background makes
#' every set look more enriched than it is.
#' @return list(ids, note); ids is NULL for "database" (all genes of the database)
enrichment_background <- function(de, mode = "tested", universe_ids = NULL, count_ids = NULL, filtered = FALSE, custom = NULL) {
  tx <- "parent_gene_id" %in% colnames(de)
  uq <- function(u) unique(as.character(u[!is.na(u) & u != ""]))
  n <- function(u) format(length(u), big.mark = ",")
  if (identical(mode, "database")) return(list(ids = NULL, note = "Background: every gene annotated in the database."))
  if (identical(mode, "custom")) {
    if (is.null(custom) || !length(custom)) stop("Paste or upload the background genes first.")
    return(list(ids = uq(custom), note = sprintf("Background: your own list, %s genes.", n(uq(custom)))))
  }
  if (identical(mode, "matrix") && !is.null(count_ids) && !tx) return(list(ids = uq(count_ids), note = sprintf("Background: all %s genes in the count matrix.", n(count_ids))))
  if (length(universe_ids) && !tx) return(list(ids = uq(universe_ids), note = sprintf("Background: the %s genes that were tested.", n(universe_ids))))
  if (isTRUE(filtered) && length(count_ids) && !tx) return(list(ids = uq(count_ids), note = sprintf("Background: all %s genes in the count matrix, because this table lists significant genes only.", n(count_ids))))
  p <- !is.na(de$padj); if (!any(p)) p <- !is.na(de$pvalue); if (!any(p)) p <- rep(TRUE, nrow(de))
  col <- if (tx) "parent_gene_id" else "gene_id"; u <- uq(de[[col]][p]); out <- length(uq(de[[col]])) - length(u)
  list(ids = u, note = sprintf("Background: the %s genes that were tested%s.", n(u),
    if (out > 0) sprintf(" (%s more have no adjusted p-value, mostly because of too few reads, and are not counted)", format(out, big.mark = ",")) else ""))
}

# ---- goseq: length-bias corrected ORA ---------------------------------------------------

#' One length per gene: the median over samples of a length matrix, or the vector itself.
gene_length_vector <- function(lengths) {
  if (is.null(lengths)) return(NULL)
  v <- if (is.matrix(lengths) || is.data.frame(lengths)) stats::setNames(matrixStats::rowMedians(as.matrix(lengths), na.rm = TRUE), rownames(lengths)) else lengths
  v[!is.finite(v) | v <= 0] <- NA; v
}

goseq_core <- function(de_genes, universe, len, sets, method = "Wallenius") {
  x <- stats::setNames(as.integer(universe %in% de_genes), universe)
  pwf <- suppressWarnings(goseq::nullp(x, bias.data = unname(len[universe]), plot.fit = FALSE))
  g2c <- data.frame(gene = unlist(sets, use.names = FALSE), category = rep(names(sets), lengths(sets)), stringsAsFactors = FALSE)
  r <- suppressMessages(goseq::goseq(pwf, gene2cat = g2c, method = method, use_genes_without_cat = TRUE))
  list(pwf = pwf, table = r)
}

#' ORA with goseq. Genes without a length are left out of the test.
run_goseq <- function(genes, universe, lengths, database, symbol_map = NULL, organism = NULL, custom = NULL,
                      min_size = 10, max_size = 500, p_adjust = "BH", method = "Wallenius") {
  if (!requireNamespace("goseq", quietly = TRUE)) stop('Length-bias correction needs the goseq package. Run: BiocManager::install("goseq")')
  len <- gene_length_vector(lengths)
  if (is.null(len)) stop("goseq needs gene lengths. Load a lengths file or a GTF on the Data tab, or run the analysis with lengths.")
  # whole bases: goseq's curve can react to the 12th decimal of a length, so the app and the exported script must use the same numbers
  names(len) <- sub("\\.[0-9]+$", "", names(len)); base <- sub("\\.[0-9]+$", "", universe)
  L <- stats::setNames(pmax(1, round(unname(len[base]))), universe); ok <- !is.na(L); notes <- character(0)
  if (mean(ok) < 0.5) stop(sprintf("Only %.0f%% of the background genes have a length; check that the lengths use the same gene ids.", 100 * mean(ok)))
  if (any(!ok)) notes <- c(notes, sprintf("%s genes without a length were left out.", format(sum(!ok), big.mark = ",")))
  u <- universe[ok]; g <- intersect(genes, u)
  if (length(g) < 10) stop("goseq needs at least 10 significant genes with a length to see the bias (", length(g), " here).")
  ts <- sets_for_table(database, u, symbol_map, organism, custom, min_size, max_size)
  r <- goseq_core(g, u, L, ts$sets, method)
  t <- r$table[r$table$numDEInCat > 0, , drop = FALSE]
  s <- ts$sets[t$category]; hit <- lapply(s, function(x) intersect(x, g))
  annotated <- unique(unlist(ts$sets, use.names = FALSE)); k <- length(intersect(g, annotated)); N <- length(intersect(u, annotated))
  tab <- data.frame(ID = t$category, Description = unname(ts$names[t$category]), GeneRatio = paste0(t$numDEInCat, "/", k), BgRatio = paste0(t$numInCat, "/", N),
                    FoldEnrichment = (t$numDEInCat / k) / (t$numInCat / N), pvalue = pmin(1, t$over_represented_pvalue), stringsAsFactors = FALSE)
  tab$p.adjust <- stats::p.adjust(tab$pvalue, p_adjust, n = nrow(r$table))
  tab$geneID <- vapply(hit, paste, "", collapse = "/"); tab$Count <- t$numDEInCat
  tab$Description[is.na(tab$Description)] <- tab$ID[is.na(tab$Description)]
  tab <- tab[order(tab$pvalue), ]; rownames(tab) <- NULL
  b <- r$pwf; rg <- range(b$pwf, na.rm = TRUE)
  notes <- c(notes, sprintf("The chance of being significant rises from %.1f%% to %.1f%% with gene length; goseq weighs every gene by it.", 100 * rg[1], 100 * rg[2]))
  list(table = tab, sets = ts$sets, names = ts$names, genes = g, universe = u, lengths = L[u], pwf = b, database = database, version = ts$version, notes = notes,
       settings = list(method = method, min_size = min_size, max_size = max_size, p_adjust = p_adjust, goseq = as.character(utils::packageVersion("goseq"))))
}

#' A goseq result in clusterProfiler's class, so every ORA figure and table works on it.
goseq_as_enrich_result <- function(g, cutoff = 0.05, organism = NULL) {
  t <- g$table[g$table$pvalue <= cutoff & g$table$p.adjust <= cutoff, , drop = FALSE]
  t$qvalue <- NA_real_; t$geneID_ensembl <- t$geneID; rownames(t) <- t$ID
  t <- t[, c("ID", "Description", "GeneRatio", "BgRatio", "FoldEnrichment", "pvalue", "p.adjust", "qvalue", "geneID", "Count", "geneID_ensembl")]
  loadNamespace("DOSE")
  r <- methods::new("enrichResult", result = t, pvalueCutoff = cutoff, pAdjustMethod = g$settings$p_adjust, qvalueCutoff = 1, gene = g$genes, universe = g$universe,
                    geneSets = g$sets, organism = "UNKNOWN", keytype = "UNKNOWN", ontology = "UNKNOWN", readable = FALSE)
  attr(r, "dex_orgdb") <- (organism %||% .default_organism())$orgdb; attr(r, "dex_version") <- g$version; r
}

#' How much gene length changes the chance of being called significant.
make_pwf_plot <- function(g, bin = 300, style = default_style(), title = NULL) {
  st <- resolve_style(style); d <- g$pwf[!is.na(g$pwf$bias.data) & !is.na(g$pwf$pwf), ]; d <- d[order(d$bias.data), ]
  b <- ceiling(seq_len(nrow(d)) / bin); m <- data.frame(x = tapply(d$bias.data, b, stats::median), y = tapply(d$DEgenes, b, mean))
  p <- ggplot2::ggplot(m, ggplot2::aes(x, y)) + ggplot2::geom_point(colour = "#4393C3", alpha = .7, size = st$point_size) +
    ggplot2::geom_line(data = d, ggplot2::aes(bias.data, pwf), colour = "#B2182B", linewidth = 1) +
    ggplot2::scale_x_log10() + ggplot2::scale_y_continuous(labels = function(v) paste0(100 * v, "%")) + deg_theme(st)
  apply_labels(p, title, sprintf("Points: bins of %d genes. Line: the weight goseq gives each gene.", bin), NULL, NULL, default_title = "Gene length and the chance of being significant",
               default_x = "Gene length (bases, log scale)", default_y = "Significant genes")
}

# ---- the model behind a comparison --------------------------------------------------------

#' Design matrix and contrast of one comparison of a run on the Analysis tab.
comparison_design <- function(run, id) {
  cr <- run$contrasts[match(id, run$contrasts$id), , drop = FALSE]
  if (!nrow(cr) || is.na(cr$id)) stop("That comparison is not part of the last run.")
  if (isTRUE(run$level == "dtu") || identical(run$level, "transcript")) stop("These tests work on gene counts. Run the analysis on genes first.")
  if (!is.null(run$spec)) {
    if (!cr$kind %in% c("interaction", "within")) stop("A time-course comparison tests a whole curve and has no single direction. Choose a comparison between groups, or use GSEA.")
    return(list(design = dm_matrix(run$coldata, run$spec), contrast = dm_contrast(run$coldata, run$spec, cr), coldata = run$coldata, label = contrast_question(cr, run$spec)))
  }
  dm <- .cell_means_design(run$coldata, run$main, run$covariates)
  list(design = dm$design, contrast = .contrast_vector(dm, cr$reference, cr$target), coldata = run$coldata,
       label = comparison_label(cr), covariates = run$covariates)
}

#' The same for two groups of a sample sheet, when the results came from elsewhere.
manual_design <- function(meta, samples, main, reference, target, covariates = character(0)) {
  if (identical(reference, target)) stop("Choose two different groups.")
  m <- meta[match(intersect(samples, meta$sample), meta$sample), , drop = FALSE]
  covariates <- setdiff(covariates, main)
  cd <- data.frame(sample = m$sample, stringsAsFactors = FALSE)
  for (v in c(main, covariates)) { x <- m[[v]]; num <- suppressWarnings(as.numeric(x))
    cd[[v]] <- if (v != main && !anyNA(num) && length(unique(num)) > 4) num else factor(x, levels = natural_sort(unique(as.character(x)))) }
  if (!all(c(reference, target) %in% levels(cd[[main]]))) stop("Both groups need samples in the count matrix.")
  dm <- .cell_means_design(cd, main, covariates)
  if (qr(dm$design)$rank < ncol(dm$design)) stop("The covariates are confounded with the groups. Untick one of them.")
  if (nrow(dm$design) - ncol(dm$design) < 1) stop("There are no replicates left to measure variability. Untick a covariate.")
  list(design = dm$design, contrast = .contrast_vector(dm, reference, target), coldata = cd, label = sprintf("%s vs %s", target, reference), covariates = covariates)
}

#' Normalised counts with voom's precision weights. `keep` limits it to the genes already tested.
settest_voom <- function(counts, design, keep = NULL) {
  y <- edgeR::DGEList(round(as.matrix(counts[, , drop = FALSE])))
  k <- if (is.null(keep)) edgeR::filterByExpr(y, design = design) else rownames(y) %in% keep
  y <- y[k, , keep.lib.sizes = FALSE]
  if (nrow(y) < 100) stop("Only ", nrow(y), " genes have enough counts.")
  y <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) edgeR::normLibSizes(y) else edgeR::calcNormFactors(y)
  limma::voom(y, design)
}

# ---- CAMERA, ROAST, FRY ------------------------------------------------------------------------

SET_TESTS <- c("CAMERA: competitive test, allows for correlated genes" = "camera", "FRY: self-contained test, fast ROAST" = "fry",
               "MROAST: self-contained test with rotations, every set" = "mroast", "ROAST: one chosen set in detail" = "roast")

settest_core <- function(method, v, index, design, contrast, nrot = 1999, inter_gene_cor = 0.01, seed = 42) {
  set.seed(seed)
  r <- switch(method,
    camera = limma::camera(v, index, design, contrast = contrast, inter.gene.cor = inter_gene_cor, sort = FALSE),
    fry = limma::fry(v, index, design, contrast = contrast, sort = "none"),
    mroast = limma::mroast(v, index, design, contrast = contrast, nrot = nrot, sort = "none"),
    stop("Unknown test: ", method))
  as.data.frame(r)
}

#' Test every set of a database on the counts.
#' @param model list(design, contrast, coldata, label) from comparison_design() or manual_design()
run_set_test <- function(counts, model, database, method = "camera", keep = NULL, symbol_map = NULL, organism = NULL, custom = NULL,
                         min_size = 10, max_size = 500, nrot = 1999, inter_gene_cor = 0.01, p_adjust = "BH", seed = 42, roast_set = NULL) {
  for (p in c("limma", "edgeR")) if (!requireNamespace(p, quietly = TRUE)) stop(sprintf('This test needs %s. Run: BiocManager::install("%s")', p, p))
  v <- settest_voom(counts[, model$coldata$sample, drop = FALSE], model$design, keep)
  ts <- sets_for_table(database, rownames(v), symbol_map, organism, custom, min_size, max_size)
  if (method == "roast") {
    if (is.null(roast_set) || !roast_set %in% names(ts$sets)) stop("Choose one gene set for ROAST; it must be within the size limits.")
    ts$sets <- ts$sets[roast_set]
  }
  notes <- character(0)
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, model$design), model$contrast))
  t_stat <- fit$t[, 1]; lfc <- fit$coefficients[, 1]
  if (method == "roast") {
    set.seed(seed)
    r <- limma::roast(v, ts$sets[[1]], model$design, contrast = model$contrast, nrot = nrot)
    a <- r$p.value; d <- rownames(a)[1:2][which.min(a$P.Value[1:2])]
    raw <- data.frame(NGenes = r$ngenes.in.set, PropDown = a["Down", 1], PropUp = a["Up", 1], Direction = d, PValue = a["UpOrDown", 2], PValue.Mixed = a["Mixed", 2])
    rownames(raw) <- roast_set
  } else raw <- settest_core(method, v, ts$sets, model$design, model$contrast, nrot, inter_gene_cor, seed)
  raw <- raw[names(ts$sets), , drop = FALSE]
  tab <- data.frame(ID = rownames(raw), Description = unname(ts$names[rownames(raw)]), Genes = raw$NGenes, Direction = raw$Direction, stringsAsFactors = FALSE)
  tab$Description[is.na(tab$Description)] <- tab$ID[is.na(tab$Description)]
  if (!is.null(raw$PropUp)) { tab$PropUp <- raw$PropUp; tab$PropDown <- raw$PropDown }
  if (!is.null(raw$Correlation)) tab$Correlation <- raw$Correlation
  tab$medianLog2FC <- vapply(ts$sets, function(g) stats::median(lfc[g]), 0)
  tab$pvalue <- raw$PValue; tab$p.adjust <- stats::p.adjust(raw$PValue, p_adjust)
  if (!is.null(raw$PValue.Mixed)) { tab$pvalue.mixed <- raw$PValue.Mixed; tab$p.adjust.mixed <- stats::p.adjust(raw$PValue.Mixed, p_adjust) }
  tab <- tab[order(tab$pvalue, -abs(tab$medianLog2FC)), ]; rownames(tab) <- NULL
  if (method %in% c("mroast", "roast")) notes <- c(notes, sprintf("%s rotations: the smallest possible p-value is %.2g.", format(nrot, big.mark = ","), 1 / (nrot + 1)))
  if (method == "camera") notes <- c(notes, if (is.na(inter_gene_cor)) "The correlation between genes was estimated for every set." else sprintf("Correlation between genes of a set fixed at %g, limma's default.", inter_gene_cor))
  o <- order(-t_stat)
  list(table = tab, sets = ts$sets, names = ts$names, stats = t_stat[o], lfc = lfc, voom = v, model = model, method = method, database = database, version = ts$version, notes = notes,
       settings = list(nrot = nrot, inter_gene_cor = inter_gene_cor, min_size = min_size, max_size = max_size, p_adjust = p_adjust, seed = seed,
                       limma = as.character(utils::packageVersion("limma")), edgeR = as.character(utils::packageVersion("edgeR"))))
}

#' Top sets of a directional test: signed -log10 p, one bar per set.
make_settest_barplot <- function(x, top_n = 10, cutoff = 0.05, style = default_style(), title = NULL, xlab = NULL, ylab = NULL) {
  st <- resolve_style(style); t <- x$table[!is.na(x$table$p.adjust) & x$table$p.adjust <= cutoff, , drop = FALSE]
  if (!nrow(t)) stop(sprintf("No gene set reaches adjusted p \u2264 %g.", cutoff))
  t <- rbind(utils::head(t[t$Direction == "Up", ], top_n), utils::head(t[t$Direction == "Down", ], top_n))
  t$v <- ifelse(t$Direction == "Up", 1, -1) * -log10(pmax(t$p.adjust, 1e-300)); t <- t[order(t$v), ]
  t$label <- .unique_labels(.trunc_label(t$Description, 60)); t$label <- factor(t$label, levels = t$label)
  p <- ggplot2::ggplot(t, ggplot2::aes(v, label, fill = Direction)) + ggplot2::geom_col(width = .75) + ggplot2::geom_vline(xintercept = 0, colour = "grey30", linewidth = st$line_width) +
    ggplot2::scale_x_continuous(labels = function(v) abs(v)) + ggplot2::scale_fill_manual(values = c(Up = DEG_COLOURS$up, Down = DEG_COLOURS$down), name = NULL) + deg_theme(st)
  apply_labels(p, title, x$model$label, xlab, ylab, default_title = sprintf("%s: gene sets that change", toupper(x$method)), default_x = "\u2212log10(adjusted p); down on the left, up on the right", default_y = NULL)
}

#' Where the genes of chosen sets fall when all genes are ordered by their t statistic.
make_barcode_plot <- function(x, ids, style = default_style(), title = NULL) {
  ids <- intersect(ids, names(x$sets)); if (!length(ids)) stop("Choose a gene set: click a row of the table.")
  t <- x$table[match(ids, x$table$ID), ]; t$NES <- 0
  make_gsea_running(list(stats = x$stats, sets = x$sets, table = t), ids, style, title %||% x$model$label, show_stats = FALSE)
}

# ---- GSVA and relatives -------------------------------------------------------------------------

GSVA_METHODS <- c("GSVA (recommended)" = "gsva", "ssGSEA" = "ssgsea", "Combined z-score" = "zscore", "PLAGE" = "plage")

gsva_core <- function(expr, sets, method = "gsva", min_size = 10, max_size = 500) {
  p <- switch(method,
    gsva = GSVA::gsvaParam(expr, sets, minSize = min_size, maxSize = max_size, kcdf = "Gaussian"),
    ssgsea = GSVA::ssgseaParam(expr, sets, minSize = min_size, maxSize = max_size),
    zscore = GSVA::zscoreParam(expr, sets, minSize = min_size, maxSize = max_size),
    plage = GSVA::plageParam(expr, sets, minSize = min_size, maxSize = max_size),
    stop("Unknown method: ", method))
  suppressMessages(suppressWarnings(GSVA::gsva(p, verbose = FALSE)))
}

#' limma on the scores, with the variance trend over set size that the GSVA vignette advises.
gsva_limma <- function(scores, design, contrast, sizes = NULL) {
  f <- limma::contrasts.fit(limma::lmFit(scores, design), contrast)
  f <- if (is.null(sizes) || nrow(scores) < 10) limma::eBayes(f, robust = nrow(scores) >= 10) else limma::eBayes(f, robust = TRUE, trend = sqrt(sizes))
  limma::topTable(f, coef = 1, number = Inf, sort.by = "none")
}

#' Score every sample for every set, then test the scores between the groups.
#' @param expr log2 expression, genes x samples; NULL = log2-CPM of the counts
run_gsva <- function(counts, model, database, method = "gsva", expr = NULL, keep = NULL, symbol_map = NULL, organism = NULL, custom = NULL,
                     min_size = 10, max_size = 500, p_adjust = "BH") {
  for (p in c("GSVA", "limma")) if (!requireNamespace(p, quietly = TRUE)) stop(sprintf('This needs %s. Run: BiocManager::install("%s")', p, p))
  smp <- model$coldata$sample
  if (is.null(expr)) { expr <- settest_voom(counts[, smp, drop = FALSE], model$design, keep)$E; src <- "log2-CPM (TMM)" } else {
    if (!all(smp %in% colnames(expr))) stop("The expression matrix does not hold every sample of the comparison.")
    expr <- as.matrix(expr[, smp, drop = FALSE]); if (!is.null(keep)) expr <- expr[rownames(expr) %in% keep, , drop = FALSE]
    src <- "the supplied normalised matrix" }
  sd <- matrixStats::rowSds(expr); expr <- expr[is.finite(sd) & sd > 0, , drop = FALSE]
  ts <- sets_for_table(database, rownames(expr), symbol_map, organism, custom, min_size, max_size)
  es <- gsva_core(expr, ts$sets, method, min_size, max_size)
  sets <- ts$sets[rownames(es)]; n <- lengths(sets)
  tt <- gsva_limma(es, model$design, model$contrast, n)
  tab <- data.frame(ID = rownames(es), Description = unname(ts$names[rownames(es)]), Genes = unname(n), Difference = tt$logFC, Direction = ifelse(tt$logFC > 0, "Up", "Down"),
                    t = tt$t, pvalue = tt$P.Value, p.adjust = stats::p.adjust(tt$P.Value, p_adjust), stringsAsFactors = FALSE)
  tab$Description[is.na(tab$Description)] <- tab$ID[is.na(tab$Description)]
  if (method == "plage") tab$Direction <- "not defined"
  tab <- tab[order(tab$pvalue), ]; rownames(tab) <- NULL
  notes <- sprintf("Scored from %s of %s genes in %d samples.", src, format(nrow(expr), big.mark = ","), ncol(expr))
  if (method == "plage") notes <- c(notes, "PLAGE scores have no fixed sign, so a positive difference does not mean up-regulation. Use GSVA or ssGSEA when the direction matters.")
  if (ncol(expr) < 10 && method == "gsva") notes <- c(notes, "With fewer than 10 samples the scores are rough: GSVA compares each gene across the samples you have.")
  list(table = tab, scores = es, sets = sets, names = ts$names, expr = expr, model = model, method = method, database = database, version = ts$version, notes = notes,
       settings = list(min_size = min_size, max_size = max_size, p_adjust = p_adjust, GSVA = as.character(utils::packageVersion("GSVA")), limma = as.character(utils::packageVersion("limma"))))
}

make_gsva_heatmap <- function(x, meta, top_n = 25, cutoff = 1, annotate = "condition", palette = "RdBu", style = default_style(), title = NULL, scale_rows = TRUE) {
  t <- x$table[x$table$p.adjust <= cutoff, , drop = FALSE]
  if (nrow(t) < 2) stop(sprintf("Fewer than 2 gene sets reach adjusted p \u2264 %g. Raise the cutoff.", cutoff))
  t <- utils::head(t, top_n); m <- x$scores[t$ID, , drop = FALSE]
  lab <- data.frame(gene_id = t$ID, display_gene = .unique_labels(.trunc_label(t$Description, 55)))
  make_heatmap(t$ID, m, meta, lab, scale_rows = scale_rows, cluster_rows = TRUE, annotate_by = annotate, palette = palette, style = style,
               title = axis_label(title, sprintf("%s scores per sample", names(GSVA_METHODS)[match(x$method, GSVA_METHODS)] |> sub(" \\(.*", "", x = _))))$plot
}

make_gsva_boxplot <- function(x, meta, id, group = "condition", style = default_style(), title = NULL, xlab = NULL, ylab = NULL) {
  if (!length(id) || !id[1] %in% rownames(x$scores)) stop("Choose a gene set: click a row of the table.")
  st <- resolve_style(style); id <- id[1]; s <- colnames(x$scores); g <- meta[[group]][match(s, meta$sample)]
  d <- data.frame(sample = s, score = x$scores[id, ], group = factor(g, levels = natural_sort(unique(as.character(g)))))
  t <- x$table[match(id, x$table$ID), ]; n <- nlevels(d$group)
  p <- ggplot2::ggplot(d, ggplot2::aes(group, score, fill = group)) + ggplot2::geom_boxplot(width = .5, outlier.shape = NA, alpha = .35) +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = st$highlight_size, position = ggplot2::position_jitter(width = .08, height = 0, seed = 1)) +
    ggplot2::scale_fill_manual(values = group_palette(n), guide = "none") + ggplot2::scale_colour_manual(values = group_palette(n), guide = "none") + deg_theme(st)
  apply_labels(p, title, sprintf("%s: difference %.2f, adj. P %s", x$model$label, t$Difference, formatC(t$p.adjust, format = "g", digits = 2)), xlab, ylab,
               default_title = .trunc_label(t$Description, 70), default_x = NULL, default_y = paste(toupper(x$method), "score"))
}

# ---- SPIA: pathway topology ------------------------------------------------------------------------

SPIA_DATABASES <- c("Reactome" = "reactome", "PANTHER" = "panther", "WikiPathways" = "wikipathways", "KEGG" = "kegg")
GRAPHITE_SPECIES <- c(human = "hsapiens", mouse = "mmusculus", rat = "rnorvegicus", zebrafish = "drerio", chicken = "ggallus", pig = "sscrofa", cow = "btaurus",
                      dog = "cfamiliaris", fly = "dmelanogaster", worm = "celegans", yeast = "scerevisiae", arabidopsis = "athaliana")

spia_databases <- function(organism) {
  sp <- unname(GRAPHITE_SPECIES[organism$key %||% "human"]); if (is.na(sp) || !has_pkg("graphite")) return(character(0))
  d <- graphite::pathwayDatabases(); d <- as.character(d$database[d$species == sp])
  x <- SPIA_DATABASES[SPIA_DATABASES %in% d]
  if (kegg_enabled()) x else x[x != "kegg"]
}

#' Give every pathway of a graphite list other identifiers.
#'
#' graphite::convertIdentifiers() reads the whole annotation package again for each pathway, about a
#' second each, or half an hour for Reactome. Stacking the edges of all pathways first gives the same
#' edges with one look-up.
graphite_convert <- function(p, to = "ENTREZID") {
  E <- p@entries; big <- E[[1]]; parts <- c("protEdges", "protPropEdges", "metabolEdges", "metabolPropEdges", "mixedEdges")
  for (s in parts) {
    l <- unname(lapply(E, function(x) methods::slot(x, s))); n <- vapply(l, nrow, 0L); if (!any(n > 0)) next
    d <- do.call(rbind, lapply(l[n > 0], function(x) { x[] <- lapply(x, as.character); x })); d$.path <- rep(seq_along(E)[n > 0], n[n > 0]); methods::slot(big, s) <- d
  }
  big <- suppressWarnings(suppressMessages(graphite::convertIdentifiers(big, to)))
  for (s in parts) {
    d <- methods::slot(big, s); if (is.null(d$.path)) next
    h <- split(d[names(d) != ".path"], factor(d$.path, seq_along(E)))
    for (i in seq_along(E)) { x <- h[[i]]; rownames(x) <- NULL; methods::slot(E[[i]], s) <- x }
  }
  p@entries <- E; p
}

#' Pathways as SPIA uses them (Entrez ids and SPIA's relation types), prepared once and kept on disk.
#'
#' graphite::prepareSPIA() writes 25 full gene-by-gene matrices per pathway, which takes several GB
#' for Reactome. Here a pathway is its nodes and its edges (from, to, relation).
#' @return list(name, version, paths = list(title, nodes, from, to, rel), genes)
spia_pathways <- function(database, species) {
  v <- as.character(utils::packageVersion("graphite")); name <- sprintf("spia_edges_%s_%s_%s", species, database, v); f <- file.path(gene_set_cache_dir(), paste0(name, ".rds"))
  if (file.exists(f)) return(c(list(name = name), readRDS(f)))
  p <- tryCatch(suppressMessages(graphite::pathways(species, database)), error = function(e) stop("The pathways could not be downloaded. They need the internet the first time. (", conditionMessage(e), ")"))
  q <- graphite_convert(p); translate <- utils::getFromNamespace("translateEdges", "graphite")   # the step inside prepareSPIA()
  paths <- lapply(q@entries, function(x) {
    e <- suppressMessages(translate(x)); if (is.null(e) || nrow(e$edges) < 5) return(NULL)
    d <- unique(data.frame(from = as.integer(e$edges$src), to = as.integer(e$edges$dest), rel = as.character(e$edges$type)))
    list(title = x@title, nodes = e$nodes, from = d$from, to = d$to, rel = d$rel)
  })
  paths <- unname(Filter(Negate(is.null), paths))
  genes <- lapply(stats::setNames(as.list(q), names(q)), function(x) sub("^ENTREZID:", "", grep("^ENTREZID:", suppressWarnings(graphite::nodes(x)), value = TRUE)))
  r <- list(version = sprintf("graphite %s, data of %s", v, format(as.Date(p@timestamp))), paths = paths, genes = genes); saveRDS(r, f)
  c(list(name = name), r)
}

#' The published SPIA calculation, for `de` = log2 fold changes named by Entrez id and `all` = tested genes.
#'
#' Same steps, random numbers and output as SPIA::spia. The package solves one linear system per
#' permutation (x + B x + B^2 x ...); the sum it needs is linear in x, so one solution per pathway is
#' enough, which takes seconds instead of minutes. The tests and the exported script compare the two.
#' @param paths pathways from spia_pathways()
spia_core <- function(de, all, paths, nB = 2000, prefix = "ENTREZID:") {
  # SPIA's weights: does the first gene raise (1) or lower (-1) the activity of the second?
  beta <- c("activation" = 1, "expression" = 1, "inhibition" = -1, "activation_phosphorylation" = 1, "inhibition_phosphorylation" = -1, "inhibition_dephosphorylation" = -1,
            "activation_dephosphorylation" = 1, "activation_indirect effect" = 1, "inhibition_ubiquination" = -1, "expression_indirect effect" = 1, "inhibition_indirect effect" = -1,
            "repression" = -1, "activation_binding/association" = 1, "activation_compound" = 1, "activation_ubiquination" = 1)
  names(de) <- paste0(prefix, names(de)); all <- paste0(prefix, all)
  set.seed(1); out <- list()                                   # SPIA fixes this seed itself
  for (p in paths) {
    g <- p$nodes; X <- unname(de[g]); n <- sum(!is.na(X)); use <- p$rel %in% names(beta); if (n == 0 || !any(use)) next
    M <- matrix(0, length(g), length(g)); con <- numeric(length(g))
    for (r in unique(p$rel[use])) { k <- p$rel == r; ij <- cbind(p$from[k], p$to[k]); M[ij] <- M[ij] + beta[[r]]; con <- con + tabulate(p$to[k], length(g)) }
    con[con == 0] <- 1; M <- t(t(M) / con); if (sum(abs(M)) == 0) next      # a gene's effect is shared between its targets
    diag(M) <- diag(M) - 1; ok <- g %in% all
    if (!(abs(det(M)) > 1e-7)) next
    w <- solve(t(M), rep(-1, length(g))) - 1; w[abs(w) < 1e-12] <- 0; X[is.na(X)] <- 0
    obs <- sum(w * X); wk <- w[ok]; k <- sum(ok); per <- numeric(nB)
    for (i in seq_len(nB)) { v <- sample(de, n); per[i] <- sum(wk[sample(1:k, n)] * v) }
    m <- stats::median(per); per <- per - m; ob <- obs - m; if (abs(ob) < 1e-9) ob <- 0
    pp <- if (ob > 0) sum(per >= ob - 1e-9) / nB * 2 else if (ob < 0) sum(per <= ob + 1e-9) / nB * 2 else if (all(abs(per) < 1e-9)) NA_real_ else 1
    if (!is.na(pp)) pp <- if (pp <= 0) 1 / nB / 100 else min(pp, 1)
    sz <- length(intersect(g, all)); ph <- stats::phyper(n - 1, sz, length(all) - sz, length(de), lower.tail = FALSE)
    cp <- if (is.na(pp)) ph else { q <- pp * ph; q - q * log(q) }  # Fisher's product of the two p-values
    out[[length(out) + 1]] <- data.frame(Name = p$title, pSize = sz, NDE = n, pNDE = ph, tA = ob, pPERT = pp, pG = cp, stringsAsFactors = FALSE)
  }
  if (!length(out)) return(data.frame())
  o <- do.call(rbind, out); o$Status <- ifelse(o$tA > 0, "Activated", ifelse(o$tA < 0, "Inhibited", "No direction"))
  o[order(o$pG), ]
}

run_spia <- function(de, sig_ids, universe, database = "reactome", organism = NULL, symbol_map = NULL, nB = 2000, p_adjust = "BH") {
  org <- organism %||% .default_organism()
  if (!requireNamespace("graphite", quietly = TRUE)) stop('Pathway topology needs graphite. Run: BiocManager::install("graphite")')
  if (database == "kegg" && !kegg_enabled()) stop(KEGG_OFF_NOTE)
  sp <- unname(GRAPHITE_SPECIES[org$key]); if (is.na(sp)) stop("graphite has no pathways for ", org$label, ".")
  v <- enrichment_gene_view(de); id <- union(universe, sig_ids); ez <- ids_to_entrez(id, org, symbol_map)
  lfc <- stats::setNames(v$log2FoldChange, v$gene_id)
  s <- data.frame(id = sig_ids, ez = unname(ez[sig_ids]), lfc = unname(lfc[sig_ids])); s <- s[!is.na(s$ez) & is.finite(s$lfc), ]
  s <- s[order(-abs(s$lfc)), ]; s <- s[!duplicated(s$ez), ]
  all <- unique(stats::na.omit(unname(ez)))
  if (nrow(s) < 10) stop("Only ", nrow(s), " significant genes have an Entrez id; SPIA needs at least 10.")
  pw <- spia_pathways(database, sp)
  r <- spia_core(stats::setNames(s$lfc, s$ez), all, pw$paths, nB)
  if (!nrow(r)) stop("None of the significant genes is in a pathway with known interactions.")
  back <- stats::setNames(s$id, s$ez)
  g <- lapply(pw$genes[r$Name], function(x) unname(back[intersect(x, s$ez)]))
  tab <- data.frame(ID = r$Name, Description = r$Name, Genes = r$pSize, Significant = r$NDE, Status = r$Status, tA = r$tA, pNDE = r$pNDE, pPERT = r$pPERT,
                    pvalue = r$pG, p.adjust = stats::p.adjust(r$pG, p_adjust), geneID = vapply(g, paste, "", collapse = "/"), stringsAsFactors = FALSE)
  tab <- tab[order(tab$pvalue), ]; rownames(tab) <- NULL
  notes <- c(sprintf("%s significant genes out of %s tested, as Entrez ids.", format(nrow(s), big.mark = ","), format(length(all), big.mark = ",")),
             "Only pathways with directed interactions between genes can be scored; the others are missing from the table.")
  list(table = tab, de = stats::setNames(s$lfc, s$ez), all = all, pathways = pw, database = database, version = paste(names(SPIA_DATABASES)[match(database, SPIA_DATABASES)], "from", pw$version), notes = notes, method = "spia",
       settings = list(nB = nB, p_adjust = p_adjust, graphite = as.character(utils::packageVersion("graphite"))))
}

#' SPIA's two-way evidence plot: over-representation against perturbation.
make_spia_plot <- function(x, cutoff = 0.05, top_n = 10, style = default_style(), title = NULL, xlab = NULL, ylab = NULL, max_overlaps = 30) {
  st <- resolve_style(style); t <- x$table; t$x <- -log10(pmax(t$pNDE, 1e-20)); t$y <- -log10(pmax(ifelse(is.na(t$pPERT), 1, t$pPERT), 1e-20))
  t$sig <- ifelse(t$p.adjust <= cutoff, as.character(t$Status), "Not significant")
  lab <- utils::head(t[t$p.adjust <= cutoff, ], top_n); lab$label <- .trunc_label(lab$Description, 40)
  p <- ggplot2::ggplot(t, ggplot2::aes(x, y, colour = sig, size = Significant)) + ggplot2::geom_point(alpha = st$point_alpha) +
    ggplot2::scale_colour_manual(values = c(Activated = DEG_COLOURS$up, Inhibited = DEG_COLOURS$down, "No direction" = "#8073ac", "Not significant" = "grey75"), name = NULL) +
    ggplot2::scale_size_area(max_size = 8, name = "Significant genes") + deg_theme(st)
  if (nrow(lab)) p <- p + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = label), size = st$label_size, colour = "black", max.overlaps = max_overlaps, seed = 42, show.legend = FALSE)
  apply_labels(p, title, NULL, xlab, ylab, default_title = "SPIA: two kinds of evidence", default_x = "Over-representation: \u2212log10(pNDE)", default_y = "Perturbation: \u2212log10(pPERT)")
}

make_spia_barplot <- function(x, top_n = 15, cutoff = 0.05, style = default_style(), title = NULL, xlab = NULL, ylab = NULL) {
  st <- resolve_style(style); t <- utils::head(x$table[x$table$p.adjust <= cutoff, ], top_n); if (!nrow(t)) stop(sprintf("No pathway reaches adjusted p \u2264 %g.", cutoff))
  t$label <- .unique_labels(.trunc_label(t$Description, 60)); t$label <- factor(t$label, levels = rev(t$label))
  p <- ggplot2::ggplot(t, ggplot2::aes(-log10(pmax(p.adjust, 1e-300)), label, fill = Status)) + ggplot2::geom_col(width = .75) +
    ggplot2::scale_fill_manual(values = c(Activated = DEG_COLOURS$up, Inhibited = DEG_COLOURS$down, "No direction" = "#8073ac"), name = NULL) + deg_theme(st)
  apply_labels(p, title, NULL, xlab, ylab, default_title = "SPIA pathways", default_x = "\u2212log10(adjusted p)", default_y = NULL)
}

# ---- several comparisons -----------------------------------------------------------------------------

# display_gene falls back to the ID for unannotated rows. Fill only those
# rows, preserving symbols supplied with each individual comparison.
comparison_symbols <- function(d, shared) {
  sm <- enrichment_symbol_map(d)
  if (is.null(shared)) return(sm)
  fallback <- shared[names(sm)]
  blank <- is.na(sm) | trimws(sm) %in% c("", "-", "NA") | sm == names(sm)
  use <- blank & !is.na(fallback) & !trimws(fallback) %in% c("", "-", "NA") &
    fallback != names(sm)
  sm[use] <- fallback[use]
  sm
}

#' ORA or GSEA on every results table of a list.
#' @param tables named list of standard results tables (one per comparison)
run_compare <- function(tables, database, method = "ora", padj = 0.05, lfc = 1, basemean = 0, split = TRUE, universe = NULL, rank_by = "auto", min_size = 10, max_size = 500,
                        p_adjust = "BH", symbol_map = NULL, organism = NULL, custom = NULL, seed = 42, progress = NULL) {
  if (length(tables) < 2) stop("At least two comparisons are needed. Run several comparisons on the Analysis tab, or add results tables.")
  out <- list(); notes <- character(0); genes <- list(); version <- NULL; i <- 0
  for (n in names(tables)) {
    i <- i + 1; if (is.function(progress)) progress((i - 1) / length(tables), n)
    d <- tables[[n]]; sm <- comparison_symbols(d, symbol_map)
    c1 <- classify_degs(d, padj, lfc, basemean)
    sg <- list(Up = enrichment_ids(d, c1$gene_id[c1$status == "Up"]), Down = enrichment_ids(d, c1$gene_id[c1$status == "Down"]))
    genes[[n]] <- sg
    if (method == "gsea") {
      g <- tryCatch(run_gsea(d, database, rank_by, min_size, max_size, sm, organism, custom, seed, p_adjust), error = function(e) e)
      if (inherits(g, "error")) { notes <- c(notes, sprintf("%s: %s", n, conditionMessage(g))); next }
      t <- g$table; version <- g$version
      out[[length(out) + 1]] <- data.frame(Comparison = n, Direction = ifelse(t$NES > 0, "Up", "Down"), ID = t$ID, Description = t$Description, NES = t$NES, Count = t$leading_edge, setSize = t$setSize,
                                           pvalue = t$pvalue, p.adjust = t$p.adjust, geneID = t$geneID, stringsAsFactors = FALSE)
    } else {
      if (!split) sg <- list(All = unique(unlist(sg)))
      u <- universe %||% enrichment_background(d)$ids
      for (s in names(sg)) {
        if (length(sg[[s]]) < 3) { notes <- c(notes, sprintf("%s, %s: only %d significant genes, not tested.", n, tolower(s), length(sg[[s]]))); next }
        r <- tryCatch(run_enrichment(sg[[s]], u, database, 1, 1, sm, organism, p_adjust, min_size, max_size, custom), error = function(e) e)
        if (inherits(r, "error")) { notes <- c(notes, sprintf("%s, %s: %s", n, tolower(s), conditionMessage(r))); next }
        t <- as.data.frame(r); if (!nrow(t)) next; version <- attr(r, "dex_version")
        out[[length(out) + 1]] <- data.frame(Comparison = n, Direction = s, ID = t$ID, Description = t$Description, GeneRatio = t$GeneRatio, BgRatio = t$BgRatio, Count = t$Count,
                                             pvalue = t$pvalue, p.adjust = t$p.adjust, geneID = if ("geneID_ensembl" %in% colnames(t)) t$geneID_ensembl else t$geneID, stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(out)) stop(paste(c("Nothing could be tested.", notes), collapse = " "))
  tab <- do.call(rbind, out)
  tab$Comparison <- droplevels(factor(tab$Comparison, levels = names(tables)))
  rownames(tab) <- NULL
  list(table = tab, genes = genes, method = method, database = database, version = version, notes = notes, tables = tables,
       settings = list(padj = padj, lfc = lfc, basemean = basemean, split = split, rank_by = rank_by, min_size = min_size, max_size = max_size, p_adjust = p_adjust, seed = seed))
}

make_compare_dotplot <- function(x, top_n = 5, cutoff = 0.05, style = default_style(), title = NULL, xlab = NULL, ylab = NULL) {
  st <- resolve_style(style); t <- x$table; s <- t[t$p.adjust <= cutoff, ]
  if (!nrow(s)) stop(sprintf("No gene set reaches adjusted p \u2264 %g in any comparison.", cutoff))
  s <- s[order(s$p.adjust), ]; k <- paste(s$Comparison, s$Direction); r <- stats::ave(seq_along(k), k, FUN = seq_along)
  ids <- unique(s$ID[r <= top_n]); d <- t[t$ID %in% ids & t$p.adjust <= cutoff, ]
  lab <- stats::setNames(.unique_labels(.trunc_label(d$Description[match(ids, d$ID)], 55)), ids); d$label <- factor(lab[d$ID], levels = rev(lab))
  cmp <- levels(d$Comparison); d$Comparison <- factor(d$Comparison, levels = cmp, labels = .comparison_labels(cmp))
  if (x$method == "gsea") {
    lim <- max(abs(d$NES)); p <- ggplot2::ggplot(d, ggplot2::aes(Comparison, label, colour = NES, size = -log10(p.adjust))) + ggplot2::geom_point() +
      ggplot2::scale_colour_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", limits = c(-lim, lim)) + ggplot2::scale_size_continuous(range = c(2, 7), name = expression(-log[10] ~ "adj. P"))
  } else {
    d$ratio <- ratio_to_numeric(d$GeneRatio); d$Direction <- factor(d$Direction, levels = c("Up", "Down", "All"))
    p <- ggplot2::ggplot(d, ggplot2::aes(Comparison, label, colour = p.adjust, size = ratio)) + ggplot2::geom_point() +
      ggplot2::scale_colour_gradient(low = "red", high = "blue", name = "adj. P") + ggplot2::scale_size_continuous(range = c(2, 7), name = "Gene ratio")
    if (length(unique(d$Direction)) > 1) p <- p + ggplot2::facet_grid(~Direction, drop = TRUE)
  }
  p <- p + ggplot2::scale_x_discrete(drop = FALSE) + deg_theme(st) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
  apply_labels(p, title, NULL, xlab, ylab, default_title = if (x$method == "gsea") "GSEA across comparisons" else "Over-representation across comparisons", default_x = NULL, default_y = NULL)
}

# ---- UpSet plot -----------------------------------------------------------------------------------------

#' How several gene lists overlap. Each column is one exact combination of lists.
make_upset_plot <- function(sets, max_columns = 25, min_genes = 1, style = default_style(), title = NULL, xlab = NULL, ylab = NULL, what = "genes") {
  sets <- lapply(sets, unique); sets <- sets[lengths(sets) > 0]
  if (length(sets) < 2) stop("At least two lists with genes are needed for an UpSet plot.")
  sets <- utils::head(sets, 15); st <- resolve_style(style); nm <- .trunc_label(names(sets), 50); names(sets) <- if (anyDuplicated(nm)) .unique_labels(.comparison_labels(names(sets), 40)) else nm
  g <- unique(unlist(sets, use.names = FALSE)); m <- vapply(sets, function(s) g %in% s, logical(length(g))); if (is.null(dim(m))) m <- matrix(m, nrow = 1, dimnames = list(NULL, names(sets)))
  k <- apply(m, 1, function(r) paste(which(r), collapse = ",")); n <- sort(table(k), decreasing = TRUE); n <- utils::head(n[n >= min_genes], max_columns)
  if (!length(n)) stop("No combination has that many genes.")
  lv <- names(n); bars <- data.frame(k = factor(lv, levels = lv), n = as.integer(n))
  o <- names(sets)[order(lengths(sets))]
  dots <- do.call(rbind, lapply(lv, function(x) data.frame(k = x, set = names(sets), on = seq_along(sets) %in% as.integer(strsplit(x, ",")[[1]]))))
  dots$k <- factor(dots$k, levels = lv); dots$set <- factor(dots$set, levels = o)
  seg <- do.call(rbind, lapply(lv, function(x) { y <- range(match(names(sets)[as.integer(strsplit(x, ",")[[1]])], o)); data.frame(k = factor(x, levels = lv), y0 = y[1], y1 = y[2]) }))
  bare <- ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank())
  p1 <- ggplot2::ggplot(bars, ggplot2::aes(k, n)) + ggplot2::geom_col(fill = "#2c3e50", width = .65) + ggplot2::geom_text(ggplot2::aes(label = n), vjust = -.35, size = st$axis_text_size / 3.4) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .12))) + deg_theme(st) + bare + ggplot2::labs(y = axis_label(ylab, paste("Shared", what)), title = axis_label(title, "Overlap of the gene lists"))
  p2 <- ggplot2::ggplot(dots, ggplot2::aes(k, set)) + ggplot2::geom_point(ggplot2::aes(colour = on), size = 3.2, show.legend = FALSE) + ggplot2::scale_colour_manual(values = c("TRUE" = "#2c3e50", "FALSE" = "grey86")) +
    ggplot2::geom_segment(data = seg, ggplot2::aes(x = k, xend = k, y = y0, yend = y1), colour = "#2c3e50", linewidth = .9, inherit.aes = FALSE) + deg_theme(st) + bare + ggplot2::labs(y = NULL)
  sz <- data.frame(set = factor(names(sets), levels = o), n = lengths(sets))
  p3 <- ggplot2::ggplot(sz, ggplot2::aes(n, set)) + ggplot2::geom_col(fill = "#4393C3", width = .6) + ggplot2::geom_text(ggplot2::aes(label = n), hjust = -.15, size = st$axis_text_size / 3.6) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .3)), breaks = function(l) pretty(l, 2)) + deg_theme(st) + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), panel.grid.major.y = ggplot2::element_blank()) +
    ggplot2::labs(x = "Genes in list", y = NULL)
  g1 <- ggplot2::ggplotGrob(p1); g2 <- ggplot2::ggplotGrob(p2); g3 <- ggplot2::ggplotGrob(p3)
  w <- grid::unit.pmax(g1$widths, g2$widths); g1$widths <- w; g2$widths <- w; h <- grid::unit.pmax(g2$heights, g3$heights); g2$heights <- h; g3$heights <- h
  gtable::gtable_matrix("upset", matrix(list(g1, g2, grid::nullGrob(), g3), 2), widths = grid::unit(c(4, 1), "null"), heights = grid::unit(c(3, .8 + .32 * length(sets)), "null"))
}

# ---- ridge plot -------------------------------------------------------------------------------------------

#' Distribution of the ranking score (or log2 fold change) of each set's genes.
make_gsea_ridge <- function(g, de = NULL, top_n = 10, cutoff = 0.05, independent = FALSE, use = "lfc", core_only = FALSE, style = default_style(), title = NULL, xlab = NULL, ylab = NULL) {
  st <- resolve_style(style); t <- gsea_top(g, top_n, cutoff, independent)
  val <- if (use == "lfc" && !is.null(de)) { v <- enrichment_gene_view(de); v$log2FoldChange[match(g$key_to_id[names(g$stats)], v$gene_id)] } else unname(g$stats)
  names(val) <- names(g$stats); le <- strsplit(t$geneID, "/", fixed = TRUE)
  d <- do.call(rbind, lapply(seq_len(nrow(t)), function(i) {
    k <- if (core_only) names(g$key_to_id)[g$key_to_id %in% le[[i]]] else g$sets[[t$ID[i]]]
    x <- val[k]; x <- x[is.finite(x)]; if (length(x) < 3) return(NULL)
    e <- stats::density(x, n = 256); h <- e$y / max(e$y) * 1.7
    data.frame(i = i, x = e$x, y = i, ymax = i + h, p = t$p.adjust[i]) }))
  d$i <- factor(d$i, levels = rev(seq_len(nrow(t))))      # the lower ridges are drawn last, in front
  p <- ggplot2::ggplot(d, ggplot2::aes(x, ymin = y, ymax = ymax, group = i, fill = -log10(p))) + ggplot2::geom_vline(xintercept = 0, colour = "grey55", linetype = 2) +
    ggplot2::geom_ribbon(colour = "grey25", linewidth = .35, alpha = .92) + ggplot2::scale_y_continuous(breaks = seq_len(nrow(t)), labels = as.character(t$label), expand = ggplot2::expansion(add = c(.3, .4))) +
    ggplot2::scale_fill_gradient(low = "#deebf7", high = "#08519c", name = expression(-log[10] ~ "adj. P")) + deg_theme(st)
  apply_labels(p, title, if (core_only) "Leading-edge genes only" else "All genes of each set", xlab, ylab, default_title = "How the genes of each set change",
               default_x = if (use == "lfc" && !is.null(de)) "log2 fold change" else paste("Ranking score:", g$rank_label), default_y = NULL)
}

# ---- STRING ---------------------------------------------------------------------------------------------------

STRING_TAXA <- c(human = 9606, mouse = 10090, rat = 10116, zebrafish = 7955, chicken = 9031, pig = 9823, cow = 9913, dog = 9615, rhesus = 9544, fly = 7227, worm = 6239, yeast = 4932, arabidopsis = 3702)

string_call <- function(base, method, params = NULL) {
  h <- curl::new_handle(timeout = 60, connecttimeout = 20, useragent = "DEGexplorer (R; https://github.com/Kaisarimam/DEGexplorer)")
  if (!is.null(params)) { params$caller_identity <- "DEGexplorer"
    curl::handle_setopt(h, copypostfields = paste(names(params), vapply(params, function(x) curl::curl_escape(as.character(x)), ""), sep = "=", collapse = "&")) }
  r <- tryCatch(curl::curl_fetch_memory(paste0(base, "/api/json/", method), handle = h), error = function(e) stop("STRING could not be reached (", conditionMessage(e), "). It needs the internet."))
  txt <- rawToChar(r$content); Encoding(txt) <- "UTF-8"
  if (r$status_code == 404) return(NULL)
  if (r$status_code != 200) stop("STRING answered with an error (", r$status_code, "). Try again in a minute.")
  jsonlite::fromJSON(txt)
}

#' Protein network of a gene list from STRING. The symbols are sent to string-db.org.
run_string <- function(symbols, lfc = NULL, organism = NULL, taxon = NULL, score = 400, type = "functional", call = string_call) {
  org <- organism %||% .default_organism(); tx <- taxon %||% unname(STRING_TAXA[org$key]); if (is.na(tx)) stop("STRING has no taxon set for ", org$label, ".")
  symbols <- unique(symbols[!is.na(symbols) & nzchar(symbols)]); if (length(symbols) < 2) stop("At least two genes with symbols are needed.")
  if (length(symbols) > 400) stop("Please send at most 400 genes; larger networks cannot be read.")
  v <- call("https://string-db.org", "version"); base <- sub("/$", "", v$stable_address[1] %||% "https://string-db.org")
  m <- call(base, "get_string_ids", list(identifiers = paste(symbols, collapse = "\r"), species = tx, limit = 1, echo_query = 1))
  if (is.null(m) || !NROW(m)) stop("STRING did not recognise any of the genes. Check the Organism setting.")
  m <- m[!duplicated(m$stringId), ]; ids <- paste(m$stringId, collapse = "\r")
  e <- call(base, "network", list(identifiers = ids, species = tx, required_score = score, network_type = type))
  q <- call(base, "ppi_enrichment", list(identifiers = ids, species = tx, required_score = score, network_type = type))
  ed <- if (is.null(e) || !NROW(e)) data.frame(from = character(0), to = character(0), score = numeric(0)) else {
    x <- data.frame(from = pmin(e$preferredName_A, e$preferredName_B), to = pmax(e$preferredName_A, e$preferredName_B), score = as.numeric(e$score),
                    experiments = as.numeric(e$escore), databases = as.numeric(e$dscore), textmining = as.numeric(e$tscore), coexpression = as.numeric(e$ascore), stringsAsFactors = FALSE)
    x[!duplicated(x[, 1:2]) & x$from != x$to, ] }
  nodes <- data.frame(gene = m$queryItem, protein = m$preferredName, stringId = m$stringId, stringsAsFactors = FALSE)
  nodes$Partners <- vapply(nodes$protein, function(x) sum(ed$from == x | ed$to == x), 0L); nodes$log2FoldChange <- if (is.null(lfc)) NA_real_ else unname(lfc[nodes$gene])
  nodes <- nodes[order(-nodes$Partners), ]; rownames(nodes) <- NULL
  list(nodes = nodes, edges = ed, p = if (is.null(q)) NA_real_ else as.numeric(q$p_value[1]), expected = if (is.null(q)) NA else q$expected_number_of_edges[1], missing = setdiff(symbols, m$queryItem),
       version = paste("STRING", v$string_version[1]), base = base, taxon = tx, score = score, type = type)
}

string_link <- function(x) sprintf("%s/cgi/network?identifiers=%s&species=%s&required_score=%s&network_type=%s&caller_identity=DEGexplorer", x$base,
                                   paste(vapply(x$nodes$stringId, curl::curl_escape, ""), collapse = "%0d"), x$taxon, x$score, x$type)

make_string_plot <- function(x, connected_only = TRUE, max_nodes = 150, style = default_style(), title = NULL) {
  st <- resolve_style(style); n <- x$nodes; if (connected_only) n <- n[n$Partners > 0, ]
  if (nrow(n) < 2) stop("No interactions at this confidence. Lower it, or use more genes.")
  n <- utils::head(n, max_nodes); e <- x$edges[x$edges$from %in% n$protein & x$edges$to %in% n$protein, ]
  f <- match(e$from, n$protein); t <- match(e$to, n$protein); pos <- .fr_layout(nrow(n), f, t, e$score)
  n$x <- pos[, 1]; n$y <- pos[, 2]; p <- ggplot2::ggplot()
  if (nrow(e)) p <- p + ggplot2::geom_segment(data = data.frame(x = n$x[f], y = n$y[f], xend = n$x[t], yend = n$y[t], score = e$score), ggplot2::aes(x, y, xend = xend, yend = yend, linewidth = score), colour = "grey72") +
    ggplot2::scale_linewidth_continuous(range = c(.2, 1.6), name = "Confidence")
  has <- any(is.finite(n$log2FoldChange)); lim <- if (has) stats::quantile(abs(n$log2FoldChange), .98, na.rm = TRUE) else 1
  p <- p + ggplot2::geom_point(data = n, ggplot2::aes(x, y, size = Partners, fill = if (has) pmax(-lim, pmin(lim, log2FoldChange)) else 0), shape = 21, colour = "grey30") +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", limits = c(-lim, lim), name = "log2 FC", guide = if (has) "colourbar" else "none") + ggplot2::scale_size_continuous(range = c(2.5, 9)) +
    ggrepel::geom_text_repel(data = n, ggplot2::aes(x, y, label = protein), size = st$label_size, fontface = if (isTRUE(st$label_bold)) "bold" else "plain", max.overlaps = 40, seed = 42, segment.colour = "grey60", segment.size = .2) +
    ggplot2::theme_void(base_size = st$base_size) + ggplot2::theme(plot.title = ggplot2::element_text(size = st$title_size, face = "bold", hjust = .5), plot.subtitle = ggplot2::element_text(hjust = .5))
  p + ggplot2::labs(title = axis_label(title, "STRING protein network"), subtitle = sprintf("%s, %s associations, confidence \u2265 %.2f", x$version, x$type, x$score / 1000))
}

# ---- gene ids --------------------------------------------------------------------------------------------------

ID_TYPES <- c("Gene symbol" = "SYMBOL", "Ensembl gene" = "ENSEMBL", "NCBI Gene (Entrez)" = "ENTREZID", "UniProt" = "UNIPROT", "Gene name" = "GENENAME", "Alias / old symbol" = "ALIAS",
              "Ensembl transcript" = "ENSEMBLTRANS", "Ensembl protein" = "ENSEMBLPROT", "RefSeq" = "REFSEQ", "TAIR" = "TAIR", "FlyBase" = "FLYBASE", "ORF" = "ORF")

split_ids <- function(text) { x <- unique(trimws(unlist(strsplit(text %||% "", "[,;\t\r\n ]+")))); x[nzchar(x)] }

#' Convert gene ids through the organism's OrgDb. One input can give several rows.
convert_gene_ids <- function(ids, organism, from = "auto", to = c("SYMBOL", "ENSEMBL", "ENTREZID")) {
  l <- organism_orgdb_missing(organism); if (!is.null(l)) stop("This needs the organism's annotation package. ", l)
  db <- getExportedValue(organism$orgdb, organism$orgdb); kts <- AnnotationDbi::keytypes(db); base <- sub("(?<=[0-9])\\.[0-9]+$", "", ids, perl = TRUE)
  if (from == "auto") {   # a mixed list is split by id type
    cand <- intersect(c("ENSEMBL", "ENTREZID", "SYMBOL", "UNIPROT", "ENSEMBLTRANS", "ENSEMBLPROT", "REFSEQ", "TAIR", "FLYBASE", "ORF", "ALIAS"), kts)
    kind <- rep(NA_character_, length(base)); for (k in cand) { i <- is.na(kind) & base %in% AnnotationDbi::keys(db, k); kind[i] <- k }
    if (all(is.na(kind))) stop("None of the ids is known for ", organism$label, ".")
    n <- sort(table(kind), decreasing = TRUE); kind[is.na(kind)] <- names(n)[1]
    if (length(n) == 1) from <- names(n) else {
      p <- lapply(names(n), function(k) convert_gene_ids(ids[kind == k], organism, k, union(to, setdiff(names(n), k))))
      w <- c("Input", names(ID_TYPES)[ID_TYPES %in% to], "Status")
      p <- lapply(seq_along(p), function(j) { d <- p[[j]]; own <- names(ID_TYPES)[match(names(n)[j], ID_TYPES)]; if (own %in% w && !own %in% colnames(d)) d[[own]] <- ifelse(d$Status == "not found", NA, sub("(?<=[0-9])\\.[0-9]+$", "", d$Input, perl = TRUE)); for (z in setdiff(w, colnames(d))) d[[z]] <- NA; d[, w, drop = FALSE] })
      r <- do.call(rbind, p); r <- r[order(match(r$Input, ids)), ]; rownames(r) <- NULL
      attr(r, "from") <- paste(names(ID_TYPES)[match(names(n), ID_TYPES)], collapse = " and "); attr(r, "version") <- orgdb_version(organism$orgdb); return(r) }
  }
  if (!from %in% kts) stop(organism$orgdb, " has no ", from, " ids.")
  to <- setdiff(intersect(to, kts), from); known <- base %in% AnnotationDbi::keys(db, from)
  if (!any(known)) stop("None of the ids is a ", from, " id of ", organism$label, ".")
  r <- if (length(to)) suppressMessages(suppressWarnings(AnnotationDbi::select(db, keys = unique(base[known]), columns = to, keytype = from))) else stats::setNames(data.frame(unique(base[known])), from)
  o <- merge(data.frame(Input = ids, k = base, i = seq_along(ids), stringsAsFactors = FALSE), r, by.x = "k", by.y = from, all.x = TRUE, sort = FALSE)
  o <- o[order(o$i), ]; o$Status <- ifelse(o$k %in% base[known], ifelse(o$i %in% o$i[duplicated(o$i)], "several matches", "found"), "not found")
  res <- o[, c("Input", to, "Status"), drop = FALSE]; rownames(res) <- NULL
  colnames(res) <- ifelse(colnames(res) %in% ID_TYPES, names(ID_TYPES)[match(colnames(res), ID_TYPES)], colnames(res))
  attr(res, "from") <- names(ID_TYPES)[match(from, ID_TYPES)]; attr(res, "version") <- orgdb_version(organism$orgdb); res
}

#' Orthologs between human and another organism (babelgene: HCOP, support = number of agreeing sources).
convert_orthologs <- function(symbols, organism, to_human = TRUE) {
  if (!has_pkg("babelgene")) stop('Orthologs need install.packages("babelgene").')
  if (identical(organism$key, "human")) stop("Choose the other organism in the Organism setting; orthologs are between it and human.")
  symbols <- unique(sub("(?<=[0-9])\\.[0-9]+$", "", symbols, perl = TRUE)); ens <- grepl("^ENS[A-Z]*G[0-9]+$", symbols)
  part <- function(x) if (length(x)) tryCatch(as.data.frame(babelgene::orthologs(x, species = organism$msigdbr, human = !to_human)), error = function(e) NULL)   # takes either symbols or Ensembl ids
  r1 <- part(symbols[!ens]); r2 <- part(symbols[ens]); r <- rbind(r1, r2)
  if (is.null(r) || !nrow(r)) stop("No orthologs were found.")
  inp <- c(if (to_human) r1$symbol else r1$human_symbol, if (to_human) r2$ensembl else r2$human_ensembl)
  o <- data.frame(Input = inp, `Human symbol` = r$human_symbol, `Human Ensembl` = r$human_ensembl, Symbol = r$symbol, Ensembl = r$ensembl, `Agreeing sources` = r$support_n, check.names = FALSE)
  colnames(o)[4:5] <- paste(organism$species, c("symbol", "Ensembl")); o[order(match(o$Input, symbols)), ]
}
