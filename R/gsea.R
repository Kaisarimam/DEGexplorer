# =============================================================================
# gsea.R -- gene set enrichment analysis (GSEA) on the full ranked gene list
#
# Over-representation analysis (R/enrichment.R) asks which gene sets are common
# among the genes that passed a cutoff. GSEA uses every tested gene, ranked by
# its change, and asks whether a set's genes gather at the top or bottom of the
# list, so it needs no cutoff and picks up small shifts shared by many genes.
#
# fgsea (Korotkevich et al. 2021) computes the statistics. Gene sets come from
# the same databases as the over-representation tab, or from a GMT file.
# =============================================================================

GSEA_RANKS <- c(
  "Automatic (test statistic, else signed p-value)" = "auto",
  "Test statistic (Wald / t)" = "stat",
  "Signed p-value: sign(log2 FC) \u00d7 \u2212log10(p)" = "signed_p",
  "log2 fold change" = "lfc")

GSEA_PLOTS <- c("Dot plot (NES)" = "dot", "Bar plot (NES)" = "bar", "Running score of chosen sets" = "running",
                "Leading-edge genes (heatmap)" = "leading")

CUSTOM_DATABASE <- c("My gene sets (GMT file)" = "CUSTOM")

gsea_missing_packages <- function(database, organism = NULL) {
  miss <- if (!has_pkg("fgsea")) 'BiocManager::install("fgsea")' else character(0)
  c(miss, term_set_missing_packages(database, organism))
}

#' What the gene sets of one database need. Lines that start with "#" are explanations.
term_set_missing_packages <- function(database, organism = NULL) {
  org <- organism %||% .default_organism()
  if (identical(database, "CUSTOM")) return(character(0))
  if (identical(database, "KEGG") && !kegg_enabled()) return(paste("#", KEGG_OFF_NOTE))
  if (database %in% c("BP", "MF", "CC", "KEGG")) {
    miss <- character(0)
    l <- organism_orgdb_missing(org)
    if (!is.null(l)) miss <- if (startsWith(l, "BiocManager")) l else paste("#", l, "Set its OrgDb package under Organism (Other).")
    pkg <- if (database == "KEGG") "clusterProfiler" else "GO.db"
    if (!has_pkg(pkg)) miss <- c(miss, sprintf('BiocManager::install("%s")', pkg))
    return(miss)
  }
  miss <- enrichment_missing_packages(database, organism = org)
  miss[!grepl("clusterProfiler", miss)]
}

# ---- gene sets -------------------------------------------------------------------

#' Read a GMT file (name <tab> description <tab> gene <tab> gene ...).
read_gmt <- function(path) {
  x <- readLines(path, warn = FALSE); x <- x[nzchar(trimws(x))]
  p <- strsplit(x, "\t", fixed = TRUE)
  ok <- lengths(p) >= 3
  if (!any(ok)) stop("No gene sets found. A GMT file has one set per line: name, description, then the genes, separated by tabs.")
  p <- p[ok]
  sets <- lapply(p, function(v) { g <- trimws(v[-(1:2)]); unique(g[nzchar(g)]) })
  names(sets) <- make.unique(vapply(p, function(v) trimws(v[1]), ""))
  sets <- sets[lengths(sets) > 0]
  if (!length(sets)) stop("The gene sets in that file are empty.")
  sets
}

.term_set_cache <- new.env(parent = emptyenv())

#' Gene sets of one database, keyed the way the database names its genes.
#'
#' @param ids        the table's gene ids
#' @param symbol_map names = ids, values = symbols
#' @param custom     named list of gene vectors (from read_gmt) for database "CUSTOM"
#' @return list(sets = term -> keys, names = term -> description, key = id -> key)
term_gene_sets <- function(database, ids, symbol_map = NULL, organism = NULL, custom = NULL) {
  org <- organism %||% .default_organism()
  ids <- unique(ids[!is.na(ids)])
  base <- function(x) sub("\\.[0-9]+$", "", x)
  sym <- if (is.null(symbol_map)) NULL else stats::setNames(unname(symbol_map[ids]), ids)

  if (identical(database, "CUSTOM")) {
    if (is.null(custom) || !length(custom)) stop("Load a GMT file with your gene sets first.")
    all <- unique(unlist(custom, use.names = FALSE)); up <- toupper(all)
    tries <- list(ids = stats::setNames(ids, ids), base = stats::setNames(base(ids), ids), symbol = sym)
    hit <- vapply(tries, function(k) if (is.null(k)) 0L else sum(toupper(k) %in% up, na.rm = TRUE), 0L)
    if (max(hit) < 10) stop("Fewer than 10 of the table's genes are in that GMT file. Its genes must use the same ids or symbols as the table.")
    k <- tries[[which.max(hit)]]
    i <- match(toupper(k), up)            # tolerate case differences between symbols
    k[!is.na(i)] <- all[i[!is.na(i)]]     # genes in no set stay in the ranking as background
    k[is.na(k)] <- ids[is.na(k)]
    return(list(sets = custom, names = stats::setNames(gsub("_", " ", names(custom)), names(custom)), key = k))
  }
  miss <- term_set_missing_packages(database, org)
  if (length(miss)) stop(if (all(startsWith(miss, "#"))) paste(sub("^# ", "", miss), collapse = " ") else
    paste0("Required package(s) not installed. Run:\n", paste(miss, collapse = "\n")))

  if (database %in% GO_RELEASE_DATABASES) {
    if (is.null(symbol_map)) stop("Gene symbols are needed for the GO release databases.")
    s <- go_release_sets(); ont <- sub("^GOREL_", "", database)
    t <- s$t2g[s$t2g$ontology == ont, ]; n <- s$t2n[s$t2n$ontology == ont, ]
    return(list(sets = split(t$gene_symbol, t$go_id), names = stats::setNames(n$name, n$go_id), key = sym))
  }
  if (database %in% c("BP", "MF", "CC")) {
    kt <- orgdb_keytype(org$orgdb, ids, symbol_map)
    ck <- paste(org$orgdb, kt$keytype, database)
    if (is.null(.term_set_cache[[ck]])) {
      db <- getExportedValue(org$orgdb, org$orgdb)
      go <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = AnnotationDbi::keys(GO.db::GO.db, "GOID"),
                                                   columns = c("GOID", "TERM", "ONTOLOGY"), keytype = "GOID"))
      go <- go[!is.na(go$ONTOLOGY) & go$ONTOLOGY == database, ]
      keep <- intersect(go$GOID, AnnotationDbi::keys(db, "GOALL"))
      s <- suppressMessages(AnnotationDbi::mapIds(db, keys = keep, column = kt$keytype, keytype = "GOALL", multiVals = "list"))
      .term_set_cache[[ck]] <- list(sets = lapply(s, function(g) unique(g[!is.na(g)])),
                                    names = stats::setNames(go$TERM, go$GOID))
    }
    return(c(.term_set_cache[[ck]], list(key = kt$map)))
  }
  if (database == "KEGG") {
    if (!nzchar(org$kegg %||% "")) stop("No KEGG organism code is set for ", org$label, ".")
    kt <- orgdb_keytype(org$orgdb, ids, symbol_map)
    m <- suppressMessages(suppressWarnings(clusterProfiler::bitr(unique(stats::na.omit(unname(kt$map))), kt$keytype, "ENTREZID", org$orgdb)))
    key <- stats::setNames(m$ENTREZID[match(kt$map, m[[kt$keytype]])], names(kt$map))
    kegg_kt <- if (org$kegg %in% c("hsa", "mmu", "rno", "dre", "gga", "ssc", "bta", "cfa", "mcc")) "kegg" else "ncbi-geneid"
    ck <- paste("KEGG", org$kegg)
    if (is.null(.term_set_cache[[ck]])) {
      k <- tryCatch(clusterProfiler::download_KEGG(org$kegg, keggType = "KEGG", keyType = kegg_kt),
                    error = function(e) stop("KEGG could not be reached (", conditionMessage(e), "). It needs an internet connection."))
      a <- k$KEGGPATHID2EXTID; n <- k$KEGGPATHID2NAME
      .term_set_cache[[ck]] <- list(sets = split(as.character(a[[2]]), a[[1]]),
                                    names = stats::setNames(sub(" - [^-]*\\([^)]*\\)$", "", n[[2]]), n[[1]]))
    }
    return(c(.term_set_cache[[ck]], list(key = key)))
  }
  # MSigDB: match by Ensembl id, or by symbol when the ids are not Ensembl ids.
  t2 <- msigdb_term2gene(database, org$msigdbr)
  if (mean(base(ids) %in% t2$t2g$gene) >= 0.3) { key <- stats::setNames(base(ids), ids); t <- t2$t2g }
  else if (!is.null(sym) && !is.null(t2$t2s)) { key <- sym; t <- t2$t2s }
  else stop("Few of the gene ids match MSigDB's ", org$label, " gene sets.")
  list(sets = split(t$gene, t$term), names = stats::setNames(t2$t2n$name, t2$t2n$term), key = key)
}

# ---- ranking ------------------------------------------------------------------------

#' One score per gene from a results table, highest = most up-regulated.
#'
#' Transcript-level tables contribute each gene's most significant transcript.
#' @return list(scores = named numeric (table gene ids), label, note)
gsea_ranking <- function(de, by = "auto") {
  stat <- if ("stat" %in% colnames(de)) suppressWarnings(as.numeric(de$stat)) else rep(NA_real_, nrow(de))
  signed <- any(stat < 0, na.rm = TRUE) && mean(!is.na(stat)) > 0.5
  note <- NULL
  if (by == "auto") by <- if (signed) "stat" else "signed_p"
  if (by == "stat" && !signed) {
    note <- "The table has no signed test statistic (F and likelihood-ratio statistics have no direction), so signed p-values were used."
    by <- "signed_p"
  }
  p <- de$pvalue; lfc <- de$log2FoldChange
  if (by == "signed_p" && any(p == 0, na.rm = TRUE)) {   # p-values below the smallest double: order them by fold change
    z <- which(p == 0); low <- min(p[p > 0], na.rm = TRUE)
    lp <- -log10(p); top <- -log10(low)
    lp[z] <- top + 1 + rank(abs(lfc[z])) / length(z)
  } else lp <- -log10(p)
  s <- switch(by, stat = stat, signed_p = sign(lfc) * lp, lfc = lfc, stop("Unknown ranking: ", by))
  id <- if ("parent_gene_id" %in% colnames(de)) de$parent_gene_id else de$gene_id
  ok <- is.finite(s) & !is.na(id) & nzchar(id)
  o <- which(ok)[order(p[ok], -abs(s[ok]), na.last = TRUE)]
  o <- o[!duplicated(id[o])]                              # the most significant row stands for its gene
  s <- stats::setNames(s[o], id[o])
  s <- s[order(-s, names(s))]
  list(scores = s, by = by, label = c(stat = "test statistic", signed_p = "sign(log2 FC) \u00d7 \u2212log10(p)", lfc = "log2 fold change")[[by]],
       note = note)
}

# ---- run ------------------------------------------------------------------------------

#' Preranked GSEA. The same few lines go into the exported script.
gsea_core <- function(sets, stats, min_size, max_size, seed) {
  set.seed(seed)
  as.data.frame(fgsea::fgseaMultilevel(pathways = sets, stats = stats, minSize = min_size, maxSize = max_size,
                                       eps = 0, nPermSimple = 10000, BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)))
}

#' Run GSEA on a results table.
#'
#' @return list(table, stats, sets, key_to_id, rank_label, database, settings, notes);
#'   `table` is sorted by p-value and has one row per gene set tested.
run_gsea <- function(de, database, rank_by = "auto", min_size = 10, max_size = 500,
                     symbol_map = NULL, organism = NULL, custom = NULL, seed = 42) {
  if (!requireNamespace("fgsea", quietly = TRUE)) stop('GSEA needs the fgsea package. Run: BiocManager::install("fgsea")')
  rk <- gsea_ranking(de, rank_by)
  notes <- rk$note
  if (length(rk$scores) < 100) stop("Only ", length(rk$scores), " genes can be ranked. GSEA needs the full results table, not a list of significant genes.")
  ts <- term_gene_sets(database, names(rk$scores), symbol_map, organism, custom)
  key <- ts$key[names(rk$scores)]
  ok <- !is.na(key) & nzchar(key)
  if (sum(ok) < 100) stop("Only ", sum(ok), " genes of the table are known to this database; check the Organism setting and the gene ids.")
  k <- unname(key[ok]); s <- unname(rk$scores[ok]); id <- names(rk$scores)[ok]
  first <- !duplicated(k[order(-abs(s))]); o <- order(-abs(s))[first]     # one score per database gene
  o <- o[order(-s[o], k[o])]
  stats <- stats::setNames(s[o], k[o])
  sets <- lapply(ts$sets, function(g) intersect(g, names(stats)))
  sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
  if (!length(sets)) stop("No gene set has between ", min_size, " and ", max_size, " genes in the table.")
  res <- withCallingHandlers(gsea_core(sets, stats, min_size, max_size, seed), warning = function(w) {
    m <- conditionMessage(w)
    if (grepl("ties", m)) notes <<- c(notes, "Some genes share the same score; their order in the ranking is arbitrary.")
    else if (grepl("unbalanced|P-values? (is|were) likely", m)) notes <<- c(notes, "For some sets the p-value could not be estimated precisely.")
    invokeRestart("muffleWarning") })
  res <- res[!is.na(res$pval), , drop = FALSE]
  to_id <- stats::setNames(id[match(names(stats), k)], names(stats))
  tab <- data.frame(ID = res$pathway, Description = unname(ts$names[res$pathway]), setSize = res$size,
                    enrichmentScore = res$ES, NES = res$NES, pvalue = res$pval, p.adjust = res$padj,
                    stringsAsFactors = FALSE)
  tab$Description[is.na(tab$Description)] <- tab$ID[is.na(tab$Description)]
  tab$leading_edge <- lengths(res$leadingEdge)
  tab$geneID <- vapply(res$leadingEdge, function(g) paste(to_id[g], collapse = "/"), "")
  o <- order(tab$pvalue, -abs(tab$NES)); tab <- tab[o, ]; rownames(tab) <- NULL
  tab$independent <- gsea_independent(tab)
  list(table = tab, stats = stats, sets = sets[tab$ID], names = ts$names, key_to_id = to_id, rank_by = rk$by, rank_label = rk$label,
       database = database, notes = notes, n_ranked = length(stats),
       settings = list(min_size = min_size, max_size = max_size, seed = seed, fgsea = as.character(utils::packageVersion("fgsea"))))
}

#' Mark sets that are not repeats of a more significant one. Going down the list, a set
#' is a repeat when at least `share` of its leading-edge genes (or of the smaller of the
#' two leading edges) already belong to a kept set that changes in the same direction.
gsea_independent <- function(tab, share = 0.5, max_sets = 1000) {
  le <- strsplit(tab$geneID, "/", fixed = TRUE); up <- tab$NES > 0
  keep <- rep(NA, nrow(tab)); kept <- integer(0)
  for (i in seq_len(min(nrow(tab), max_sets))) {
    k <- kept[up[kept] == up[i]]
    keep[i] <- !any(vapply(le[k], function(g) length(intersect(g, le[[i]])) / max(1, min(length(g), length(le[[i]]))), 0) >= share)
    if (keep[i]) kept <- c(kept, i)
  }
  keep
}

#' The table for screen and export: gene symbols of the leading edge next to the ids.
gsea_table <- function(g, de = NULL, cutoff = 1) {
  t <- g$table[g$table$p.adjust <= cutoff, , drop = FALSE]
  if (!nrow(t)) return(t)
  t$Direction <- ifelse(t$NES > 0, "Up", "Down")
  t$geneName <- ensembl_to_symbols(t$geneID, de)
  front <- c("ID", "Description", "Direction", "setSize", "enrichmentScore", "NES", "pvalue", "p.adjust", "leading_edge")
  t[, c(front, setdiff(colnames(t), c(front, "geneName", "geneID")), "geneName", "geneID"), drop = FALSE]
}

# ---- figures ----------------------------------------------------------------------------

#' Top sets in each direction; `independent` leaves out sets that repeat a more significant one.
gsea_top <- function(g, top_n = 10, cutoff = 0.05, independent = FALSE) {
  t <- g$table[g$table$p.adjust <= cutoff, , drop = FALSE]
  if (independent) t <- t[!is.na(t$independent) & t$independent, , drop = FALSE]
  if (!nrow(t)) stop(sprintf("No gene set reaches adjusted p \u2264 %g.", cutoff))
  t <- t[order(t$p.adjust, -abs(t$NES)), ]
  t <- rbind(utils::head(t[t$NES > 0, ], top_n), utils::head(t[t$NES < 0, ], top_n))
  t$label <- .unique_labels(.trunc_label(t$Description, 60))
  t$Direction <- factor(ifelse(t$NES > 0, "Up", "Down"), levels = c("Up", "Down"))
  t <- t[order(t$NES), ]; t$label <- factor(t$label, levels = t$label)
  t
}

make_gsea_dotplot <- function(g, top_n = 10, cutoff = 0.05, independent = FALSE, style = default_style(), title = NULL, xlab = NULL, ylab = NULL) {
  st <- resolve_style(style); t <- gsea_top(g, top_n, cutoff, independent)
  p <- ggplot2::ggplot(t, ggplot2::aes(x = NES, y = label, size = setSize, colour = -log10(p.adjust))) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = st$line_width) +
    ggplot2::geom_point() +
    ggplot2::scale_colour_gradient(low = "#9ecae1", high = "#08306b", name = expression(-log[10] ~ "adj. P")) +
    ggplot2::scale_size_area(max_size = 7, name = "Genes in set") + deg_theme(st)
  apply_labels(p, title, NULL, xlab, ylab, default_title = "Gene set enrichment analysis",
               default_x = "Normalised enrichment score (NES)", default_y = NULL)
}

make_gsea_barplot <- function(g, top_n = 10, cutoff = 0.05, independent = FALSE, style = default_style(),
                              up_colour = DEG_COLOURS$up, down_colour = DEG_COLOURS$down, title = NULL, xlab = NULL, ylab = NULL) {
  st <- resolve_style(style); t <- gsea_top(g, top_n, cutoff, independent)
  p <- ggplot2::ggplot(t, ggplot2::aes(x = NES, y = label, fill = Direction)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey30", linewidth = st$line_width) +
    ggplot2::scale_fill_manual(values = c(Up = up_colour, Down = down_colour), name = NULL, drop = FALSE) + deg_theme(st)
  apply_labels(p, title, NULL, xlab, ylab, default_title = "Gene set enrichment analysis",
               default_x = "Normalised enrichment score (NES)", default_y = NULL)
}

#' Running enrichment score of one set along the ranking (weight 1, as fgsea uses).
gsea_running_score <- function(stats, set) {
  hit <- names(stats) %in% set
  w <- abs(stats) * hit
  up <- cumsum(w) / sum(w); down <- cumsum(!hit) / sum(!hit)
  data.frame(rank = seq_along(stats), score = up - down, hit = hit)
}

#' The classic GSEA figure for one or a few sets: running score, position of the
#' set's genes, and the ranking score.
make_gsea_running <- function(g, ids, style = default_style(), title = NULL, xlab = NULL, show_stats = TRUE) {
  st <- resolve_style(style)
  ids <- intersect(ids, names(g$sets))
  if (!length(ids)) stop("Choose at least one gene set.")
  ids <- utils::head(ids, 6)
  t <- g$table[match(ids, g$table$ID), ]
  lab <- .unique_labels(.trunc_label(t$Description, 60))
  if (show_stats) lab2 <- sprintf("%s (NES %.2f, adj. P %s)", lab, t$NES, formatC(t$p.adjust, format = "g", digits = 2)) else lab2 <- lab
  d <- do.call(rbind, lapply(seq_along(ids), function(i) cbind(gsea_running_score(g$stats, g$sets[[ids[i]]]), set = lab2[i])))
  d$set <- factor(d$set, levels = lab2)
  pal <- if (length(ids) == 1) "#1b7837" else group_palette(length(ids))
  col <- ggplot2::scale_colour_manual(values = stats::setNames(pal, lab2), name = NULL)
  bare <- ggplot2::theme(axis.title.x = ggplot2::element_blank(), axis.text.x = ggplot2::element_blank(),
                         axis.ticks.x = ggplot2::element_blank())
  xs <- ggplot2::scale_x_continuous(expand = c(0.01, 0), limits = c(1, length(g$stats)))
  p1 <- ggplot2::ggplot(d, ggplot2::aes(x = rank, y = score, colour = set)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = st$line_width) +
    ggplot2::geom_line(linewidth = 0.9) + col + xs + deg_theme(st) + bare +
    ggplot2::theme(legend.position = "top", legend.direction = "vertical", plot.margin = ggplot2::margin(6, 8, 2, 6)) +
    ggplot2::labs(y = "Running score", title = title)
  h <- d[d$hit, ]
  p2 <- ggplot2::ggplot(h, ggplot2::aes(x = rank, colour = set)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = 0, ymax = 1), linewidth = 0.25, show.legend = FALSE) +
    ggplot2::facet_grid(set ~ .) + col + xs + deg_theme(st) + bare +
    ggplot2::theme(strip.text = ggplot2::element_blank(), strip.background = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(), panel.spacing = grid::unit(1, "pt"),
                   plot.margin = ggplot2::margin(0, 8, 0, 6)) + ggplot2::labs(y = NULL)
  r <- data.frame(rank = seq_along(g$stats), v = unname(g$stats))
  if (nrow(r) > 4000) r <- r[unique(round(seq(1, nrow(r), length.out = 4000))), ]
  p3 <- ggplot2::ggplot(r, ggplot2::aes(x = rank, y = v)) + ggplot2::geom_area(fill = "grey70") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = st$line_width) + xs + deg_theme(st) +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 8, 6, 6)) +
    ggplot2::coord_cartesian(ylim = as.numeric(stats::quantile(g$stats, c(0.002, 0.998)))) +   # a few extreme genes would flatten the rest
    ggplot2::labs(x = xlab %||% "Genes, from most up-regulated to most down-regulated", y = "Ranking score")
  gr <- lapply(list(p1, p2, p3), ggplot2::ggplotGrob)
  w <- do.call(grid::unit.pmax, lapply(gr, function(x) x$widths))
  gr <- lapply(gr, function(x) { x$widths <- w; x })
  out <- gtable::gtable_matrix("gsea", matrix(gr, ncol = 1), widths = grid::unit(1, "npc"),
                               heights = grid::unit(c(5, 0.5 + 0.5 * length(ids), 2.2), "null"))
  out
}

#' Which genes drive the top sets: sets x leading-edge genes, coloured by log2 fold change.
make_gsea_leading <- function(g, de, ids = NULL, top_n = 10, cutoff = 0.05, independent = FALSE, max_genes = 60, style = default_style(), title = NULL) {
  st <- resolve_style(style)
  t <- if (length(ids)) g$table[match(ids, g$table$ID), ] else { x <- gsea_top(g, top_n, cutoff, independent); x[rev(seq_len(nrow(x))), ] }
  sets <- strsplit(t$geneID, "/", fixed = TRUE); names(sets) <- .unique_labels(.trunc_label(t$Description, 50))
  n <- sort(table(unlist(sets)), decreasing = TRUE)
  v <- enrichment_gene_view(de); i <- match(names(n), v$gene_id)
  o <- order(-as.integer(n), -abs(v$log2FoldChange[i])); genes <- utils::head(names(n)[o], max_genes)
  d <- do.call(rbind, lapply(names(sets), function(s) { x <- intersect(genes, sets[[s]]); if (length(x)) data.frame(set = s, id = x) }))
  j <- match(d$id, v$gene_id); d$gene <- v$display_gene[j]; d$lfc <- v$log2FoldChange[j]
  lv <- v$display_gene[match(genes, v$gene_id)]
  d$gene <- factor(d$gene, levels = unique(lv)); d$set <- factor(d$set, levels = rev(names(sets)))
  lim <- max(abs(d$lfc), na.rm = TRUE)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = gene, y = set, fill = lfc)) + ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", limits = c(-lim, lim), name = "log2 FC") +
    deg_theme(st) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
                                   panel.grid = ggplot2::element_blank())
  apply_labels(p, title, sprintf("%d leading-edge genes shared by most sets", length(genes)), NULL, NULL,
               default_title = "Leading-edge genes", default_x = NULL, default_y = NULL)
}

build_gsea_figure <- function(plot_type, g, de, ids = NULL, top_n = 10, cutoff = 0.05, independent = FALSE,
                              style = default_style(), labels = list()) {
  if (is.null(g)) stop("No GSEA results yet. Choose a database and press Run GSEA.")
  switch(plot_type,
    dot = make_gsea_dotplot(g, top_n, cutoff, independent, style, labels$title, labels$xlab, labels$ylab),
    bar = make_gsea_barplot(g, top_n, cutoff, independent, style, title = labels$title, xlab = labels$xlab, ylab = labels$ylab),
    running = make_gsea_running(g, if (length(ids)) ids else utils::head(g$table$ID, 1), style,
                                title = if (nzchar(labels$title %||% "")) labels$title else NULL),
    leading = make_gsea_leading(g, de, NULL, top_n, cutoff, independent, style = style, title = labels$title),
    stop("Unknown plot type: ", plot_type))
}

# ---- export --------------------------------------------------------------------------------

#' Zip with the results, the ranked list, the gene sets used, and a script that repeats the test.
write_gsea_bundle <- function(g, de, file, comparison = "") {
  dir <- tempfile("gsea_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  utils::write.csv(gsea_table(g, de), file.path(dir, "gsea_results.csv"), row.names = FALSE)
  writeLines(sprintf("%s\t%.17g", names(g$stats), g$stats), file.path(dir, "ranked_genes.rnk"))
  writeLines(vapply(names(g$sets), function(i) paste(c(i, gsub("\t", " ", g$names[[i]] %||% i), g$sets[[i]]), collapse = "\t"), ""),
             file.path(dir, "gene_sets.gmt"))
  s <- g$settings
  writeLines(c("# Repeats the DEGexplorer GSEA run from the files in this folder.",
    sprintf("# Database: %s. Ranking: %s. %d genes ranked. fgsea %s.", g$database, g$rank_label, g$n_ranked, s$fgsea),
    if (nzchar(comparison)) paste("# Comparison:", comparison), "library(fgsea)", "",
    "x <- read.delim(\"ranked_genes.rnk\", header = FALSE)", "stats <- setNames(x[[2]], x[[1]])",
    "sets <- gmtPathways(\"gene_sets.gmt\")", "",
    paste("gsea_core <-", paste(deparse(gsea_core), collapse = "\n")), "",
    sprintf("res <- gsea_core(sets, stats, min_size = %s, max_size = %s, seed = %s)", s$min_size, s$max_size, s$seed),
    "res$leadingEdge <- vapply(res$leadingEdge, paste, \"\", collapse = \"/\")",
    "res <- res[order(res$pval), ]", "write.csv(res, \"gsea_reproduced.csv\", row.names = FALSE)"),
    file.path(dir, "reproduce_gsea.R"))
  zip_directory(dir, file)
}
