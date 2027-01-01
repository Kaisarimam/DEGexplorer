# =============================================================================
# gene_set_export.R -- a zip for every enrichment method: results, inputs, the
# database version, and an R script that repeats the test without DEGexplorer
# =============================================================================

.csv <- function(df, file) utils::write.csv(df, file, row.names = FALSE, na = "")
.fun <- function(name) paste(name, "<-", paste(deparse(get(name), control = c("keepNA", "keepInteger", "showAttributes")), collapse = "\n"))

#' DATABASE.txt: which gene sets, from where, and which software read them.
write_versions <- function(dir, database, version = NULL, packages = character(0)) {
  p <- unique(c(packages, "clusterProfiler", "fgsea", "limma", "GSVA", "msigdbr", "graphite", "goseq", "SPIA")); p <- p[p %in% loadedNamespaces()]
  writeLines(c(paste("Database:", database_label(database)), paste("Version:", version %||% "not recorded"), paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M")),
               R.version.string, vapply(p, function(x) paste(x, utils::packageVersion(x)), "")), file.path(dir, "DATABASE.txt"))
}

.zip_run <- function(file, write) { dir <- tempfile("run_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE), add = TRUE); write(dir); zip_directory(dir, file) }
.head_lines <- function(what, database, version, comparison = "") c(sprintf("# Repeats the DEGexplorer %s from the files in this folder.", what),
  sprintf("# Database: %s (%s)", database_label(database), version %||% "version not recorded"), if (nzchar(comparison)) paste("# Comparison:", comparison))

#' ORA. `run` = list(genes = named list of gene vectors, universe, database, settings, organism, symbol_map, custom, version)
write_ora_bundle <- function(run, table, file, comparison = "") .zip_run(file, function(dir) {
  s <- run$settings; d <- GENE_SET_CATALOGUE[[run$database]]; org <- run$organism; nm <- names(run$genes)
  .csv(table, file.path(dir, "ora_results.csv"))
  for (n in nm) writeLines(run$genes[[n]], file.path(dir, sprintf("genes_%s.txt", tolower(n))))
  if (!is.null(run$universe)) writeLines(run$universe, file.path(dir, "background.txt"))
  if (isTRUE(run$method == "goseq")) { g <- run$goseq
    .csv(data.frame(gene = names(g[[1]]$lengths), length = unname(g[[1]]$lengths)), file.path(dir, "gene_lengths.csv")); write_gmt(g[[1]]$sets, g[[1]]$names, file.path(dir, "gene_sets.gmt"))
    writeLines(c(.head_lines("length-corrected over-representation test (goseq)", run$database, run$version, comparison), "library(goseq)", "", .fun("goseq_core"), "",
      "l <- read.csv(\"gene_lengths.csv\", colClasses = c(\"character\", \"numeric\")); len <- setNames(l$length, l$gene); universe <- names(len)",
      "gmt <- strsplit(readLines(\"gene_sets.gmt\"), \"\\t\"); sets <- setNames(lapply(gmt, function(x) x[-(1:2)]), vapply(gmt, `[`, \"\", 1))",
      sprintf("for (n in c(%s)) {", paste0('"', tolower(nm), '"', collapse = ", ")),
      "  genes <- intersect(readLines(sprintf(\"genes_%s.txt\", n)), universe)", sprintf("  r <- goseq_core(genes, universe, len, sets, \"%s\")$table", s$method %||% "Wallenius"),
      sprintf("  r$p.adjust <- p.adjust(pmin(1, r$over_represented_pvalue), \"%s\")", s$p_adjust), "  write.csv(r[r$numDEInCat > 0, ], sprintf(\"ora_reproduced_%s.csv\", n), row.names = FALSE)", "}"), file.path(dir, "reproduce_ora.R"))
  } else {
    lims <- sprintf("pAdjustMethod = \"%s\", pvalueCutoff = %s, qvalueCutoff = %s, minGSSize = %s, maxGSSize = %s", s$p_adjust, s$pvalue_cutoff, s$qvalue_cutoff, s$min_size, s$max_size)
    direct <- !identical(run$database, "CUSTOM") && d$source %in% c("orgdb", "kegg"); body <- NULL
    if (direct) {
      .csv(entrez_pairs(unique(c(run$universe, unlist(run$genes))), org, run$symbol_map), file.path(dir, "id_map.csv"))   # NCBI Gene (Entrez) ids
      if (d$source == "orgdb") {
        body <- c(sprintf("  r <- enrichGO(genes, universe = universe, OrgDb = \"%s\", keyType = \"ENTREZID\", ont = \"%s\", %s)", org$orgdb, run$database, lims))
      } else {
        body <- c("  # KEGG changes over time: a later run can give other numbers", sprintf("  r <- enrichKEGG(genes, universe = universe, organism = \"%s\", %s)", org$kegg, lims)) }
    } else {
      ids <- unique(c(run$universe, unlist(run$genes))); ts <- term_gene_sets(run$database, ids, run$symbol_map, org, run$custom)
      write_gmt(ts$sets, ts$names, file.path(dir, "gene_sets.gmt")); .csv(data.frame(id = names(ts$key), key = unname(ts$key)), file.path(dir, "id_map.csv"))
      if (identical(run$database, "CUSTOM") && !is.null(run$universe)) lims <- sub("maxGSSize = .*$", sprintf("maxGSSize = min(%s, length(universe) - 1)", s$max_size), lims)
      body <- sprintf("  r <- enricher(genes, universe = universe, TERM2GENE = t2g, TERM2NAME = t2n, %s)", lims)
    }
    writeLines(c(.head_lines("over-representation test", run$database, run$version, comparison), "library(clusterProfiler)", "",
      "m <- read.csv(\"id_map.csv\", colClasses = \"character\", na.strings = c(\"\", \"NA\")); m <- m[!is.na(m$key), ]; key <- function(x) unique(m$key[m$id %in% x])",
      if (is.null(run$universe)) "universe <- NULL    # every gene of the database" else "universe <- key(readLines(\"background.txt\"))",
      if (!direct) c("gmt <- strsplit(readLines(\"gene_sets.gmt\"), \"\\t\"); id <- vapply(gmt, `[`, \"\", 1); g <- lapply(gmt, function(x) x[-(1:2)])",
                     "t2g <- data.frame(term = rep(id, lengths(g)), gene = unlist(g)); t2n <- data.frame(term = id, name = vapply(gmt, `[`, \"\", 2))",
                     if (identical(run$database, "CUSTOM") && !is.null(run$universe)) c("# enricher() leaves out genes that are in no set; this extra set, too large to be tested, keeps every tested gene in the count",
                       "t2g <- rbind(t2g, data.frame(term = \"(all tested genes)\", gene = universe))")),
      sprintf("for (n in c(%s)) {", paste0('"', tolower(nm), '"', collapse = ", ")), "  genes <- key(readLines(sprintf(\"genes_%s.txt\", n)))", body,
      "  write.csv(as.data.frame(r), sprintf(\"ora_reproduced_%s.csv\", n), row.names = FALSE)", "}"), file.path(dir, "reproduce_ora.R"))
  }
  write_versions(dir, run$database, run$version)
})

#' CAMERA / FRY / MROAST / ROAST.
write_settest_bundle <- function(x, counts, file, table = x$table) .zip_run(file, function(dir) {
  s <- x$settings; m <- x$model
  .csv(table, file.path(dir, "gene_set_tests.csv")); smp <- m$coldata$sample
  .csv(data.frame(gene = rownames(x$voom), round(as.matrix(counts[rownames(x$voom), smp, drop = FALSE])), check.names = FALSE), file.path(dir, "counts.csv"))
  .csv(data.frame(sample = smp, m$design, check.names = FALSE), file.path(dir, "design.csv")); .csv(data.frame(coefficient = names(m$contrast), weight = unname(m$contrast)), file.path(dir, "contrast.csv"))
  write_gmt(x$sets, x$names, file.path(dir, "gene_sets.gmt"))
  writeLines(c(.head_lines(sprintf("gene set test (%s)", toupper(x$method)), x$database, x$version, m$label), "library(limma); library(edgeR)", "",
    "counts <- as.matrix(read.csv(\"counts.csv\", row.names = 1, check.names = FALSE))", "design <- as.matrix(read.csv(\"design.csv\", row.names = 1, check.names = FALSE))",
    "k <- read.csv(\"contrast.csv\"); contrast <- setNames(k$weight, k$coefficient)",
    "gmt <- strsplit(readLines(\"gene_sets.gmt\"), \"\\t\"); sets <- setNames(lapply(gmt, function(x) x[-(1:2)]), vapply(gmt, `[`, \"\", 1))", "",
    "y <- DGEList(counts)", "y <- if (\"normLibSizes\" %in% getNamespaceExports(\"edgeR\")) normLibSizes(y) else calcNormFactors(y)", "v <- voom(y, design)", "",
    if (x$method == "roast") c(sprintf("set.seed(%d)", s$seed), sprintf("r <- roast(v, sets[[1]], design, contrast = contrast, nrot = %d)", as.integer(s$nrot)), "print(r)", "write.csv(r$p.value, \"reproduced.csv\")") else
      c(.fun("settest_core"), "", sprintf("r <- settest_core(\"%s\", v, sets, design, contrast, nrot = %d, inter_gene_cor = %s, seed = %d)", x$method, as.integer(s$nrot), format(s$inter_gene_cor), s$seed),
        sprintf("r$p.adjust <- p.adjust(r$PValue, \"%s\")", s$p_adjust), "write.csv(r[order(r$PValue), ], \"reproduced.csv\")")), file.path(dir, "reproduce_gene_set_test.R"))
  write_versions(dir, x$database, x$version, c("limma", "edgeR"))
})

#' GSVA / ssGSEA scores and their test.
write_gsva_bundle <- function(x, file, table = x$table) .zip_run(file, function(dir) {
  s <- x$settings; m <- x$model
  .csv(table, file.path(dir, "score_differences.csv")); .csv(data.frame(ID = rownames(x$scores), Description = unname(x$names[rownames(x$scores)]), x$scores, check.names = FALSE), file.path(dir, "scores_per_sample.csv"))
  saveRDS(x$expr, file.path(dir, "expression.rds")); .csv(data.frame(gene = rownames(x$expr), signif(x$expr, 6), check.names = FALSE), file.path(dir, "expression.csv"))
  .csv(data.frame(sample = m$coldata$sample, m$design, check.names = FALSE), file.path(dir, "design.csv")); .csv(data.frame(coefficient = names(m$contrast), weight = unname(m$contrast)), file.path(dir, "contrast.csv"))
  write_gmt(x$sets, x$names, file.path(dir, "gene_sets.gmt"))
  writeLines(c(.head_lines(sprintf("sample scores (%s)", x$method), x$database, x$version, m$label), "library(GSVA); library(limma)", "",
    "expr <- readRDS(\"expression.rds\")      # full precision; expression.csv holds the same values rounded", "design <- as.matrix(read.csv(\"design.csv\", row.names = 1, check.names = FALSE))",
    "k <- read.csv(\"contrast.csv\"); contrast <- setNames(k$weight, k$coefficient)",
    "gmt <- strsplit(readLines(\"gene_sets.gmt\"), \"\\t\"); sets <- setNames(lapply(gmt, function(x) x[-(1:2)]), vapply(gmt, `[`, \"\", 1))", "", .fun("gsva_core"), "", .fun("gsva_limma"), "",
    sprintf("scores <- gsva_core(expr, sets, \"%s\", min_size = %s, max_size = %s)", x$method, s$min_size, s$max_size), "r <- gsva_limma(scores, design, contrast, lengths(sets[rownames(scores)]))",
    sprintf("r$p.adjust <- p.adjust(r$P.Value, \"%s\")", s$p_adjust), "write.csv(scores, \"scores_reproduced.csv\"); write.csv(r[order(r$P.Value), ], \"reproduced.csv\")"), file.path(dir, "reproduce_scores.R"))
  write_versions(dir, x$database, x$version, c("GSVA", "limma"))
})

#' SPIA, with the pathways as SPIA read them.
write_spia_bundle <- function(x, file, table = x$table, comparison = "") .zip_run(file, function(dir) {
  s <- x$settings
  .csv(table, file.path(dir, "spia_results.csv")); .csv(data.frame(entrez = names(x$de), log2FoldChange = unname(x$de)), file.path(dir, "significant_genes.csv")); writeLines(x$all, file.path(dir, "tested_genes.txt"))
  saveRDS(x$pathways$paths, file.path(dir, "pathways.rds"))
  writeLines(c("# Repeats the DEGexplorer SPIA run.", paste("# Pathways:", x$version), if (nzchar(comparison)) paste("# Comparison:", comparison),
    "# spia_core() is the calculation of the SPIA package (Tarca et al. 2009) with one linear system per pathway instead of one per permutation.", "", .fun("spia_core"), "",
    "d <- read.csv(\"significant_genes.csv\", colClasses = c(\"character\", \"numeric\")); de <- setNames(d$log2FoldChange, d$entrez); all <- readLines(\"tested_genes.txt\")",
    "paths <- readRDS(\"pathways.rds\")   # nodes and edges of every pathway", sprintf("r <- spia_core(de, all, paths, nB = %d)", as.integer(s$nB)), sprintf("r$p.adjust <- p.adjust(r$pG, \"%s\")", s$p_adjust),
    "write.csv(r[order(r$pG), ], \"reproduced.csv\", row.names = FALSE)", "",
    "# Check against the SPIA package itself, on the ten best pathways of up to 300 genes (takes a few minutes; needs graphite and SPIA)",
    "if (requireNamespace(\"graphite\", quietly = TRUE) && requireNamespace(\"SPIA\", quietly = TRUE)) {",
    "  small <- Filter(function(p) length(p$nodes) <= 300, paths); best <- r$Name[order(r$pG)]; small <- small[order(match(vapply(small, `[[`, \"\", \"title\"), best))]; small <- head(small, 10)",
    "  rel <- c(\"activation\", \"compound\", \"binding/association\", \"expression\", \"inhibition\", \"activation_phosphorylation\", \"phosphorylation\", \"inhibition_phosphorylation\",",
    "    \"inhibition_dephosphorylation\", \"dissociation\", \"dephosphorylation\", \"activation_dephosphorylation\", \"state change\", \"activation_indirect effect\", \"inhibition_ubiquination\",",
    "    \"ubiquination\", \"expression_indirect effect\", \"inhibition_indirect effect\", \"repression\", \"dissociation_phosphorylation\", \"indirect effect_phosphorylation\",",
    "    \"activation_binding/association\", \"indirect effect\", \"activation_compound\", \"activation_ubiquination\")",
    "  path.info <- lapply(small, function(p) { n <- length(p$nodes)", "    m <- lapply(setNames(rel, rel), function(k) { x <- matrix(0, n, n, dimnames = list(p$nodes, p$nodes)); x[cbind(p$from, p$to)[p$rel == k, , drop = FALSE]] <- 1; x })",
    "    c(m, list(title = p$title, nodes = p$nodes, NumberOfReactions = 0)) })", "  names(path.info) <- vapply(path.info, `[[`, \"\", \"title\"); save(path.info, file = \"checkSPIA.RData\")",
    "  a <- spia_core(de, all, small, nB = 500); library(graphite); b <- runSPIA(setNames(de, paste0(\"ENTREZID:\", names(de))), paste0(\"ENTREZID:\", all), \"check\", nB = 500)", "  m <- merge(a, b, by = \"Name\", suffixes = c(\"\", \".package\"))",
    "  write.csv(m, \"check_with_package.csv\", row.names = FALSE); print(m[, c(\"Name\", \"tA\", \"tA.package\", \"pPERT\", \"pPERT.package\", \"pG\", \"pG.package\")])", "}"),
    file.path(dir, "reproduce_spia.R"))
  writeLines(c(x$version, R.version.string, paste("graphite", s$graphite)), file.path(dir, "DATABASE.txt"))
})

#' Every comparison: the long table, a wide table of adjusted p-values, and the gene lists.
compare_wide <- function(x) {
  t <- x$table; k <- paste(t$Comparison, if (x$method == "gsea") "" else t$Direction); k <- trimws(k); v <- if (x$method == "gsea") c("NES", "p.adjust") else c("p.adjust", "Count")
  ids <- unique(t$ID[order(t$p.adjust)]); o <- data.frame(ID = ids, Description = t$Description[match(ids, t$ID)], stringsAsFactors = FALSE)
  for (n in unique(k)) { s <- t[k == n, ]; for (c in v) o[[paste(n, c, sep = ": ")]] <- s[[c]][match(ids, s$ID)] }
  o
}
write_compare_bundle <- function(x, file, table = x$table) .zip_run(file, function(dir) {
  .csv(table, file.path(dir, "all_comparisons.csv")); .csv(compare_wide(x), file.path(dir, "wide_table.csv"))
  g <- do.call(rbind, lapply(names(x$genes), function(n) do.call(rbind, lapply(names(x$genes[[n]]), function(s) if (length(x$genes[[n]][[s]])) data.frame(Comparison = n, Direction = s, gene_id = x$genes[[n]][[s]])))))
  if (!is.null(g)) .csv(g, file.path(dir, "significant_genes.csv"))
  dir.create(file.path(dir, "results")); for (n in names(x$tables)) .csv(x$tables[[n]], file.path(dir, "results", paste0(make.names(n), ".csv")))
  if (length(x$notes)) writeLines(x$notes, file.path(dir, "NOTES.txt"))
  s <- x$settings; writeLines(c(sprintf("Method: %s", if (x$method == "gsea") "GSEA" else "over-representation"), sprintf("%s: %s", names(s), vapply(s, format, ""))), file.path(dir, "SETTINGS.txt"))
  write_versions(dir, x$database, x$version)
})
