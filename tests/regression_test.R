# =============================================================================
# regression_test.R -- one check for every fault that was found in an earlier
# version. Sourced by smoke_test.R, which supplies check() and root; `e$dex` is the
# app as it runs, loaded through app.R.
# =============================================================================
local({
  e <- new.env(); suppressPackageStartupMessages(source(file.path(root, "app.R"), chdir = TRUE, local = e)); app <- e$dex
  read_result <- function(name) app$read_table_auto(file.path(root, "data", "example_files", "results", name))
  convert <- app$standardise_de_table; rank_genes <- app$gsea_ranking
  as_file <- function(lines) { f <- tempfile(fileext = ".tsv"); writeLines(lines, f); f }

  # ---- reversing a comparison (1.4.0: the ranking statistic kept its old sign)
  raw <- read_result("DESeq2.csv"); a <- convert(raw)$data; b <- convert(raw, reverse = TRUE)$data
  for (by in c("auto", "stat", "signed_p", "lfc", "lfc_p")) check(paste("reversing a comparison reverses the GSEA ranking:", by), {
    one <- rank_genes(a, by)$scores; two <- rank_genes(b, by)$scores; length(one) > 100 && isTRUE(all.equal(one, -two[names(one)])) })
  check("reversing twice restores the statistic", identical(convert(b, reverse = TRUE)$data$stat, a$stat))
  raw$stat <- abs(raw$stat); u <- convert(raw, reverse = TRUE)$data
  check("F and likelihood ratio statistics have no sign to reverse", identical(u$stat, raw$stat) && rank_genes(u)$by == "signed_p")

  # ---- limma's t (1.4.0: imported tables were ranked by p-value instead)
  lim <- read_result("limma_voom.csv")
  for (rev in c(FALSE, TRUE)) check(paste("limma tables are ranked by the moderated t, reversed:", rev), {
    z <- convert(lim, reverse = rev)$data; identical(z$stat, if (rev) -lim$t else lim$t) && rank_genes(z)$by == "stat" })
  fit <- read_result("limma_write.fit.txt")
  check("limma write.fit uses the t of the chosen coefficient", identical(convert(fit, comparison = "Coef.treated")$data$stat, fit$t.treated))
  check("a t statistic stays signed in a table of up-regulated genes only", rank_genes(convert(lim[lim$t > 0, ])$data)$by == "stat")

  # ---- several comparisons in one table (1.4.0: lists without a shared gene were pooled)
  two <- data.frame(gene = letters[1:6], comparison = rep(c("A", "B"), each = 3), logFC = c(1:3, -1:-3), pvalue = 0.01)
  check("stacked comparisons without a shared gene are told apart", identical(convert(two, comparison = "B")$data$gene_id, letters[4:6]))
  n2 <- two; names(n2)[2] <- "cluster"
  check("a cluster per gene is an annotation, not a comparison", is.null(app$de_comparisons(n2)) && nrow(convert(n2)$data) == 6)
  many <- data.frame(gene = sprintf("g%04d", 1:400), contrast = seq(-2, 2, length.out = 400), logFC = 1, pvalue = 0.01)
  check("a number per gene in a contrast column is an annotation", is.null(app$de_comparisons(many)) && nrow(convert(many)$data) == 400)
  many$contrast <- NA; many$contrast[1:4] <- c("x", "x", "y", "y")
  check("a mostly empty comparison column is an annotation", is.null(app$de_comparisons(many)))
  many$contrast <- rep(1:2, each = 200)
  check("numbered comparisons are recognised", identical(app$de_comparisons(many)$labels, c("1", "2")))

  # ---- count matrices (1.4.0: without a header, the first sample was lost; duplicate names were changed)
  for (ids in list(c("ENSG1", "ENSG2"), c("100", "200"), c("geneA", "geneB", "geneC"), c("TP53", "ACTB"))) check(paste("a matrix without a header keeps every sample and gene:", ids[1]), {
    m <- app$read_count_files(as_file(paste(ids, c("11\t21\t31\t41", "12\t22\t32\t42", "13\t23\t33\t43")[seq_along(ids)], sep = "\t")))$matrix
    identical(colnames(m), paste0("V", 2:5)) && identical(rownames(m), ids) && all(m[, 1] == 10 + seq_along(ids)) })
  check("a header of numbers stays a header", { m <- app$read_count_files(as_file(c("gene_id\t1\t2\t3", "geneA\t5\t6\t7", "geneB\t8\t9\t10")))$matrix
    identical(colnames(m), c("1", "2", "3")) && nrow(m) == 2 })
  for (reader in c("read_count_files", "read_transcript_matrix")) check(paste("two samples with the same name are refused:", reader), {
    f <- as_file(c("gene_id\tA\tA\tB", "g1\t1\t2\t3", "g2\t4\t5\t6")); grepl("Duplicate column names", tryCatch({ app[[reader]](f); "" }, error = conditionMessage)) })

  # ---- symbols in Several comparisons (1.4.0: a shared annotation was ignored when one table had symbols)
  check("a shared annotation fills missing symbols and keeps the table's own", {
    d <- data.frame(gene_id = c("g1", "g2", "g3", "g4"), display_gene = c("g1", "own", NA, "g4"))
    identical(unname(app$comparison_symbols(d, c(g3 = "S3", g1 = "S1", g2 = "S2"))), c("S1", "own", "S3", "g4")) })

  # ---- names in Several comparisons (1.4.0: names with the same beginning were drawn in one column)
  check("comparisons whose names differ only at the end keep their own column and row", {
    n <- paste0("salmonella_infected_vs_uninfected_in_", c("primed", "unprimed", "primed_vs_unprimed"))
    t <- data.frame(Comparison = factor(rep(n, each = 2), levels = n), Direction = "Up", ID = rep(c("a", "b"), 3), Description = rep(c("set a", "set b"), 3), NES = 2, Count = 5, setSize = 20, pvalue = 1e-4, p.adjust = 1e-3, geneID = "g1/g2")
    p <- app$make_compare_dotplot(list(table = t, method = "gsea")); l <- levels(p$data$Comparison)
    long <- app$.comparison_labels(c(n, strrep("x", 60), "a b"))
    grDevices::pdf(NULL); on.exit(grDevices::dev.off()); u <- app$make_upset_plot(stats::setNames(list(letters[1:5], letters[3:9], letters[1:9]), paste(n[3], c("up", "down", "all"))))
    length(l) == 3 && identical(gsub("\n", "", l), n) && nlevels(ggplot2::ggplot_build(p)$plot$data$Comparison) == 3 && identical(gsub("\n", "", long), c(n, strrep("x", 60), "a b")) &&
      max(nchar(unlist(strsplit(long, "\n")))) <= 26 && inherits(u, "gtable") })

  # ---- KEGG categories (1.4.0: 23 pathways were in the wrong one)
  check("KEGG pathways are in KEGG's own categories", {
    k <- list("Human Diseases" = c("hsa04940", "hsa04930", "hsa04931", "hsa01524", "hsa05200"), "Cellular Processes" = c("map05111", "sce04149", "hsa04156", "hsa04110"), "Organismal Systems" = c("hsa04910", "hsa04612", "hsa03320"),
              "Environmental Information Processing" = c("map03070", "hsa04517", "hsa04518", "hsa04060"), "Genetic Information Processing" = c("hsa00970", "hsa03010"), "Metabolism" = c("hsa00010", "hsa01100"))
    all(vapply(names(k), function(n) all(app$kegg_pathway_class(k[[n]]) == n), NA)) })

  # ---- gene descriptions (1.4.0: the reply of MyGene.info was not understood)
  reply <- function(...) data.frame(query = c("B", "A", "X"), symbol = c("B", "A", NA), summary = c("summary B", "summary A", NA))
  s <- app$fetch_gene_summaries(c("A", "B", "X"), query = reply)
  check("genes without a description are listed", identical(attr(s, "missing_queries"), "X"))
  check("an empty reply is reported as a failure", app$is_fetch_error(app$fetch_gene_summaries("X", query = function(...) data.frame())))
  check("each description stands under its own gene", { d <- a[1:2, ]; d$display_gene <- c("A", "B"); grepl("summary A.*summary B", app$build_gene_report(d$gene_id, d, summaries = s)) })

  # ---- Clear everything and old reports (1.4.0: both survived)
  res <- logical(0)
  utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(app$app_server, {
    session$setInputs(padj_cutoff = .05, lfc_cutoff = 1, basemean_cutoff = 0, g_gene_mode = "top_n", g_top_n = 2, g_live = FALSE)
    session$setInputs(g_build = 1); res["built"] <<- nzchar(rv$gene_report_html)
    session$setInputs(example_choice = "limma_results", load_example = 1); res["gone with another table"] <<- is.null(rv$gene_report_html) && is.null(rv$gene_report_msg)
    session$setInputs(g_build = 2, a_example = "paired", a_use_example = 1); av <- analysis_state$av
    res["both loaded"] <<- !is.null(av$counts) && !is.null(rv$gene_report_html); batch_cache[["earlier study"]] <- matrix(42)
    session$setInputs(reset_all = 1)
    res["cleared"] <<- !length(ls(batch_cache)) && !rv$loaded && is.null(rv$de) && is.null(rv$gene_report_html) && is.null(av$counts) && is.null(av$sheet) && is.null(av$result) &&
      !nrow(av$contrasts) && is.null(analysis_state$pending_covars())
    session$setInputs(example_choice = "deseq2", load_example = 2); res["loads again"] <<- rv$loaded && nrow(rv$de) > 0
  }))))
  check("a new table removes the old gene report, and Clear everything clears both workspaces", { if (!all(res)) cat("     failed:", names(res)[!res], "\n"); length(res) == 5 && all(res) })

  # ---- exported scripts (1.4.0: base R on Apple silicon changed the last digits of decimals)
  standalone <- new.env(parent = baseenv()); eval(parse(text = app$.replay_reader_code()), envir = standalone); read_input <- standalone$read_input; f <- tempfile(fileext = ".tsv")
  check("the reader in exported scripts returns every number and id exactly", {
    set.seed(4); x <- c(runif(20000, 1, 5), runif(20000, 100, 5000), round(runif(20000, 0, 10000), 3), round(runif(2000, 1e15, 1e17)), 0, 1, -1.25, 1e-120, 1e200,
                        .Machine$double.xmin, .Machine$double.xmax, NA, Inf, -Inf)
    id <- sprintf("%08d", seq_along(x)); id[1:4] <- c("NA", "001", "transcript.7", "1e04")
    app$.write_tsv_exact(data.frame(transcript_id = id, overdispersion = x), f); d <- read_input(f, as_matrix = FALSE); identical(d$transcript_id, id) && identical(d$overdispersion, x) })
  check("matrices keep their names and missing cells", {
    m <- cbind("sample A" = c(1.1, 2.25, 3e-7), "A-02" = c(1, NA, 3), "03" = NA_real_); rownames(m) <- c("NA", "001", "1e04"); app$.write_tsv_exact(app$.matrix_df(m), f); identical(read_input(f), m) })
  check("broken cells and repeated ids stop the script", all(vapply(list(c("a\t1", "a\t2"), "a\t1,2", "a\tno"), function(bad) { writeLines(c("gene_id\tS1", bad), f); inherits(try(read_input(f), silent = TRUE), "try-error") }, NA)))
})
