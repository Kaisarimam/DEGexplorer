# =============================================================================
# examples_test.R -- the public studies in data/example_studies/ and the examples
# made from them (R/examples.R). Sourced by smoke_test.R, which supplies check(),
# has() and root.
# =============================================================================
local({
  dir <- file.path(root, "data", "example_studies")
  check("the README of the studies names every file", { r <- paste(readLines(file.path(dir, "README.md")), collapse = "\n"); f <- setdiff(list.files(dir), "README.md")
    length(f) > 10 && all(vapply(f, function(x) grepl(x, r, fixed = TRUE), NA)) })

  # ---- Data tab
  for (k in EXAMPLE_DATASETS) check(paste("Data example loads and fits together:", k), {
    x <- example_results(k); d <- standardise_de_table(x$de)$data
    nrow(d) > 3000 && !anyDuplicated(d$gene_id) && all(d$gene_id %in% rownames(x$counts)) && identical(colnames(x$counts), x$meta$sample) &&
      all(x$groups %in% x$meta$condition) && (is.null(x$norm) || identical(colnames(x$norm), x$meta$sample)) && is.null(count_matrix_warning(x$counts)) })
  lfc <- function(k, genes) { d <- standardise_de_table(example_results(k)$de)$data; d$log2FoldChange[match(genes, d$gene_name)] }
  check("IFN-gamma raises its classical target genes in both macrophage tables", all(lfc("deseq2", c("CXCL9", "GBP1", "IDO1", "CD74", "CIITA")) > 2) && all(lfc("limma_annotated", c("CXCL9", "GBP1", "IDO1", "CD74", "CIITA")) > 2))
  check("lactation raises the milk protein gene Csn1s2b", lfc("mouse_edger", "Csn1s2b") > 2)
  check("the two limma variants are the same table", { a <- example_results("limma_annotated")$de; b <- example_results("limma_results")$de; x <- example_results("limma_filtered")
    identical(a$t, b$t) && !"gene_name" %in% names(b) && all(x$de$gene_id %in% b$gene_id) && identical(x$universe, b$gene_id) && all(x$de$adj.P.Val <= 0.05) })

  # ---- Analysis tab
  kinds <- unname(unlist(DESIGN_EXAMPLES)); ex <- lapply(stats::setNames(kinds, kinds), design_example)
  for (k in kinds) check(paste("Analysis example has a complete design:", k), {
    x <- ex[[k]]; m <- if (is.null(x$quant)) x$counts else x$quant$counts; v <- if (is.null(x$design)) x$main else unlist(x$design[c("main", "modifier", "time", "group")])
    setequal(intersect(x$sheet$sample, colnames(m)), colnames(m)) && all(c(v, x$covariates) %in% names(x$sheet)) && nrow(x$contrasts) > 0 && !anyNA(m) && all(m >= 0) })
  check("every donor has every condition, and the donor left out by the authors is absent", { s <- ex$macrophage_2x2$sheet
    all(table(s$donor, s$ifng, s$salmonella) == 1) && length(unique(s$donor)) == 5 && !"qaqx" %in% s$donor })
  q <- ex$macrophage_dte$quant; tr <- ex$spikein_dte$truth
  check("the transcript panel holds 2,000 genes with lengths and overdispersion", length(unique(q$tx2gene$gene_id)) == 2000 && identical(dim(q$lengths), dim(q$counts)) && all(q$lengths > 0) &&
    all(q$overdispersion >= 1) && isTRUE(all.equal(unname(colSums(q$abundance)), rep(1e6, 10))))
  check("spike-in names carry the true values", { n <- ex$spikein_dte$tx2gene$transcript_name; u <- ex$spikein_dtu$tx2gene$transcript_name
    n[1] == "R1_101_1 (true -4.6)" && u[1] == "R1_101_1 (true -50%)" && identical(tr$transcript_id, rownames(ex$spikein_dte$counts)) && abs(sum(tr$true_share_H1975) - length(unique(tr$gene_id))) < 0.05 })
  check("the accuracy line counts true and false calls", {
    d <- data.frame(gene_id = tr$transcript_id, padj = ifelse(tr$true_log2FC_transcript != 0, 0.01, 0.9)); d$padj[which(tr$true_log2FC_transcript == 0)[1:2]] <- 0.01
    s <- spikein_check(list(level = "transcript", results = list(d)), tr); n <- sum(tr$true_log2FC_transcript != 0)
    grepl(sprintf("^Known answers: %d of the %d tested", n, n), s) && grepl(sprintf("so are 2 of the %d ", 160 - n), s) && is.null(spikein_check(list(level = "gene", results = list(d)), tr)) && is.null(spikein_check(list(level = "transcript"), NULL)) })

  # ---- every example through the app, from Load to the result
  if (has("limma", "edgeR", "statmod", "stageR")) {
    e <- new.env(); suppressPackageStartupMessages(source(file.path(root, "app.R"), chdir = TRUE, local = e)); app <- e$dex; got <- list()
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(app$app_server, {
      av <- analysis_state$av
      session$setInputs(padj_cutoff = .05, lfc_cutoff = 1, basemean_cutoff = 0, a_filter_mode = "group", a_min_abundance = 10, a_indep = TRUE, a_cooks = TRUE, a_shrink = "none", a_dtu_counts = "auto", a_stager = TRUE)
      for (i in seq_along(kinds)) {
        k <- kinds[i]; x <- ex[[k]]; ds <- x$design
        session$setInputs(a_level = "gene", a_engine = "limma", a_example = k, a_use_example = i)
        session$setInputs(a_level = x$level, a_engine = if (x$level == "dtu") "edger_dtu" else "limma", a_include = av$sheet$sample, a_design = if (is.null(ds)) "groups" else ds$type)
        if (is.null(ds)) session$setInputs(a_main = x$main) else if (ds$type == "interaction") session$setInputs(a_main = ds$main, a_modifier = ds$modifier) else session$setInputs(a_time = ds$time, a_tc_group = ds$group, a_spline_df = ds$df)
        session$setInputs(a_covars = x$covariates, a_length_offset = FALSE, a_run = i); r <- I(av$result)
        got[[k]] <<- list(level = r$level, ids = names(r$results), n = vapply(r$results, function(d) sum(d$padj <= .05, na.rm = TRUE), 0), formula = r$formula, known = app$spikein_check(r, I(av$truth)))
      }
      if (!is.null(av$truth)) got$stale <<- TRUE
    }))))
    for (k in kinds) check(paste("Analysis example runs in the app:", k), identical(got[[k]]$level, ex[[k]]$level) && identical(got[[k]]$ids, ex[[k]]$contrasts$id) && all(got[[k]]$n > 20))
    check("the paired models use the donor", grepl("donor", got$paired$formula) && grepl("donor", got$macrophage_2x2$formula) && grepl("ifng:salmonella", got$macrophage_2x2$formula) && grepl("donor", got$macrophage_dtu$formula))
    check("the spike-in examples report their accuracy, the others do not", all(grepl("^Known answers", c(got$spikein_dte$known, got$spikein_dtu$known))) && is.null(got$paired$known) && is.null(got$macrophage_dtu$known) && is.null(got$stale))
    check("most true differences of the spike-ins are found, with few false ones", { n <- function(s) as.numeric(regmatches(s, gregexpr("[0-9]+(?= of the)", s, perl = TRUE))[[1]]); a <- n(got$spikein_dte$known); b <- n(got$spikein_dtu$known)
      a[1] >= 55 && a[2] <= 6 && b[1] >= 18 && b[2] <= 6 })
  }
})
