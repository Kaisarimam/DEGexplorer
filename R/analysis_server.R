# =============================================================================
# analysis_server.R -- server logic for the Analysis tab
#
# Called from app_server(). A finished run is handed to the Explorer by filling
# the same reactive values an uploaded results file fills, so every other tab
# works on it unchanged.
# =============================================================================

analysis_server <- function(input, output, session, rv, reset_enrichment) {

  initial_analysis <- list(
    counts = NULL, counts_ann = NULL, annot = NULL, source = "",
    len_file = NULL, len_gtf = NULL, len_label = "",
    sheet = NULL, types = list(), contrasts = empty_contrasts(),
    model_contrasts = list(),    # comparisons of the interaction and time-course designs
    result = NULL, explored = NULL,
    # transcript level
    tx_counts = NULL,            # transcript -> gene columns that came with the counts
    tx_file = NULL,              # an uploaded tx2gene table
    tx_gtf = NULL, gtf_path = NULL,  # transcripts of a GTF (parsed on demand)
    overdisp = NULL, quant_note = NULL, ngvec = NULL,
    # Salmon / kallisto / RSEM output as read, so that it can be used for genes and for transcripts
    quant = NULL, quant_as = "", quant_genes = NULL, include = NULL,
    count_notes = NULL, truth = NULL,                                       # truth = known concentrations of the spike-in example
    strand_used = "auto", strands = NULL                # what was changed in the count files; STAR / GDC files with three count columns
  )
  av <- do.call(reactiveValues, initial_analysis)
  observeEvent(input$reset_all, {
    for (nm in names(initial_analysis)) av[[nm]] <- initial_analysis[[nm]]
    pending_design(NULL)
    pending_covars(NULL)
    updateSelectInput(session, "a_explore_cmp", choices = character(0))
    for (id in c("a_qc_colour", "a_qc_shape", "a_qc_cmps"))
      updateSelectInput(session, id, choices = character(0))
    for (id in c("a_profile_genes", "a_usage_gene"))
      updateSelectizeInput(session, id, choices = character(0), selected = character(0), server = TRUE)
    updateCheckboxGroupInput(session, "a_include", choices = character(0))
  }, ignoreInit = TRUE)
  level <- reactive(input$a_level %||% "gene")
  tx_level <- reactive(level() %in% c("transcript", "dtu"))

  # DTU has its own methods; the engine list follows the analysis type.
  observeEvent(level(), {
    dtu <- identical(level(), "dtu")
    ch <- if (dtu) DTU_ENGINES else DE_ENGINES
    cur <- isolate(input$a_engine)
    updateSelectInput(session, "a_engine", choices = ch,
                      selected = if (!is.null(cur) && cur %in% ch) cur else if (dtu) "edger_dtu" else "deseq2")
  }, ignoreInit = TRUE)

  # DTU and EBSeq have no interaction or time-course models: go back to comparing groups.
  observe({
    if ((identical(level(), "dtu") || identical(input$a_engine, "ebseq")) && !identical(input$a_design %||% "groups", "groups")) {
      updateRadioButtons(session, "a_design", selected = "groups")
      showNotification("Interaction and time-course designs need DESeq2, limma-voom or edgeR on genes or transcripts; the design was set back to comparing groups.", type = "message", duration = 10)
    }
  })
  output$a_has_result <- renderText(if (is.null(av$result)) "no" else "yes")
  outputOptions(output, "a_has_result", suspendWhenHidden = FALSE)

  variables <- reactive(names(av$types))
  factor_vars <- reactive({
    v <- variables(); v[vapply(v, function(x) identical(av$types[[x]], "factor"), logical(1))]
  })
  included <- reactive({
    req(av$sheet)
    intersect(av$sheet$sample, input$a_include %||% character(0))
  })

  # ---- 1. counts and annotation ---------------------------------------------

  #' @param keep keep the samples, variables and comparisons (the same samples, counted differently)
  set_counts <- function(m, label, ann = NULL, keep = FALSE) {
    if (is.null(m) || !ncol(m)) stop("No numeric sample columns found in that file.")
    if (any(m < 0, na.rm = TRUE)) stop("The matrix has negative values; raw counts are needed, not normalised data.")
    av$counts <- m; av$counts_ann <- ann; av$source <- label
    av$len_file <- NULL   # a lengths file belongs to its own matrix; a GTF still applies
    av$overdisp <- NULL; av$quant_note <- NULL; av$ngvec <- NULL; av$tx_counts <- NULL
    av$quant_genes <- NULL; av$include <- NULL; av$count_notes <- NULL; av$strands <- NULL; av$truth <- NULL
    if (keep && identical(av$sheet$sample, colnames(m))) { av$include <- isolate(input$a_include); return(invisible()) }
    av$quant <- NULL; av$quant_as <- ""
    av$sheet <- design_scaffold(colnames(m)); av$types <- list()
    av$contrasts <- empty_contrasts(); av$model_contrasts <- list(); av$result <- NULL; av$explored <- NULL
  }

  #' @param paths one count matrix, or one file per sample of the same program
  load_counts <- function(paths, label, gene_level = FALSE, names = basename(paths), strand = "auto", keep = FALSE) {
    tool <- if (gene_level) NA else quant_file_tool(paths, names)
    if (!is.na(tool)) {                               # quant.sf, abundance.tsv or *.isoforms.results sent as single files
      root <- quant_files_to_dir(paths, names, tool); on.exit(unlink(root, recursive = TRUE), add = TRUE)
      return(use_quant(read_quant_dirs(root)))
    }
    r <- read_count_files(paths, names, strand)
    is_tx <- !gene_level && (tx_level() || looks_like_transcripts(rownames(r$matrix)) || (length(paths) == 1 && is_transcript_table(paths)))
    if (is_tx) {
      t <- if (length(paths) == 1 && is.null(r$source)) read_transcript_matrix(paths) else list(matrix = r$matrix, tx2gene = NULL)
      set_counts(t$matrix, label, keep = keep)
      av$tx_counts <- t$tx2gene
      if (!tx_level()) {
        updateRadioButtons(session, "a_level", selected = "transcript")
        showNotification("This table has one row per transcript, so the analysis was set to Transcript expression (DTE).",
                         type = "message", duration = 8)
      }
    } else {
      set_counts(r$matrix, label, r$annotation, keep = keep)
      if (!is.null(r$lengths)) av$len_file <- r$lengths
    }
    av$count_notes <- c(r$notes, count_matrix_warning(av$counts))
    av$strand_used <- strand
    av$strands <- if (is.null(r$strand_sums) && !any(grepl("count column", r$notes))) NULL else r$source
  }

  # Salmon / kallisto / RSEM folders: counts, effective lengths, overdispersion.
  observeEvent(input$a_quant_read, {
    root <- NULL
    if (!is.null(input$a_quant_zip)) {
      root <- tempfile("quant_")
      z <- tryCatch(safe_unzip(input$a_quant_zip$datapath, root), error = function(e) e)
      if (inherits(z, "error")) { showNotification(conditionMessage(z), type = "error", duration = 15); return() }
      on.exit(unlink(root, recursive = TRUE), add = TRUE)   # everything needed is read below
    } else if (!is_hosted() && nzchar(trimws(input$a_quant_path %||% ""))) {
      root <- path.expand(trimws(input$a_quant_path))
    }
    if (is.null(root)) { showNotification("Give a folder path or a .zip of the quantification folders.", type = "warning"); return() }
    q <- withProgress(message = "Reading quantifications", value = 0.3,
                      tryCatch(read_quant_dirs(root), error = function(e) e))
    if (inherits(q, "error")) {
      showNotification(paste("Could not read the quantifications:", conditionMessage(q)), type = "error", duration = 20)
      return()
    }
    if (tx_level()) {
      use_quant(q)
      showNotification(paste0(sprintf("%s transcripts \u00d7 %d samples read, with effective lengths",
                                      format(nrow(q$counts), big.mark = ","), q$n_samples),
                              if (!is.null(q$overdispersion)) " and quantification overdispersion." else ".",
                              if (!is.null(q$note)) paste0(" ", q$note) else ""),
                       type = if (is.null(q$note)) "message" else "warning", duration = 15)
    } else use_quant(q)
  })

  quant_label <- function(q) sprintf("%s quantifications (%d samples)", c(salmon = "Salmon", kallisto = "kallisto", rsem = "RSEM")[[q$tool]], q$n_samples)

  #' Make the count matrix from the quantifications: transcripts, or their sums per gene.
  #' @param keep keep the design (another analysis level or another map for the same samples)
  use_quant <- function(q, keep = FALSE, transcripts = tx_level()) {
    if (transcripts) {
      set_counts(q$counts, quant_label(q), keep = keep)
      av$len_file <- q$lengths; av$overdisp <- q$overdispersion; av$quant_note <- q$note
      av$tx_counts <- q$tx2gene; av$quant <- q; av$quant_as <- "transcript"
      return(invisible(TRUE))
    }
    if (is.null(av$tx_file) && is.null(av$tx_gtf) && !is.null(av$gtf_path))
      av$tx_gtf <- withProgress(message = "Reading transcripts from the GTF", value = 0.5,
                                tryCatch(gtf_transcript_table(av$gtf_path), error = function(e) NULL))
    has_map <- !is.null(av$tx_file) || !is.null(av$tx_gtf) || any(!is.na(q$tx2gene$gene_id))
    g <- if (has_map) tryCatch(quant_to_genes(q$counts, q$abundance, q$lengths, av$tx_file, q$tx2gene, av$tx_gtf), error = function(e) e)
    if (is.null(g) || inherits(g, "error")) {
      # wait for a (matching) map; the matrix of an earlier data set must not stay in place
      av$counts <- NULL; av$counts_ann <- NULL; av$len_file <- NULL; av$overdisp <- NULL; av$tx_counts <- NULL
      if (!keep) { av$sheet <- NULL; av$types <- list(); av$contrasts <- empty_contrasts(); av$model_contrasts <- list(); av$result <- NULL; av$explored <- NULL }
      av$quant <- q; av$quant_as <- "waiting"; av$quant_genes <- if (inherits(g, "error")) conditionMessage(g)
      showNotification(if (is.null(g)) "The quantifications are read. Gene counts also need a transcript-to-gene map: load a tx2gene table or a GTF." else
        paste("No gene counts:", conditionMessage(g)), type = "warning", duration = 15)
      return(invisible(FALSE))
    }
    set_counts(g$counts, paste0(quant_label(q), ", added up to genes"), g$symbols, keep = keep)
    av$len_file <- g$lengths; av$quant <- q; av$quant_as <- "gene"; av$quant_genes <- g$note
    updateCheckboxInput(session, "a_length_offset", value = TRUE)
    showNotification(sprintf("%s genes \u00d7 %d samples. %s Gene-length offsets are switched on (DESeq2 and edgeR use them).",
                             format(nrow(g$counts), big.mark = ","), q$n_samples, g$note),
                     type = if (g$lost > 5) "warning" else "message", duration = 15)
    invisible(TRUE)
  }
  # The same quantifications serve genes and transcripts, and a new map changes the genes.
  observeEvent(level(), {
    if (!is.null(av$quant) && !identical(av$quant_as, if (tx_level()) "transcript" else "gene")) use_quant(av$quant, keep = TRUE)
  }, ignoreInit = TRUE)
  quant_map_changed <- function() if (!is.null(av$quant) && !tx_level()) use_quant(av$quant, keep = TRUE)

  output$a_quant_status <- renderUI({
    q <- av$quant; if (is.null(q)) return(NULL)
    if (identical(av$quant_as, "waiting")) return(div(class = "note-warn", style = "font-size:.88em", sprintf(
      "%s read: %s transcripts. %s", quant_label(q), format(nrow(q$counts), big.mark = ","),
      if (is.null(av$quant_genes)) "Gene counts need a transcript-to-gene map: load a tx2gene table below, or load or download a GTF on the right." else
        paste0("No gene counts yet: ", av$quant_genes))))
    div(class = "note-ok", style = "font-size:.88em", if (identical(av$quant_as, "gene")) av$quant_genes else
      sprintf("%s read as transcripts. Switch the analysis to Gene expression (DGE) to use them for genes; the design is kept.", quant_label(q)))
  })

  observeEvent(input$a_tx2gene, {
    t <- tryCatch(withProgress(message = "Reading the transcript-to-gene map", value = 0.5,
                               read_tx2gene(input$a_tx2gene$datapath)), error = function(e) e)
    if (inherits(t, "error")) {
      showNotification(paste("Could not read the transcript-to-gene map:", conditionMessage(t)), type = "error", duration = 12)
      return()
    }
    av$tx_file <- t
    n <- if (is.null(av$counts)) NA else sum(rownames(av$counts) %in% t$transcript_id |
                                              sub("\\.[0-9]+$", "", rownames(av$counts)) %in% sub("\\.[0-9]+$", "", t$transcript_id))
    showNotification(sprintf("Transcript-to-gene map: %s transcripts%s.", format(nrow(t), big.mark = ","),
                             if (is.na(n) || !tx_level()) "" else sprintf(", %s of the matrix's", format(n, big.mark = ","))),
                     type = "message")
    quant_map_changed()
  })

  observeEvent(input$a_ngvec, {
    req(av$counts)
    v <- tryCatch(read_ngvector(input$a_ngvec$datapath, rownames(av$counts)), error = function(e) e)
    if (inherits(v, "error")) {
      showNotification(paste("Could not read the Ng vector:", conditionMessage(v)), type = "error", duration = 15)
      return()
    }
    av$ngvec <- v
    showNotification(sprintf("Ng vector: %s.", paste(sprintf("Ng=%s: %s", names(table(v)), table(v)), collapse = "; ")),
                     type = "message")
  })

  #' Everything a transcript-level run needs, merged from the available sources.
  transcript_inputs <- function() {
    if (is.null(av$counts)) return(NULL)
    if (is.null(av$tx_file) && is.null(av$tx_counts) && is.null(av$tx_gtf) && !is.null(av$gtf_path)) {
      av$tx_gtf <- withProgress(message = "Reading transcripts from the GTF", value = 0.5,
                                tryCatch(gtf_transcript_table(av$gtf_path), error = function(e) NULL))
    }
    list(tx2gene = merge_tx2gene(rownames(av$counts), av$tx_file, av$tx_counts, av$tx_gtf),
         overdispersion = av$overdisp, ngvec = av$ngvec)
  }

  format_help_server(input, output, "a_fmt")
  observeEvent(input$a_counts, {
    f <- input$a_counts
    r <- tryCatch({ load_counts(f$datapath, if (length(f$name) == 1) f$name else sprintf("%d count files", length(f$name)), names = f$name); NULL },
                  error = function(e) conditionMessage(e))
    if (!is.null(r)) showNotification(paste("Could not read the counts:", r), type = "error", duration = 20)
  })
  # STAR and GDC files hold unstranded, forward and reverse counts: the choice can be changed.
  output$a_strand_ui <- renderUI({
    if (is.null(av$strands)) return(NULL)
    selectInput("a_strand", "Count column of the STAR files", STRAND_CHOICES, selected = isolate(input$a_strand) %||% "auto")
  })
  observeEvent(input$a_strand, {
    f <- input$a_counts; if (is.null(f) || is.null(av$strands) || identical(input$a_strand, av$strand_used)) return()
    r <- tryCatch({ load_counts(f$datapath, av$source, names = f$name, strand = input$a_strand, keep = TRUE); NULL }, error = function(e) conditionMessage(e))
    if (!is.null(r)) showNotification(r, type = "error", duration = 12)
  }, ignoreInit = TRUE)

  observeEvent(input$a_annot, {
    a <- tryCatch(read_gene_annotation(input$a_annot$datapath, input$a_annot$name),
                  error = function(e) e)
    if (inherits(a, "error")) {
      showNotification(paste("Could not read the annotation:", conditionMessage(a)), type = "error", duration = 12)
      return()
    }
    av$annot <- a
    if (is_gtf_file(input$a_annot$datapath, input$a_annot$name)) {
      av$gtf_path <- input$a_annot$datapath; av$tx_gtf <- NULL
      l <- withProgress(message = "Computing gene lengths from the GTF", value = 0.5,
                        tryCatch(gtf_gene_lengths(input$a_annot$datapath), error = function(e) NULL))
      if (!is.null(l)) { av$len_gtf <- l; av$len_label <- paste("exon union from", input$a_annot$name) }
      quant_map_changed()
    }
  })

  observeEvent(input$a_lengths, {
    m <- tryCatch(read_matrix_auto(input$a_lengths$datapath, what = "lengths")$matrix, error = function(e) e)
    if (inherits(m, "error") || is.null(m)) {
      showNotification(paste("Could not read the gene lengths:",
                             if (inherits(m, "error")) conditionMessage(m) else "no numeric columns"),
                       type = "error", duration = 12)
      return()
    }
    av$len_file <- m
  })

  annotation_fetch_server(input, output, session, "a",
    ids = reactive(rownames(av$counts) %||% rownames(av$quant$counts)),
    on_loaded = function(ann, len, label, tx = NULL, organism_key = NULL) {
      attr(ann, "source") <- label
      av$annot <- ann; av$len_gtf <- len; av$len_label <- paste("exon union from", label)
      if (!is.null(tx)) { av$tx_gtf <- tx; quant_map_changed() }
      if (!is.null(organism_key)) updateSelectInput(session, "organism", selected = organism_key)
      showNotification(sprintf("%s: symbols for %s genes and lengths for %s.", label,
                               format(sum(!is.na(ann$gene_name)), big.mark = ","),
                               format(length(len), big.mark = ",")), type = "message", duration = 10)
    })

  #' Gene lengths for the Explorer: an uploaded lengths file wins over a GTF.
  lengths_for_explorer <- function() {
    if (!is.null(av$len_file)) return(av$len_file)
    if (!is.null(av$len_gtf) && !is.null(av$counts)) {
      l <- match_gene_lengths(av$len_gtf, rownames(av$counts))
      if (length(l)) return(l)
    }
    NULL
  }

  # The public studies and simulations of R/examples.R, each with its sample sheet and design.
  observeEvent(input$a_use_example, {
    ex <- withProgress(message = "Loading the example", value = 0.4, tryCatch(design_example(input$a_example %||% "paired"), error = function(e) e))
    if (inherits(ex, "error")) { showNotification(paste("Could not load the example:", conditionMessage(ex)), type = "error", duration = 12); return() }
    for (k in c("tx_file", "tx_gtf", "gtf_path", "annot", "len_gtf")) av[[k]] <- NULL       # annotation of an earlier study
    av$len_label <- ""; pending_design(NULL); pending_covars(NULL)
    if (!is.null(ex$quant)) { use_quant(ex$quant, transcripts = TRUE); av$source <- ex$label } else {
      set_counts(ex$counts, ex$label, ex$annotation)
      av$len_file <- ex$lengths; av$tx_counts <- ex$tx2gene; av$truth <- ex$truth
    }
    sh <- ex$sheet[match(av$sheet$sample, ex$sheet$sample), , drop = FALSE]; rownames(sh) <- NULL
    av$sheet <- sh; av$types <- stats::setNames(as.list(rep("factor", ncol(sh) - 1)), names(sh)[-1])
    updateRadioButtons(session, "a_level", selected = ex$level)
    fits <- if (ex$level == "dtu") unname(DTU_ENGINES) else if (!is.null(ex$design)) c("deseq2", "limma", "edger") else unname(DE_ENGINES)
    if (!(input$a_engine %||% "deseq2") %in% fits) updateSelectInput(session, "a_engine", selected = fits[1])
    if (ex$level != "dtu") updateCheckboxInput(session, "a_length_offset", value = !is.null(dim(av$len_file)))
    if (!is.null(ex$organism)) updateSelectInput(session, "organism", selected = ex$organism)
    if (is.null(ex$design)) {
      av$contrasts <- ex$contrasts
      updateRadioButtons(session, "a_design", selected = "groups")
      updateSelectInput(session, "a_main", choices = names(av$types), selected = ex$main)
    } else {
      pending_design(ex$design)
      m <- av$model_contrasts; m[[ex$design$type]] <- ex$contrasts; av$model_contrasts <- m
      updateRadioButtons(session, "a_design", selected = ex$design$type)
      if (!is.null(ex$design$main)) updateSelectInput(session, "a_main", choices = names(av$types), selected = ex$design$main)
    }
    if (!is.null(ex$covariates)) pending_covars(ex$covariates)
    showNotification(ex$note %||% paste0(ex$label, ". The design is filled in. Press Run analysis."), type = "message", duration = 12)
  })

  gene_annotation <- reactive({
    if (!is.null(av$annot)) return(av$annot)
    a <- av$counts_ann
    if (is.null(a) || !all(c("gene_id", "gene_name") %in% colnames(a))) return(NULL)
    a
  })

  output$a_counts_note <- renderUI({
    if (is.null(av$counts)) return(div(class = "note-warn", if (identical(av$quant_as, "waiting"))
      "The quantifications are read, but there are no gene counts yet, because the transcript-to-gene map is missing or does not match." else
      "Upload a raw count matrix, or load one of the examples."))
    if (tx_level()) {
      t2g <- merge_tx2gene(rownames(av$counts), av$tx_file, av$tx_counts, av$tx_gtf)
      n_map <- sum(!is.na(t2g$gene_id))
      return(div(class = if (n_map == 0) "note-warn" else "note-ok", sprintf(
        "%s: %s transcripts \u00d7 %d samples; transcript-to-gene map for %s%s; %s; %s.",
        av$source, format(nrow(av$counts), big.mark = ","), ncol(av$counts),
        format(n_map, big.mark = ","),
        if (n_map == 0) (if (!is.null(av$gtf_path)) " (read from the GTF at run time)" else " (load a GTF or a tx2gene table)") else "",
        if (is.null(av$len_file)) "no effective lengths" else "effective lengths loaded",
        if (!is.null(av$overdisp)) sprintf("quantification overdispersion loaded (median %.2f)", stats::median(av$overdisp))
        else sub("\\.$", "", av$quant_note %||% "no quantification resamples (read the Salmon / kallisto folders to add them)"))))
    }
    ann <- gene_annotation()
    len <- if (!is.null(av$len_file)) (if (identical(av$quant_as, "gene")) "average transcript lengths per sample for the offsets" else if (is.null(input$a_lengths)) "gene lengths from the count files" else "gene lengths from the uploaded file") else
           if (!is.null(av$len_gtf)) paste("gene lengths:", av$len_label) else
           "no gene lengths (TPM / FPKM unavailable; add a GTF or a lengths file)"
    look <- count_matrix_warning(av$counts)
    tagList(div(class = "note-ok", sprintf("%s: %s genes \u00d7 %d samples%s; %s.",
      av$source, format(nrow(av$counts), big.mark = ","), ncol(av$counts),
      if (is.null(ann)) "; no gene symbols yet (add or download a GTF)" else
        sprintf("; gene symbols from %s", if (!is.null(av$annot)) attr(av$annot, "source") %||% "the annotation file"
                                           else if (identical(av$quant_as, "gene")) "the transcript-to-gene map" else "the count table"),
      len), if (length(setdiff(av$count_notes, look))) div(style = "margin-top:4px", paste(setdiff(av$count_notes, look), collapse = " "))),
      if (!is.null(look)) div(class = "note-warn", look))
  })

  output$a_tx_sop <- renderUI({
    e <- input$a_engine %||% "deseq2"
    txt <- switch(e,
      deseq2 = paste("DESeq2 on estimated transcript counts with each sample's effective transcript lengths",
                     "as offsets (tximport txOut): tick Gene-length offsets below. Fold-change shrinkage helps",
                     "with the many low-count transcripts."),
      limma  = paste("limma-voom on counts divided by their quantification overdispersion (Baldoni et al. 2024);",
                     "the filter works on the divided counts."),
      edger  = paste("edgeR quasi-likelihood on counts divided by their quantification overdispersion",
                     "(Baldoni et al. 2024, edgeR 4); the filter works on the divided counts."),
      ebseq  = paste("EBSeq isoform mode: transcripts are grouped by their Ng (isoforms per gene, or",
                     "rsem-generate-ngvector), each group with its own variance."))
    helpText(style = "font-size:.82em", txt)
  })
  output$a_dtu_sop <- renderUI({
    e <- input$a_engine %||% "edger_dtu"
    txt <- switch(e,
      edger_dtu = paste("edgeR (Baldoni et al. 2025, NAR): counts divided by their quantification overdispersion,",
                        "filterByExpr, glmQLFit and diffSplice; gene-level Simes p-values. Controlled the FDR in every",
                        "benchmark scenario of that paper and was the most powerful. Recommended."),
      limma_dtu = paste("limma (Baldoni et al. 2025): divided counts, voomLmFit and diffSplice. As good as edgeR, and",
                        "suits complex designs."),
      dexseq = paste("DEXSeq as in Love, Soneson & Patro 2018 (F1000Research): scaledTPM counts, DRIMSeq's filter,",
                     "~sample + exon + condition:exon, per-gene q-values. Each comparison is fitted on its two groups.",
                     "Can be liberal with three samples per group."),
      drimseq = paste("DRIMSeq (Dirichlet-multinomial) as in Love et al. 2018, with its post-hoc proportion-SD filter.",
                      "Each comparison is fitted on its two groups. Liberal in recent benchmarks; slow."),
      saturn = paste("satuRn (Gilis et al. 2022): quasi-binomial models, empirical p-values. Scales to large",
                     "datasets; conservative with fewer than about ten samples per group, and can find nothing when many transcripts change."))
    helpText(style = "font-size:.82em", txt,
             "All need a transcript-to-gene map. Results are per transcript, with a gene-level FDR (gene_padj).")
  })
  output$a_dtu_filter_note <- renderUI({
    if (!identical(input$a_dtu_filter %||% "auto", "auto")) return(NULL)
    e <- input$a_engine %||% "edger_dtu"
    helpText(style = "font-size:.82em", switch(e,
      dexseq = , drimseq = "Recommended here: DRIMSeq dmFilter (values below).",
      saturn = "Recommended here: filterByExpr with satuRn's settings, single-transcript genes removed.",
      "Recommended here: filterByExpr on the design (defaults)."))
  })
  output$a_recommended_help <- renderUI({
    helpText(style = "font-size:.82em", if (identical(level(), "dtu"))
      "edgeR diffSplice on divided counts, filterByExpr, Simes gene-level test, stageR." else
      "DESeq2; at least 10 counts in 1 sample; ashr-shrunken fold changes; gene-length offsets when sample-specific lengths are loaded.")
  })
  output$a_stager_note <- renderUI({
    if (has_pkg("stageR")) return(NULL)
    div(class = "note-warn", style = "font-size:.82em", "Needs stageR:", tags$code('BiocManager::install("stageR")'))
  })

  output$a_engine_note <- renderUI({
    miss <- de_engine_missing(input$a_engine %||% "deseq2")
    if (is.null(miss)) return(NULL)
    div(class = "note-warn", strong("Not installed. Run:"), tags$pre(miss))
  })

  # ---- 2. sample sheet ---------------------------------------------------------

  output$a_include_ui <- renderUI({
    req(av$counts)   # only a new matrix resets the selection
    s <- isolate(av$sheet$sample)
    checkboxGroupInput("a_include", sprintf("Samples to include (%d in the matrix)", length(s)),
                       choices = s, selected = isolate(av$include) %||% s, inline = TRUE)
  })

  sheet_editor_server(
    input, output, session, "a",
    get_sheet = function() av$sheet, set_sheet = function(x) av$sheet <- x,
    get_types = function() av$types, set_types = function(x) av$types <- x,
    on_remove = function(v) {
      av$contrasts <- av$contrasts[av$contrasts$variable != v, , drop = FALSE]
      av$model_contrasts <- list()
    })

  # ---- the question asked: groups, interaction or time course --------------------------

  design <- reactive(input$a_design %||% "groups")
  pending_design <- reactiveVal(NULL)   # selections named by a loaded comparisons file
  wanted <- function(field, current) pending_design()[[field]] %||% isolate(input[[current]])

  time_choices <- reactive({
    v <- variables()
    v[vapply(v, function(x) length(unique(stats::na.omit(parse_time_values(av$sheet[[x]])))) > 1, logical(1))]
  })
  time_var <- reactive({ t <- input$a_time %||% ""; if (t %in% time_choices()) t else "" })
  tc_group <- reactive({ g <- input$a_tc_group %||% ""; if (g %in% setdiff(factor_vars(), time_var())) g else "" })
  modifier <- reactive({ m <- input$a_modifier %||% ""; if (m %in% setdiff(factor_vars(), input$a_main)) m else "" })

  #' The variable the comparisons are between (time itself for a one-group time course).
  main_var <- reactive({
    if (identical(design(), "timecourse")) (if (nzchar(tc_group())) tc_group() else time_var()) else input$a_main %||% ""
  })
  covars <- reactive(setdiff(input$a_covars %||% character(0),
                             c(main_var(), if (design() == "interaction") modifier(), if (design() == "timecourse") time_var())))
  #' Sheet and types as the model sees them: a time variable is read as numbers ("6h" -> 6).
  model_sheet <- reactive({
    sh <- av$sheet
    if (identical(design(), "timecourse") && nzchar(time_var())) {
      v <- parse_time_values(sh[[time_var()]]); sh[[time_var()]] <- ifelse(is.na(v), "", as.character(v))
    }
    sh
  })
  model_types <- reactive({
    ty <- av$types
    if (identical(design(), "timecourse") && nzchar(time_var())) ty[[time_var()]] <- "numeric"
    ty
  })
  model_spec <- reactive({
    if (identical(design(), "groups")) return(NULL)
    sp <- design_spec(main_var(), input$a_covars, analysis_options(), input$a_engine %||% "deseq2")
    sp$nested <- tryCatch({   # incomplete designs are reported by the checks, not here
      v <- unique(c(sp$covariates, sp$block, sp$modifier, sp$time, sp$main))
      dm_nested(design_coldata(model_sheet(), included(), v, model_types()), sp)
    }, error = function(e) FALSE)
    sp
  })
  cur_contrasts <- reactive({
    if (identical(design(), "groups")) av$contrasts else av$model_contrasts[[design()]] %||% empty_model_contrasts()
  })
  set_contrasts <- function(x) {
    if (identical(design(), "groups")) av$contrasts <- x else {
      m <- av$model_contrasts; m[[design()]] <- x; av$model_contrasts <- m
    }
  }

  observe({
    ch <- setdiff(factor_vars(), input$a_main %||% ""); sel <- wanted("modifier", "a_modifier")
    updateSelectInput(session, "a_modifier", choices = ch, selected = if (!is.null(sel) && sel %in% ch) sel else ch[1])
  })
  observe({
    ch <- time_choices(); sel <- wanted("time", "a_time")
    guess <- c(grep("time|hour|day|week|min|age|stage", ch, ignore.case = TRUE, value = TRUE), ch)[1]
    updateSelectInput(session, "a_time", choices = if (length(ch)) ch else c("(no variable with numbers yet)" = ""),
                      selected = if (!is.null(sel) && sel %in% ch) sel else guess)
  })
  observe({
    ch <- setdiff(factor_vars(), time_var()); sel <- wanted("group", "a_tc_group")
    updateSelectInput(session, "a_tc_group", choices = c("(none: one group)" = "", ch),
                      selected = if (!is.null(sel) && sel %in% c("", ch)) sel else "")
  })
  observe({   # comparison types that fit the design
    ch <- if (design() == "interaction") DM_KINDS[c("interaction", "within")] else
      if (nzchar(tc_group())) DM_KINDS[c("profile", "time", "any")] else DM_KINDS["time"]
    ch <- stats::setNames(names(ch), unname(ch)); sel <- isolate(input$a_kind)
    updateSelectInput(session, "a_kind", choices = ch, selected = if (!is.null(sel) && sel %in% ch) sel else ch[[1]])
  })
  level_values <- function(v) {
    req(av$sheet)
    if (!nzchar(v) || !v %in% colnames(av$sheet)) return(character(0))
    x <- trimws(av$sheet[[v]][av$sheet$sample %in% included()])
    natural_sort(unique(x[!is.na(x) & nzchar(x)]))
  }
  observe({
    lv <- level_values(modifier()); a <- isolate(input$a_level2); b <- isolate(input$a_level_ref)
    base <- if (!is.null(b) && b %in% lv) b else default_reference(lv)
    updateSelectInput(session, "a_level_ref", choices = lv, selected = base)
    updateSelectInput(session, "a_level2", choices = lv,
                      selected = if (!is.null(a) && a %in% lv && a != base) a else c(setdiff(lv, base), base)[1])
  })
  observe({
    lv <- level_values(tc_group()); a <- isolate(input$a_tc_level)
    updateSelectInput(session, "a_tc_level", choices = lv, selected = if (!is.null(a) && a %in% lv) a else lv[1])
  })
  time_points <- reactive({
    req(av$sheet); if (!nzchar(time_var())) return(numeric(0))
    sort(unique(stats::na.omit(parse_time_values(av$sheet[[time_var()]][av$sheet$sample %in% included()]))))
  })
  observeEvent(time_points(), {
    if (!is.null(pending_design())) return()
    n <- length(time_points()); if (n > 1) updateNumericInput(session, "a_spline_df", value = min(3, n - 1), max = n - 1)
  })
  output$a_df_note <- renderUI({
    tp <- time_points(); n <- length(tp)
    if (n < 2) return(helpText(style = "font-size:.82em", "Add a variable with the time points (0, 6, 24 or 0h, 6h, 24h) in section 2."))
    helpText(style = "font-size:.82em", sprintf(
      "%d time points (%s). 1 is a straight line, %d lets every time point move freely; 3 suits most time courses.",
      n, paste(tp, collapse = ", "), n - 1))
  })
  output$a_design_help <- renderUI({
    txt <- switch(design(),
      interaction = paste("Example: does the drug change expression more in the knockout than in the wild type? The main variable is",
        "the treatment and the second factor is the genotype. The result is the difference between the two effects.",
        "You need replicates of every combination."),
      timecourse = paste("Expression is modelled as a smooth curve over time, so one test covers all time points instead of",
        "comparing them pair by pair. With groups, you can also ask whether the curves differ (for example treated vs control)."),
      NULL)
    if (is.null(txt)) NULL else div(class = "note-ok", style = "font-size:.9em", txt)
  })

  # A loaded comparisons file's selections hold until the browser shows them.
  observe({
    p <- pending_design(); req(p)
    ok <- identical(design(), p$type) &&
      (if (p$type == "interaction") identical(input$a_main, p$main) && identical(input$a_modifier, p$modifier)
       else identical(input$a_time, p$time) && identical(input$a_tc_group %||% "", p$group) && isTRUE(input$a_spline_df == p$df))
    if (ok) pending_design(NULL)
  })

  observe({
    f <- factor_vars()
    sel <- wanted("main", "a_main")
    updateSelectInput(session, "a_main", choices = f,
                      selected = if (!is.null(sel) && sel %in% f) sel else f[1])
  })

  pending_covars <- reactiveVal(NULL)   # covariates named by a loaded contrasts file
  observe({
    others <- setdiff(variables(), c(main_var(), if (design() == "interaction") modifier(), if (design() == "timecourse") time_var()))
    pc <- pending_covars()
    sel <- intersect(if (!is.null(pc)) pc else isolate(input$a_covars) %||% character(0), others)
    updateCheckboxGroupInput(session, "a_covars", choices = others, selected = sel)
  })

  # ---- design files: load and save (CSV) -------------------------------

  # A loaded contrasts file's covariates hold until the browser reports the new ticks.
  observeEvent(input$a_covars, pending_covars(NULL), ignoreInit = TRUE, ignoreNULL = FALSE)

  observeEvent(input$a_load_sheet, {
    if (is.null(av$sheet)) { showNotification("Load a count matrix first.", type = "warning"); return() }
    r <- tryCatch(read_design_samplesheet(input$a_load_sheet$datapath, av$sheet$sample),
                  error = function(e) e)
    if (inherits(r, "error")) {
      showNotification(paste("Could not read the sample sheet:", conditionMessage(r)), type = "error", duration = 12)
      return()
    }
    sh <- av$sheet; ty <- av$types
    for (v in setdiff(colnames(r$sheet), "sample")) { sh[[v]] <- r$sheet[[v]]; ty[[v]] <- r$types[[v]] }
    av$sheet <- sh; av$types <- ty
    showNotification(sprintf("Sample sheet loaded: %d of %d samples matched; variables %s.%s",
      r$matched, nrow(sh), paste(setdiff(colnames(r$sheet), "sample"), collapse = ", "),
      if (length(r$unmatched)) paste0(" Not in the file: ", paste(utils::head(r$unmatched, 5), collapse = ", "),
                                     if (length(r$unmatched) > 5) ", ..." else "", ".") else ""),
      type = if (length(r$unmatched)) "warning" else "message", duration = 12)
  })

  observeEvent(input$a_load_contrasts, {
    r <- tryCatch(read_design_contrasts(input$a_load_contrasts$datapath), error = function(e) e)
    if (inherits(r, "error")) {
      showNotification(paste("Could not read the comparisons:", conditionMessage(r)), type = "error", duration = 12)
      return()
    }
    vars <- unique(r$contrasts$variable)
    miss <- setdiff(c(vars, r$blocking), variables())
    if (length(miss)) {
      showNotification(sprintf("The comparisons use %s, which the sample sheet does not have. Load or add %s first.",
                               paste(miss, collapse = ", "), if (length(miss) > 1) "these variables" else "this variable"),
                       type = "error", duration = 15)
      return()
    }
    if (!is.null(r$design)) {
      d <- r$design; inter <- d$type == "interaction"
      bad <- setdiff(c(d$with, if (nzchar(d$group)) d$group), variables())
      if (length(bad)) {
        showNotification(sprintf("The design uses %s, which the sample sheet does not have.", paste(bad, collapse = ", ")),
                         type = "error", duration = 15)
        return()
      }
      pending_design(if (inter) list(type = d$type, main = d$group, modifier = d$with) else
        list(type = d$type, time = d$with, group = d$group, df = d$df))
      m <- av$model_contrasts; m[[d$type]] <- r$contrasts; av$model_contrasts <- m
      updateRadioButtons(session, "a_design", selected = d$type)
      if (inter) updateSelectInput(session, "a_main", selected = d$group) else {
        updateSelectInput(session, "a_time", selected = d$with)
        updateSelectInput(session, "a_tc_group", selected = d$group)
        updateNumericInput(session, "a_spline_df", value = d$df)
      }
      pending_covars(setdiff(r$blocking, c(d$group, d$with)))
      showNotification(sprintf("%s design loaded with %d comparison(s).", if (inter) "Interaction" else "Time-course",
                               nrow(r$contrasts)), type = "message")
      return()
    }
    updateRadioButtons(session, "a_design", selected = "groups")
    if (length(vars) > 1) showNotification(sprintf(
      "The file compares several variables (%s); the app tests one main variable at a time, so only '%s' comparisons were loaded.",
      paste(vars, collapse = ", "), vars[1]), type = "warning", duration = 15)
    av$contrasts <- r$contrasts[r$contrasts$variable == vars[1], , drop = FALSE]
    updateSelectInput(session, "a_main", selected = vars[1])
    pending_covars(setdiff(r$blocking, vars[1]))
    showNotification(sprintf("%d comparison(s) loaded%s.", nrow(av$contrasts),
                             if (length(r$blocking)) paste0("; covariates ticked: ", paste(r$blocking, collapse = ", ")) else ""),
                     type = "message")
  })

  output$a_dl_sheet <- downloadHandler(
    filename = function() "samplesheet.csv",
    content = function(file) {
      req(av$sheet)
      sh <- model_sheet()[av$sheet$sample %in% included(), , drop = FALSE]
      utils::write.csv(sh, file, row.names = FALSE)
    })

  output$a_dl_contrasts <- downloadHandler(
    filename = function() "contrasts.csv",
    content = function(file) {
      utils::write.csv(de_contrasts_table(cur_contrasts(), covars(), model_spec()), file, row.names = FALSE)
    })

  # ---- 3. model and comparisons -----------------------------------------------

  main_levels <- reactive({ m <- main_var(); req(nzchar(m)); level_values(m) })

  observe({
    lv <- main_levels()
    if (!length(lv)) {
      updateSelectInput(session, "a_ref", choices = character(0))
      updateSelectInput(session, "a_target", choices = character(0))
      return()
    }
    r0 <- isolate(input$a_ref); t0 <- isolate(input$a_target)
    ref <- if (!is.null(r0) && r0 %in% lv) r0 else default_reference(lv)
    tg  <- if (!is.null(t0) && t0 %in% lv && t0 != ref) t0 else c(setdiff(lv, ref), ref)[1]
    updateSelectInput(session, "a_ref", choices = lv, selected = ref)
    updateSelectInput(session, "a_target", choices = lv, selected = tg)
  })

  output$a_formula <- renderUI({
    req(nzchar(main_var()))
    f <- if (is.null(model_spec())) paste(deparse(design_formula(main_var(), covars())), collapse = "") else
      design_label(model_spec())
    div(style = "margin-top:6px", "Model: ", tags$code(f))
  })

  add_contrasts <- function(targets, ref) {
    m <- input$a_main
    new <- data.frame(id = contrast_id(m, targets, ref), variable = m, reference = ref,
                      target = targets, stringsAsFactors = FALSE)
    new <- new[new$target != new$reference, , drop = FALSE]
    keep <- !(new$id %in% av$contrasts$id)
    if (!any(keep)) { showNotification("That comparison is already in the list.", type = "warning"); return() }
    av$contrasts <- rbind(av$contrasts, new[keep, , drop = FALSE])
  }

  #' Add rows to the current interaction / time-course list, skipping ones already there.
  add_model_contrasts <- function(new) {
    cur <- cur_contrasts()
    new <- new[!new$id %in% cur$id & !duplicated(new$id), , drop = FALSE]
    if (!nrow(new)) { showNotification("Those comparisons are already in the list.", type = "warning"); return() }
    set_contrasts(rbind(cur, new))
  }

  observeEvent(input$a_add_cmp, {
    nm <- trimws(input$a_cmp_name %||% "")
    if (nzchar(nm) && make.names(nm) %in% cur_contrasts()$id) {
      showNotification("That name is taken.", type = "warning"); return()
    }
    if (design() != "groups") {
      k <- input$a_kind; req(k)
      new <- tryCatch({
        if (k != "time") { req(input$a_ref, input$a_target)
          if (identical(input$a_ref, input$a_target)) stop("Choose two different levels.") }
        if (k == "interaction" && identical(input$a_level2, input$a_level_ref))
          stop(sprintf("Choose two different levels of %s.", modifier()))
        model_contrast(k, model_spec(), target = if (k == "time") "" else input$a_target,
                       reference = if (k == "time") "" else input$a_ref,
                       level = if (k %in% c("interaction", "within")) input$a_level2 else
                         if (k == "time" && nzchar(tc_group())) input$a_tc_level else "",
                       level_ref = if (k == "interaction") input$a_level_ref else "", id = nm)
      }, error = function(e) e)
      if (inherits(new, "shiny.silent.error")) return()
      if (inherits(new, "error")) { showNotification(conditionMessage(new), type = "warning"); return() }
      add_model_contrasts(new)
      if (nzchar(nm)) updateTextInput(session, "a_cmp_name", value = "")
      return()
    }
    req(input$a_main, input$a_ref, input$a_target)
    if (identical(input$a_ref, input$a_target)) {
      showNotification("Choose two different levels.", type = "warning"); return()
    }
    if (nzchar(nm)) {
      av$contrasts <- rbind(av$contrasts, data.frame(id = make.names(nm), variable = input$a_main,
        reference = input$a_ref, target = input$a_target, stringsAsFactors = FALSE))
      updateTextInput(session, "a_cmp_name", value = "")
    } else add_contrasts(input$a_target, input$a_ref)
  })

  # A formula of group means, such as (drugA + drugB)/2 - control.
  observeEvent(input$a_add_custom, {
    f <- trimws(input$a_custom %||% ""); lv <- main_levels()
    w <- tryCatch(parse_contrast(f, lv), error = function(e) e)
    if (inherits(w, "error")) { showNotification(conditionMessage(w), type = "error", duration = 12); return() }
    nm <- trimws(input$a_custom_name %||% ""); id <- make.names(if (nzchar(nm)) nm else paste0(input$a_main, "_", gsub("^_|_$", "", gsub("[^[:alnum:]]+", "_", f))))
    if (id %in% av$contrasts$id) { showNotification("That comparison is already in the list.", type = "warning"); return() }
    av$contrasts <- rbind(av$contrasts, data.frame(id = id, variable = input$a_main, reference = CUSTOM_CONTRAST, target = f, stringsAsFactors = FALSE))
    showNotification(paste("Added. Weights:", paste(sprintf("%s %s", names(w)[w != 0], format(round(w[w != 0], 3))), collapse = ", ")), type = "message")
    updateTextInput(session, "a_custom", value = ""); updateTextInput(session, "a_custom_name", value = "")
  })
  output$a_custom_help <- renderUI({
    lv <- main_levels(); if (length(lv) < 3) return(helpText("Useful with three or more groups."))
    helpText(style = "font-size:.88em", "Groups: ", tags$code(paste(lv, collapse = ", ")), ". Example: ", tags$code(sprintf("(%s + %s)/2 - %s", lv[2], lv[3], lv[1])),
             " asks whether the average of the first two differs from the third. Put names with spaces or signs between backticks.")
  })

  observeEvent(input$a_all_vs_ref, {
    req(nzchar(main_var()))
    if (design() == "groups") { req(input$a_ref); add_contrasts(setdiff(main_levels(), input$a_ref), input$a_ref); return() }
    sp <- model_spec(); new <- list()
    if (design() == "interaction") {
      req(input$a_ref, input$a_level_ref)
      l2 <- level_values(modifier())
      for (t in setdiff(main_levels(), input$a_ref)) {
        for (l in setdiff(l2, input$a_level_ref)) new[[length(new) + 1]] <- model_contrast("interaction", sp, t, input$a_ref, l, input$a_level_ref)
        for (l in c(input$a_level_ref, setdiff(l2, input$a_level_ref))) new[[length(new) + 1]] <- model_contrast("within", sp, t, input$a_ref, l)
      }
    } else if (nzchar(tc_group())) {
      req(input$a_ref)
      for (t in setdiff(main_levels(), input$a_ref)) for (k in c("profile", "any")) new[[length(new) + 1]] <- model_contrast(k, sp, t, input$a_ref)
      for (l in c(input$a_ref, setdiff(main_levels(), input$a_ref))) new[[length(new) + 1]] <- model_contrast("time", sp, level = l)
    } else new[[1]] <- model_contrast("time", sp)
    if (length(new)) add_model_contrasts(do.call(rbind, new))
  })

  observeEvent(input$a_clear_cmp, set_contrasts(if (design() == "groups") empty_contrasts() else empty_model_contrasts()))

  observeEvent(input$a_remove_cmp, {
    rows <- input$a_cmp_table_rows_selected
    if (!length(rows)) { showNotification("Select comparisons in the table first.", type = "warning"); return() }
    set_contrasts(cur_contrasts()[-rows, , drop = FALSE])
  })

  output$a_cmp_table <- DT::renderDT({
    df <- cur_contrasts()
    if (design() == "groups") colnames(df) <- c("Name", "Variable", "Reference", "Target") else {
      sp <- model_spec()
      df <- data.frame(Name = df$id, Question = vapply(seq_len(nrow(df)), function(i) contrast_question(df[i, ], sp), ""),
                       stringsAsFactors = FALSE)
    }
    DT::datatable(df, rownames = FALSE, selection = "multiple",
                  options = list(dom = "t", pageLength = 100, ordering = FALSE, scrollX = TRUE,
                                 language = list(emptyTable = "No comparisons yet.")))
  })

  checks <- reactive({
    req(av$sheet)
    ck <- if (is.null(model_spec())) validate_design(av$sheet, included(), input$a_main, covars(), av$types, av$contrasts) else
      validate_model_design(model_sheet(), included(), model_spec(), model_types(), cur_contrasts())
    ck$errors <- c(ck$errors, engine_design_errors(input$a_engine %||% "deseq2", covars(), model_types(),
                                                   analysis_options()),
                   if (is.null(model_spec())) custom_contrast_errors(input$a_engine %||% "deseq2", av$contrasts, analysis_options()))
    if (identical(level(), "dtu")) {
      e <- input$a_engine %||% "edger_dtu"
      if (!is_dtu_engine(e)) ck$errors <- c(ck$errors, "Choose a transcript-usage method.")
      if (!is.null(av$counts) && is.null(av$gtf_path) &&
          all(is.na(merge_tx2gene(rownames(av$counts), av$tx_file, av$tx_counts, av$tx_gtf)$gene_id)))
        ck$errors <- c(ck$errors, "Transcript usage needs a transcript-to-gene map: load a GTF or a tx2gene table.")
      if (is_dtu_engine(e)) {
        len <- lengths_for_explorer()
        rc <- dtu_resolve_counts(e, input$a_dtu_counts %||% "auto", !is.null(dim(len)), !is.null(av$overdisp))
        if (!is.null(rc$note)) ck$warnings <- c(ck$warnings, rc$note)
      }
    }
    if (identical(level(), "transcript")) {
      e <- input$a_engine %||% "deseq2"
      if (e == "ebseq" && identical(input$a_ebseq_ng, "file") && is.null(av$ngvec))
        ck$errors <- c(ck$errors, "EBSeq: choose the Ng vector file, or use 'Isoforms per gene'.")
      if (e %in% c("edger", "limma") && isTRUE(input$a_divide_od) && is.null(av$overdisp))
        ck$warnings <- c(ck$warnings, paste(
          "No quantification resamples are loaded, so transcript counts will be used without dividing out",
          "read-to-transcript ambiguity. Read the Salmon / kallisto folders (quantified with Gibbs or bootstrap samples) to add them."))
      if (!is.null(av$counts) && is.null(av$tx_file) && is.null(av$tx_counts) && is.null(av$tx_gtf) && is.null(av$gtf_path))
        ck$warnings <- c(ck$warnings, "No transcript-to-gene map: load a GTF or a tx2gene table for gene symbols, EBSeq isoform groups and stage-wise testing.")
    }
    ck
  })

  analysis_options <- reactive({
    o <- de_default_options()
    o$feature_level <- level()
    o$divide_overdispersion <- isTRUE(input$a_divide_od %||% TRUE)
    o$ebseq_ng <- input$a_ebseq_ng %||% o$ebseq_ng
    o$ebseq_trunthre <- input$a_ebseq_trunthre %||% o$ebseq_trunthre
    o$stager <- isTRUE(input$a_stager %||% TRUE)
    o$stager_alpha <- input$a_stager_alpha %||% o$stager_alpha
    o$dtu_counts <- input$a_dtu_counts %||% o$dtu_counts
    o$dtu_filter <- input$a_dtu_filter %||% o$dtu_filter
    o$dtu_min_gene_expr <- input$a_dtu_min_gene %||% o$dtu_min_gene_expr
    o$dtu_min_feature_expr <- input$a_dtu_min_tx %||% o$dtu_min_feature_expr
    o$dtu_min_feature_prop <- input$a_dtu_min_prop %||% o$dtu_min_feature_prop
    o$dtu_gene_test <- input$a_dtu_gene_test %||% o$dtu_gene_test
    o$dtu_robust <- !isFALSE(input$a_dtu_robust)
    o$drimseq_sd_filter <- input$a_drimseq_sd %||% o$drimseq_sd_filter
    o$saturn_pvalues <- input$a_saturn_p %||% o$saturn_pvalues
    o$min_abundance <- input$a_min_abundance %||% o$min_abundance
    o$use_cpm <- isTRUE(input$a_use_cpm)
    o$filter_mode <- input$a_filter_mode %||% o$filter_mode
    o$min_samples <- input$a_min_samples %||% o$min_samples
    o$min_proportion <- input$a_min_proportion %||% o$min_proportion
    o$fit_type <- input$a_fit_type %||% o$fit_type
    o$alpha <- input$a_alpha %||% o$alpha
    o$lfc_threshold <- input$a_lfc_threshold %||% o$lfc_threshold
    o$independent_filtering <- isTRUE(input$a_indep)
    o$cooks_cutoff <- isTRUE(input$a_cooks)
    o$transform <- input$a_transform %||% o$transform
    o$blind <- isTRUE(input$a_blind)
    o$norm_method <- input$a_norm_method %||% o$norm_method
    o$limma_voom <- input$a_limma_voom %||% o$limma_voom
    o$limma_trend <- isTRUE(input$a_limma_trend)
    o$limma_robust <- isTRUE(input$a_limma_robust)
    o$limma_block <- input$a_limma_block %||% "(none)"
    o$limma_lfc <- input$a_limma_lfc %||% 0
    o$edger_test <- input$a_edger_test %||% o$edger_test
    o$edger_robust <- !isFALSE(input$a_edger_robust)
    o$edger_lfc <- input$a_edger_lfc %||% 0
    o$ebseq_maxround <- input$a_ebseq_maxround %||% o$ebseq_maxround
    o$deseq2_test <- input$a_deseq2_test %||% o$deseq2_test
    o$shrink <- input$a_shrink %||% o$shrink
    o$length_offset <- isTRUE(input$a_length_offset)
    o$design_type <- design()
    o$modifier <- if (design() == "interaction") modifier() else ""
    o$time_var <- if (design() == "timecourse") time_var() else ""
    o$spline_df <- suppressWarnings(as.integer(input$a_spline_df %||% o$spline_df))
    o
  })

  # One button sets every control to the recommended DESeq2 settings.
  observeEvent(input$a_recommended, {
    if (identical(level(), "dtu")) {
      updateSelectInput(session, "a_engine", selected = "edger_dtu")
      updateSelectInput(session, "a_dtu_counts", selected = "auto")
      updateSelectInput(session, "a_dtu_filter", selected = "auto")
      updateRadioButtons(session, "a_dtu_gene_test", selected = "simes")
      updateCheckboxInput(session, "a_dtu_robust", value = TRUE)
      updateCheckboxInput(session, "a_stager", value = TRUE)
      updateNumericInput(session, "a_stager_alpha", value = 0.05)
      showNotification(paste0("Recommended transcript-usage settings applied (edgeR diffSplice, Baldoni et al. 2025)",
                              if (is.null(av$overdisp)) "; read the Salmon / kallisto folders with resamples to divide the counts" else "",
                              "."), type = "message", duration = 10)
      return()
    }
    o <- recommended_options()
    updateSelectInput(session, "a_engine", selected = "deseq2")
    updateNumericInput(session, "a_min_abundance", value = o$min_abundance)
    updateCheckboxInput(session, "a_use_cpm", value = o$use_cpm)
    updateRadioButtons(session, "a_filter_mode", selected = o$filter_mode)
    updateNumericInput(session, "a_min_samples", value = o$min_samples)
    updateSelectInput(session, "a_fit_type", selected = o$fit_type)
    updateNumericInput(session, "a_alpha", value = o$alpha)
    updateNumericInput(session, "a_lfc_threshold", value = o$lfc_threshold)
    updateCheckboxInput(session, "a_indep", value = o$independent_filtering)
    updateCheckboxInput(session, "a_cooks", value = o$cooks_cutoff)
    updateRadioButtons(session, "a_deseq2_test", selected = o$deseq2_test)
    shrink <- if (has_pkg("ashr")) "ashr" else "normal"
    updateSelectInput(session, "a_shrink", selected = shrink)
    len <- lengths_for_explorer()
    updateCheckboxInput(session, "a_length_offset", value = !is.null(dim(len)))
    updateRadioButtons(session, "a_transform", selected = o$transform)
    updateCheckboxInput(session, "a_blind", value = o$blind)
    showNotification(paste0("Recommended DESeq2 settings applied",
      if (shrink != "ashr") " (normal shrinkage; install.packages(\"ashr\") for ashr)" else "",
      if (is.null(dim(len))) "; gene-length offsets are off because no sample-specific lengths are loaded" else "",
      "."), type = "message", duration = 10)
  })

  output$a_shrink_note <- renderUI({
    sh <- input$a_shrink %||% "none"
    if (!sh %in% c("apeglm", "ashr") || has_pkg(sh)) return(NULL)
    div(class = "note-warn", strong("Not installed. Run:"),
        tags$pre(if (sh == "apeglm") 'BiocManager::install("apeglm")' else 'install.packages("ashr")'))
  })

  output$a_offset_note <- renderUI({
    len <- lengths_for_explorer()
    msg <- if (is.null(len)) "No gene lengths loaded: load a lengths file such as rsem.merged.gene_lengths.tsv." else
      if (is.null(dim(len))) "The loaded lengths are one per gene (from a GTF); offsets need sample-specific lengths (RSEM / Salmon) and would have no effect." else
      if (tx_level()) sprintf("Effective lengths loaded for %s transcripts.", format(nrow(len), big.mark = ",")) else
      sprintf("Sample-specific lengths loaded (%s genes). Corrects for differences in transcript usage between samples.",
              format(nrow(len), big.mark = ","))
    if (!isTRUE(input$a_length_offset) && !is.null(dim(len))) return(helpText(style = "font-size:.82em", msg))
    if (!isTRUE(input$a_length_offset)) return(NULL)
    div(class = if (is.null(dim(len))) "note-warn" else "note-ok", style = "font-size:.82em", msg)
  })

  # limma's random block is chosen among the ticked factor covariates.
  observe({
    cv <- input$a_covars %||% character(0)
    f <- cv[vapply(cv, function(x) identical(av$types[[x]], "factor"), logical(1))]
    sel <- isolate(input$a_limma_block)
    updateSelectInput(session, "a_limma_block", choices = c("(none)", f),
                      selected = if (!is.null(sel) && sel %in% f) sel else "(none)")
  })

  output$a_checks <- renderUI({
    if (is.null(av$sheet)) return(NULL)
    ck <- checks()
    parts <- list()
    if (length(ck$errors)) parts[[1]] <- div(class = "note-err", strong("Fix before running: "),
      tags$ul(lapply(ck$errors, tags$li)))
    if (length(ck$warnings)) parts[[length(parts) + 1]] <- div(class = "note-warn",
      tags$ul(lapply(ck$warnings, tags$li)))
    if (!length(ck$errors) && identical(level(), "dtu")) {
      e <- input$a_engine %||% "edger_dtu"
      parts[[length(parts) + 1]] <- div(class = "note-ok", sprintf(
        "Design OK: %d samples, %d comparison(s). %s filters the transcripts when it runs (%s).",
        length(included()), nrow(cur_contrasts()), engine_label(e),
        if (identical(dtu_resolve_filter(e, input$a_dtu_filter %||% "auto"), "drimseq")) "DRIMSeq dmFilter" else "edgeR filterByExpr"))
    } else if (!length(ck$errors)) {
      o <- analysis_options()
      sp <- model_spec()
      cd <- design_coldata(model_sheet(), included(), unique(c(main_var(), sp$modifier, sp$time)), model_types())
      flt <- tryCatch(filter_counts(round(av$counts[, cd$sample, drop = FALSE]), o$min_abundance,
                                    o$filter_mode, o$min_samples, o$min_proportion,
                                    group = if (is.null(sp)) cd[[input$a_main]] else design_cells(cd, sp), use_cpm = o$use_cpm),
                      error = function(e) NULL)
      parts[[length(parts) + 1]] <- div(class = "note-ok", sprintf(
        "Design OK: %d samples, %d comparison(s).%s", length(included()), nrow(cur_contrasts()),
        if (is.null(flt)) "" else sprintf(" Filtering keeps %s of %s %s (%s).",
          format(sum(flt$keep), big.mark = ","), format(length(flt$keep), big.mark = ","), if (tx_level()) "transcripts" else "genes", flt$description)))
    }
    tagList(parts)
  })

  # ---- 4. run -------------------------------------------------------------------

  output$a_ready <- renderText(if (is.null(av$sheet) || length(checks()$errors)) "no" else "yes")
  outputOptions(output, "a_ready", suspendWhenHidden = FALSE)

  observeEvent(list(input$a_run, input$a_run2), {
    if (!isTRUE((input$a_run %||% 0) + (input$a_run2 %||% 0) > 0)) return()
    if (is.null(av$counts)) { showNotification("Load a count matrix first.", type = "warning"); return() }
    ck <- checks()
    if (length(ck$errors)) {
      showNotification("The design has problems; see step 3.", type = "error", duration = 10); return()
    }
    engine <- input$a_engine %||% "deseq2"
    res <- withProgress(message = paste("Running", engine_label(engine)), value = 0, {
      tryCatch(run_de_analysis(av$counts, model_sheet(), included(), main_var(),
                               covars(), model_types(), cur_contrasts(),
                               engine, analysis_options(),
                               progress = function(f, d) setProgress(value = f, detail = d),
                               lengths = if (isTRUE(input$a_length_offset) || identical(level(), "dtu")) lengths_for_explorer() else NULL,
                               transcripts = if (tx_level()) transcript_inputs() else NULL),
               error = function(e) e)
    })
    if (inherits(res, "error")) {
      showNotification(paste("The analysis failed:", conditionMessage(res)), type = "error", duration = 20)
      return()
    }
    if (identical(res$level, "gene") && identical(av$quant_as, "gene")) res$notes <- c(av$quant_genes, res$notes)
    res$explorer <- list(counts_ann = av$counts_ann, lengths = lengths_for_explorer())   # the counts can change after the run
    av$result <- res
    ids <- names(res$results)
    updateSelectInput(session, "a_explore_cmp", choices = ids, selected = ids[1])
    explore_comparison(ids[1])
    showNotification(sprintf("%s finished: %d comparison(s). '%s' is now loaded in the Explorer tabs.",
                             res$engine, length(ids), ids[1]), type = "message", duration = 10)
    if (length(res$warnings)) showNotification(sprintf("Check %s before you use the results: see section 4.",
      if (length(res$warnings) == 1) "one point" else sprintf("%d points", length(res$warnings))), type = "warning", duration = 15)
  })

  #' Load one comparison into the Explorer.
  explore_comparison <- function(id) {
    res <- av$result; req(res, id %in% names(res$results))
    df <- res$results[[id]]
    std <- standardise_de_table(df)
    tx <- isTRUE(res$level %in% c("transcript", "dtu"))
    ann <- if (tx) NULL else gene_annotation()
    fill <- apply_gene_annotation(std$data, ann)
    if (tx) {
      # transcripts are labelled by transcript name (IFIT1-201), else "symbol (transcript id)"
      d <- fill$data
      lab <- ifelse(!is.na(d$transcript_name) & nzchar(d$transcript_name), d$transcript_name,
             ifelse(!is.na(d$gene_name) & nzchar(d$gene_name), paste0(d$gene_name, " (", d$gene_id, ")"), d$gene_id))
      d$display_gene <- lab
      fill$data <- d
      ann <- data.frame(gene_id = d$gene_id, gene_name = lab, stringsAsFactors = FALSE)
    }
    samples <- res$coldata$sample

    meta <- res$sheet
    meta[] <- lapply(meta, as.character)
    cr <- res$contrasts[res$contrasts$id == id, ]
    groups <- if (is_custom_contrast(cr)) NULL else c(cr$reference, cr$target)
    if (is.null(res$spec)) {
      if (res$main != "condition") meta$condition <- meta[[res$main]]
    } else {
      # groups for the figures: every combination of the two factors, or of group and time
      cells <- as.character(design_cells(res$coldata, res$spec))[match(meta$sample, res$coldata$sample)]
      meta[[if (res$main == "condition") "design_group" else "condition"]] <- cells
      groups <- if (res$spec$type == "interaction") paste(groups, cr$level, sep = " / ") else NULL
    }
    rownames(meta) <- NULL

    rv$de <- fill$data; rv$de_raw <- df
    rv$de_notes <- c(std$notes, res$notes)
    rv$de_pipeline <- sprintf("%s (run in DEGexplorer)", res$engine_label %||% res$engine)
    rv$de_info <- list(pipeline = res$engine, flavour = "all genes",
                       annotated = !is.null(ann), filtered = FALSE,
                       label = rv$de_pipeline, notes = character(0))
    rv$gene_ann <- ann
    rv$universe_ids <- NULL   # the table holds every tested gene
    same <- identical(rownames(av$counts), rownames(res$input_counts))   # not after a switch between genes and transcripts
    rv$counts <- res$input_counts[, samples, drop = FALSE]; rv$counts_ann <- if (same) av$counts_ann else res$explorer$counts_ann
    rv$lengths <- if (same) lengths_for_explorer() else res$explorer$lengths; rv$norm_supplied <- res$transformed
    rv$meta <- meta; rv$loaded <- TRUE
    rv$source_label <- sprintf("Analysis tab: %s, %s (%s)", res$engine, id, res$formula)
    rv$messages <- list(type = "ok", text = sprintf(
      "Loaded comparison %s from the Analysis tab: %s %s tested; %s matrix loaded for PCA and heatmaps.",
      id, format(nrow(df), big.mark = ","), if (tx) "transcripts" else "genes", res$transform_label))
    reset_enrichment(res$run_at)
    rv$spec <- res$spec; rv$run_results <- res$results; rv$cmp_groups <- groups; rv$run <- res; rv$run_cmp <- id
    rv$norm_label <- paste(res$transform_label, "values from the analysis")
    rv$cmp_label <- if (is.null(res$spec)) paste0(comparison_label(cr), if (isTRUE(res$level == "dtu")) ", transcript usage" else "") else
      contrast_question(cr, res$spec)
    rv$lfc_label <- if (isTRUE(res$level == "dtu")) "log2 change in transcript usage" else if (is.null(res$spec) || cr$kind == "within") NULL else
      if (cr$kind == "interaction") "Difference in log2 fold change" else "Largest fitted log2 change"
    av$explored <- id
  }

  # Sidebar switch between the comparisons of the last run, available on every tab.
  output$cmp_switch_ui <- renderUI({
    res <- av$result
    if (is.null(res) || !startsWith(rv$source_label %||% "", "Analysis tab") || length(res$results) < 2) return(NULL)
    selectInput("cmp_switch", "Comparison shown", choices = names(res$results), selected = av$explored)
  })
  observeEvent(input$cmp_switch, {
    if (!is.null(av$result) && !identical(input$cmp_switch, av$explored) && input$cmp_switch %in% names(av$result$results)) {
      explore_comparison(input$cmp_switch)
      updateSelectInput(session, "a_explore_cmp", selected = input$cmp_switch)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$a_explore, {
    req(input$a_explore_cmp)
    explore_comparison(input$a_explore_cmp)
    showNotification(sprintf("'%s' is now loaded in the Explorer tabs.", input$a_explore_cmp),
                     type = "message")
  })

  output$a_result_note <- renderUI({
    res <- av$result
    if (is.null(res)) return(div(class = "note-warn", "No analysis run yet."))
    tagList(if (length(res$warnings)) div(class = "note-warn", strong("Check these results"),
        tags$ul(style = "margin:6px 0 0 0", lapply(res$warnings, tags$li))),
      div(class = "note-ok",
      sprintf("%s (%s), run %s. Model %s. Filter: %s; %s of %s %s tested. %s matrix for PCA and heatmaps.",
              res$engine_label %||% res$engine,
              paste(names(res$versions), res$versions, collapse = ", "), res$run_at, res$formula, res$filter,
              format(length(res$kept), big.mark = ","), format(res$n_input, big.mark = ","),
              if (isTRUE(res$level %in% c("transcript", "dtu"))) "transcripts" else "genes",
              res$transform_label),
      if (!is.null(av$explored)) div(strong("In the Explorer now: "), av$explored),
      if (!is.null(known <- spikein_check(res, av$truth, input$padj_cutoff %||% 0.05))) div(strong("Accuracy: "), known),
      if (length(res$notes)) tags$ul(style = "margin:6px 0 0 0", lapply(res$notes, tags$li))))
  })

  output$a_result_table <- DT::renderDT({
    res <- av$result; req(res)
    p <- input$padj_cutoff %||% 0.05; l <- input$lfc_cutoff %||% 1
    tab <- do.call(rbind, lapply(names(res$results), function(id) {
      n <- de_result_counts(res$results[[id]], p, l)
      cr <- res$contrasts[res$contrasts$id == id, ]
      out <- data.frame(Comparison = id, Target = cr$target, Reference = cr$reference,
                        Tested = n[["tested"]], Up = n[["up"]], Down = n[["down"]],
                        stringsAsFactors = FALSE)
      if (!is.null(res$spec)) out <- cbind(Comparison = id, Question = contrast_question(cr, res$spec), out[, -(1:3)])
      if (identical(res$level, "dtu")) out$`Genes with DTU` <- dtu_gene_count(res$results[[id]], p)
      out
    }))
    DT::datatable(tab, rownames = FALSE, selection = "none",
                  caption = if (identical(res$level, "dtu"))
                    sprintf("Transcripts whose share of their gene rises (Up) or falls (Down) at adjusted p \u2264 %g and |log2 FC| \u2265 %g; genes at gene-level FDR \u2264 %g.", p, l, p)
                  else sprintf("Counts at adjusted p \u2264 %g and |log2 FC| \u2265 %g (sidebar thresholds).", p, l),
                  options = list(dom = "t", pageLength = 100, ordering = FALSE, scrollX = TRUE))
  })

  output$a_dl_result <- downloadHandler(
    filename = function() de_result_filename(input$a_explore_cmp %||% "results", result_file_tag(av$result)),
    content = function(file) {
      res <- av$result; req(res, input$a_explore_cmp)
      df <- de_result_for_export(res, input$a_explore_cmp, gene_annotation())
      utils::write.table(df, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    })

  output$a_dl_sig <- downloadHandler(
    filename = function() sub("\\.results\\.tsv$", ".significant.tsv",
                              de_result_filename(input$a_explore_cmp %||% "results", result_file_tag(av$result))),
    content = function(file) {
      res <- av$result; req(res, input$a_explore_cmp)
      df <- res$results[[input$a_explore_cmp]]
      p <- input$padj_cutoff %||% 0.05; l <- input$lfc_cutoff %||% 1
      df <- df[!is.na(df$padj) & df$padj <= p & !is.na(df$log2FoldChange) & abs(df$log2FoldChange) >= l, , drop = FALSE]
      df$direction <- ifelse(df$log2FoldChange > 0, "Up", "Down")
      df <- de_result_for_export(res, input$a_explore_cmp, gene_annotation(), df = df)
      utils::write.table(df, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    })

  # ---- run record, script and bundle ------------------------------------------------

  record_lines <- reactive({
    res <- av$result; req(res)
    de_run_record(res, input$padj_cutoff %||% 0.05, input$lfc_cutoff %||% 1, av$source)
  })
  output$a_record <- renderUI({
    if (is.null(av$result)) return(helpText("Run an analysis first."))
    div(style = "font-size:.88em;max-height:480px;overflow:auto;border:1px solid #e3e7ea;padding:8px 12px;border-radius:4px",
        shiny::markdown(paste(record_lines(), collapse = "\n")))
  })
  output$a_dl_record <- downloadHandler(
    filename = function() stamp_name("DEGexplorer_run_record", "md"),
    content = function(file) writeLines(record_lines(), file))
  output$a_dl_script <- downloadHandler(
    filename = function() "reproduce.R",
    content = function(file) { res <- av$result; req(res); writeLines(de_reproduce_script(res), file) })
  output$a_dl_bundle <- downloadHandler(
    filename = function() stamp_name(paste0("DEGexplorer_", result_file_tag(av$result)), "zip"),
    content = function(file) {
      res <- av$result; req(res)
      withProgress(message = "Building the export bundle", value = 0.3, {
        r <- tryCatch(write_de_bundle(res, file, input$padj_cutoff %||% 0.05, input$lfc_cutoff %||% 1,
                                      annotation = gene_annotation(), source = av$source),
                      error = function(e) e)
      })
      if (inherits(r, "error")) showNotification(paste("Could not build the bundle:", conditionMessage(r)),
                                                 type = "error", duration = 15)
    })

  # ---- 5. quality control ---------------------------------------------------------

  QC_HINTS <- c(
    library = "Very unequal library sizes are handled by normalisation, but a sample with far fewer reads or detected genes than the rest deserves a look.",
    distribution = "After normalisation the boxes should line up; a sample that stays shifted may be a technical outlier.",
    pca = "Samples should group by the condition you compare. If they group by donor or batch instead, add that variable as a covariate.",
    distance = "Replicates of a group should sit close together (small distances, joined early in the tree).",
    dispersion = "Gene-wise estimates (grey) should scatter around the red trend and fall with expression; blue points are the values used for testing.",
    pvalues = "Expect a flat background with a peak at 0. A peak at 1 or a hump in the middle suggests a mis-specified model or outliers.")
  QC_HINTS_ENGINE <- list(
    limma = c(dispersion = "voom: the square-root standard deviation should fall smoothly with expression along the red trend; the weights used in testing come from this trend."),
    edgeR = c(dispersion = "Biological coefficient of variation per gene (grey) around the trend (red) and the common value (blue line); a BCV of 0.1-0.4 is typical for replicate cell lines or mice, higher for human donors."),
    EBSeq = c(dispersion = "EBSeq fits no dispersion trend to show.",
              pvalues = "PPDE per gene: most genes sit near 0, differentially expressed ones near 1. Genes right of the dashed line (0.95) are called at FDR 5%."),
    `edgeR diffSplice` = c(dispersion = "Quasi-likelihood dispersions per transcript (quarter-root): raw (grey), squeezed (blue) and the trend (red), as edgeR's plotQLDisp draws them."),
    `limma diffSplice` = c(dispersion = "voomLmFit: the square-root standard deviation should fall smoothly with expression along the red trend."),
    DEXSeq = c(dispersion = "DEXSeq dispersions per transcript (first comparison): gene-wise estimates (grey) around the fitted trend (red); blue are the values used."),
    DRIMSeq = c(dispersion = "DRIMSeq precision per gene (first comparison) against mean gene expression; the red line is the common precision. Higher precision = less variable transcript shares."),
    satuRn = c(dispersion = "satuRn shrinks its quasi-binomial dispersions internally and has no plot to show here."))

  observe({
    res <- av$result; req(res)
    vars <- setdiff(colnames(qc_sample_table(res)), "sample")
    updateSelectInput(session, "a_qc_colour", choices = vars, selected = res$main)
    updateSelectInput(session, "a_qc_shape", choices = c("(none)", vars),
                      selected = if (length(res$covariates)) res$covariates[1] else "(none)")
    ids <- names(res$results)
    updateSelectizeInput(session, "a_qc_cmps", choices = ids, selected = ids)
  })

  output$a_qc_note <- renderUI({
    if (is.null(av$result)) return(div(class = "note-warn", "Run an analysis to see its quality-control plots."))
    w <- input$a_qc_which %||% "library"
    h <- QC_HINTS_ENGINE[[av$result$engine]][w]
    div(style = "font-size:.9em;color:#42525f;margin-bottom:6px",
        if (!is.null(h) && !is.na(h)) h else QC_HINTS[[w]])
  })

  qc_obj <- reactive({
    res <- av$result; req(res, input$a_qc_which)
    shp <- input$a_qc_shape
    build_qc_figure(input$a_qc_which, res,
                    colour_by = input$a_qc_colour %||% res$main,
                    shape_by = if (is.null(shp) || identical(shp, "(none)")) NULL else shp,
                    ntop = input$a_qc_ntop %||% 500,
                    annotate_by = unique(c(input$a_qc_colour %||% res$main, res$covariates)),
                    ids = input$a_qc_cmps)
  })

  output$a_qc_plot <- renderPlot({
    o <- qc_obj()
    if (inherits(o, "pheatmap")) { grid::grid.newpage(); grid::grid.draw(o$gtable) } else print(o)
  })

  register_figure(output, "a_qc_dl", qc_obj, function() paste0("qc_", input$a_qc_which %||% "plot"), session,
                  function() input$a_qc_w, function() input$a_qc_h, function() input$a_qc_dpi)

  output$a_qc_table <- DT::renderDT({
    res <- av$result; req(res)
    DT::datatable(qc_sample_summary(res), rownames = FALSE, selection = "none",
                  options = list(dom = "t", pageLength = 200, scrollX = TRUE))
  })

  # ---- transcript usage plot (DTU runs) ------------------------------------------

  output$a_usage_ui <- renderUI({
    res <- av$result
    if (is.null(res) || !identical(res$level, "dtu")) return(NULL)
    tagList(
      h5("Isoform switches"),
      helpText("Genes where one transcript takes over from another: the gene has DTU at the sidebar's adjusted p, one transcript gains and another loses at least this much of the gene's expression, and at least one of the two is significant. Click a row to see the gene below."),
      fluidRow(
        column(3, numericInput("a_switch_min", "Smallest change in share", 0.1, min = 0.02, max = 0.9, step = 0.05)),
        column(3, checkboxInput("a_switch_main", "Only genes whose main transcript changes", FALSE)),
        column(6, uiOutput("a_switch_note"))),
      DT::DTOutput("a_switch_table"),
      fluidRow(column(4, downloadButton("a_switch_csv", "Isoform switches (CSV)", class = "btn-block"))),
      tags$details(tags$summary(tags$strong("Plot of all transcripts")),
        plotOutput("a_switch_plot", height = "480px"), figure_buttons("a_switch_dl")),
      h5("Transcript usage of one gene"),
      fluidRow(
        column(5, selectizeInput("a_usage_gene", "Gene (most significant first)", choices = NULL)),
        column(7, helpText(style = "margin-top:26px",
          "Each point is one sample's share of the gene's counts carried by that transcript; bars are group means. * marks transcripts significant at the sidebar's adjusted p."))),
      plotOutput("a_usage_plot", height = "460px"),
      fluidRow(
        column(2, numericInput("a_usage_w", "Width (in)", 8, min = 2, max = 30, step = 0.5)),
        column(2, numericInput("a_usage_h", "Height (in)", 5, min = 2, max = 30, step = 0.5)),
        column(2, numericInput("a_usage_dpi", "DPI", 300, min = 72, max = 1200, step = 1)),
        column(6, br(), figure_buttons("a_usage_dl"))))
  })
  observe({
    res <- av$result; id <- input$a_explore_cmp
    req(res, usage_ready(), identical(res$level, "dtu"), id %in% names(res$results))
    ch <- dtu_gene_choices(res, id)
    updateSelectizeInput(session, "a_usage_gene", choices = ch, selected = if (length(ch)) ch[[1]] else NULL,
                         server = TRUE)
  })
  # These blocks appear only after a run. They are drawn even while hidden, and their gene
  # menus are filled once the browser has them; otherwise the first update would be lost.
  outputOptions(output, "a_usage_ui", suspendWhenHidden = FALSE)
  usage_ready <- reactiveVal(FALSE); profile_ready <- reactiveVal(FALSE)
  observeEvent(input$a_usage_w, usage_ready(TRUE))
  observeEvent(input$a_profile_w, profile_ready(TRUE))

  switches <- reactive({
    res <- av$result; id <- input$a_explore_cmp
    req(res, identical(res$level, "dtu"), id %in% names(res$results))
    s <- isoform_switches(res, id, input$padj_cutoff %||% 0.05, input$a_switch_min %||% 0.1)
    if (isTRUE(input$a_switch_main)) s <- s[s$main_changes, , drop = FALSE]
    s
  })
  output$a_switch_note <- renderUI({
    s <- switches()
    div(class = if (nrow(s)) "note-ok" else "note-warn", sprintf("%d gene(s) switch; in %d of them the main transcript changes. Biotypes come from the annotation; effects on the protein are not predicted.",
                                                                 nrow(s), sum(s$main_changes)))
  })
  output$a_switch_table <- DT::renderDT({
    s <- switches(); req(nrow(s) > 0)
    t <- isoform_switch_display(s, av$result, input$a_explore_cmp)
    DT::datatable(t, rownames = FALSE, selection = "single", options = list(pageLength = 8, scrollX = TRUE, columnDefs = list(p_value_columns(t))))
  })
  observeEvent(input$a_switch_table_rows_selected, {
    g <- switches()$gene_id[input$a_switch_table_rows_selected]
    ch <- dtu_gene_choices(av$result, input$a_explore_cmp)
    if (length(g) && !is.na(g)) updateSelectizeInput(session, "a_usage_gene", choices = ch, selected = g, server = TRUE)
  })
  output$a_switch_csv <- downloadHandler(
    filename = function() paste0(input$a_explore_cmp, ".isoform_switches.csv"),
    content = function(file) utils::write.csv(switches(), file, row.names = FALSE))
  switch_obj <- reactive({ req(av$result, identical(av$result$level, "dtu"), input$a_explore_cmp)
    make_switch_plot(av$result, input$a_explore_cmp, input$padj_cutoff %||% 0.05, input$a_switch_min %||% 0.1) })
  output$a_switch_plot <- renderPlot(print(switch_obj()))
  register_figure(output, "a_switch_dl", switch_obj, "isoform_switches", session, function() 8, function() 6, function() 300)

  usage_obj <- reactive({
    res <- av$result; req(res, identical(res$level, "dtu"), input$a_usage_gene, input$a_explore_cmp)
    dtu_usage_plot(res, input$a_explore_cmp, input$a_usage_gene, padj_cutoff = input$padj_cutoff %||% 0.05)
  })
  output$a_usage_plot <- renderPlot(print(usage_obj()))
  register_figure(output, "a_usage_dl", usage_obj, function() paste0("usage_", input$a_usage_gene %||% "gene"), session,
                  function() input$a_usage_w, function() input$a_usage_h, function() input$a_usage_dpi)

  # ---- expression profiles for interaction and time-course runs --------------------------

  output$a_profile_ui <- renderUI({
    res <- av$result
    if (is.null(res) || is.null(res$spec)) return(NULL)
    tagList(
      h5(if (res$spec$type == "interaction") "Expression in each combination" else "Expression over time"),
      fluidRow(
        column(6, selectizeInput("a_profile_genes", "Genes (most significant first)", choices = NULL, multiple = TRUE,
                                 options = list(maxItems = 16), width = "100%")),
        column(6, helpText(style = "margin-top:26px", if (res$spec$type == "interaction")
          "Points are samples and lines join group means. Lines that are not parallel show an effect that differs between the groups." else
          "Points are samples and lines join the means of the time points."))),
      plotOutput("a_profile_plot", height = "480px"),
      fluidRow(
        column(2, numericInput("a_profile_w", "Width (in)", 9, min = 2, max = 30, step = 0.5)),
        column(2, numericInput("a_profile_h", "Height (in)", 6, min = 2, max = 30, step = 0.5)),
        column(2, numericInput("a_profile_dpi", "DPI", 300, min = 72, max = 1200, step = 1)),
        column(6, br(), figure_buttons("a_profile_dl"))))
  })
  outputOptions(output, "a_profile_ui", suspendWhenHidden = FALSE)
  profile_labels <- reactive({
    res <- av$result; req(res)
    ann <- if (isTRUE(res$level == "transcript")) NULL else gene_annotation()
    ids <- res$kept
    lab <- if (is.null(ann)) ids else { s <- ann$gene_name[annotation_match(ids, ann$gene_id)]; ifelse(is.na(s) | !nzchar(s), ids, s) }
    stats::setNames(lab, ids)
  })
  observe({
    res <- av$result; id <- input$a_explore_cmp
    req(res, profile_ready(), !is.null(res$spec), id %in% names(res$results))
    g <- res$results[[id]]$gene_id
    lab <- profile_labels()[g]
    updateSelectizeInput(session, "a_profile_genes", server = TRUE, selected = utils::head(g, 4),
                         choices = stats::setNames(g, ifelse(lab == g, g, paste0(lab, " (", g, ")"))))
  })
  profile_obj <- reactive({
    res <- av$result; req(res, !is.null(res$spec), input$a_profile_genes)
    design_profile_plot(res, input$a_profile_genes, profile_labels())
  })
  output$a_profile_plot <- renderPlot(print(profile_obj()))
  register_figure(output, "a_profile_dl", profile_obj, "expression_profile", session,
                  function() input$a_profile_w, function() input$a_profile_h, function() input$a_profile_dpi)

  # Returned for tests; the app ignores it.
  invisible(list(av = av, checks = checks, pending_covars = pending_covars, pending_design = pending_design,
                 cur_contrasts = cur_contrasts, model_spec = model_spec))
}
