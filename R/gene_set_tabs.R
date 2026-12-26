# =============================================================================
# gene_set_tabs.R -- the GSEA and Clusters tabs (interface and server logic)
#
# The methods are in R/gsea.R and R/clusters.R. Finished gene sets are placed in
# rv$gsea_sets and rv$cluster_sets, so every "Genes from a gene set" picker and
# the over-representation tab can use them.
# =============================================================================

# ---- batch controls, shared by PCA, Heatmap and Clusters ----------------------------------

batch_controls <- function(p) {
  b <- paste0(p, "_batch")
  tagList(
    selectInput(b, "Remove a batch effect (figure only)", choices = c("(none)" = "")),
    conditionalPanel(sprintf("input.%s != ''", b),
      radioButtons(paste0(p, "_batch_method"), NULL, choices = BATCH_METHODS),
      helpText(style = "font-size:.82em", "Differences between the groups (the condition column) are protected. The differential expression test never uses these values: add the batch as a covariate on the Analysis tab instead.")))
}

# ---- GSEA -----------------------------------------------------------------------------------

gsea_sidebar_ui <- function() {
  tagList(
    h4("Gene set enrichment (GSEA)", class = "section"),
    helpText("Ranks every tested gene by its change and asks whether a gene set gathers at the top or the bottom. No cutoff is needed."),
    selectInput("gs_database", "Gene sets", choices = database_choices()),
    selectInput("gs_rank", "Rank genes by", choices = GSEA_RANKS),
    fluidRow(
      column(6, numericInput("gs_min", "Smallest set", 10, min = 3, max = 200, step = 1)),
      column(6, numericInput("gs_max", "Largest set", 500, min = 50, max = 20000, step = 50))),
    p_adjust_control("gs"),
    actionButton("gs_run", "Run GSEA", class = "btn-primary btn-block"),
    helpText(style = "font-size:.82em", if (kegg_enabled()) "Hallmark and KEGG take seconds; GO biological process can take a minute." else "Hallmark takes seconds; GO biological process can take a minute or two."),
    tags$hr(),
    selectInput("gs_plot", "Figure", choices = GSEA_PLOTS),
    conditionalPanel("input.gs_plot == 'ridge'",
      radioButtons("gs_ridge_use", "Show", choices = c("log2 fold changes" = "lfc", "Ranking scores" = "score"), inline = TRUE),
      checkboxInput("gs_ridge_core", "Leading-edge genes only", FALSE)),
    conditionalPanel("input.gs_plot == 'pathway'", checkboxInput("gs_heat_core", "Leading-edge genes only", TRUE)),
    conditionalPanel("input.gs_plot == 'running' || input.gs_plot == 'pathway'",
      selectizeInput("gs_terms", "Gene sets to draw (up to 6)", choices = NULL, multiple = TRUE, options = list(maxItems = 6))),
    conditionalPanel("input.gs_plot != 'running' && input.gs_plot != 'pathway'",
      numericInput("gs_top", "Sets per direction", 10, min = 1, max = 40)),
    numericInput("gs_cutoff", "Adjusted p \u2264", 0.05, min = 0, max = 1, step = 0.01),
    checkboxInput("gs_independent", "Leave out sets that repeat a more significant one", TRUE),
    helpText(style = "font-size:.82em", "A set repeats another when at least half of its leading-edge genes are the same. The table always shows every set."),
    label_controls("gs", ""),
    style_controls("gs"),
    export_controls("gs", w = 9, h = 7),
    tags$strong("Tables"),
    fluidRow(column(6, downloadButton("gs_dl_csv", "CSV", class = "btn-block")),
             column(6, downloadButton("gs_dl_xlsx", "Excel", class = "btn-block"))),
    downloadButton("gs_dl_zip", "Results, inputs and R script (.zip)", class = "btn-block"))
}

gsea_tab_ui <- function() {
  tagList(uiOutput("gs_note"), uiOutput("gs_plot_ui"), hr(),
    h4("Gene sets"),
    helpText("NES above 0: the set's genes are mostly up-regulated in the target group; below 0: mostly down-regulated. The leading edge is the part of the set that drives the score. Click a row to draw its running score."),
    DT::DTOutput("gs_table"))
}

gsea_server <- function(input, output, session, rv, organism, register_export, collect_style, term_heatmap) {
  observeEvent(input$gs_run, {
    req(rv$de)
    miss <- gsea_missing_packages(input$gs_database, organism())
    if (length(miss)) { showNotification("Something is missing for this database; see the note at the top of the tab.", type = "error", duration = 10); return() }
    if (isTRUE(rv$de_info$filtered)) showNotification("This table lists only significant genes. GSEA needs the full results table, so the result will be misleading.", type = "warning", duration = 15)
    g <- withProgress(message = "Running GSEA", value = 0.3, detail = "reading gene sets and testing",
      tryCatch(run_gsea(rv$de, input$gs_database, input$gs_rank %||% "auto", input$gs_min %||% 10, input$gs_max %||% 500,
                        symbol_map = enrichment_symbol_map(rv$de), organism = organism(), custom = rv$gmt, p_adjust = input$gs_padj %||% "BH"), error = function(e) e))
    if (inherits(g, "error")) { showNotification(paste("GSEA failed:", conditionMessage(g)), type = "error", duration = 20); return() }
    g$source <- rv$source_label
    rv$gsea <- g
    sig <- g$table[g$table$p.adjust <= 0.25, , drop = FALSE]; if (!nrow(sig)) sig <- utils::head(g$table, 20)
    s <- strsplit(sig$geneID, "/", fixed = TRUE); names(s) <- sprintf("[GSEA leading edge] %s  (%s)", sig$Description, sig$ID)
    rv$gsea_sets <- enrichment_sets_to_rows(s, rv$de)
    t <- utils::head(g$table, 2000)
    updateSelectizeInput(session, "gs_terms", server = TRUE, selected = t$ID[1],
                         choices = stats::setNames(t$ID, sprintf("%s (NES %.2f)", t$Description, t$NES)))
    n <- sum(g$table$p.adjust <= (input$gs_cutoff %||% 0.05))
    showNotification(sprintf("GSEA finished: %d of %d gene sets at adjusted p \u2264 %g.", n, nrow(g$table), input$gs_cutoff %||% 0.05),
                     type = if (n) "message" else "warning")
  })

  output$gs_note <- renderUI({
    miss <- gsea_missing_packages(input$gs_database %||% "BP", organism())
    note <- if (length(miss)) div(class = "note-warn", if (all(startsWith(miss, "#"))) paste(sub("^# ", "", miss), collapse = " ") else
      tagList(strong("Not installed. Run:"), tags$pre(paste(miss, collapse = "\n"))))
    g <- rv$gsea
    if (is.null(g)) return(tagList(note, if (is.null(note)) div(class = "note-warn", "Choose gene sets in the sidebar and press ", strong("Run GSEA", .noWS = "outside"), ".")))
    n <- g$table$p.adjust <= (input$gs_cutoff %||% 0.05)
    tagList(note, div(class = "note-ok", sprintf("%s: %s genes ranked by %s; %s sets tested, %d up and %d down at adjusted p \u2264 %g. fgsea %s, seed %s.",
      database_label(g$database), format(g$n_ranked, big.mark = ","), g$rank_label, format(nrow(g$table), big.mark = ","),
      sum(n & g$table$NES > 0), sum(n & g$table$NES < 0), input$gs_cutoff %||% 0.05, g$settings$fgsea, g$settings$seed),
      tags$ul(style = "margin:6px 0 0 0", lapply(c(g$notes, paste("Database:", g$version)), tags$li))))
  })

  gs_heat <- function(id) {   # expression of one set's genes, leading edge or all
    g <- rv$gsea; i <- match(id, g$table$ID)
    ids <- if (isTRUE(input$gs_heat_core)) strsplit(g$table$geneID[i], "/", fixed = TRUE)[[1]] else unname(g$key_to_id[g$sets[[id]]])
    lb <- collect_labels(input, "gs"); term_heatmap(ids, axis_label(lb$title, g$table$Description[i]), collect_style(input, "gs"))
  }
  gs_obj <- reactive({
    build_gsea_figure(input$gs_plot %||% "dot", rv$gsea, rv$de, input$gs_terms, input$gs_top %||% 10, input$gs_cutoff %||% 0.05,
                      isTRUE(input$gs_independent), collect_style(input, "gs"), collect_labels(input, "gs"),
                      ridge_use = input$gs_ridge_use %||% "lfc", core_only = isTRUE(input$gs_ridge_core), heat = gs_heat)
  })
  output$gs_plot_ui <- renderUI({
    req(rv$gsea)
    n <- if (input$gs_plot %in% c("running")) 12 else if (input$gs_plot %in% c("upset", "emap", "cnet", "pathway")) 24 else 2 * (input$gs_top %||% 10)
    plotOutput("gs_figure", height = paste0(max(420, min(1400, 160 + 24 * n)), "px"))
  })
  output$gs_figure <- renderPlot({
    o <- tryCatch(gs_obj(), error = function(e) e)
    validate(need(!inherits(o, "error"), if (inherits(o, "error")) conditionMessage(o) else ""))
    draw_figure(o)
  })
  register_export("gs", gs_obj, "gsea")

  tab <- reactive({ req(rv$gsea); gsea_table(rv$gsea, enrichment_gene_view(rv$de)) })
  output$gs_table <- DT::renderDT({
    t <- tab(); t$independent <- NULL
    for (cl in c("enrichmentScore", "NES")) t[[cl]] <- round(t[[cl]], 3)
    t <- format_enrich_numbers(t)
    for (cl in c("geneName", "geneID")) t[[cl]] <- collapsible_gene_cell(t[[cl]])
    hd <- c(setSize = "Genes", enrichmentScore = "ES", pvalue = "P value", p.adjust = "adj. P", leading_edge = "Leading edge", geneName = "Leading-edge genes", geneID = "Ids")
    cn <- ifelse(colnames(t) %in% names(hd), hd[colnames(t)], colnames(t))
    gc <- which(colnames(t) %in% c("geneName", "geneID")) - 1L
    nw <- which(!colnames(t) %in% c("Description", "geneName", "geneID")) - 1L
    DT::datatable(t, escape = -(gc + 1L), rownames = FALSE, selection = "single", colnames = cn,
                  options = list(pageLength = 10, scrollX = TRUE, autoWidth = FALSE, columnDefs = list(
                    list(targets = as.list(gc), className = "gene-col", orderable = FALSE), list(targets = as.list(nw), className = "nowrap"),
                    list(targets = as.list(which(colnames(t) == "Description") - 1L), className = "desc-col"),
                    p_value_columns(t), list(targets = "_all", className = "dt-head-nowrap"))))
  })
  observeEvent(input$gs_table_rows_selected, {
    g <- rv$gsea; id <- tab()$ID[input$gs_table_rows_selected]; t <- utils::head(g$table, 2000)
    if (!length(id)) return()
    if (!id %in% t$ID) t <- rbind(g$table[g$table$ID == id, ], t)
    updateSelectizeInput(session, "gs_terms", server = TRUE, selected = id, choices = stats::setNames(t$ID, sprintf("%s (NES %.2f)", t$Description, t$NES)))
    updateSelectInput(session, "gs_plot", selected = "running")
    shinyjs::runjs("document.getElementById('gs_plot_ui').scrollIntoView({behavior: 'smooth', block: 'center'});")   # the figure is above the table
  })
  output$gs_dl_csv <- downloadHandler(filename = function() stamp_name(paste0("gsea_", rv$gsea$database %||% "results"), "csv"),
                                      content = function(f) utils::write.csv(tab(), f, row.names = FALSE))
  output$gs_dl_xlsx <- downloadHandler(filename = function() stamp_name(paste0("gsea_", rv$gsea$database %||% "results"), "xlsx"),
                                       content = function(f) {   # Excel cells hold at most 32,767 characters
                                         t <- tab(); for (cl in c("geneName", "geneID")) t[[cl]] <- substr(t[[cl]], 1, 32000)
                                         openxlsx::write.xlsx(t, f) })
  output$gs_dl_zip <- downloadHandler(filename = function() stamp_name("gsea", "zip"), contentType = "application/zip",
                                      content = function(f) { req(rv$gsea); write_gsea_bundle(rv$gsea, enrichment_gene_view(rv$de), f, rv$gsea$source %||% "") })
}

# ---- clusters ----------------------------------------------------------------------------------

CLUSTER_PLOTS_KMEANS <- c("Expression profiles" = "profiles", "Heatmap" = "heatmap", "Choosing k" = "k", "Enriched terms per cluster" = "enrich")
CLUSTER_PLOTS_WGCNA <- c("Module and sample variables" = "traits", "Module profiles" = "profiles", "Heatmap" = "heatmap",
                         "Soft-thresholding power" = "power", "Enriched terms per module" = "enrich")

clusters_sidebar_ui <- function() {
  tagList(
    h4("Gene clusters", class = "section"),
    helpText("Groups genes that behave alike across the samples."),
    radioButtons("cl_method", "Method", choices = c("k-means: genes with the same profile" = "kmeans", "WGCNA: co-expression modules (15+ samples)" = "wgcna")),
    selectInput("cl_matrix", "Expression source", choices = NULL),
    conditionalPanel("input.cl_matrix == 'counts'",
      selectInput("cl_norm", "Normalisation", choices = NORM_METHODS[grepl("^log", NORM_METHODS)], selected = "logcpm")),
    batch_controls("cl"),
    conditionalPanel("input.cl_method == 'kmeans'",
      selectInput("cl_genes", "Genes", choices = c("Significant genes of the current comparison" = "sig", "Significant in any comparison of the run" = "any",
                                                   "Most variable genes" = "var", "Paste my own list" = "paste")),
      conditionalPanel("input.cl_genes == 'var'", numericInput("cl_top_var", "How many", 2000, min = 50, max = 20000, step = 100)),
      conditionalPanel("input.cl_genes == 'paste'", textAreaInput("cl_paste", NULL, rows = 4, placeholder = "symbols or ids")),
      fluidRow(column(6, numericInput("cl_k", "Clusters (k)", 4, min = 2, max = 30, step = 1)),
               column(6, br(), actionButton("cl_suggest", "Suggest k", class = "btn-block")))),
    conditionalPanel("input.cl_method == 'wgcna'",
      numericInput("cl_w_genes", "Most variable genes to use", 5000, min = 200, max = 20000, step = 500),
      helpText(style = "font-size:.82em", "Not filtered by differential expression, as the WGCNA authors advise."),
      fluidRow(column(6, numericInput("cl_w_power", "Power (0 = choose)", 0, min = 0, max = 30, step = 1)),
               column(6, numericInput("cl_w_min", "Smallest module", 30, min = 10, max = 500, step = 5))),
      fluidRow(column(6, numericInput("cl_w_merge", "Merge height", 0.25, min = 0.05, max = 0.8, step = 0.05)),
               column(6, selectInput("cl_w_net", "Network", c("signed", "unsigned", "signed hybrid"))))),
    actionButton("cl_run", "Find clusters", class = "btn-primary btn-block"),
    tags$hr(),
    selectInput("cl_plot", "Figure", choices = CLUSTER_PLOTS_KMEANS),
    conditionalPanel("input.cl_plot == 'profiles' || input.cl_method == 'kmeans'",
      selectInput("cl_x", "X axis of the profiles", choices = NULL),
      selectInput("cl_split", "Separate lines by", choices = c("(none)" = ""))),
    conditionalPanel("input.cl_plot == 'traits' || input.cl_plot == 'heatmap'", checkboxGroupInput("cl_vars", "Sample variables", choices = NULL)),
    conditionalPanel("input.cl_plot == 'enrich'",
      selectInput("cl_database", "Database", choices = database_choices()),
      numericInput("cl_terms", "Terms per cluster", 5, min = 1, max = 20),
      actionButton("cl_enrich", "Test every cluster", class = "btn-block")),
    label_controls("cl", ""),
    style_controls("cl"),
    export_controls("cl", w = 9, h = 6.5),
    downloadButton("cl_dl_csv", "Genes and clusters (CSV)", class = "btn-block"),
    downloadButton("cl_dl_zip", "Table, input and R script (.zip)", class = "btn-block"))
}

clusters_tab_ui <- function() {
  tagList(uiOutput("cl_note"), plotOutput("cl_figure", height = "640px"), hr(),
    uiOutput("cl_table_title"),
    helpText("Membership is the correlation of the gene with its cluster's mean profile (k-means) or module eigengene (WGCNA); the highest values mark the most typical genes. Every cluster can be used elsewhere: pick 'Genes from a gene set' in a plot's sidebar, or 'A cluster' under Over-representation."),
    DT::DTOutput("cl_table"))
}

clusters_server <- function(input, output, session, rv, de_classified, figure_matrix, matrix_choices, organism, register_export, collect_style) {
  observe({
    ch <- matrix_choices(); sel <- isolate(input$cl_matrix)
    updateSelectInput(session, "cl_matrix", choices = ch, selected = if ("supplied" %in% ch) "supplied" else if (length(ch)) ch[[1]] else character(0))
  })
  observe({
    m <- if (is.null(rv$lengths)) setdiff(NORM_METHODS, LENGTH_DEPENDENT) else unname(NORM_METHODS)
    ch <- NORM_METHODS[NORM_METHODS %in% m & grepl("^log", NORM_METHODS)]
    updateSelectInput(session, "cl_norm", choices = ch, selected = "logcpm")
  })
  observe({
    req(rv$meta); v <- setdiff(colnames(rv$meta), "sample"); sp <- rv$spec
    v <- v[vapply(v, function(x) length(unique(rv$meta[[x]])) > 1, NA)]; if (!length(v)) v <- setdiff(colnames(rv$meta), "sample")
    x <- if (!is.null(sp) && all(c(sp$time, sp$main) %in% v)) sp$time %||% sp$main else if ("condition" %in% v) "condition" else v[1]
    s <- if (!is.null(sp)) { if (identical(sp$type, "timecourse")) { if (identical(sp$main, sp$time)) "" else sp$main } else sp$modifier } else ""
    updateSelectInput(session, "cl_x", choices = v, selected = x)
    updateSelectInput(session, "cl_split", choices = c("(none)" = "", v), selected = if (s %in% v) s else "")
    updateCheckboxGroupInput(session, "cl_vars", choices = v, selected = if (is.null(sp)) x else setdiff(v, c("condition", "design_group")))
  })
  observeEvent(input$cl_method, {
    updateSelectInput(session, "cl_plot", choices = if (input$cl_method == "wgcna") CLUSTER_PLOTS_WGCNA else CLUSTER_PLOTS_KMEANS)
  }, ignoreInit = TRUE)

  expr <- reactive({ req(rv$meta); m <- figure_matrix("cl", input$cl_matrix %||% "supplied", input$cl_norm %||% "logcpm"); m[, intersect(colnames(m), rv$meta$sample), drop = FALSE] })
  chosen <- function() {
    m <- expr()
    switch(input$cl_genes %||% "sig",
      sig = significant_degs(de_classified())$gene_id,
      any = { r <- rv$run_results
        if (is.null(r)) stop("Run an analysis on the Analysis tab first; its comparisons are combined here.")
        unique(unlist(lapply(r, function(d) d$gene_id[!is.na(d$padj) & d$padj <= input$padj_cutoff & !is.na(d$log2FoldChange) & abs(d$log2FoldChange) >= input$lfc_cutoff]))) },
      var = { v <- matrixStats::rowVars(as.matrix(m)); rownames(m)[order(-v)[seq_len(min(input$cl_top_var %||% 2000, nrow(m)))]] },
      paste = match_user_genes(input$cl_paste %||% "", rv$de)$ids)
  }
  profiles_now <- function(genes) {
    g <- intersect(genes, rownames(expr()))
    if (length(g) < 10) stop(sprintf("Only %d gene(s) selected; at least 10 are needed. Loosen the thresholds or use the most variable genes.", length(g)))
    cluster_profiles(expr(), rv$meta, g, input$cl_x, if (nzchar(input$cl_split %||% "")) input$cl_split else NULL)
  }
  fail <- function(e) showNotification(conditionMessage(e), type = "error", duration = 15)

  observeEvent(input$cl_suggest, {
    r <- withProgress(message = "Comparing numbers of clusters", value = 0.4, tryCatch({ p <- profiles_now(chosen()); suggest_k(p$z, 2:min(12, nrow(p$z) - 1)) }, error = function(e) e))
    if (inherits(r, "error")) { fail(r); return() }
    rv$cl_ks <- r
    if (!is.na(attr(r, "best"))) updateNumericInput(session, "cl_k", value = attr(r, "best"))
    updateSelectInput(session, "cl_plot", selected = "k")
    showNotification(sprintf("Highest silhouette width at k = %s. A larger k can still be useful when you expect more patterns.", attr(r, "best")), type = "message", duration = 10)
  })

  observeEvent(input$cl_run, {
    r <- withProgress(message = "Finding clusters", value = 0.1, tryCatch({
      if (input$cl_method == "wgcna") run_wgcna(expr(), rv$meta, input$cl_w_genes %||% 5000, input$cl_w_power %||% 0, input$cl_w_min %||% 30, input$cl_w_merge %||% 0.25,
                                                input$cl_w_net %||% "signed", progress = function(f, d) setProgress(value = f, detail = d))
      else run_kmeans(profiles_now(chosen()), as.integer(input$cl_k %||% 4))
    }, error = function(e) e))
    if (inherits(r, "error")) { fail(r); return() }
    r$source <- rv$source_label; r$batch <- input$cl_batch %||% ""
    rv$clusters <- r; rv$cluster_sets <- cluster_gene_sets(r); rv$cl_enrich <- NULL
    if (input$cl_plot %in% c("k", "power", "enrich")) updateSelectInput(session, "cl_plot", selected = if (r$method == "wgcna") "traits" else "profiles")
    showNotification(sprintf("%d %s from %s genes.", length(rv$cluster_sets), if (r$method == "wgcna") "modules" else "clusters", format(length(r$cluster), big.mark = ",")), type = "message")
  })

  observeEvent(input$cl_enrich, {
    cl <- rv$clusters; if (is.null(cl)) { showNotification("Find clusters first.", type = "warning"); return() }
    r <- withProgress(message = "Testing each cluster", value = 0, tryCatch(cluster_enrichment(cl,
      universe = if (cl$method == "wgcna") enrichment_ids(rv$de, names(cl$cluster)) else enrichment_background(rv$de, "tested", rv$universe_ids, rownames(rv$counts), isTRUE(rv$de_info$filtered))$ids,
      database = input$cl_database, map_ids = function(g) enrichment_ids(rv$de, g), progress = function(f, d) setProgress(value = f, detail = d),
      symbol_map = enrichment_symbol_map(rv$de), organism = organism(), custom = rv$gmt), error = function(e) e))
    if (inherits(r, "error")) { fail(r); return() }
    if (is.null(r)) { showNotification("No terms were found.", type = "warning"); return() }
    rv$cl_enrich <- r
  })

  output$cl_note <- renderUI({
    if (is.null(rv$counts) && is.null(rv$norm_supplied)) return(div(class = "note-warn", "Clustering needs an expression matrix: run an analysis, or load one on the Data tab."))
    cl <- rv$clusters
    if (is.null(cl)) return(div(class = "note-warn", "Choose the genes and press ", strong("Find clusters", .noWS = "outside"), "."))
    s <- cl$settings
    div(class = "note-ok", if (cl$method == "kmeans") sprintf("k-means: %s genes in %d clusters; the clusters explain %.0f%% of the variance of the profiles. Seed %d, 25 starts.%s",
          format(length(cl$cluster), big.mark = ","), s$k, cl$explained, s$seed, if (nzchar(cl$batch)) paste0(" Batch effect of ", cl$batch, " removed.") else "") |>
        paste0(if (isTRUE(cl$profiles$by_sample)) " With two groups, the samples themselves are used as the profile." else "")
      else sprintf("WGCNA %s: %s genes, %s network, power %s; %d modules and %s unassigned genes.%s", s$WGCNA, format(s$n_genes, big.mark = ","), s$network, s$power,
          sum(names(cl$labels) != "0"), format(sum(cl$cluster == 0), big.mark = ","), if (nzchar(cl$batch)) paste0(" Batch effect of ", cl$batch, " removed.") else ""),
      if (length(cl$notes)) tags$ul(style = "margin:6px 0 0 0", lapply(cl$notes, tags$li)))
  })

  cl_obj <- reactive({
    w <- input$cl_plot %||% "profiles"; st <- collect_style(input, "cl"); lb <- collect_labels(input, "cl"); cl <- rv$clusters
    if (w == "k") { if (is.null(rv$cl_ks)) stop("Press 'Suggest k' to compare numbers of clusters."); return(make_k_plot(rv$cl_ks, input$cl_k, st)) }
    if (is.null(cl)) stop("Choose the genes and press Find clusters.")
    switch(w,
      profiles = make_cluster_profiles(cl, if (cl$method == "wgcna") cluster_profiles(expr(), rv$meta, names(cl$cluster), input$cl_x, if (nzchar(input$cl_split %||% "")) input$cl_split else NULL) else cl$profiles,
                                       st, title = lb$title, xlab = lb$xlab, ylab = lb$ylab),
      heatmap = make_cluster_heatmap(cl, expr(), rv$meta, input$cl_vars, style = st, title = lb$title),
      power = { if (cl$method != "wgcna") stop("This figure belongs to WGCNA; run it first."); make_power_plot(cl, st) },
      traits = { if (cl$method != "wgcna") stop("This figure belongs to WGCNA; run it first.")
        if (!length(input$cl_vars)) stop("Tick at least one sample variable."); make_module_trait_plot(cl, rv$meta, input$cl_vars, st, lb$title) },
      enrich = { if (is.null(rv$cl_enrich)) stop("Choose a database and press 'Test every cluster'."); make_cluster_enrichment_plot(rv$cl_enrich, input$cl_terms %||% 5, style = st, title = lb$title) })
  })
  output$cl_figure <- renderPlot({
    if (is.null(rv$clusters)) req(identical(input$cl_plot, "k"))   # the note above already says what to do
    o <- tryCatch(cl_obj(), error = function(e) e)
    validate(need(!inherits(o, "error"), if (inherits(o, "error")) conditionMessage(o) else ""))
    if (inherits(o, "pheatmap")) { grid::grid.newpage(); grid::grid.draw(o$gtable) } else print(o)
  })
  register_export("cl", cl_obj, "gene_clusters")

  showing_terms <- reactive(identical(input$cl_plot, "enrich") && !is.null(rv$cl_enrich))
  output$cl_table_title <- renderUI(h4(if (showing_terms()) "Enriched terms" else "Genes and clusters"))
  output$cl_table <- DT::renderDT({
    req(rv$clusters)
    if (showing_terms()) {
      t <- rv$cl_enrich[rv$cl_enrich$p.adjust <= 0.05, , drop = FALSE]
      t <- t[, intersect(c("Cluster", "ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count"), colnames(t))]
      t <- format_enrich_numbers(t); t$Cluster <- factor(t$Cluster, levels = unname(rv$clusters$labels))
      return(DT::datatable(t, rownames = FALSE, filter = "top", selection = "none", colnames = enrich_table_colnames(t),
                           options = list(pageLength = 10, scrollX = TRUE, columnDefs = list(p_value_columns(t)))))
    }
    t <- cluster_table(rv$clusters, rv$de); t$Cluster <- factor(t$Cluster, levels = unname(rv$clusters$labels))
    DT::datatable(t, rownames = FALSE, filter = "top", selection = "none", options = list(pageLength = 10, scrollX = TRUE, columnDefs = list(p_value_columns(t))))
  })
  output$cl_dl_csv <- downloadHandler(
    filename = function() stamp_name(if (showing_terms()) "cluster_enrichment" else "gene_clusters", "csv"),
    content = function(f) utils::write.csv(if (showing_terms()) rv$cl_enrich else cluster_table(rv$clusters, rv$de), f, row.names = FALSE))
  output$cl_dl_zip <- downloadHandler(filename = function() stamp_name("gene_clusters", "zip"), contentType = "application/zip",
    content = function(f) { req(rv$clusters); write_cluster_bundle(rv$clusters, expr(), rv$meta, rv$de, f, rv$clusters$source %||% "") })
}
