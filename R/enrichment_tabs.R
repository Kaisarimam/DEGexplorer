# =============================================================================
# enrichment_tabs.R -- interface and server logic of the enrichment tabs that go
# beyond ORA and GSEA: tests on the counts, sample scores, pathway topology, several
# comparisons, STRING, database versions; and the gene id converter
#
# The methods are in R/gene_set_methods.R, the databases in R/gene_sets.R, the zip
# files in R/gene_set_export.R.
# =============================================================================

small <- function(...) helpText(style = "font-size:.82em", ...)

#' Set size limits, p-value correction. `p` is the prefix of the tab.
set_size_controls <- function(p, min = 10, max = 500) fluidRow(
  column(6, numericInput(paste0(p, "_min"), "Smallest set", min, min = 1, max = 500, step = 1)),
  column(6, numericInput(paste0(p, "_max"), "Largest set", max, min = 10, max = 20000, step = 50)))
p_adjust_control <- function(p) selectInput(paste0(p, "_padj"), "Multiple-testing correction", choices = P_ADJUST_METHODS)
table_buttons <- function(p, zip = "Results, inputs and R script (.zip)") tagList(tags$strong("Tables"),
  fluidRow(column(6, downloadButton(paste0(p, "_dl_csv"), "CSV", class = "btn-block")), column(6, downloadButton(paste0(p, "_dl_xlsx"), "Excel", class = "btn-block"))),
  downloadButton(paste0(p, "_dl_zip"), zip, class = "btn-block"))

#' The one GMT upload, shown wherever "My gene sets" is chosen.
gmt_ui <- function() conditionalPanel(
  paste(sprintf("(input.tabs == '%s' && input.%s_database == 'CUSTOM')", c("enrich", "gsea", "settest", "gsva", "compare", "clusters"), c("e", "gs", "st", "gv", "cc", "cl")), collapse = " || "),
  div(class = "note-ok", fileInput("gs_gmt", "GMT file with your gene sets", accept = c(".gmt", ".txt")), uiOutput("gs_gmt_note")))

#' The comparison for the tests on the counts and the sample scores.
model_ui <- function() conditionalPanel("['settest','gsva'].indexOf(input.tabs) > -1",
  h4("Comparison", class = "section"), uiOutput("mdl_note"),
  conditionalPanel("output.mdl_from_run == 'yes'", selectInput("mdl_cmp", "Comparison of the last run", choices = NULL)),
  conditionalPanel("output.mdl_from_run != 'yes'",
    selectInput("mdl_main", "Groups are in the variable", choices = NULL),
    fluidRow(column(6, selectInput("mdl_ref", "Reference", choices = NULL)), column(6, selectInput("mdl_target", "Target", choices = NULL))),
    checkboxGroupInput("mdl_cov", "Covariates (batch, donor for pairs)", choices = NULL)), tags$hr())

# ---- sidebars ------------------------------------------------------------------------------

settest_sidebar_ui <- function() tagList(
  h4("Gene set tests on the counts", class = "section"),
  helpText("Test whole gene sets on the expression data. They respect that genes of a set rise and fall together, which ORA and preranked GSEA ignore."),
  selectInput("st_method", "Test", choices = SET_TESTS), selectInput("st_database", "Gene sets", choices = database_choices(), selected = "HALLMARK"), set_size_controls("st"),
  conditionalPanel("input.st_method == 'camera'", selectInput("st_cor", "Correlation between genes of a set", choices = c("Fixed at 0.01 (limma's default)" = "0.01", "Estimate for every set (stricter)" = "NA"))),
  conditionalPanel("input.st_method == 'mroast' || input.st_method == 'roast'", numericInput("st_nrot", "Rotations", 1999, min = 99, max = 99999, step = 1000)),
  conditionalPanel("input.st_method == 'roast'", selectizeInput("st_set", "Gene set", choices = NULL), actionButton("st_load_sets", "List the sets of this database", class = "btn-sm btn-block")),
  conditionalPanel("input.st_method != 'roast'", p_adjust_control("st")),
  actionButton("st_run", "Run test", class = "btn-primary btn-block"), tags$hr(),
  selectInput("st_plot", "Figure", choices = c("Sets that change (bar plot)" = "bar", "Barcode plot of chosen sets" = "barcode", "Expression heatmap of one set" = "heat")),
  conditionalPanel("input.st_plot != 'bar'", selectizeInput("st_terms", "Gene sets to draw", choices = NULL, multiple = TRUE, options = list(maxItems = 6))),
  conditionalPanel("input.st_plot == 'bar'", numericInput("st_top", "Sets per direction", 10, min = 1, max = 40)),
  numericInput("st_cutoff", "Adjusted p \u2264", 0.05, min = 0, max = 1, step = 0.01),
  label_controls("st", ""), style_controls("st"), export_controls("st", w = 9, h = 7), table_buttons("st"))

gsva_sidebar_ui <- function() tagList(
  h4("Scores per sample", class = "section"),
  helpText("Turns the gene matrix into a gene set matrix: one activity score per set and sample. The scores are then compared between the groups with limma."),
  selectInput("gv_method", "Method", choices = GSVA_METHODS), selectInput("gv_database", "Gene sets", choices = database_choices(), selected = "HALLMARK"), set_size_controls("gv"),
  selectInput("gv_expr", "Expression values", choices = c("log2-CPM of the counts" = "cpm", "The normalised matrix of the app (VST, voom ...)" = "norm")), p_adjust_control("gv"),
  actionButton("gv_run", "Score samples", class = "btn-primary btn-block"), tags$hr(),
  selectInput("gv_plot", "Figure", choices = c("Heatmap of scores" = "heatmap", "One set across the groups" = "box", "Expression heatmap of one set" = "heat")),
  conditionalPanel("input.gv_plot != 'heatmap'", selectizeInput("gv_term", "Gene set", choices = NULL)),
  conditionalPanel("input.gv_plot == 'heatmap'", numericInput("gv_top", "Sets to show", 25, min = 2, max = 100), checkboxInput("gv_scale", "Scale each set (row z-score)", TRUE), checkboxGroupInput("gv_annot", "Annotate samples by", choices = NULL)),
  numericInput("gv_cutoff", "Adjusted p \u2264", 1, min = 0, max = 1, step = 0.01),
  label_controls("gv", ""), style_controls("gv"), export_controls("gv", w = 9, h = 7), table_buttons("gv"))

spia_sidebar_ui <- function() tagList(
  h4("Pathway topology (SPIA)", class = "section"),
  helpText("Combines two questions: are there more significant genes in the pathway than expected, and do their changes add up along its arrows?"),
  selectInput("sp_database", "Pathways", choices = NULL), numericInput("sp_nb", "Permutations", 2000, min = 100, max = 20000, step = 500), p_adjust_control("sp"),
  actionButton("sp_run", "Run SPIA", class = "btn-primary btn-block"), small("Uses the significant genes at the thresholds above. The first run of a database prepares its pathways, about a minute for Reactome."), tags$hr(),
  selectInput("sp_plot", "Figure", choices = c("Two-way evidence plot" = "evidence", "Bar plot" = "bar", "Expression heatmap of one pathway" = "heat")),
  conditionalPanel("input.sp_plot == 'heat'", selectizeInput("sp_term", "Pathway", choices = NULL)),
  conditionalPanel("input.sp_plot != 'heat'", numericInput("sp_top", "Pathways to label or draw", 10, min = 1, max = 40)), numericInput("sp_cutoff", "Adjusted p \u2264", 0.05, min = 0, max = 1, step = 0.01),
  label_controls("sp", ""), style_controls("sp"), export_controls("sp", w = 9, h = 7), table_buttons("sp"))

compare_sidebar_ui <- function() tagList(
  h4("Several comparisons", class = "section"),
  helpText("Runs the same enrichment on every comparison and puts the results side by side."),
  checkboxGroupInput("cc_cmps", "Comparisons", choices = NULL), fileInput("cc_files", "Add results tables from any tool", multiple = TRUE),
  radioButtons("cc_method", "Method", choices = c("Over-representation (ORA)" = "ora", "GSEA" = "gsea"), inline = TRUE), selectInput("cc_database", "Gene sets", choices = database_choices(), selected = "HALLMARK"),
  conditionalPanel("input.cc_method == 'ora'", checkboxInput("cc_split", "Test up and down separately", TRUE)), conditionalPanel("input.cc_method == 'gsea'", selectInput("cc_rank", "Rank genes by", choices = GSEA_RANKS)),
  set_size_controls("cc"), p_adjust_control("cc"), actionButton("cc_run", "Compare", class = "btn-primary btn-block"), tags$hr(),
  selectInput("cc_plot", "Figure", choices = c("Dot plot of gene sets" = "dot", "UpSet plot of significant genes" = "upset", "UpSet plot of enriched sets" = "upset_sets")),
  conditionalPanel("input.cc_plot == 'dot'", numericInput("cc_top", "Top sets per comparison", 5, min = 1, max = 30)), numericInput("cc_cutoff", "Adjusted p \u2264", 0.05, min = 0, max = 1, step = 0.01),
  label_controls("cc", ""), style_controls("cc"), export_controls("cc", w = 10, h = 7), table_buttons("cc", "Tables, gene lists and settings (.zip)"))

string_sidebar_ui <- function() tagList(
  h4("Protein network (STRING)", class = "section"),
  helpText("Which of the significant genes encode proteins that are known or predicted to work together?"),
  radioButtons("sn_source", "Genes", choices = c("All DEGs" = "all", "Up-regulated" = "up", "Down-regulated" = "down", "A cluster (Clusters tab)" = "cluster")),
  conditionalPanel("input.sn_source == 'cluster'", selectInput("sn_cluster", NULL, choices = c("Find clusters first" = ""))),
  numericInput("sn_max", "Most significant genes to send", 100, min = 5, max = 400, step = 10),
  selectInput("sn_score", "Confidence at least", choices = c("0.90 (highest)" = "900", "0.70 (high)" = "700", "0.40 (medium)" = "400", "0.15 (low)" = "150"), selected = "400"),
  selectInput("sn_type", "Associations", choices = c("Functional: work in the same process" = "functional", "Physical: part of the same complex" = "physical")),
  conditionalPanel("input.organism == 'other'", numericInput("sn_taxon", "NCBI taxon id", NA, min = 1)),
  actionButton("sn_run", "Get network from STRING", class = "btn-primary btn-block"),
  div(class = "note-warn", style = "font-size:.85em", "This button sends the gene symbols, and nothing else, to string-db.org. Do not use it when the gene list itself is confidential."), tags$hr(),
  checkboxInput("sn_connected", "Hide proteins without a partner", TRUE), label_controls("sn", ""), style_controls("sn", label_size = 3), export_controls("sn", w = 9, h = 8),
  tags$strong("Tables"), fluidRow(column(6, downloadButton("sn_dl_csv", "Proteins", class = "btn-block")), column(6, downloadButton("sn_dl_edges", "Interactions", class = "btn-block"))))

ids_sidebar_ui <- function() tagList(
  h4("Gene ID converter", class = "section"), helpText("Uses the annotation package of the organism chosen above."),
  textAreaInput("id_text", "Gene ids or symbols", rows = 7, placeholder = "ENSG00000185745\nTP53\n7124"), actionButton("id_degs", "Use the significant genes", class = "btn-sm btn-block"),
  radioButtons("id_mode", "Convert", choices = c("To other id types" = "ids", "To orthologs in human" = "to_human", "Human genes to this organism" = "from_human")),
  conditionalPanel("input.id_mode == 'ids'", selectInput("id_from", "From", choices = c("Work it out" = "auto", ID_TYPES)), checkboxGroupInput("id_to", "To", choices = ID_TYPES[1:7], selected = c("SYMBOL", "ENSEMBL", "ENTREZID"))),
  actionButton("id_run", "Convert", class = "btn-primary btn-block"), downloadButton("id_dl", "Table (CSV)", class = "btn-block"))

# ---- main panels ------------------------------------------------------------------------------

.set_tab <- function(p, help) tagList(uiOutput(paste0(p, "_note")), uiOutput(paste0(p, "_plot_ui")), hr(), h4("Results"), helpText(help), DT::DTOutput(paste0(p, "_table")))
settest_tab_ui <- function() .set_tab("st", "Direction and median log2 fold change describe the genes of the set. Click a row to see where its genes fall in the ranking.")
gsva_tab_ui <- function() .set_tab("gv", "Difference is the mean score in the target group minus the reference group, adjusted for the covariates. Click a row to see the score of every sample.")
spia_tab_ui <- function() .set_tab("sp", "tA above 0: the pathway is activated; below 0: inhibited. pNDE is the over-representation p-value, pPERT the perturbation p-value, and the P value combines both.")
compare_tab_ui <- function() .set_tab("cc", "One row per gene set and comparison. The zip also holds a wide table with one column per comparison.")
string_tab_ui <- function() tagList(uiOutput("sn_note"), uiOutput("sn_plot_ui"), hr(), h4("Proteins"), helpText("Partners is the number of connections in this network. Proteins with many partners are often called hubs."), DT::DTOutput("sn_table"))
ids_tab_ui <- function() tagList(uiOutput("id_note"), DT::DTOutput("id_table"))
versions_tab_ui <- function() tagList(h4("Databases and versions"), helpText("Every gene set source of the app for the organism chosen in the sidebar. The version is also written into each results zip. Report it in your methods section, because results change when a database is updated."),
  fluidRow(column(3, actionButton("dbv_refresh", "Refresh", class = "btn-block")), column(3, downloadButton("dbv_dl", "Table (CSV)", class = "btn-block"))), br(), DT::DTOutput("dbv_table"))

# ---- server ---------------------------------------------------------------------------------------

#' Drop the entries of a named list that carry a tag, e.g. the previous result of the same tab.
without_tag <- function(x, tag) if (length(x)) x[!startsWith(names(x), tag)] else list()

#' Draw whatever a figure function returns.
draw_figure <- function(o) {
  validate(need(!inherits(o, "error"), if (inherits(o, "error")) conditionMessage(o) else ""))
  if (inherits(o, "pheatmap")) { grid::grid.newpage(); grid::grid.draw(o$gtable) } else if (inherits(o, "gtable")) { grid::grid.newpage(); grid::grid.draw(o) } else print(o)
}

#' Results on screen: rounded, gene lists folded, p-values sortable.
set_datatable <- function(t, headers = character(0), selection = "single") {
  for (cl in intersect(c("NES", "enrichmentScore", "medianLog2FC", "Difference", "t", "tA", "PropUp", "PropDown", "Correlation", "FoldEnrichment", "log2FoldChange"), colnames(t))) t[[cl]] <- round(as.numeric(t[[cl]]), 3)
  for (cl in intersect(c("pvalue", "p.adjust", "pvalue.mixed", "p.adjust.mixed", "pNDE", "pPERT"), colnames(t))) t[[cl]] <- signif(as.numeric(t[[cl]]), 3)
  g <- intersect(c("geneName", "geneID"), colnames(t)); for (cl in g) t[[cl]] <- collapsible_gene_cell(t[[cl]])
  hd <- c(headers, Description = "Gene set", medianLog2FC = "Median log2 FC", PropUp = "Share up", PropDown = "Share down", pvalue = "P value", p.adjust = "adj. P", pvalue.mixed = "P (mixed)", p.adjust.mixed = "adj. P (mixed)", geneName = "Genes", geneID = "Ids")
  hd <- hd[!duplicated(names(hd))]; cn <- ifelse(colnames(t) %in% names(hd), hd[colnames(t)], colnames(t)); gi <- which(colnames(t) %in% g) - 1L; dd <- which(colnames(t) %in% c("Description")) - 1L
  defs <- list(list(targets = as.list(setdiff(seq_along(t) - 1L, c(gi, dd))), className = "nowrap"), p_value_columns(t), list(targets = "_all", className = "dt-head-nowrap"))
  if (length(gi)) defs <- c(list(list(targets = as.list(gi), className = "gene-col", orderable = FALSE)), defs)
  if (length(dd)) defs <- c(list(list(targets = as.list(dd), className = "desc-col")), defs)
  DT::datatable(t, escape = if (length(gi)) -(gi + 1L) else TRUE, rownames = FALSE, selection = selection, colnames = cn, options = list(pageLength = 10, scrollX = TRUE, autoWidth = FALSE, columnDefs = defs))
}

enrichment_tabs_server <- function(input, output, session, rv, de_classified, get_expression, organism, register_export, collect_style, term_heatmap) {
  fail <- function(e, what) showNotification(paste0(what, ": ", conditionMessage(e)), type = "error", duration = 20)
  num <- function(id, d) { v <- suppressWarnings(as.numeric(input[[id]])); if (length(v) == 1 && is.finite(v)) v else d }
  need_note <- function(miss) if (length(miss)) div(class = "note-warn", if (all(startsWith(miss, "#"))) paste(sub("^# ", "", miss), collapse = " ") else tagList(strong("Not installed. Run:"), tags$pre(paste(miss[!startsWith(miss, "#")], collapse = "\n"))))
  need_pkg <- function(p) { m <- p[!vapply(p, has_pkg, NA)]; if (length(m)) sprintf('BiocManager::install(c(%s))', paste0('"', m, '"', collapse = ", ")) }
  notes <- function(x) if (length(x)) tags$ul(style = "margin:6px 0 0 0", lapply(x, tags$li))
  with_genes <- function(t) { if (!"geneID" %in% colnames(t)) return(t); t$geneName <- ensembl_to_symbols(t$geneID, enrichment_gene_view(rv$de)); t[, c(setdiff(colnames(t), c("geneName", "geneID")), "geneName", "geneID"), drop = FALSE] }
  tables <- function(p, get, stem, zip) {
    output[[paste0(p, "_dl_csv")]] <- downloadHandler(function() stamp_name(stem(), "csv"), function(f) utils::write.csv(get(), f, row.names = FALSE, na = ""))
    output[[paste0(p, "_dl_xlsx")]] <- downloadHandler(function() stamp_name(stem(), "xlsx"), function(f) { t <- get(); for (cl in intersect(c("geneName", "geneID"), colnames(t))) t[[cl]] <- substr(t[[cl]], 1, 32000); openxlsx::write.xlsx(t, f) })
    if (!is.null(zip)) output[[paste0(p, "_dl_zip")]] <- downloadHandler(function() stamp_name(stem(), "zip"), zip, contentType = "application/zip")
  }
  figure <- function(p, obj, stem, height = function() 620) {
    output[[paste0(p, "_plot_ui")]] <- renderUI({ req(rv[[c(st = "settest", gv = "gsva", sp = "spia", cc = "compare", sn = "string")[[p]]]]); plotOutput(paste0(p, "_figure"), height = paste0(height(), "px")) })
    output[[paste0(p, "_figure")]] <- renderPlot(draw_figure(tryCatch(obj(), error = function(e) e)))
    register_export(p, obj, stem)
  }
  terms_choices <- function(t, k = 2000) { t <- utils::head(t, k); stats::setNames(t$ID, sprintf("%s (adj. P %s)", t$Description, formatC(t$p.adjust, format = "g", digits = 2))) }
  scroll_to <- function(id) shinyjs::runjs(sprintf("document.getElementById('%s').scrollIntoView({behavior: 'smooth', block: 'center'});", id))

  # ---- GMT file, shared ----
  observeEvent(input$gs_gmt, {
    g <- tryCatch(read_gmt(input$gs_gmt$datapath), error = function(e) e)
    if (inherits(g, "error")) { showNotification(conditionMessage(g), type = "error", duration = 12); rv$gmt <- NULL; return() }
    attr(g, "source") <- paste("GMT file", input$gs_gmt$name); rv$gmt <- g
  })
  output$gs_gmt_note <- renderUI({
    g <- rv$gmt; if (is.null(g)) return(small("One set per line: name, description, genes (tab-separated). Works for any organism. The file is used on every enrichment tab."))
    div(style = "font-size:.85em", sprintf("%s gene sets, %s genes.", format(length(g), big.mark = ","), format(length(unique(unlist(g))), big.mark = ",")))
  })

  # ---- the comparison ----
  from_run <- reactive(!is.null(rv$run) && !identical(rv$run$level, "transcript") && !identical(rv$run$level, "dtu") && is.null(rv$run$divided) | (!is.null(rv$run) && identical(rv$run$level, "gene")))
  output$mdl_from_run <- renderText(if (isTRUE(from_run())) "yes" else "no"); outputOptions(output, "mdl_from_run", suspendWhenHidden = FALSE)
  observe({ if (isTRUE(from_run())) updateSelectInput(session, "mdl_cmp", choices = rv$run$contrasts$id, selected = rv$run_cmp) })
  observe({ m <- rv$meta; if (is.null(m)) return(); v <- setdiff(colnames(m), "sample"); v <- v[vapply(v, function(x) { n <- length(unique(m[[x]])); n > 1 && n < nrow(m) }, NA)]
    updateSelectInput(session, "mdl_main", choices = v, selected = if ("condition" %in% v) "condition" else v[1]) })
  observe({ m <- rv$meta; v <- input$mdl_main; if (is.null(m) || is.null(v) || !v %in% colnames(m)) return(); lv <- natural_sort(unique(as.character(m[[v]]))); r <- if (!is.null(rv$cmp_groups) && all(rv$cmp_groups %in% lv)) rv$cmp_groups[1] else default_reference(lv)
    updateSelectInput(session, "mdl_ref", choices = lv, selected = r); updateSelectInput(session, "mdl_target", choices = lv, selected = setdiff(lv, r)[1])
    o <- setdiff(colnames(m), c("sample", v, "design_group")); o <- o[vapply(o, function(x) { n <- length(unique(m[[x]])); n > 1 && n < nrow(m) }, NA)]; updateCheckboxGroupInput(session, "mdl_cov", choices = o, selected = intersect("donor", o)) })
  output$mdl_note <- renderUI({
    if (is.null(rv$counts)) return(div(class = "note-warn", "This needs raw counts. Load them on the Data tab or run an analysis."))
    if (isTRUE(from_run())) small("The design of your run on the Analysis tab is used, with its covariates.") else small("The results came from a file, so say here which samples are compared. Tick the donor or animal for paired samples.") })
  model_now <- function() {
    if (is.null(rv$counts)) stop("This needs raw counts. Load them on the Data tab or run an analysis.")
    if (isTRUE(from_run())) return(list(model = comparison_design(rv$run, input$mdl_cmp), counts = rv$run$counts, keep = rownames(rv$run$counts)))
    if (is.null(rv$meta)) stop("Load a sample sheet, so the app knows which samples form each group.")
    if ("parent_gene_id" %in% colnames(rv$de)) stop("These tests work on gene counts. Run the analysis on genes first.")
    list(model = manual_design(rv$meta, colnames(rv$counts), input$mdl_main, input$mdl_ref, input$mdl_target, input$mdl_cov %||% character(0)), counts = rv$counts, keep = NULL)
  }
  sets_for_pickers <- function(x, tag, n = 200) { t <- utils::head(x$table[x$table$p.adjust <= .05, , drop = FALSE], n); if (!nrow(t)) return(list()); s <- x$sets[t$ID]; names(s) <- sprintf("[%s] %s  (%s)", tag, t$Description, t$ID); s }

  # ---- CAMERA, ROAST, FRY ----
  output$st_note <- renderUI({
    miss <- c(need_pkg(c("limma", "edgeR")), term_set_missing_packages(input$st_database %||% "HALLMARK", organism())); x <- rv$settest
    tagList(need_note(miss), if (is.null(x)) { if (!length(miss)) div(class = "note-warn", "Choose the test and the gene sets in the sidebar and press ", strong("Run test", .noWS = "outside"), ".") } else {
      k <- x$table$p.adjust <= num("st_cutoff", .05); div(class = "note-ok", sprintf("%s, %s: %s sets of %s tested, %d up and %d down at adjusted p \u2264 %g.", toupper(x$method), x$model$label, format(nrow(x$table), big.mark = ","), database_label(x$database),
        sum(k & x$table$Direction == "Up", na.rm = TRUE), sum(k & x$table$Direction == "Down", na.rm = TRUE), num("st_cutoff", .05)), notes(c(x$notes, paste("Database:", x$version)))) }) })
  observeEvent(input$st_load_sets, {
    r <- withProgress(message = "Reading gene sets", value = .5, tryCatch(sets_for_table(input$st_database, unique(rownames(rv$counts)), enrichment_symbol_map(rv$de), organism(), rv$gmt, num("st_min", 10), num("st_max", 500)), error = function(e) e))
    if (inherits(r, "error")) return(fail(r, "Gene sets")); updateSelectizeInput(session, "st_set", choices = stats::setNames(names(r$sets), ifelse(is.na(r$names), names(r$sets), r$names)), server = TRUE) })
  observeEvent(input$st_run, {
    r <- withProgress(message = "Testing gene sets", value = .3, detail = if (identical(input$st_method, "mroast")) "rotations take a while with many sets" else NULL, tryCatch({ m <- model_now()
      run_set_test(m$counts, m$model, input$st_database, input$st_method, m$keep, enrichment_symbol_map(rv$de), organism(), rv$gmt, num("st_min", 10), num("st_max", 500), num("st_nrot", 1999), suppressWarnings(as.numeric(input$st_cor %||% "0.01")), input$st_padj %||% "BH", roast_set = input$st_set) }, error = function(e) e))
    if (inherits(r, "error")) return(fail(r, "The test failed"))
    r$counts <- if (isTRUE(from_run())) rv$run$counts else rv$counts; rv$settest <- r; rv$more_sets <- c(without_tag(rv$more_sets, "[Set test]"), sets_for_pickers(r, "Set test"))
    ch <- terms_choices(r$table); updateSelectizeInput(session, "st_terms", choices = ch, selected = ch[[1]], server = TRUE); if (r$method == "roast") updateSelectInput(session, "st_plot", selected = "barcode")
    showNotification(sprintf("%d of %d sets at adjusted p \u2264 0.05.", sum(r$table$p.adjust <= .05, na.rm = TRUE), nrow(r$table)), type = "message") })
  st_obj <- reactive({ x <- rv$settest; req(x); lb <- collect_labels(input, "st"); s <- collect_style(input, "st"); id <- input$st_terms
    switch(input$st_plot %||% "bar", bar = make_settest_barplot(x, num("st_top", 10), num("st_cutoff", .05), s, lb$title, lb$xlab, lb$ylab), barcode = make_barcode_plot(x, id %||% x$table$ID[1], s, axis_label(lb$title, x$model$label)),
           heat = { i <- (id %||% x$table$ID[1])[1]; term_heatmap(x$sets[[i]], axis_label(lb$title, x$table$Description[match(i, x$table$ID)]), s) }) })
  figure("st", st_obj, "gene_set_test", function() if (identical(input$st_plot, "bar")) max(420, min(1300, 180 + 48 * num("st_top", 10))) else 640)
  output$st_table <- DT::renderDT({ req(rv$settest); set_datatable(rv$settest$table) })
  observeEvent(input$st_table_rows_selected, { x <- rv$settest; id <- x$table$ID[input$st_table_rows_selected]; if (!length(id)) return(); updateSelectizeInput(session, "st_terms", choices = terms_choices(rbind(x$table[x$table$ID == id, ], x$table[x$table$ID != id, ])), selected = id, server = TRUE)
    if (identical(input$st_plot, "bar")) updateSelectInput(session, "st_plot", selected = "barcode"); scroll_to("st_plot_ui") })
  tables("st", function() { req(rv$settest); rv$settest$table }, function() paste0(rv$settest$method %||% "test", "_", rv$settest$database %||% ""), function(f) { req(rv$settest); write_settest_bundle(rv$settest, rv$settest$counts, f) })

  # ---- GSVA ----
  observe({ m <- rv$meta; if (is.null(m)) return(); v <- setdiff(colnames(m), "sample"); updateCheckboxGroupInput(session, "gv_annot", choices = v, selected = intersect("condition", v)) })
  output$gv_note <- renderUI({
    miss <- c(need_pkg(c("GSVA", "limma", "edgeR")), term_set_missing_packages(input$gv_database %||% "HALLMARK", organism())); x <- rv$gsva
    tagList(need_note(miss), if (is.null(x)) { if (!length(miss)) div(class = "note-warn", "Choose the method and the gene sets in the sidebar and press ", strong("Score samples", .noWS = "outside"), ".") } else
      div(class = "note-ok", sprintf("%s, %s: %s sets of %s scored, %d differ at adjusted p \u2264 0.05.", toupper(x$method), x$model$label, format(nrow(x$table), big.mark = ","), database_label(x$database), sum(x$table$p.adjust <= .05, na.rm = TRUE)), notes(c(x$notes, paste("Database:", x$version))))) })
  observeEvent(input$gv_run, {
    if (!has_pkg("GSVA")) return(fail(simpleError('Run: BiocManager::install("GSVA")'), "GSVA is not installed")); requireNamespace("GSVA", quietly = TRUE)
    r <- withProgress(message = "Scoring samples", value = .3, tryCatch({ m <- model_now(); ex <- if (identical(input$gv_expr, "norm")) { if (is.null(rv$norm_supplied)) stop("No normalised matrix is loaded. Choose log2-CPM."); rv$norm_supplied } else NULL
      run_gsva(m$counts, m$model, input$gv_database, input$gv_method, ex, m$keep, enrichment_symbol_map(rv$de), organism(), rv$gmt, num("gv_min", 10), num("gv_max", 500), input$gv_padj %||% "BH") }, error = function(e) e))
    if (inherits(r, "error")) return(fail(r, "Scoring failed"))
    rv$gsva <- r; rv$more_sets <- c(without_tag(rv$more_sets, "[Scores]"), sets_for_pickers(r, "Scores")); ch <- terms_choices(r$table); updateSelectizeInput(session, "gv_term", choices = ch, selected = ch[[1]], server = TRUE)
    showNotification(sprintf("%s sets scored in %d samples.", format(nrow(r$scores), big.mark = ","), ncol(r$scores)), type = "message") })
  gv_obj <- reactive({ x <- rv$gsva; req(x); lb <- collect_labels(input, "gv"); s <- collect_style(input, "gv"); id <- if (nzchar(input$gv_term %||% "")) input$gv_term else x$table$ID[1]
    grp <- if (isTRUE(from_run())) "condition" else input$mdl_main %||% "condition"
    switch(input$gv_plot %||% "heatmap", heatmap = make_gsva_heatmap(x, rv$meta, num("gv_top", 25), num("gv_cutoff", 1), input$gv_annot %||% "condition", style = s, title = lb$title, scale_rows = isTRUE(input$gv_scale)),
           box = make_gsva_boxplot(x, rv$meta, id, grp, s, lb$title, lb$xlab, lb$ylab), heat = term_heatmap(x$sets[[id]], axis_label(lb$title, x$table$Description[match(id, x$table$ID)]), s)) })
  figure("gv", gv_obj, "sample_scores", function() if (identical(input$gv_plot, "box")) 560 else 700)
  output$gv_table <- DT::renderDT({ req(rv$gsva); set_datatable(rv$gsva$table) })
  observeEvent(input$gv_table_rows_selected, { x <- rv$gsva; id <- x$table$ID[input$gv_table_rows_selected]; if (!length(id)) return(); updateSelectizeInput(session, "gv_term", choices = terms_choices(rbind(x$table[x$table$ID == id, ], x$table[x$table$ID != id, ])), selected = id, server = TRUE)
    if (identical(input$gv_plot, "heatmap")) updateSelectInput(session, "gv_plot", selected = "box"); scroll_to("gv_plot_ui") })
  tables("gv", function() { req(rv$gsva); rv$gsva$table }, function() paste0(rv$gsva$method %||% "scores", "_", rv$gsva$database %||% ""), function(f) { req(rv$gsva); write_gsva_bundle(rv$gsva, f) })

  # ---- SPIA ----
  observe({ d <- tryCatch(spia_databases(organism()), error = function(e) character(0)); updateSelectInput(session, "sp_database", choices = if (length(d)) d else c("Not available for this organism" = "")) })
  output$sp_note <- renderUI({
    o <- organism_orgdb_missing(organism()); miss <- c(need_pkg("graphite"), if (!is.null(o)) if (startsWith(o, "BiocManager")) o else paste("#", o)); x <- rv$spia
    tagList(need_note(miss), if (is.null(x)) { if (!length(miss)) div(class = "note-warn", "Choose the pathways in the sidebar and press ", strong("Run SPIA", .noWS = "outside"), ".") } else { k <- x$table$p.adjust <= num("sp_cutoff", .05)
      div(class = "note-ok", sprintf("SPIA: %d pathways scored. At adjusted p \u2264 %g, %d are activated, %d inhibited and %d have no net direction.", nrow(x$table), num("sp_cutoff", .05), sum(k & x$table$Status == "Activated"), sum(k & x$table$Status == "Inhibited"), sum(k & x$table$Status == "No direction")), notes(c(x$notes, paste("Database:", x$version)))) }) })
  observeEvent(input$sp_run, { req(rv$de); if (!nzchar(input$sp_database %||% "")) return(fail(simpleError("no pathways with interactions for this organism"), "SPIA"))
    d <- de_classified(); sig <- enrichment_ids(rv$de, d$gene_id[d$status %in% c("Up", "Down")]); requireNamespace("graphite", quietly = TRUE)
    r <- withProgress(message = "Running SPIA", value = .3, detail = "this can take a few minutes", tryCatch(run_spia(rv$de, sig, enrichment_background(rv$de, "tested", rv$universe_ids, rownames(rv$counts), isTRUE(rv$de_info$filtered))$ids, input$sp_database, organism(), enrichment_symbol_map(rv$de), num("sp_nb", 2000), input$sp_padj %||% "BH"), error = function(e) e))
    if (inherits(r, "error")) return(fail(r, "SPIA failed")); r$source <- rv$source_label; rv$spia <- r; ch <- terms_choices(r$table); updateSelectizeInput(session, "sp_term", choices = ch, selected = ch[[1]], server = TRUE)
    showNotification(sprintf("%d of %d pathways at adjusted p \u2264 0.05.", sum(r$table$p.adjust <= .05, na.rm = TRUE), nrow(r$table)), type = "message") })
  sp_obj <- reactive({ x <- rv$spia; req(x); lb <- collect_labels(input, "sp"); s <- collect_style(input, "sp"); id <- if (nzchar(input$sp_term %||% "")) input$sp_term else x$table$ID[1]
    switch(input$sp_plot %||% "evidence", evidence = make_spia_plot(x, num("sp_cutoff", .05), num("sp_top", 10), s, lb$title, lb$xlab, lb$ylab, input$sp_max_overlaps %||% 30), bar = make_spia_barplot(x, num("sp_top", 10), num("sp_cutoff", .05), s, lb$title, lb$xlab, lb$ylab),
           heat = term_heatmap(strsplit(x$table$geneID[match(id, x$table$ID)], "/", fixed = TRUE)[[1]], axis_label(lb$title, paste(id, "(significant genes)")), s)) })
  figure("sp", sp_obj, "spia"); output$sp_table <- DT::renderDT({ req(rv$spia); t <- with_genes(rv$spia$table); t$ID <- NULL; set_datatable(t, c(Description = "Pathway", Genes = "Genes in pathway")) })
  observeEvent(input$sp_table_rows_selected, { id <- rv$spia$table$ID[input$sp_table_rows_selected]; if (length(id)) { updateSelectizeInput(session, "sp_term", choices = terms_choices(rv$spia$table), selected = id, server = TRUE) } })
  tables("sp", function() { req(rv$spia); with_genes(rv$spia$table) }, function() paste0("spia_", rv$spia$database %||% ""), function(f) { req(rv$spia); write_spia_bundle(rv$spia, f, with_genes(rv$spia$table), rv$spia$source %||% "") })

  # ---- several comparisons ----
  extra <- reactive({ fl <- input$cc_files; if (is.null(fl)) return(list()); out <- list()
    for (i in seq_len(nrow(fl))) { r <- tryCatch(standardise_de_table(read_table_auto(fl$datapath[i]))$data, error = function(e) e); n <- sub("\\.(tsv|csv|txt|tab|tabular|xlsx|diff)(\\.gz)?$", "", fl$name[i], ignore.case = TRUE)
      if (inherits(r, "error")) showNotification(sprintf("%s: %s", fl$name[i], conditionMessage(r)), type = "error", duration = 12) else out[[n]] <- r }
    out })
  cc_tables <- reactive({ run <- if (identical(rv$run$level, "dtu")) list() else rv$run_results; if (length(run)) { an <- rv$gene_ann; run <- lapply(run, function(d) { s <- standardise_de_table(d)$data; if (is.null(an)) s else apply_gene_annotation(s, an)$data }) }
    c(run, if (!length(run) && !is.null(rv$de)) stats::setNames(list(rv$de), "Loaded table"), extra()) })
  observe({ n <- names(cc_tables())      # a long name may break after an underscore
    updateCheckboxGroupInput(session, "cc_cmps", choiceNames = lapply(n, function(s) HTML(gsub("_", "_<wbr>", htmltools::htmlEscape(s), fixed = TRUE))), choiceValues = as.list(n), selected = n) })
  output$cc_note <- renderUI({ x <- rv$compare; miss <- term_set_missing_packages(input$cc_database %||% "HALLMARK", organism())
    tagList(need_note(miss), if (is.null(x)) div(class = "note-warn", if (length(cc_tables()) < 2) "Run an analysis with at least two comparisons, or add results tables in the sidebar." else tagList("Press ", strong("Compare", .noWS = "outside"), " to test every ticked comparison.")) else
      div(class = if (nlevels(x$table$Comparison) < length(x$tables)) "note-warn" else "note-ok",
          sprintf("%s returned results for %d of %d comparisons. %d sets reach adjusted p \u2264 %g in at least one.",
                  database_label(x$database), nlevels(x$table$Comparison), length(x$tables),
                  length(unique(x$table$ID[x$table$p.adjust <= num("cc_cutoff", .05)])), num("cc_cutoff", .05)),
          notes(c(x$notes, paste("Database:", x$version))))) })
  observeEvent(input$cc_run, { t <- cc_tables()[input$cc_cmps %||% character(0)]
    r <- withProgress(message = "Comparing", value = 0, tryCatch(run_compare(t, input$cc_database, input$cc_method, num("padj_cutoff", .05), num("lfc_cutoff", 1), num("basemean_cutoff", 0), isTRUE(input$cc_split), NULL, input$cc_rank %||% "auto", num("cc_min", 10), num("cc_max", 500), input$cc_padj %||% "BH",
      if (is.null(rv$de)) NULL else enrichment_symbol_map(rv$de), organism(), rv$gmt, progress = function(f, d) setProgress(f, detail = d)), error = function(e) e))
    if (inherits(r, "error")) return(fail(r, "The comparison failed")); rv$compare <- r })
  cc_obj <- reactive({ x <- rv$compare; req(x); lb <- collect_labels(input, "cc"); s <- collect_style(input, "cc"); k <- num("cc_cutoff", .05)
    switch(input$cc_plot %||% "dot", dot = make_compare_dotplot(x, num("cc_top", 5), k, s, lb$title, lb$xlab, lb$ylab),
      upset = { g <- unlist(lapply(names(x$genes), function(n) { l <- x$genes[[n]]; if (isTRUE(x$settings$split)) stats::setNames(l, paste(n, tolower(names(l)))) else stats::setNames(list(unlist(l)), n) }), recursive = FALSE); make_upset_plot(g, style = s, title = axis_label(lb$title, "Significant genes shared between comparisons"), ylab = lb$ylab) },
      upset_sets = { t <- x$table[x$table$p.adjust <= k, ]; make_upset_plot(split(t$ID, droplevels(t$Comparison)), style = s, title = axis_label(lb$title, "Enriched sets shared between comparisons"), ylab = lb$ylab, what = "gene sets") }) })
  figure("cc", cc_obj, "comparisons", function() if (identical(input$cc_plot, "dot")) max(460, min(1300, 200 + 34 * num("cc_top", 5) * 2)) else 600)
  output$cc_table <- DT::renderDT({ req(rv$compare); t <- with_genes(rv$compare$table); t <- t[order(t$p.adjust), ]; set_datatable(t, selection = "none") })
  tables("cc", function() { req(rv$compare); with_genes(rv$compare$table) }, function() paste0("compare_", rv$compare$method %||% "", "_", rv$compare$database %||% ""), function(f) { req(rv$compare); write_compare_bundle(rv$compare, f, with_genes(rv$compare$table)) })

  # ---- STRING ----
  observe({ s <- names(rv$cluster_sets); updateSelectInput(session, "sn_cluster", choices = if (length(s)) s else c("Find clusters first" = "")) })
  output$sn_note <- renderUI({ x <- rv$string; if (is.null(x)) return(div(class = "note-warn", "Choose the genes in the sidebar and press ", strong("Get network from STRING", .noWS = "outside"), "."))
    div(class = "note-ok", sprintf("%d proteins and %d interactions. ", nrow(x$nodes), nrow(x$edges)), if (is.finite(x$p)) sprintf("%s interactions would be expected for a random set of this size (p = %s).", format(x$expected), formatC(x$p, format = "g", digits = 2)), " ", a("Open this network in STRING", href = string_link(x), target = "_blank", rel = "noopener"),
      notes(c(if (length(x$missing)) sprintf("Not recognised by STRING: %s%s.", paste(utils::head(x$missing, 15), collapse = ", "), if (length(x$missing) > 15) " and others" else ""), "The p-value compares with the whole genome. Genes that are expressed in the same cells are often connected anyway, so a small p-value is common.", paste("Database:", x$version)))) })
  observeEvent(input$sn_run, { req(rv$de); d <- enrichment_gene_view(de_classified()); ids <- switch(input$sn_source %||% "all", up = d$gene_id[d$status == "Up"], down = d$gene_id[d$status == "Down"], cluster = enrichment_ids(rv$de, rv$cluster_sets[[input$sn_cluster %||% ""]] %||% character(0)), d$gene_id[d$status %in% c("Up", "Down")])
    k <- d[d$gene_id %in% ids, ]; k <- k[order(k$pvalue, -abs(k$log2FoldChange)), ]; k <- utils::head(k, num("sn_max", 100))
    r <- withProgress(message = "Asking STRING", value = .4, tryCatch(run_string(k$display_gene, stats::setNames(k$log2FoldChange, k$display_gene), organism(), if (identical(input$organism, "other")) input$sn_taxon else NULL, as.integer(input$sn_score %||% "400"), input$sn_type %||% "functional"), error = function(e) e))
    if (inherits(r, "error")) return(fail(r, "STRING")); rv$string <- r })
  sn_obj <- reactive({ req(rv$string); make_string_plot(rv$string, isTRUE(input$sn_connected), style = collect_style(input, "sn"), title = collect_labels(input, "sn")$title) })
  figure("sn", sn_obj, "string_network", function() 760)
  output$sn_table <- DT::renderDT({ req(rv$string); set_datatable(rv$string$nodes, c(gene = "Gene", protein = "Protein", stringId = "STRING id", log2FoldChange = "log2 FC"), "none") })
  output$sn_dl_csv <- downloadHandler(function() stamp_name("string_proteins", "csv"), function(f) { req(rv$string); utils::write.csv(rv$string$nodes, f, row.names = FALSE) })
  output$sn_dl_edges <- downloadHandler(function() stamp_name("string_interactions", "csv"), function(f) { req(rv$string); utils::write.csv(rv$string$edges, f, row.names = FALSE) })

  # ---- gene ids ----
  id_res <- reactiveVal(NULL)
  observeEvent(input$reset_all, id_res(NULL), ignoreInit = TRUE)
  observeEvent(input$id_degs, { req(rv$de); d <- de_classified(); updateTextAreaInput(session, "id_text", value = paste(enrichment_ids(rv$de, d$gene_id[d$status %in% c("Up", "Down")]), collapse = "\n")) })
  observeEvent(input$id_run, { x <- split_ids(input$id_text); if (!length(x)) return(showNotification("Paste some gene ids first.", type = "warning"))
    r <- tryCatch(if (identical(input$id_mode, "ids")) convert_gene_ids(x, organism(), input$id_from %||% "auto", input$id_to) else convert_orthologs(x, organism(), identical(input$id_mode, "to_human")), error = function(e) e)
    if (inherits(r, "error")) return(fail(r, "Conversion")); id_res(r) })
  output$id_note <- renderUI({ r <- id_res(); if (is.null(r)) return(div(class = "note-warn", "Paste gene ids in the sidebar and press ", strong("Convert", .noWS = "outside"), "."))
    if (!"Status" %in% colnames(r)) return(div(class = "note-ok", sprintf("%d ortholog pairs. A gene can have several orthologs; the more sources agree, the safer the pair.", nrow(r))))
    div(class = "note-ok", sprintf("Read as %s: %d of %d found, %d with several matches. %s.", attr(r, "from"), length(unique(r$Input[r$Status != "not found"])), length(unique(r$Input)), length(unique(r$Input[r$Status == "several matches"])), attr(r, "version"))) })
  output$id_table <- DT::renderDT({ req(id_res()); DT::datatable(id_res(), rownames = FALSE, selection = "none", options = list(pageLength = 25, scrollX = TRUE)) })
  output$id_dl <- downloadHandler(function() stamp_name("gene_ids", "csv"), function(f) { req(id_res()); utils::write.csv(id_res(), f, row.names = FALSE, na = "") })

  # ---- versions ----
  dbv <- reactive({ input$dbv_refresh; rv$gsea; rv$enrich_db; rv$settest; rv$gsva; gene_set_versions(organism()) })
  output$dbv_table <- DT::renderDT(DT::datatable(dbv(), rownames = FALSE, selection = "none", options = list(pageLength = 50, scrollX = TRUE)))
  output$dbv_dl <- downloadHandler(function() stamp_name("gene_set_databases", "csv"), function(f) utils::write.csv(dbv(), f, row.names = FALSE))
}
