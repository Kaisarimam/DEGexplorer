# =============================================================================
# DEGexplorer -- an interactive workbench for RNA-seq differential expression
#
#   Differential expression (groups, interactions, time courses), transcript usage |
#   volcano | MA | scatter | PCA | heatmap | gene clusters |
#   GO/KEGG/MSigDB over-representation and GSEA | gene intelligence
#
# Run with:   shiny::runApp()      (from this directory)
#        or:  R -e 'shiny::runApp("path/to/DEGexplorer", launch.browser = TRUE)'
#
# Licence: MIT. See LICENSE.
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(DT)
  library(readr)
  library(RColorBrewer)
  library(matrixStats)
  library(grid)
})

# The interface is built with these three; without them the app cannot start.
local({
  miss <- Filter(function(p) !requireNamespace(p, quietly = TRUE), c("shinyjs", "colourpicker", "shinythemes"))
  if (length(miss)) stop("DEGexplorer needs these packages: ", paste(miss, collapse = ", "), ".\nRun:  install.packages(c(",
                         paste0('"', miss, '"', collapse = ", "), "))\nor  source(\"install_dependencies.R\")", call. = FALSE)
})
# Optional at load time; the app reports precisely what is missing where used.
for (p in c("openxlsx", "gridExtra", "plotly")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message(sprintf("Package '%s' is not installed; %s will be unavailable. Run install.packages(\"%s\").", p,
                    c(openxlsx = "Excel files", gridExtra = "some two-panel figures", plotly = "interactive plots")[[p]], p))
  }
}

# ---- locate files relative to the app directory ----------------------------
# shiny::runApp() evaluates app.R in its own environment while the modules
# below are sourced into the global environment, so these two helpers are
# assigned globally to keep them visible to every module.
local({
  d <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(d) || !nzchar(d)) d <- getwd()
  assign("APP_DIR", normalizePath(d, mustWork = FALSE), envir = globalenv())
})

#' Resolve a path inside the app directory, falling back to the working
#' directory so the app runs from either location.
assign("app_file", function(...) {
  p <- file.path(get("APP_DIR", envir = globalenv()), ...)
  if (file.exists(p)) return(p)
  p2 <- file.path(getwd(), ...)
  if (file.exists(p2)) return(p2)
  p
}, envir = globalenv())

# ---- load modules -----------------------------------------------------------
for (f in c("hosting.R", "utils_io.R", "utils_normalise.R", "utils_theme.R", "utils_export.R",
            "plots_de.R", "plots_qc.R", "enrichment.R", "enrichment_tables.R",
            "plots_enrichment.R", "gene_report.R", "design_models.R", "gsea.R", "clusters.R", "interactive.R",
            "sheet_editor.R", "organisms.R", "annotation_sources.R", "transcripts.R",
            "de_analysis.R", "dtu.R", "de_qc.R", "de_report.R", "analysis_ui.R", "analysis_server.R",
            "gene_explorer.R", "gene_set_tabs.R",
            "ui.R", "server.R")) {
  source(app_file("R", f), local = FALSE, encoding = "UTF-8")
}

shinyApp(ui = app_ui(), server = app_server)
