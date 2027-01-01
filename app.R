# =============================================================================
# DEGexplorer -- an interactive workbench for RNA-seq differential expression
#
#   Differential expression (groups, interactions, time courses), transcript usage |
#   volcano | MA | scatter | PCA | heatmap | gene clusters |
#   enrichment (ORA, goseq, GSEA, CAMERA, ROAST, GSVA, SPIA) | gene intelligence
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
  if (!nzchar(system.file(package = p))) {   # checked, not loaded: they are loaded when first used
    message(sprintf("Package '%s' is not installed; %s will be unavailable. Run install.packages(\"%s\").", p,
                    c(openxlsx = "Excel files", gridExtra = "some two-panel figures", plotly = "interactive plots")[[p]], p))
  }
}

# ---- the app's own environment ----------------------------------------------
# Every function of the app lives here and not in the workspace, so running it from
# RStudio neither fills the Environment pane nor overwrites anything of yours.
dex <- new.env(parent = globalenv())
dex$APP_DIR <- normalizePath(mustWork = FALSE, local({   # runApp() sets the working directory; source("path/app.R") does not
  d <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (file.exists(file.path("R", "server.R")) || is.null(d) || !nzchar(d)) getwd() else d
}))

# Path inside the app directory, falling back to the working directory.
dex$app_file <- local(function(...) {
  p <- file.path(APP_DIR, ...); p2 <- file.path(getwd(), ...)
  if (!file.exists(p) && file.exists(p2)) p2 else p
}, envir = dex)

# ---- load modules -----------------------------------------------------------
for (f in c("hosting.R", "help.R", "utils_io.R", "input_formats.R", "utils_normalise.R", "utils_theme.R", "utils_export.R",
            "plots_de.R", "plots_qc.R", "enrichment.R", "gene_sets.R", "enrichment_tables.R",
            "plots_enrichment.R", "gene_report.R", "design_models.R", "examples.R", "gsea.R", "gene_set_methods.R", "gene_set_export.R", "clusters.R", "interactive.R",
            "sheet_editor.R", "organisms.R", "annotation_sources.R", "transcripts.R",
            "de_analysis.R", "dtu.R", "de_qc.R", "de_report.R", "analysis_ui.R", "analysis_server.R",
            "gene_explorer.R", "gene_set_tabs.R", "enrichment_tabs.R",
            "ui.R", "server.R")) {
  source(dex$app_file("R", f), local = dex, encoding = "UTF-8")
}

shinyApp(ui = dex$app_ui(), server = dex$app_server)
