# =============================================================================
# make_readme_figures.R -- redraw the gallery figures shown in the README
# (man/figures/gallery_*.png) from the bundled example enrichment tables, with the
# app's own gallery code at its default sizes (80 dpi). Run from the repository
# root after data-raw/make_example_enrichment.R:
#
#   Rscript data-raw/make_readme_figures.R
# =============================================================================
suppressPackageStartupMessages(invisible(source("app.R"))); attach(dex)      # the functions of the app
de <- standardise_de_table(example_results("deseq2")$de)$data
tabs <- import_enrichment_files(example_enrichment_files("data/example_enrichment"), de = de)$tables
fc <- stats::setNames(de$log2FoldChange, de$display_gene)
fc <- fc[!is.na(fc) & !duplicated(names(fc))]
figs <- list(score_bar = "BP", score_dot = "BP", go3_h = NULL, go3_v = NULL, sankey = "BP",
             kegg_class = NULL, cnet = "MF", emap = "BP")
# Fewer terms and genes than the defaults where every gene has a label, more in the enrichment map.
opts <- list(sankey = list(top_n = 6, max_genes = 40), cnet = list(top_n = 6, max_genes = 50), emap = list(top_n = 20))
# The KEGG example table is built locally only (KEGG data are not redistributed);
# without it the KEGG figure is left as it is.
if (!"KEGG" %in% names(tabs)) figs$kegg_class <- NULL
for (f in names(figs)) {
  obj <- build_gallery_figure(f, tabs, figs[[f]], if (is.null(opts[[f]])) list() else opts[[f]], fc = fc)
  sz <- gallery_figure_size(f)
  out <- file.path("man", "figures", paste0("gallery_", f, ".png"))
  export_plot(obj, out, "png", sz[1], sz[2], 80)
  cat("wrote", out, "\n")
}
