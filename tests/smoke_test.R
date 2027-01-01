# =============================================================================
# smoke_test.R -- end-to-end checks against the public example studies.
#
#   Rscript tests/smoke_test.R        (from the repository root)
#
# Exits non-zero on the first failure so CI catches regressions.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(pheatmap)
  library(readr); library(RColorBrewer); library(matrixStats); library(grid)
})

root <- if (file.exists("app.R")) "." else ".."
app_file <- function(...) file.path(root, ...)
for (f in c("hosting.R", "help.R", "utils_io.R", "input_formats.R", "utils_normalise.R", "utils_theme.R", "utils_export.R", "organisms.R",
            "plots_de.R", "plots_qc.R", "enrichment.R", "gene_sets.R", "enrichment_tables.R",
            "plots_enrichment.R", "gene_report.R", "design_models.R", "examples.R", "gsea.R", "gene_set_methods.R", "gene_set_export.R", "clusters.R", "interactive.R", "de_analysis.R",
            "annotation_sources.R", "transcripts.R", "dtu.R", "de_qc.R", "de_report.R", "gene_explorer.R")) {
  source(file.path(root, "R", f))
}

ok <- 0L
has <- function(...) all(vapply(c(...), requireNamespace, NA, quietly = TRUE)); near <- function(a, b, tol = 1e-10) length(a) == length(b) && max(abs(a - b)) <= tol
check <- function(label, expr) {
  res <- tryCatch(isTRUE(expr), error = function(e) {
    cat("FAIL ", label, " -- ", conditionMessage(e), "\n", sep = ""); FALSE
  })
  if (res) { cat("ok   ", label, "\n", sep = ""); ok <<- ok + 1L }
  else { cat("FAIL ", label, "\n", sep = ""); quit(status = 1L) }
}

d <- function(f) file.path(root, "data", f)

# ---- 1. readers and format detection ---------------------------------------

study <- function(f) d(file.path("example_studies", f))      # human macrophages, IFN-gamma against naive, 5 donors
deseq_raw <- read_table_auto(study("macrophage_IFNg_vs_naive_DESeq2.tsv.gz"))
limma_raw <- read_table_auto(study("macrophage_IFNg_vs_naive_limma.tsv.gz"))

check("DESeq2 file is recognised", guess_de_pipeline(deseq_raw) == "DESeq2")
check("limma file is recognised", grepl("limma", guess_de_pipeline(limma_raw)))

# result-table layouts (annotated, plain, DEGs only)
as_file <- function(x) { f <- tempfile(fileext = ".tsv"); utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE); f }
plain_raw <- read_table_auto(as_file(example_results("limma_results")$de))
filt_raw  <- read_table_auto(as_file(example_results("limma_filtered")$de))

i_ann  <- describe_de_table(limma_raw, "x.limma.annotated.tsv")
i_res  <- describe_de_table(plain_raw, "x.limma.results.tsv")
i_filt <- describe_de_table(filt_raw,  "x.limma.results_filtered.tsv")
i_ds2  <- describe_de_table(deseq_raw, "x.deseq2.annotated.tsv")

check("limma annotated layout recognised",
      i_ann$tool == "limma" && i_ann$annotated && !i_ann$filtered)
check("limma plain results layout recognised",
      i_res$tool == "limma" && !i_res$annotated && !i_res$filtered)
check("limma DEGs-only layout recognised",
      i_filt$tool == "limma" && i_filt$filtered)
check("DESeq2 layout recognised", i_ds2$tool == "deseq2" && i_ds2$pipeline == "DESeq2")
check("filtered table raises a warning note", length(i_filt$notes) > 0)
check("symbol-less table is flagged",
      any(grepl("No gene symbols", i_res$notes)))
check("all three limma flavours share the statistics columns",
      identical(detect_de_columns(plain_raw)$log2FoldChange, "logFC") &&
      identical(detect_de_columns(filt_raw)$padj, "adj.P.Val"))

# annotation back-fill
ann_map <- read_gene_annotation(study("macrophage_IFNg_vs_naive_limma.tsv.gz"))
check("annotation map built", nrow(ann_map) == nrow(limma_raw) &&
      all(c("gene_id", "gene_name") %in% colnames(ann_map)))
plain_std <- standardise_de_table(plain_raw)
check("plain results have no symbols",
      all(plain_std$data$display_gene == plain_std$data$gene_id))
filled <- apply_gene_annotation(plain_std$data, ann_map)
check("symbols filled in from the annotation file", filled$n_filled > 10000)
check("filled table now shows symbols",
      sum(filled$data$display_gene != filled$data$gene_id) == filled$n_filled)
check("annotation never overwrites existing symbols",
      apply_gene_annotation(standardise_de_table(limma_raw)$data, ann_map)$n_filled == 0)

# enrichment background
filt_std <- standardise_de_table(filt_raw)$data
check("filtered table alone gives a tiny universe",
      length(enrichment_universe(filt_std)) == nrow(filt_raw) && nrow(filt_raw) < nrow(plain_raw) / 5)
check("unfiltered file restores the universe",
      setequal(enrichment_universe(filt_std, plain_raw$gene_id), plain_raw$gene_id))
check("count matrix is used as a fallback background",
      length(enrichment_universe(filt_std, NULL, paste0("G", 1:9000))) == 9000)

de_d <- standardise_de_table(deseq_raw)
de_l <- standardise_de_table(limma_raw)

check("DESeq2 maps to the canonical schema",
      all(c("gene_id", "log2FoldChange", "pvalue", "padj", "baseMean", "display_gene")
          %in% colnames(de_d$data)))
check("limma maps logFC -> log2FoldChange", de_l$mapping$log2FoldChange == "logFC")
check("limma maps adj.P.Val -> padj", de_l$mapping$padj == "adj.P.Val")
check("limma AveExpr is linearised", any(grepl("log-scaled", de_l$notes)))
check("both tables have the same gene count", nrow(de_d$data) == nrow(de_l$data))
check("gene ids are unique", !anyDuplicated(de_d$data$gene_id))
check("display_gene never empty", all(nzchar(de_d$data$display_gene)))

# ---- 2. matrices ------------------------------------------------------------

ex1 <- example_results("deseq2")
cnt <- list(matrix = ex1$counts, annotation = ex1$counts_ann); len <- list(matrix = ex1$lengths); meta <- ex1$meta

check("count matrix parsed", is.matrix(cnt$matrix) && ncol(cnt$matrix) == 10)
check("gene_name column captured separately", !is.null(cnt$annotation))
check("length matrix aligns to counts",
      length(intersect(rownames(cnt$matrix), rownames(len$matrix))) > 20000)
check("sample sheet has a condition column", "condition" %in% colnames(meta))
check("sample ids match matrix columns", all(meta$sample %in% colnames(cnt$matrix)))

# ---- 3. normalisation -------------------------------------------------------

tpm  <- normalise_counts(cnt$matrix, len$matrix, "tpm")
cpm  <- normalise_counts(cnt$matrix, NULL, "cpm")
fpkm <- normalise_counts(cnt$matrix, len$matrix, "fpkm")
ds2  <- normalise_counts(cnt$matrix, NULL, "deseq2")
tmm  <- normalise_counts(cnt$matrix, NULL, "tmm")

check("TPM sums to 1e6 per sample", all(abs(colSums(tpm) - 1e6) < 1))
check("CPM sums to 1e6 per sample", all(abs(colSums(cpm) - 1e6) < 1))
check("FPKM is finite and non-negative", all(is.finite(fpkm)) && min(fpkm) >= 0)
check("DESeq2 size factors are positive", all(deseq2_size_factors(cnt$matrix) > 0))
check("TMM factors multiply to 1", abs(prod(tmm_norm_factors(cnt$matrix)) - 1) < 1e-8)
check("DESeq2 normalisation preserves dimensions", all(dim(ds2) == dim(cnt$matrix)))
check("TPM without lengths is refused",
      inherits(tryCatch(normalise_counts(cnt$matrix, NULL, "tpm"), error = function(e) e), "error"))

# ---- 4. DE classification ---------------------------------------------------

cls <- classify_degs(de_d$data, 0.05, 1)
check("classification yields Up/Down/NS", all(levels(cls$status) == c("Up", "Down", "NS")))
check("significant genes found", sum(cls$status != "NS") > 0)
check("stricter cutoff yields no more genes",
      sum(classify_degs(de_d$data, 0.01, 2)$status != "NS") <= sum(cls$status != "NS"))

sig <- significant_degs(cls)
check("significant genes sorted by adjusted p", !is.unsorted(sig$padj, na.rm = TRUE))

# ---- 5. gene selection ------------------------------------------------------

check("top-N selection honours N", length(resolve_gene_selection("top_n", cls, 10)) == 10)
check("up-only selection is all Up",
      all(cls$status[match(resolve_gene_selection("top_up", cls, 5), cls$gene_id)] == "Up"))
check("down-only selection is all Down",
      all(cls$status[match(resolve_gene_selection("top_down", cls, 5), cls$gene_id)] == "Down"))
m <- match_user_genes("IFIT1, MX1, NOT_A_REAL_GENE", de_d$data)
check("pasted symbols matched", length(m$ids) == 2)
check("unmatched genes reported", identical(m$missing, "NOT_A_REAL_GENE"))

# ---- 6. plots ---------------------------------------------------------------

labs <- head(sig$gene_id, 8)
check("volcano builds", inherits(make_volcano(cls, label_ids = labs), "ggplot"))
check("MA builds", inherits(make_ma(cls, label_ids = labs), "ggplot"))

sdf <- group_mean_expression(fpkm, meta, "naive", "IFNg")
check("group means computed for every gene", nrow(sdf) == nrow(fpkm))
check("scatter builds",
      inherits(make_expression_scatter(sdf, cls, label_ids = labs), "ggplot"))

pca <- run_pca(log2(cpm + 1), ntop = 500)
check("PCA returns scores for every sample", nrow(pca$scores) == ncol(cpm))
check("PCA variance sums to ~100%", abs(sum(pca$percent) - 100) < 1e-6)
check("PCA plot builds", inherits(make_pca_plot(pca, meta), "ggplot"))
check("scree plot builds", inherits(make_scree_plot(pca), "ggplot"))

# ---- 7. heatmap, including the reference-left ordering -----------------------

vst <- log2(cpm + 1)
hm <- make_heatmap(head(sig$gene_id, 30), vst, meta, de_d$data,
                   reference = "naive", cluster_cols = FALSE)
cond <- meta$condition[match(hm$samples, meta$sample)]
n_ctrl <- sum(cond == "naive")
check("heatmap plots the requested genes", hm$n_genes == 30)
check("reference (control) samples occupy the leftmost columns",
      all(cond[seq_len(n_ctrl)] == "naive"))
check("IFNg samples occupy the rightmost columns",
      all(cond[(n_ctrl + 1):length(cond)] == "IFNg"))

hm_all <- make_heatmap(NULL, vst, meta, de_d$data, all_genes = TRUE,
                       reference = "naive", max_genes = 500)
check("all-genes heatmap respects the row cap", hm_all$n_genes == 500)
check("all-genes heatmap reports truncation", isTRUE(hm_all$truncated))
check("all-genes mode includes non-significant genes",
      hm_all$n_requested > sum(cls$status != "NS"))

# ---- 8. export --------------------------------------------------------------

tmp_t <- tempfile(fileext = ".tiff"); tmp_p <- tempfile(fileext = ".pdf")
export_plot(make_volcano(cls), tmp_t, "tiff", 6, 5, 150)
export_plot(hm$plot, tmp_p, "pdf", 6, 5)
check("TIFF written", file.exists(tmp_t) && file.size(tmp_t) > 5000)
check("PDF written from a pheatmap", file.exists(tmp_p) && file.size(tmp_p) > 2000)

# Shiny hands downloadHandler a temp path with NO extension, and the enrichment
# tab can produce a stacked gtable rather than a ggplot -- both must export to
# PDF as readily as to TIFF.
is_pdf <- function(f) identical(readBin(f, "raw", 4L), as.raw(c(0x25, 0x50, 0x44, 0x46)))
stacked <- gridExtra::arrangeGrob(make_volcano(cls), make_ma(cls), ncol = 1)
for (nm in c("ggplot", "gtable", "pheatmap")) {
  obj <- switch(nm, ggplot = make_volcano(cls), gtable = stacked, pheatmap = hm$plot)
  fp <- tempfile(); ft <- tempfile()            # deliberately extension-less
  export_plot(obj, fp, "pdf", 8, 7, 300)
  export_plot(obj, ft, "tiff", 8, 7, 150)
  check(paste0("PDF export from a ", nm, " is a real PDF"),
        file.size(fp) > 2000 && is_pdf(fp))
  check(paste0("TIFF export from a ", nm), file.size(ft) > 5000)
  unlink(c(fp, ft))
}

fe <- tempfile()
err <- export_plot_safe(NULL, fe, "pdf", 6, 5, 300)
check("a failed export still returns a readable PDF",
      is.character(err) && file.size(fe) > 500 && is_pdf(fe))
unlink(fe)

tmp_csv <- tempfile(fileext = ".csv")
write_matrix_file(head(tpm, 100), tmp_csv, "csv", annotation = cnt$annotation)
back <- read_table_auto(tmp_csv)
check("matrix round-trips through CSV", nrow(back) == 100)
unlink(c(tmp_t, tmp_p, tmp_csv))

# ---- 8b. GTF / GFF3 annotation ---------------------------------------------

# Small GENCODE-style fixtures: versioned ids, gene + transcript + exon rows,
# header comments; plus an Ensembl-style GFF3 and a transcript-only GTF.
gtf_src <- utils::head(limma_raw[!is.na(limma_raw$gene_name) & nzchar(limma_raw$gene_name), ], 120)
gtf_lines <- c("#!genome-build GRCh38")
for (i in seq_len(nrow(gtf_src))) {
  at <- sprintf(paste0('gene_id "%s.%d"; gene_version "%d"; gene_name "%s"; ',
                       'gene_source "havana"; gene_biotype "%s"; level 2;'),
                gtf_src$gene_id[i], i %% 9 + 1, i %% 9 + 1, gtf_src$gene_name[i],
                if (i %% 3 == 0) "lncRNA" else "protein_coding")
  row <- function(ft, a) paste(gtf_src$chromosome[i], "HAVANA", ft, 1000 * i,
                               1000 * i + 800, ".", "+", ".", a, sep = "\t")
  gtf_lines <- c(gtf_lines, row("gene", at),
                 row("transcript", paste0(at, sprintf(' transcript_id "ENST%08d.1";', i))),
                 row("exon", paste0(at, sprintf(' transcript_id "ENST%08d.1"; exon_number 1;', i))))
}
f_gtf <- tempfile(fileext = ".gtf"); writeLines(gtf_lines, f_gtf)
f_gz  <- tempfile(fileext = ".gtf.gz")
local({ cn <- gzfile(f_gz, "wt"); writeLines(gtf_lines, cn); close(cn) })
f_tx  <- tempfile(fileext = ".gtf")
writeLines(grep("\ttranscript\t|^#", gtf_lines, value = TRUE), f_tx)
f_gff <- tempfile(fileext = ".gff3")
writeLines(c("##gff-version 3", vapply(seq_len(60), function(i)
  paste(gtf_src$chromosome[i], "ensembl", "gene", 1000 * i, 1000 * i + 800, ".", "-", ".",
        sprintf("ID=gene:%s;Name=%s;biotype=protein_coding;description=test%%20gene",
                gtf_src$gene_id[i], gtf_src$gene_name[i]), sep = "\t"),
  character(1))), f_gff)

check("plain GTF recognised by content", is_gtf_file(f_gtf))
check("gzipped GTF recognised", is_gtf_file(f_gz))
check("GFF3 recognised", is_gtf_file(f_gff))
check("a TSV is not mistaken for a GTF", !is_gtf_file(study("macrophage_IFNg_vs_naive_limma.tsv.gz")))

g <- read_gtf_annotation(f_gtf)
check("GTF keeps one row per gene", nrow(g) == nrow(gtf_src))
check("GTF yields gene ids and symbols",
      all(c("gene_id", "gene_name") %in% colnames(g)) && all(!is.na(g$gene_name)))
check("GTF yields the locus", all(c("chromosome", "start", "end", "strand") %in% colnames(g)))
check("GTF yields extra attributes",
      all(c("gene_biotype", "gene_version") %in% colnames(g)))
check("transcript and exon rows did not become genes", !any(duplicated(g$gene_id)))
check("GTF source recorded", identical(attr(g, "source"), "GTF"))
check("gzipped GTF parses identically", identical(read_gtf_annotation(f_gz), g))
check("transcript-only GTF still yields genes",
      nrow(read_gtf_annotation(f_tx)) == nrow(gtf_src))

gf <- read_gtf_annotation(f_gff)
check("GFF3 strips the 'gene:' id prefix", all(grepl("^ENSG[0-9]+$", gf$gene_id)))
check("GFF3 reads Name as the symbol", all(!is.na(gf$gene_name)))
check("GFF3 percent-encoding decoded", any(grepl(" ", gf$description, fixed = TRUE)))
check("GFF3 source recorded", identical(attr(gf, "source"), "GFF3"))

check("read_gene_annotation dispatches on content",
      identical(read_gene_annotation(f_gtf), g))

# version-suffix tolerance: GENCODE ids vs unversioned pipeline ids
check("GTF ids carry versions, DE ids do not",
      all(grepl("\\.[0-9]+$", g$gene_id)) && !any(grepl("\\.", plain_std$data$gene_id)))
gfill <- apply_gene_annotation(plain_std$data, g)
check("versioned GTF ids still match unversioned DE ids", gfill$n_filled == nrow(gtf_src))
check("GTF attributes land on the DE table",
      all(c("chromosome", "strand", "gene_biotype") %in% colnames(gfill$data)))
check("a GTF alone removes the need for an id/symbol table",
      sum(gfill$data$display_gene != gfill$data$gene_id) == nrow(gtf_src))

# ---- 9. enrichment results table -------------------------------------------

set.seed(42)
fake_enrich <- local({
  n <- 6
  gl <- replicate(n, paste(sample(de_d$data$gene_id, sample(c(2, 5, 200), 1)), collapse = "/"))
  data.frame(ID = paste0("GO:", 1:n), Description = paste("term", 1:n),
             GeneRatio = paste0(6:(5 + n), "/1420"), RichFactor = runif(n),
             pvalue = runif(n, 1e-7, 1e-3), p.adjust = runif(n, 1e-5, 0.01),
             geneID = gl, Count = sample(2:200, n, TRUE), stringsAsFactors = FALSE)
})

etb <- enrich_result_table(fake_enrich, de_d$data, "Up")
check("enrichment table gains a gene symbol column", "geneName" %in% colnames(etb))
check("enrichment table keeps the Ensembl id column", "geneID" %in% colnames(etb))
check("gene columns sit at the end next to Count",
      tail(colnames(etb), 4)[1] == "Count" && tail(colnames(etb), 1) == "Direction")
check("symbols resolved where the DE table knows them",
      any(!grepl("^ENSG", unlist(strsplit(etb$geneName, "/")))))
check("unknown ids fall back to the Ensembl accession",
      all(lengths(strsplit(etb$geneName, "/")) == lengths(strsplit(etb$geneID, "/"))))
check("export table carries no HTML",
      !any(grepl("<", c(etb$geneName, etb$geneID), fixed = TRUE)))

fmt <- format_enrich_numbers(etb)
check("wide numerics rounded for display", all(nchar(format(fmt$RichFactor)) <= 6))
check("p-values stay numeric, so the tables sort by value", is.numeric(fmt$p.adjust) && is.numeric(fmt$pvalue))
pc <- p_value_columns(data.frame(Gene = "a", `P value` = 1e-9, `adj. P` = 1e-8, pvalue = "x", check.names = FALSE))
check("p-values shown in scientific notation", identical(pc$targets, list(1L, 2L)) && grepl("toExponential", pc$render))
dt_t <- deg_display_table(classify_degs(de_d$data, 0.05, 1, 0))
check("results table is ordered by numeric adjusted p", is.numeric(dt_t$`adj. P`) && !is.unsorted(dt_t$`adj. P`, na.rm = TRUE))

cells <- collapsible_gene_cell(etb$geneName)
long  <- lengths(strsplit(etb$geneName, "/")) > 3
check("long gene lists collapse into <details>", all(grepl("^<details", cells[long])))
check("short gene lists stay plain", all(grepl("^<span", cells[!long])))
check("collapsed cells still contain every gene",
      all(mapply(function(cell, src) {
        all(vapply(strsplit(src, "/")[[1]], function(g) grepl(g, cell, fixed = TRUE), logical(1)))
      }, cells, etb$geneName)))
check("the toggle reports how many are hidden", all(grepl("more</span>", cells[long])))
check("friendly headers applied",
      identical(enrich_table_colnames(etb)[match(c("geneName", "geneID"), colnames(etb))],
                c("Genes", "Ensembl IDs")))

# KEGG is the one database clusterProfiler runs on Entrez ids: those native
# accessions get their own column, and no other database gains an empty one.
kegg_fake <- local({
  ens <- fake_enrich$geneID
  ent <- vapply(strsplit(ens, "/"), function(x)
    paste(seq_along(x) + 1000L, collapse = "/"), character(1))
  cbind(fake_enrich[, setdiff(colnames(fake_enrich), "geneID")],
        geneID = ent, geneID_ensembl = ens, stringsAsFactors = FALSE)
})
ktb <- enrich_result_table(kegg_fake, de_d$data, "Up")
check("KEGG keeps its Entrez ids in their own column", "entrezID" %in% colnames(ktb))
check("Entrez column header is labelled",
      enrich_table_colnames(ktb)[match("entrezID", colnames(ktb))] == "Entrez IDs")
check("KEGG geneID column still holds Ensembl accessions",
      all(grepl("^ENS", vapply(strsplit(ktb$geneID, "/"), `[`, character(1), 1))))
check("Entrez ids align one-to-one with the symbols",
      all(lengths(strsplit(ktb$entrezID, "/")) == lengths(strsplit(ktb$geneName, "/"))))
check("Entrez ids survive untouched",
      identical(ktb$entrezID, kegg_fake$geneID))
check("non-KEGG results gain no empty Entrez column", !"entrezID" %in% colnames(etb))
check("every gene column is collapsible",
      all(vapply(intersect(ENRICH_GENE_COLS, colnames(ktb)),
                 function(cl) all(grepl("^<(details|span)", collapsible_gene_cell(ktb[[cl]]))),
                 logical(1))))
check("Entrez column exports as plain text",
      !any(grepl("<", ktb$entrezID, fixed = TRUE)))

# ---- 10. gene report --------------------------------------------------------

L <- gene_resource_links("IFIT1", "ENSG00000185745")
check("resource links generated", length(L) >= 12 && all(grepl("^https://", unlist(L))))
check("literature query includes context",
      grepl("T cell", literature_query("IFIT1", "T cell, interferon")))
tbl <- gene_link_table(head(sig$gene_id, 5), de_d$data)
check("link table built", nrow(tbl) == 5 && "Resources" %in% colnames(tbl))
html <- build_gene_report(head(sig$gene_id, 5), de_d$data)
check("HTML report built", nchar(html) > 5000 && grepl("</html>", html))
check("report contains gene symbols", grepl(sig$display_gene[1], html, fixed = TRUE))

# ---- 10b. bundled GO release ------------------------------------------------

check("GO release databases are offered", all(GO_RELEASE_DATABASES %in% ENRICH_DATABASES))
check("GO release version is read", grepl("^\\d{4}-\\d{2}-\\d{2}$", go_release_version()))
gr <- go_release_term2gene("GOREL_BP", stats::setNames(de_d$data$display_gene, de_d$data$gene_id))
check("GO release gene sets are keyed by the table's Ensembl ids",
      nrow(gr$t2g) > 10000 && all(grepl("^ENSG", gr$t2g$gene)))
check("GO release sets carry term names", "GO:0060337" %in% gr$t2n$term)
check("IFIT1 is not in GO:0060337 in this release",
      !any(de_d$data$display_gene[match(gr$t2g$gene[gr$t2g$term == "GO:0060337"],
                                        de_d$data$gene_id)] %in% "IFIT1"))
check("GO release needs no org.Hs.eg.db",
      !length(enrichment_missing_packages("GOREL_BP")) || !HAS_CLUSTERPROFILER)

# ---- 11. enrichment gallery -------------------------------------------------

demo_f <- example_enrichment_files(d("example_enrichment"))
check("three GO demo tables are shipped and no KEGG data", length(demo_f) == 3 &&
        !any(grepl("pathway", basename(demo_f))))
gimp <- import_enrichment_files(demo_f, de = de_d$data)
gt   <- gimp$tables
check("demo tables import as GO BP/CC/MF from their file names",
      identical(names(gt), c("BP", "CC", "MF")) && all(vapply(gt, nrow, 1L) > 50))
check("demo tables are in the standard nine-column layout",
      all(vapply(demo_f, function(f) identical(colnames(utils::read.csv(f, check.names = FALSE)),
                                               GALLERY_STD_COLS), logical(1))))
demo_genes <- unique(unlist(strsplit(unlist(lapply(gt, `[[`, "geneID")), "/", fixed = TRUE)))
demo_sig <- significant_degs(cls)
check("every gene in the demo tables is a DEG of the bundled demo data",
      length(demo_genes) > 50 && all(demo_genes %in% demo_sig$display_gene))
check("significance defaults to adjusted p, and p-value is the looser option",
      all(gallery_sig(gt$BP)$p.adjust <= 0.05) &&
      nrow(gallery_sig(gt$BP, "pvalue")) > nrow(gallery_sig(gt$BP)))
check("enrichment score is -log10(p)",
      isTRUE(all.equal(gt$BP$Score[1], -log10(gt$BP$pvalue[1]))))
check("gene ratios are evaluated without eval()",
      isTRUE(all.equal(ratio_to_numeric(c("8/90", "0.25", "x")), c(8 / 90, 0.25, NA))))
gal_fc <- stats::setNames(de_d$data$log2FoldChange, de_d$data$display_gene)

# importing tables written by other tools
alien <- data.frame(Category = c("GOTERM_BP_DIRECT", "GOTERM_CC_DIRECT", "KEGG_PATHWAY"),
                    Term = c("GO:0006955~immune response", "GO:0005886~plasma membrane",
                             "hsa04110:Cell cycle"),
                    PValue = c(1e-4, 2e-3, 0.03), Genes = c("A, B, C", "A, D", "E, F"),
                    FDR = c(0.01, 0.04, 0.2), stringsAsFactors = FALSE)
al <- split_enrichment_by_database(standardise_enrich_table(alien))
check("a DAVID-style table is split into its databases",
      setequal(names(al), c("BP", "CC", "KEGG")) && al$BP$ID == "GO:0006955" &&
      al$BP$Description == "immune response" && al$BP$geneID == "A/B/C" && al$BP$Count == 3 &&
      al$KEGG$ID == "hsa04110")
tmpx <- file.path(tempdir(), "my.go.MF.all.csv")
utils::write.csv(gallery_export_table(head(gt$MF, 40)), tmpx, row.names = FALSE)
imp <- import_enrichment_files(tmpx)
check("database is recognised from the file name on import",
      identical(names(imp$tables), "MF") && nrow(imp$tables$MF) == 40)
check("an unidentifiable table is reported, not guessed",
      { f2 <- file.path(tempdir(), "results.csv"); file.copy(tmpx, f2, overwrite = TRUE)
        r <- import_enrichment_files(f2); !length(r$tables) && any(grepl("could not tell", r$notes)) })
check("the sidebar hint settles an unidentifiable table",
      identical(names(import_enrichment_files(file.path(tempdir(), "results.csv"), hint = "CC")$tables), "CC"))
unlink(c(tmpx, file.path(tempdir(), "results.csv")))

check("KEGG classes are derived from pathway ids",
      identical(kegg_pathway_class(c("hsa00010", "hsa03010", "hsa04514", "hsa04110", "hsa04713",
                                     "hsa03320", "hsa05217", "hsa04141", "Cell cycle")),
                c("Metabolism", "Genetic Information Processing",
                  "Environmental Information Processing", "Cellular Processes",
                  "Organismal Systems", "Organismal Systems", "Human Diseases",
                  "Genetic Information Processing", "Unclassified")))

# every table-driven figure builds and renders. No KEGG table is shipped (KEGG data
# may not be redistributed), so the KEGG-class figure gets a stand-in table: real
# pathway-id formats (which carry the class), placeholder names, genes from GO BP.
if (is.null(gt$KEGG)) {
  kk <- head(gt$BP, 12)
  kk$ID <- c("hsa00010", "hsa03010", "hsa04514", "hsa04110", "hsa04713", "hsa05217",
             "hsa04141", "hsa03320", "hsa04060", "hsa04620", "hsa05164", "hsa04630")[seq_len(nrow(kk))]
  kk$Description <- paste("Test pathway", seq_len(nrow(kk)))
  gt$KEGG <- kk
}
gal_figs <- c(score_bar = "BP", score_dot = "CC", go3_h = NA, go3_v = NA, sankey = "BP",
              kegg_class = NA, cnet = "MF", emap = "BP")
for (fg in names(gal_figs)) {
  db <- if (is.na(gal_figs[[fg]])) NULL else gal_figs[[fg]]
  fp <- tempfile()
  r <- tryCatch({
    p <- build_gallery_figure(fg, gt, db, list(show_values = TRUE), fc = gal_fc)
    export_plot(p, fp, "png", 8, 6, 72); inherits(p, "ggplot") && file.size(fp) > 5000
  }, error = function(e) { cat("     ", conditionMessage(e), "\n"); FALSE })
  check(paste0("gallery figure renders: ", fg), r)
  unlink(fp)
}
check("PNG export is a real PNG",
      { fp <- tempfile(); export_plot(make_volcano(cls), fp, "png", 5, 4, 72)
        identical(readBin(fp, "raw", 4L), as.raw(c(0x89, 0x50, 0x4e, 0x47))) })
check("three-ontology frame keeps BP, CC, MF order with n terms each",
      { g3 <- go_three_df(gt, 5); identical(as.integer(table(g3$Ontology)), c(5L, 5L, 5L)) &&
        identical(levels(g3$Ontology), c("BP", "CC", "MF")) })
check("Sankey caps the gene count and says so",
      { p <- make_sankey_dot(gt$BP, top_n = 30, max_genes = 12)
        attr(p, "n_genes") == 12 && attr(p, "n_dropped") > 0 })
check("a cutoff nothing passes gives a clear message",
      grepl("No terms pass", tryCatch(make_score_barplot(gt$KEGG, cutoff = 1e-30),
                                      error = function(e) conditionMessage(e))))
check("figures cope with a single term",
      inherits(make_native_emap(gt$KEGG, top_n = 1), "ggplot") &&
      inherits(make_sankey_dot(gt$KEGG, top_n = 1), "ggplot") &&
      inherits(make_circular_cnet(gt$KEGG, top_n = 1), "ggplot"))
check("missing optional packages are reported by name",
      HAS_ENRICHPLOT || grepl("enrichplot", tryCatch(make_go_graph(NULL, gt$BP, "BP"),
                                                     error = function(e) conditionMessage(e))))
check("pathway maps report what they need",
      HAS_PATHVIEW || grepl("pathview", tryCatch(render_pathview_map("hsa05160", gal_fc),
                                                 error = function(e) conditionMessage(e))))

# the one-click bundle
bdir <- tempfile("bundle_"); dir.create(bdir)
blog <- write_gallery_bundle(gt[c("CC", "KEGG")], bdir, list(top_n = 5), fc = gal_fc,
                             formats = "png", dpi = 50)
bfiles <- list.files(bdir, recursive = TRUE)
check("bundle is laid out as go/ and pathway/ with tables and figures",
      all(c("go/CC_Enrichment_Score_barplot.png", "go/CC_cnetplot.png", "go/GO_Three_Ontologies.png",
            "pathway/Pathway_sankey_dot.png", "pathway/Pathway_category_summary.png",
            "bundle_log.txt") %in% bfiles) &&
      sum(grepl("^(go/go\\.CC|pathway/pathway)\\.(all|sig)\\.(xlsx|csv)$", bfiles)) == 4)
check("bundle log records no failures", !any(grepl("^(FAILED|SKIPPED)", blog)))
bzip <- tempfile(fileext = ".zip")
check("bundle zips", { zip_directory(bdir, bzip); file.size(bzip) > 10000 })
unlink(c(bdir, bzip), recursive = TRUE)

# ---- 12. differential expression in the app (Analysis tab) ------------------

meta_ex <- meta[meta$donor %in% c("diku", "eiwy", "fikt"), ]    # three donors keep the models below fast
cnt_r <- list(matrix = cnt$matrix[, meta_ex$sample], annotation = cnt$annotation)
ss <- design_scaffold(colnames(cnt_r$matrix))
for (v in c("condition", "donor")) ss[[v]] <- as.character(meta_ex[[v]][match(ss$sample, meta_ex$sample)])
ty  <- list(condition = "factor", donor = "factor")
inc <- ss$sample
cons <- data.frame(id = contrast_id("condition", "IFNg", "naive"), variable = "condition",
                   reference = "naive", target = "IFNg", stringsAsFactors = FALSE)

check("sample names split into the requested piece",
      identical(guess_from_names(c("A_x_1", "B_y_2"), "_", 2), c("x", "y")) &&
      identical(guess_from_names("A_x_1", "_", -1), "1") &&
      is.na(guess_from_names("A", "_", 3)))
check("variable names are cleaned and must be new",
      clean_variable_name("cell type") == "cell.type" &&
      inherits(tryCatch(clean_variable_name("donor", "donor"), error = function(e) e), "error"))
check("the model puts the main variable last",
      identical(paste(deparse(design_formula("condition", "donor")), collapse = ""), "~donor + condition"))
check("the example's paired design passes the checks",
      !length(validate_design(ss, inc, "condition", "donor", ty, cons)$errors))
check("a covariate confounded with the main variable is caught", {
  s2 <- ss; s2$batch <- s2$condition
  any(grepl("confounded", validate_design(s2, inc, "condition", "batch",
                                          c(ty, list(batch = "factor")), cons)$errors)) })
check("a sample with no value is caught", {
  s3 <- ss; s3$condition[1] <- ""
  any(grepl("no value", validate_design(s3, inc, "condition", character(0), ty, cons)$errors)) })
check("a design with no comparisons is caught",
      any(grepl("comparison", validate_design(ss, inc, "condition", character(0), ty, cons[0, ])$errors)))
check("a level missing from the included samples is caught", {
  keep <- ss$sample[ss$condition == "IFNg"]
  any(grepl("only one level", validate_design(ss, keep, "condition", character(0), ty, cons)$errors)) })
flt <- filter_counts(round(cnt_r$matrix[, inc]), 10, "group", group = ss$condition)
check("smallest-group filtering requires 3 of the 6 samples (3 per group)",
      flt$n_required == 3 && sum(flt$keep) > 5000 && sum(flt$keep) < nrow(cnt_r$matrix))
check("proportion filtering rounds up",
      filter_counts(matrix(1:8, 2), 1, "proportion", min_proportion = 0.6)$n_required == 3)

if (HAS_DESEQ2) {
  dres <- run_de_analysis(cnt_r$matrix, ss, inc, "condition", "donor", ty, cons, "deseq2")
  r1 <- dres$results[[cons$id]]
  check("DESeq2 returns one table per comparison, one row per kept gene",
        identical(names(dres$results), cons$id) && nrow(r1) == length(dres$kept))
  check("DESeq2 output loads as a standard DE table", {
    st <- standardise_de_table(r1)
    all(c("gene_id", "log2FoldChange", "pvalue", "padj") %in% colnames(st$data)) })
  check("the transformed matrix covers kept genes and included samples",
        identical(dim(dres$transformed), c(length(dres$kept), length(inc))))
  check("non-integer counts are reported in the run notes",
        any(grepl("rounded", dres$notes)))
  check("library sizes and detected genes cover every included sample",
        identical(names(dres$qc$lib_size), inc) && all(dres$qc$detected > 0))
  check("DESeq2 dispersions are kept for the QC plot",
        nrow(dres$qc$dispersion) == length(dres$kept) && !is.null(dres$qc$size_factors))
  for (w in QC_PLOTS) check(paste("QC figure builds:", w), {
    o <- build_qc_figure(w, dres)
    f <- tempfile(fileext = ".png")
    export_plot(o, f, "png", 6, 5, 60); file.size(f) > 1000 })
  check("the per-sample QC table has one row per sample",
        nrow(qc_sample_summary(dres)) == length(inc))
  check("the run finds differentially expressed genes",
        de_result_counts(r1, 0.05, 1)[["up"]] + de_result_counts(r1, 0.05, 1)[["down"]] > 0)
} else {
  cat("skip DESeq2 is not installed: the engine run is not tested\n")
}

# ---- 13. annotation download and gene lengths from a GTF -----------------------

gtf <- tempfile(fileext = ".gtf")
writeLines(c(
  "#!genome-build GRCh38",
  paste(sep = "\t", "1\tensembl\tgene\t100\t400\t.\t+\t.", 'gene_id "ENSG00000000001"; gene_version "3"; gene_name "AAA1"; gene_biotype "protein_coding";'),
  paste(sep = "\t", "1\tensembl\ttranscript\t100\t400\t.\t+\t.", 'gene_id "ENSG00000000001"; transcript_id "T1"; gene_name "AAA1";'),
  # transcript 1: exons 100-199 and 300-400; transcript 2: 150-249 (overlaps the first)
  paste(sep = "\t", "1\tensembl\texon\t100\t199\t.\t+\t.", 'gene_id "ENSG00000000001"; transcript_id "T1";'),
  paste(sep = "\t", "1\tensembl\texon\t300\t400\t.\t+\t.", 'gene_id "ENSG00000000001"; transcript_id "T1";'),
  paste(sep = "\t", "1\tensembl\texon\t150\t249\t.\t+\t.", 'gene_id "ENSG00000000001"; transcript_id "T2";'),
  paste(sep = "\t", "2\tensembl\tgene\t10\t59\t.\t-\t.", 'gene_id "ENSG00000000002"; gene_name "BBB2"; gene_biotype "lncRNA";'),
  paste(sep = "\t", "2\tensembl\texon\t10\t59\t.\t-\t.", 'gene_id "ENSG00000000002"; transcript_id "T3";')), gtf)
gl <- gtf_gene_lengths(gtf)
check("GTF gene length is the union of overlapping exons",
      identical(unname(gl[c("ENSG00000000001", "ENSG00000000002")]), c(251, 50)))
check("GTF lengths match version-suffixed matrix ids",
      identical(unname(match_gene_lengths(gl, c("ENSG00000000002.4", "ENSG00000000009.1"))), 50) )
check("a GTF gives symbols and biotypes too",
      identical(read_gtf_annotation(gtf)$gene_name, c("AAA1", "BBB2")))
check("GENCODE ids are recognised as GENCODE human",
      identical(guess_annotation_source(c("ENSG00000000003.15", "ENSG00000000005.6"))[c("species", "provider")],
                list(species = "human", provider = "gencode")))
check("Ensembl mouse ids are recognised",
      identical(guess_annotation_source(c("ENSMUSG00000000001", "ENSMUSG00000000003"))$provider, "ensembl"))
fake_listing <- function(u) paste('<a href="Homo_sapiens.GRCh38.115.gtf.gz">', '<a href="Homo_sapiens.GRCh38.115.chr.gtf.gz">',
                                  '<a href="gencode.v48.annotation.gtf.gz">', '<a href="gencode.v48.primary_assembly.annotation.gtf.gz">')
check("current Ensembl GTF is found in the listing",
      identical(annotation_url("ensembl", "human", "current", fake_listing)$url,
                "https://ftp.ensembl.org/pub/current/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz"))
check("latest GENCODE GTF is found in the listing",
      identical(annotation_url("gencode", "human", "latest", fake_listing)$file, "gencode.v48.annotation.gtf.gz"))
check("pinned releases build the archive address",
      identical(annotation_url("ensembl", "mouse", "110")$url,
                "https://ftp.ensembl.org/pub/release-110/gtf/mus_musculus/Mus_musculus.GRCm39.110.gtf.gz") &&
      identical(annotation_url("gencode", "mouse", "M37")$url,
                "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M37/gencode.vM37.annotation.gtf.gz"))
check("lengths from a GTF give TPM", {
  cm <- matrix(c(10, 20, 30, 40), 2, dimnames = list(c("ENSG00000000001", "ENSG00000000002"), c("s1", "s2")))
  tp <- normalise_counts(cm, match_gene_lengths(gl, rownames(cm)), "tpm")
  isTRUE(all.equal(unname(colSums(tp)), c(1e6, 1e6))) })

# ---- 14. full gene lists and the Gene explorer ------------------------------------

de_c <- classify_degs(de_d$data, 0.05, 1)
full <- de_full_table(de_c)
check("the full gene list keeps every gene, most significant first",
      nrow(full) == nrow(de_c) && identical(which.min(full$padj), 1L) &&
      all(c("gene_id", "gene_name", "log2FoldChange", "pvalue", "padj", "status") %in% colnames(full)))
check("the full gene list carries annotation columns", "gene_biotype" %in% colnames(full))
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- tempfile(fileext = ".xlsx"); write_de_workbook(de_c, wb, 0.05, 1)
  check("the Excel workbook has all, significant, up, down and thresholds sheets",
        identical(openxlsx::getSheetNames(wb), c("All genes", "Significant", "Up", "Down", "Thresholds")) &&
        nrow(openxlsx::read.xlsx(wb, "Up")) == sum(de_c$status == "Up"))
}
cnt_all <- cnt_r
catg <- gene_catalog(rownames(cnt_all$matrix), de_c, NULL, cnt_all$annotation)
check("the gene catalogue covers every matrix gene and every tested gene",
      all(rownames(cnt_all$matrix) %in% catg$gene_id) && all(de_c$gene_id %in% catg$gene_id))
check("matrix genes get symbols from the matrix's gene_name column when the DE table lacks them",
      sum(catg$symbol != catg$gene_id) > sum(de_c$display_gene != de_c$gene_id))
ex_n <- normalise_counts(cnt_all$matrix, NULL, "deseq2")
gtab <- gene_expression_table(catg, ex_n, meta_ex, de_c)
check("the all-genes table has ids, symbols, stats, group means and every sample",
      nrow(gtab) == nrow(catg) &&
      all(c("Gene ID", "Symbol", "log2 FC", "P value", "adj. P", "Status", "mean: naive", "mean: IFNg") %in% colnames(gtab)) &&
      all(colnames(ex_n) %in% colnames(gtab)))
check("genes outside the DE results are marked 'Not tested'",
      all(gtab$Status[!gtab$`Gene ID` %in% de_c$gene_id] == "Not tested"))
cd74 <- catg$gene_id[match("CD74", catg$symbol)]
check("group means match the samples", {
  ctl <- meta_ex$sample[meta_ex$condition == "naive"]
  isTRUE(all.equal(gtab$`mean: naive`[gtab$`Gene ID` == cd74], round(mean(ex_n[cd74, ctl]), 3)))
})
for (lay in c("samples", "groups")) check(paste("gene expression plot builds:", lay), {
  p <- gene_bar_plot(ex_n, meta_ex, c(cd74, catg$gene_id[match("MX1", catg$symbol)]), catg, de_c,
                     layout = lay, log_scale = lay == "groups")
  f <- tempfile(fileext = ".png"); export_plot(p, f, "png", 6, 4, 60); file.size(f) > 1000 })
check("an unknown gene gives a clear message",
      grepl("None of the selected", tryCatch(gene_bar_plot(ex_n, meta_ex, "NOPE", catg),
                                              error = function(e) conditionMessage(e))))

# ---- 15. other DE engines: limma-voom, edgeR, EBSeq ---------------------------

check("EBSeq refuses covariates with a clear message",
      any(grepl("EBSeq", engine_design_errors("ebseq", "donor", ty, de_default_options()))))
check("a limma blocking factor must be a ticked factor covariate", {
  o <- de_default_options(); o$limma_block <- "batch"
  length(engine_design_errors("limma", "donor", ty, o)) > 0 })
check("a ticked blocking factor is accepted", {
  o <- de_default_options(); o$limma_block <- "donor"
  !length(engine_design_errors("limma", "donor", ty, o)) })
check("the checks list engine-specific errors",
      any(grepl("EBSeq", c(validate_design(ss, inc, "condition", "donor", ty, cons)$errors,
                           engine_design_errors("ebseq", "donor", ty, de_default_options())))))

engine_runs <- list(
  limma = list(engine = "limma", covars = "donor", opts = list()),
  limma_quality = list(engine = "limma", covars = "donor", opts = list(limma_voom = "quality")),
  edger_ql = list(engine = "edger", covars = "donor", opts = list(edger_test = "ql")),
  edger_lrt = list(engine = "edger", covars = "donor", opts = list(edger_test = "lrt")),
  ebseq = list(engine = "ebseq", covars = character(0), opts = list(ebseq_maxround = 3)))
for (nm in names(engine_runs)) {
  er <- engine_runs[[nm]]
  if (!is.null(de_engine_missing(er$engine))) { cat("skip", nm, "- not installed:", de_engine_missing(er$engine), "\n"); next }
  o <- modifyList(de_default_options(), er$opts)
  # a gene subset keeps the smoke test quick; the engines are validated on the full matrix elsewhere
  sub <- cnt_r$matrix[seq_len(min(4000, nrow(cnt_r$matrix))), ]
  rr <- tryCatch(run_de_analysis(sub, ss, inc, "condition", er$covars, ty, cons, er$engine, o),
                 error = function(e) e)
  check(paste(nm, "runs"), !inherits(rr, "error"))
  if (inherits(rr, "error")) { cat("  ", conditionMessage(rr), "\n"); next }
  r1 <- rr$results[[cons$id]]
  check(paste(nm, "returns a standard table for every kept gene"),
        nrow(r1) == length(rr$kept) &&
        all(c("gene_id", "log2FoldChange", "pvalue", "padj") %in% colnames(r1)) &&
        all(!is.na(r1$log2FoldChange)))
  check(paste(nm, "output loads into the explorer"),
        all(c("gene_id", "log2FoldChange", "padj") %in% colnames(standardise_de_table(r1)$data)))
  check(paste(nm, "transformed matrix and size factors cover every sample"),
        identical(dim(rr$transformed), c(length(rr$kept), length(inc))) &&
        length(rr$qc$size_factors) == length(inc))
  check(paste(nm, "finds DE genes in the IFNg-vs-naive demo"),
        sum(unlist(de_result_counts(r1, 0.05, 1)[c("up", "down")])) > 0)
  check(paste(nm, "agrees with the direction of CD74 (up after treatment)"), {
    i <- match(catg$gene_id[match("CD74", catg$symbol)], r1$gene_id)
    !is.na(i) && r1$log2FoldChange[i] > 2 })
  check(paste(nm, "records engine label and package versions"),
        nzchar(rr$engine_label) && length(rr$versions) > 0)
  for (w in QC_PLOTS) {
    fig <- tryCatch(build_qc_figure(w, rr), error = function(e) e)
    if (er$engine == "ebseq" && w == "dispersion") {
      check("EBSeq dispersion panel explains why it is empty",
            inherits(fig, "error") && grepl("EBSeq", conditionMessage(fig)))
      next
    }
    check(paste(nm, "QC figure builds:", w), !inherits(fig, "error") && {
      f <- tempfile(fileext = ".png"); export_plot(fig, f, "png", 6, 5, 60); file.size(f) > 1000 })
  }
  qs <- qc_sample_summary(rr)
  check(paste(nm, "per-sample QC table has one row per sample"), nrow(qs) == length(inc))
  if (nm == "limma_quality")
    check("voom quality weights appear in the per-sample table",
          "voom quality weight" %in% colnames(qs) && all(!is.na(qs$`voom quality weight`)))
}
if (is.null(de_engine_missing("limma"))) {
  o <- modifyList(de_default_options(), list(limma_block = "donor"))
  sub <- cnt_r$matrix[seq_len(min(3000, nrow(cnt_r$matrix))), ]
  rb <- run_de_analysis(sub, ss, inc, "condition", "donor", ty, cons, "limma", o)
  check("limma with a blocking factor reports the consensus correlation",
        any(grepl("correlation", rb$notes, ignore.case = TRUE)))
  o$limma_lfc <- 1
  rt <- run_de_analysis(sub, ss, inc, "condition", "donor", ty, cons, "limma", modifyList(o, list(limma_block = "(none)")))
  check("limma TREAT (lfc threshold) runs and is no more liberal than the plain test",
        sum(rt$results[[1]]$padj < 0.05, na.rm = TRUE) <=
        sum(run_de_analysis(sub, ss, inc, "condition", "donor", ty, cons, "limma")$results[[1]]$padj < 0.05, na.rm = TRUE))
}

# ---- 16. shrinkage, LRT, length offsets, run record, script, bundle, design files ----

len_ex <- len$matrix[, meta_ex$sample]
sub16 <- cnt_r$matrix[seq_len(min(4000, nrow(cnt_r$matrix))), ]
check("length offsets need sample-specific lengths", {
  g <- rownames(sub16)[1:50]
  is.null(length_offset_matrix(NULL, g, inc)$matrix) &&
    is.null(length_offset_matrix(setNames(len_ex[, 1], rownames(len_ex)), g, inc)$matrix) &&
    identical(dim(length_offset_matrix(len_ex, g, inc)$matrix), c(50L, length(inc)))
})
check("missing lengths are filled and never zero", {
  l2 <- len_ex; l2[rownames(sub16)[1], 1] <- NA; l2[rownames(sub16)[2], ] <- 0
  m <- length_offset_matrix(l2, rownames(sub16)[1:5], inc)$matrix
  all(is.finite(m)) && all(m > 0) })
check("the recommended preset filters 10 counts in 1 sample and shrinks with ashr",
      with(recommended_options(), min_abundance == 10 && filter_mode == "samples" &&
             min_samples == 1 && shrink == "ashr" && isTRUE(length_offset)))
check("a missing shrinkage package is reported before running", {
  o <- de_default_options(); o$shrink <- "apeglm"
  requireNamespace("apeglm", quietly = TRUE) || any(grepl("apeglm", engine_design_errors("deseq2", "donor", ty, o))) })

cons16 <- rbind(cons, data.frame(id = "condition_naive_vs_IFNg", variable = "condition",
                                 reference = "IFNg", target = "naive"))
if (HAS_DESEQ2) {
  base16 <- run_de_analysis(sub16, ss, inc, "condition", "donor", ty, cons, "deseq2")
  for (sh in c("normal", "ashr", "apeglm")) {
    if (sh != "normal" && !requireNamespace(sh, quietly = TRUE)) { cat("skip", sh, "is not installed\n"); next }
    r16 <- run_de_analysis(sub16, ss, inc, "condition", "donor", ty, cons16, "deseq2",
                           list(shrink = sh))
    a <- r16$results[[1]]; b <- base16$results[[1]]; m <- match(a$gene_id, b$gene_id)
    check(paste(sh, "shrinkage keeps p-values and the unshrunken fold change"),
          isTRUE(all.equal(a$pvalue, b$pvalue[m])) && isTRUE(all.equal(a$log2FoldChange_mle, b$log2FoldChange[m])))
    check(paste(sh, "shrinkage pulls fold changes towards zero"),
          median(abs(a$log2FoldChange), na.rm = TRUE) < median(abs(a$log2FoldChange_mle), na.rm = TRUE))
    if (sh != "apeglm") {
      check(paste(sh, "shrinkage gives mirror-image fold changes for the reversed comparison"), {
        x <- r16$results[[1]]; y <- r16$results[[2]]
        cor(x$log2FoldChange, -y$log2FoldChange[match(x$gene_id, y$gene_id)], use = "c") > 0.99 })
    } else {
      # apeglm is not symmetric (its estimate for low-count genes depends on the base level),
      # so check the reversed comparison against a fresh fit with 'IFNg' as the base level.
      check("apeglm on a reversed comparison matches a fresh DESeq2 fit with that base level", {
        y <- r16$results[[2]]
        cdf <- data.frame(row.names = inc, donor = factor(ss$donor), condition = relevel(factor(ss$condition), "IFNg"))
        kk <- y$gene_id
        f2 <- suppressMessages(DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(round(sub16[kk, inc]), cdf, ~ donor + condition), quiet = TRUE))
        s2 <- suppressMessages(DESeq2::lfcShrink(f2, coef = "condition_naive_vs_IFNg", type = "apeglm", quiet = TRUE))
        cor(y$log2FoldChange, s2[kk, "log2FoldChange"], use = "c") > 0.9999 })
      check("apeglm runs carry a note about asymmetry", any(grepl("not symmetric", r16$notes)))
    }
  }
  lrt16 <- run_de_analysis(sub16, ss, inc, "condition", "donor", ty, cons16, "deseq2", list(deseq2_test = "lrt"))
  check("the LRT gives one p-value per gene, shared by every comparison", {
    x <- lrt16$results[[1]]; y <- lrt16$results[[2]]
    isTRUE(all.equal(x$pvalue, y$pvalue[match(x$gene_id, y$gene_id)])) && any(grepl("Likelihood-ratio", lrt16$notes)) })
  off16 <- run_de_analysis(sub16, ss, inc, "condition", "donor", ty, cons, "deseq2",
                           list(length_offset = TRUE), lengths = len_ex)
  check("DESeq2 length offsets change the fit and are recorded",
        isTRUE(off16$length_offset) && !isTRUE(all.equal(off16$results[[1]]$pvalue, base16$results[[1]]$pvalue)) &&
        length(off16$qc$size_factors) == length(inc))
  check("the run record lists samples, comparisons, settings and versions", {
    rec <- de_run_record(off16)
    any(grepl("^## Samples", rec)) && any(grepl("condition_IFNg_vs_naive", rec)) &&
      any(grepl("Gene-length offsets \\| yes", rec)) && any(grepl("DESeq2", rec)) })
}
if (is.null(de_engine_missing("edger"))) {
  e0 <- run_de_analysis(sub16, ss, inc, "condition", "donor", ty, cons, "edger")
  e1 <- run_de_analysis(sub16, ss, inc, "condition", "donor", ty, cons, "edger", list(length_offset = TRUE), lengths = len_ex)
  check("edgeR length offsets change the fit",
        isTRUE(e1$length_offset) && !isTRUE(all.equal(e0$results[[1]]$pvalue, e1$results[[1]]$pvalue)))
}
check("limma reports that it does not use length offsets", is.null(de_engine_missing("limma")) && {
  l1 <- run_de_analysis(sub16, ss, inc, "condition", "donor", ty, cons, "limma", list(length_offset = TRUE), lengths = len_ex)
  !isTRUE(l1$length_offset) && any(grepl("not used by limma", l1$notes)) } || !is.null(de_engine_missing("limma")))

# The generated script must reproduce the app's numbers from the bundle alone.
repro_cfgs <- list(deseq2 = list(shrink = if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal", length_offset = TRUE),
                   limma = list(limma_voom = "quality"), edger = list(length_offset = TRUE), ebseq = list(ebseq_maxround = 3))
for (eng in names(repro_cfgs)) {
  if (!is.null(de_engine_missing(eng))) next
  rr <- run_de_analysis(sub16, ss, inc, "condition", if (eng == "ebseq") character(0) else "donor", ty, cons16,
                        eng, repro_cfgs[[eng]], lengths = len_ex)
  z <- tempfile(fileext = ".zip")
  write_de_bundle(rr, z, qc = eng == "deseq2")
  ex <- tempfile(); dir.create(ex); utils::unzip(z, exdir = ex)
  check(paste(eng, "bundle has results, design, script and record"),
        all(file.exists(file.path(ex, c("reproduce.R", "run_record.md", "samplesheet.csv", "contrasts.csv", "counts.tsv")))) &&
        length(list.files(file.path(ex, "results"))) == nrow(cons16) &&
        (eng != "deseq2" || (file.exists(file.path(ex, "lengths.tsv")) && file.exists(file.path(ex, "qc", "pca.png")))))
  owd <- setwd(ex)
  st <- system2(file.path(R.home("bin"), "Rscript"), "reproduce.R", stdout = FALSE, stderr = FALSE)
  setwd(owd)
  check(paste(eng, "generated R script runs and reproduces every comparison"), st == 0 && all(vapply(names(rr$results), function(id) {
    f <- list.files(file.path(ex, "reproduced"), paste0("^", id, "\\."), full.names = TRUE)
    if (length(f) != 1) return(FALSE)
    b <- utils::read.delim(f, check.names = FALSE); a <- rr$results[[id]]; m <- match(a$gene_id, b$gene_id)
    # ashr / apeglm shrinkage is an optimisation that converges to ~1e-8, so shrunken
    # fold changes are compared at 1e-6; the unshrunken estimates must match exactly.
    shr <- "log2FoldChange_mle" %in% colnames(a)
    !anyNA(m) && isTRUE(all.equal(a$log2FoldChange, b$log2FoldChange[m], tolerance = if (shr) 1e-6 else 1e-8)) &&
      (!shr || isTRUE(all.equal(a$log2FoldChange_mle, b$log2FoldChange_mle[m], tolerance = 1e-8))) &&
      isTRUE(all.equal(a$padj, b$padj[m], tolerance = 1e-8))
  }, logical(1))))
}

# A main variable with a third level: each EBSeq comparison tests its own two groups,
# and genes it cannot test there (e.g. all-zero in those samples) come back as NA.
if (is.null(de_engine_missing("ebseq"))) {
  ss3 <- ss; ss3$condition <- c("naive", "IFNg", "naive", "IFNg", "high", "high")
  cons3 <- rbind(cons, data.frame(id = "condition_high_vs_control", variable = "condition",
                                  reference = "naive", target = "high"))
  r3 <- tryCatch(run_de_analysis(sub16, ss3, inc, "condition", character(0),
                                 list(condition = "factor"), cons3, "ebseq", list(ebseq_maxround = 3)),
                 error = function(e) e)
  check("EBSeq runs on a 3-level main variable (pairwise)", !inherits(r3, "error") &&
        length(r3$results) == 2 && nrow(r3$results[[1]]) == length(r3$kept))
  if (!inherits(r3, "error"))
    check("EBSeq: log2FoldChange is the posterior fold change (PostFC), not the raw one (RealFC)", {
      d <- r3$results[[1]]; e <- abs(d$log2FoldChange - d$log2RealFC); any(e > 1e-3, na.rm = TRUE) && mean(abs(d$log2FoldChange) <= abs(d$log2RealFC) + 1e-6, na.rm = TRUE) > 0.9 })
    check("EBSeq keeps every filtered gene in each comparison, NA where untestable",
          all(vapply(r3$results, function(df) all(!is.na(df$gene_id)) &&
                       all(is.na(df$padj) == is.na(df$log2FoldChange)), logical(1))))
}

check("a saved design reads back: sample sheet and contrasts", {
  f1 <- tempfile(fileext = ".csv"); f2 <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(sample = rev(inc), condition = rev(ss$condition), age = c(30, 41, 52, 63, 70, 81)), f1, row.names = FALSE)
  utils::write.csv(de_contrasts_table(cons16, "donor"), f2, row.names = FALSE)
  s1 <- read_design_samplesheet(f1, inc); c1 <- read_design_contrasts(f2)
  identical(s1$sheet$condition, ss$condition) && identical(s1$types$age, "numeric") && s1$matched == length(inc) &&
    identical(c1$contrasts$id, cons16$id) && identical(c1$blocking, "donor") })
check("a contrasts file without ids gets automatic names", {
  f <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(variable = "condition", reference = "naive", target = "IFNg"), f, row.names = FALSE)
  identical(read_design_contrasts(f)$contrasts$id, "condition_IFNg_vs_naive") })
check("a sample sheet that matches no sample is refused", {
  f <- tempfile(fileext = ".csv"); utils::write.csv(data.frame(sample = "x", condition = "a"), f, row.names = FALSE)
  inherits(tryCatch(read_design_samplesheet(f, inc), error = function(e) e), "error") })

# ---- 17. other organisms -------------------------------------------------------------

check("organisms are recognised from gene and transcript ids", identical(
  vapply(list(c("ENSG00000000003", "ENSG00000000005.6"), c("ENSMUSG00000000001"), c("ENSRNOG00000000001"),
              c("ENSDARG00000000001"), c("FBgn0000003"), c("WBGene00000001"), c("AT1G01010"),
              c("YAL001C", "YAL002W"), c("ENST00000456328.2"), c("foo")), guess_organism, ""),
  c("human", "mouse", "rat", "zebrafish", "fly", "worm", "arabidopsis", "yeast", "human", NA)))
check("transcript ids are told apart from gene ids",
      looks_like_transcripts(c("ENSMUST00000000001", "ENSMUST00000000010")) &&
      !looks_like_transcripts(c("ENSMUSG00000000001")) && looks_like_transcripts(c("AT1G01010.1", "AT1G01020.2")))
fake_rat <- function(u) paste('<a href="Rattus_norvegicus.GRCr8.114.gtf.gz">', '<a href="Rattus_norvegicus.GRCr8.115.gtf.gz">',
                             '<a href="Rattus_norvegicus.GRCr8.115.chr.gtf.gz">', '<a href="Rattus_norvegicus.GRCr8.115.abinitio.gtf.gz">')
check("Ensembl GTF for any species is found from the directory listing", {
  a <- annotation_url("ensembl", "rat", "current", fake_rat)
  identical(a$file, "Rattus_norvegicus.GRCr8.115.gtf.gz") && grepl("/pub/current/gtf/rattus_norvegicus/", a$url) })
check("Ensembl Genomes divisions (plants) use their own server",
      grepl("ensemblgenomes.ebi.ac.uk/pub/plants/release-61/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.61.gtf.gz",
            annotation_url("ensembl", "arabidopsis", "61", function(u) '<a href="Arabidopsis_thaliana.TAIR10.61.gtf.gz">')$url, fixed = TRUE))
check("'Other' takes any Ensembl species name", {
  a <- annotation_url("ensembl", "other", "current", function(u) '<a href="Ovis_aries.ARS-UI_Ramb_v2.0.115.gtf.gz">',
                      other = list(ensembl_dir = "ovis_aries"))
  identical(a$file, "Ovis_aries.ARS-UI_Ramb_v2.0.115.gtf.gz") })
check("GENCODE is refused for organisms it does not cover",
      inherits(tryCatch(annotation_url("gencode", "rat", "current", fake_rat), error = function(e) e), "error"))
check("enrichment asks for the organism's OrgDb and flags human-only gene sets", {
  m <- enrichment_missing_packages("BP", organism = organism_info("mouse"))
  g <- enrichment_missing_packages("GOREL_BP", organism = organism_info("mouse"))
  (requireNamespace("org.Mm.eg.db", quietly = TRUE) || any(grepl("org.Mm.eg.db", m))) && any(grepl("human GAF", g)) })
check("gene links follow the organism (KEGG code; no human-only resources for mouse)", {
  l <- gene_resource_links("Ifit1", "ENSMUSG00000034459", "Mus musculus")
  grepl("dbkey=mmu", l$KEGG) && is.null(l$GTEx) && is.null(l[["Human Protein Atlas"]]) && !is.null(l$Ensembl) })

# ---- 18. transcript (isoform)-level analysis ------------------------------------------

check("GENCODE pipe ids split into transcript, gene and names", {
  x <- split_tx_ids(c("ENST00000456328.2|ENSG00000290825.1|-|-|DDX11L2-202|DDX11L2|1657|lncRNA|", "ENST1"))
  identical(x$transcript_id, c("ENST00000456328.2", "ENST1")) && identical(x$gene_name[1], "DDX11L2") &&
    identical(x$transcript_name[1], "DDX11L2-202") && is.na(x$gene_id[2]) })

gtf_tx <- tempfile(fileext = ".gtf")
writeLines(c(paste("1", "t", "exon", "100", "199", ".", "+", ".", 'gene_id "G1"; transcript_id "T1"; gene_name "AAA"; transcript_name "AAA-201"; transcript_biotype "protein_coding";', sep = "\t"),
             paste("1", "t", "exon", "300", "349", ".", "+", ".", 'gene_id "G1"; transcript_id "T1"; gene_name "AAA"; transcript_name "AAA-201"; transcript_biotype "protein_coding";', sep = "\t"),
             paste("1", "t", "exon", "100", "149", ".", "+", ".", 'gene_id "G1"; transcript_id "T2"; gene_name "AAA"; transcript_name "AAA-202"; transcript_biotype "retained_intron";', sep = "\t")), gtf_tx)
check("a GTF gives the transcript table (gene, names, biotype, exon-sum length)", {
  t <- gtf_transcript_table(gtf_tx)
  identical(t$transcript_id, c("T1", "T2")) && identical(t$tx_length, c(150, 50)) &&
    identical(t$transcript_biotype[2], "retained_intron") && identical(t$gene_name[1], "AAA") })

# A small Salmon project with Gibbs resamples: genes split into 1-4 isoforms,
# resample variance growing with the number of isoforms (read-to-transcript ambiguity).
set.seed(7)
tx_root <- file.path(tempdir(), "salmon_fixture"); unlink(tx_root, recursive = TRUE); dir.create(tx_root)
g_m <- round(cnt_r$matrix[order(-rowMeans(cnt_r$matrix))[1:500], ])
niso <- sample(1:4, nrow(g_m), replace = TRUE)
tx_rows <- unlist(lapply(seq_len(nrow(g_m)), function(i) rep(i, niso[i])))
tx_id <- unlist(lapply(seq_len(nrow(g_m)), function(i) sprintf("%sT%02d", rownames(g_m)[i], seq_len(niso[i]))))
prop <- unlist(lapply(niso, function(n) { p <- rgamma(n, 1); p / sum(p) }))
tx_cnt <- matrix(rpois(length(tx_rows) * ncol(g_m), g_m[tx_rows, ] * prop), length(tx_rows), dimnames = list(tx_id, colnames(g_m)))
tx_len <- round(runif(nrow(tx_cnt), 500, 4000))
for (smp in colnames(tx_cnt)) {
  d <- file.path(tx_root, smp); dir.create(file.path(d, "aux_info", "bootstrap"), recursive = TRUE)
  write.table(data.frame(Name = tx_id, Length = tx_len, EffectiveLength = tx_len - 150 + sample(-3:3, length(tx_len), TRUE),
                         TPM = 1, NumReads = tx_cnt[, smp]), file.path(d, "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(sprintf('{"num_targets": %d, "num_bootstraps": 20, "samp_type": "gibbs"}', nrow(tx_cnt)), file.path(d, "aux_info", "meta_info.json"))
  phi <- 1 + 2 * (niso[tx_rows] - 1)
  b <- sapply(1:20, function(k) pmax(0, tx_cnt[, smp] + rnorm(nrow(tx_cnt), 0, sqrt(phi * pmax(tx_cnt[, smp], 0.5)))))
  con <- gzcon(file(file.path(d, "aux_info", "bootstrap", "bootstraps.gz"), "wb")); writeBin(as.vector(b), con); close(con)
}
tx_map <- data.frame(transcript_id = tx_id, gene_id = rownames(g_m)[tx_rows],
                     gene_name = catg$symbol[match(rownames(g_m)[tx_rows], catg$gene_id)],
                     transcript_name = paste0(catg$symbol[match(rownames(g_m)[tx_rows], catg$gene_id)], "-", 200 + sequence(niso)))
q_tx <- read_quant_dirs(tx_root)
# Overdispersion comes from edgeR's catchSalmon; without edgeR the counts and
# lengths are still read and the overdispersion is left out.
check("Salmon folders give counts, effective lengths and overdispersion", {
  identical(dim(q_tx$counts), dim(tx_cnt)) && identical(q_tx$tool, "salmon") &&
    if (requireNamespace("edgeR", quietly = TRUE))
      !is.null(q_tx$overdispersion) && all(q_tx$overdispersion >= 1) &&
        # more isoforms -> more ambiguity
        median(q_tx$overdispersion[niso[tx_rows] == 4]) > 2 * median(q_tx$overdispersion[niso[tx_rows] == 1])
    else is.null(q_tx$overdispersion) })
check("without resamples there is no overdispersion and the note says how to get it", {
  r2 <- file.path(tempdir(), "salmon_noboot"); unlink(r2, recursive = TRUE); dir.create(r2)
  for (smp in colnames(tx_cnt)[1:2]) {
    d <- file.path(r2, smp); dir.create(file.path(d, "aux_info"), recursive = TRUE)
    file.copy(file.path(tx_root, smp, "quant.sf"), d)
    writeLines(sprintf('{"num_targets": %d, "num_bootstraps": 0}', nrow(tx_cnt)), file.path(d, "aux_info", "meta_info.json"))
  }
  q0 <- read_quant_dirs(r2); is.null(q0$overdispersion) && grepl("numGibbsSamples", q0$note) })
check("a merged transcript table carries its transcript-to-gene map", {
  f <- tempfile(fileext = ".tsv")
  write.table(data.frame(tx = tx_id, gene_id = tx_map$gene_id, tx_cnt, check.names = FALSE), f, sep = "\t", quote = FALSE, row.names = FALSE)
  t <- read_transcript_matrix(f); identical(dim(t$matrix), dim(tx_cnt)) && identical(t$tx2gene$gene_id, tx_map$gene_id) })
check("Ng vectors read as one column (row order) or two columns (id, Ng)", {
  f1 <- tempfile(); writeLines(as.character(pmin(niso[tx_rows], 3)), f1)
  f2 <- tempfile(); write.table(data.frame(tx_id, pmin(niso[tx_rows], 3)), f2, quote = FALSE, row.names = FALSE, col.names = FALSE)
  f3 <- tempfile(); writeLines(c("1", "2"), f3)
  identical(unname(read_ngvector(f1, tx_id)), as.integer(pmin(niso[tx_rows], 3))) &&
    identical(read_ngvector(f2, rev(tx_id)), read_ngvector(f1, tx_id)[rev(tx_id)]) &&
    inherits(tryCatch(read_ngvector(f3, tx_id), error = function(e) e), "error") })

tx_in <- list(tx2gene = tx_map, overdispersion = q_tx$overdispersion)
ss_tx <- design_scaffold(colnames(q_tx$counts))
for (v in c("condition", "donor")) ss_tx[[v]] <- ss[[v]][match(ss_tx$sample, ss$sample)]
tx_runs <- list()
for (eng in c("deseq2", "limma", "edger", "ebseq")) {
  if (!is.null(de_engine_missing(eng))) next
  o <- list(feature_level = "transcript", length_offset = eng == "deseq2", ebseq_maxround = 3)
  r <- tryCatch(run_de_analysis(q_tx$counts, ss_tx, inc, "condition", if (eng == "ebseq") character(0) else "donor",
                                ty, cons16, eng, o, lengths = q_tx$lengths, transcripts = tx_in), error = function(e) e)
  check(paste(eng, "runs at transcript level"), !inherits(r, "error"))
  if (inherits(r, "error")) { cat("  ", conditionMessage(r), "\n"); next }
  tx_runs[[eng]] <- r
  d1 <- r$results[[1]]
  check(paste(eng, "transcript results carry the parent gene and transcript names"),
        all(c("parent_gene_id", "gene_name", "transcript_name") %in% colnames(d1)) &&
        identical(d1$parent_gene_id, tx_map$gene_id[match(d1$gene_id, tx_map$transcript_id)]))
  if (eng %in% c("limma", "edger"))
    check(paste(eng, "analyses counts divided by their overdispersion, unrounded"),
          isTRUE(r$divided) && identical(colnames(r$counts), ss_tx$sample) && any(r$counts != round(r$counts)) &&
          isTRUE(all.equal(r$counts[1, ], q_tx$counts[rownames(r$counts)[1], ss_tx$sample] / q_tx$overdispersion[rownames(r$counts)[1]])))
  if (eng == "deseq2") check("DESeq2 transcript run uses effective-length offsets", isTRUE(r$length_offset))
  if (eng == "ebseq") check("EBSeq groups isoforms by their gene's isoform count (GetNg)",
                            identical(unname(r$ngvector), as.integer(pmin(niso[tx_rows], 3))[match(r$kept, tx_id)]))
  check(paste(eng, "transcript results reload as a transcript table"), {
    std <- standardise_de_table(de_result_for_export(r, names(r$results)[1]))$data
    identical(std$gene_id, d1$gene_id) && "parent_gene_id" %in% colnames(std) })
}
if (!is.null(tx_runs$edger)) {
  check("dividing out ambiguity changes the edgeR result", {
    r0 <- run_de_analysis(q_tx$counts, ss_tx, inc, "condition", "donor", ty, cons16, "edger",
                          list(feature_level = "transcript", divide_overdispersion = FALSE), transcripts = tx_in)
    !isTRUE(r0$divided) && !isTRUE(all.equal(r0$results[[1]]$pvalue, tx_runs$edger$results[[1]]$pvalue)) })
  check("enrichment maps DE transcripts to their unique genes", {
    st <- standardise_de_table(de_result_for_export(tx_runs$edger, names(tx_runs$edger$results)[1]))$data
    g <- enrichment_ids(st, st$gene_id[1:50])
    !anyDuplicated(g) && all(g %in% tx_map$gene_id) &&
      identical(sort(enrichment_universe(st)), sort(unique(st$parent_gene_id))) })
}
if (requireNamespace("stageR", quietly = TRUE) && !is.null(tx_runs$edger)) {
  d1 <- tx_runs$edger$results[[1]]
  check("stageR adds gene-level screen and transcript confirmation columns",
        all(c("stageR_gene_padj", "stageR_tx_padj") %in% colnames(d1)) &&
        all(is.na(d1$stageR_tx_padj[!is.na(d1$stageR_gene_padj) & d1$stageR_gene_padj > 0.05])) &&
        (!any(d1$stageR_gene_padj <= 0.05, na.rm = TRUE) || any(!is.na(d1$stageR_tx_padj))) &&
        any(grepl("Stage-wise testing \\(stageR", tx_runs$edger$notes)))
} else cat("skip stageR is not installed\n")
for (eng in names(tx_runs)) {
  rr <- tx_runs[[eng]]
  z <- tempfile(fileext = ".zip"); write_de_bundle(rr, z, qc = FALSE)
  ex <- tempfile(); dir.create(ex); utils::unzip(z, exdir = ex)
  owd <- setwd(ex); st <- system2(file.path(R.home("bin"), "Rscript"), "reproduce.R", stdout = FALSE, stderr = FALSE); setwd(owd)
  check(paste(eng, "transcript-level script reproduces every comparison"), st == 0 && all(vapply(names(rr$results), function(id) {
    f <- list.files(file.path(ex, "reproduced"), paste0("^", id, "\\."), full.names = TRUE)
    if (length(f) != 1) return(FALSE)
    b <- utils::read.delim(f, check.names = FALSE); a <- rr$results[[id]]; m <- match(a$gene_id, b$transcript_id)
    !anyNA(m) && isTRUE(all.equal(a$log2FoldChange, b$log2FoldChange[m], tolerance = 1e-8)) &&
      isTRUE(all.equal(a$padj, b$padj[m], tolerance = 1e-8)) &&
      (!"stageR_tx_padj" %in% colnames(a) || isTRUE(all.equal(a$stageR_tx_padj, as.numeric(b$stageR_tx_padj[m]), tolerance = 1e-8)))
  }, logical(1))))
}

# ---- 18b. files that other tools write, and gene counts from quantification folders (1.2.1) -------

check("a DRIMSeq-style table (gene_id, feature_id) is read, whichever column comes first", {
  f <- tempfile(fileext = ".tsv"); g <- tempfile(fileext = ".tsv")
  write.table(data.frame(gene_id = tx_map$gene_id, feature_id = tx_id, tx_cnt, check.names = FALSE), f, sep = "\t", row.names = FALSE)
  write.table(data.frame(feature_id = tx_id, gene_id = tx_map$gene_id, tx_cnt, check.names = FALSE), g, sep = "\t", row.names = FALSE)
  a <- read_transcript_matrix(f); b <- read_transcript_matrix(g)
  identical(rownames(a$matrix), tx_id) && identical(a, b) && identical(a$tx2gene$gene_id, tx_map$gene_id) &&
    isTRUE(all.equal(unname(a$matrix), unname(tx_cnt), check.attributes = FALSE)) && is_transcript_table(f) && is_transcript_table(g) })
check("a transcript column with an unknown name is found, and gene tables are not taken for transcripts", {
  f <- tempfile(fileext = ".tsv"); g <- tempfile(fileext = ".tsv"); h <- tempfile(fileext = ".tsv")
  write.table(data.frame(gene_id = tx_map$gene_id, my_isoform = tx_id, tx_cnt, check.names = FALSE), f, sep = "\t", row.names = FALSE)
  write.table(data.frame(gene_id = rownames(g_m), gene_name = "x", g_m, check.names = FALSE), g, sep = "\t", row.names = FALSE)
  write.table(data.frame(gene_id = tx_map$gene_id, tx_cnt, check.names = FALSE), h, sep = "\t", row.names = FALSE)
  e <- tryCatch(read_transcript_matrix(h), error = conditionMessage)
  identical(rownames(read_transcript_matrix(f)$matrix), tx_id) && !is_transcript_table(g) && !is_transcript_table(h) &&
    grepl("'gene_id' are not unique", e) && grepl("feature_id", e) && grepl("Columns found: gene_id", e) })

# The same Salmon project with real TPM values, once plain and once gzipped.
sal <- lapply(c(plain = "salmon_plain", gz = "salmon_gz"), function(x) { r <- file.path(tempdir(), x); unlink(r, recursive = TRUE); dir.create(r); r })
set.seed(8)
for (smp in colnames(tx_cnt)) {
  q <- utils::read.delim(file.path(tx_root, smp, "quant.sf")); q$EffectiveLength <- pmax(q$EffectiveLength * runif(nrow(q), .7, 1.3), 20)
  q$TPM <- q$NumReads / q$EffectiveLength; q$TPM <- 1e6 * q$TPM / sum(q$TPM)
  for (r in sal) { dir.create(file.path(r, smp)); file.copy(file.path(tx_root, smp, "aux_info"), file.path(r, smp), recursive = TRUE) }
  write.table(q, file.path(sal$plain, smp, "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
  z <- gzfile(file.path(sal$gz, smp, "quant.sf.gz"), "w"); write.table(q, z, sep = "\t", quote = FALSE, row.names = FALSE); close(z)
}
q_pl <- read_quant_dirs(sal$plain); q_gz <- read_quant_dirs(sal$gz)
check("gzipped Salmon output (quant.sf.gz) gives the same numbers as plain files, resamples included",
      identical(q_pl, q_gz) && (is.null(q_gz$overdispersion) == !has("edgeR")) && !length(list.files(sal$gz, "^quant\\.sf$", recursive = TRUE)))
check("RSEM and kallisto files are read when gzipped, and one RSEM folder can hold every sample", {
  r <- file.path(tempdir(), "rsem_flat"); k <- file.path(tempdir(), "kal"); unlink(c(r, k), recursive = TRUE); dir.create(r); dir.create(k); s3 <- colnames(tx_cnt)[1:3]
  for (i in 1:3) {
    d <- data.frame(transcript_id = tx_id, gene_id = tx_map$gene_id, length = tx_len, effective_length = tx_len - 100, expected_count = tx_cnt[, i], TPM = 1, FPKM = 1, IsoPct = 1)
    z <- if (i == 2) gzfile(file.path(r, paste0(s3[i], ".isoforms.results.gz")), "w") else file(file.path(r, paste0(s3[i], ".isoforms.results")), "w")
    write.table(d, z, sep = "\t", quote = FALSE, row.names = FALSE); close(z)
    dir.create(file.path(k, s3[i])); z <- gzfile(file.path(k, s3[i], "abundance.tsv.gz"), "w")
    write.table(data.frame(target_id = tx_id, length = tx_len, eff_length = tx_len - 100, est_counts = tx_cnt[, i], tpm = 1), z, sep = "\t", quote = FALSE, row.names = FALSE); close(z)
  }
  a <- read_quant_dirs(r); b <- read_quant_dirs(k)
  setequal(colnames(a$counts), s3) && isTRUE(all.equal(a$counts[, s3], tx_cnt[, s3])) && identical(a$tx2gene$gene_id, tx_map$gene_id) &&
    isTRUE(all.equal(b$counts[, s3], tx_cnt[, s3])) && identical(b$tool, "kallisto") })

q_g <- quant_to_genes(q_pl$counts, q_pl$abundance, q_pl$lengths, tx_map)
check("gene counts are sums over transcripts and gene lengths are weighted by abundance", {
  i <- tx_map$gene_id == names(which(table(tx_map$gene_id) == 4))[1]; g <- tx_map$gene_id[i][1]
  isTRUE(all.equal(q_g$counts[g, ], colSums(q_pl$counts[i, ]))) &&
    isTRUE(all.equal(q_g$lengths[g, ], colSums(q_pl$abundance[i, ] * q_pl$lengths[i, ]) / colSums(q_pl$abundance[i, ]))) &&
    isTRUE(all.equal(sum(q_g$counts), sum(q_pl$counts))) && all(is.finite(q_g$lengths)) && all(q_g$lengths > 0) &&
    identical(q_g$symbols$gene_name, tx_map$gene_name[match(q_g$symbols$gene_id, tx_map$gene_id)]) })
if (has("tximport")) check("gene counts and lengths equal tximport's", {
  f <- file.path(sal$gz, colnames(q_gz$counts), "quant.sf.gz"); names(f) <- colnames(q_gz$counts)
  t <- suppressMessages(tximport::tximport(f, type = "salmon", tx2gene = tx_map[, 1:2], dropInfReps = TRUE))
  isTRUE(all.equal(t$counts, q_g$counts[rownames(t$counts), ], tolerance = 1e-12)) && isTRUE(all.equal(t$length, q_g$lengths[rownames(t$length), ], tolerance = 1e-12)) }) else cat("skip tximport is not installed\n")
check("missing lengths are filled as in tximport, and transcripts without a gene are reported", {
  cn <- rbind(c(0, 10, 10), c(0, 0, 0), c(0, 0, 0), c(5, 5, 5)); ab <- cn; le <- rbind(c(100, 200, 800), c(300, 300, 300), c(500, 700, 900), c(1, 1, 1))
  dimnames(cn) <- dimnames(ab) <- dimnames(le) <- list(paste0("T", 1:4), paste0("s", 1:3))
  r <- quant_to_genes(cn, ab, le, data.frame(transcript_id = c("T1", "T2", "T3"), gene_id = c("G1", "G2", "G2")))
  e <- tryCatch(quant_to_genes(cn, ab, le, data.frame(transcript_id = "X", gene_id = "G")), error = conditionMessage)
  near(r$lengths["G1", 1], sqrt(200 * 800)) && near(r$lengths["G2", 1], 500) && near(r$lost, 100 * 15 / 35) && grepl("1 of 4 transcripts, with 42.9% of the reads", r$note) && grepl("none of the transcripts", e) })

# Genes without a single read in one group (DESeq2 can report a very large fold change for them).
nr_c <- rbind(g_m[1:60, ], none_stim = 0, none_both = 0); nr_s <- ss[match(colnames(nr_c), ss$sample), ]; nr_i <- nr_s$sample %in% inc
nr_c["none_stim", nr_i & nr_s$condition == cons16$reference[1]] <- c(400, 250, 300, 350)[seq_len(sum(nr_i & nr_s$condition == cons16$reference[1]))]
check("groups without reads are found, and custom and interaction comparisons name theirs", {
  m <- rbind(a = c(0, 0, 3, 4), b = c(1, 0, 0, 0), c = c(0, 0, 0, 0)); g <- c("x", "x", "y", "y")
  sp <- list(type = "interaction", main = "drug", modifier = "geno")
  identical(no_reads_in(m, g, c("x", "y")), c(a = "x", b = "y", c = "x; y")) &&
    identical(compared_groups(data.frame(reference = CUSTOM_CONTRAST, target = "(A + B)/2 - C"), NULL, c("A", "B", "C", "D")), c("A", "B", "C")) &&
    setequal(compared_groups(model_contrast("interaction", sp, "yes", "no", "KO", "WT"), sp), c("no / WT", "yes / WT", "no / KO", "yes / KO")) &&
    identical(compared_groups(model_contrast("within", sp, "yes", "no", "KO"), sp), c("no / KO", "yes / KO")) && is.null(compared_groups(NULL, list(type = "timecourse"))) })
for (eng in c("deseq2", "limma", "edger", "ebseq")) {
  if (!is.null(de_engine_missing(eng))) next
  r <- suppressWarnings(run_de_analysis(nr_c, ss, inc, "condition", if (eng == "ebseq") character(0) else "donor", ty, cons16, eng, list(ebseq_maxround = 3)))
  d <- r$results[[1]]; flagged <- !is.na(d$no_reads_in) & nzchar(d$no_reads_in)
  check(paste(eng, "marks a gene without reads in one group and says so"), identical(d$no_reads_in[d$gene_id == "none_stim"], cons16$target[1]) && !any(flagged[!d$gene_id %in% c("none_stim", "none_both")]) &&
    any(grepl("without a single read in one of the compared groups", if (eng == "deseq2") r$warnings else r$notes)) && (eng != "deseq2" || grepl("none_stim", r$warnings[1]) && any(grepl("Check these results", de_run_record(r)))))
  if (eng == "deseq2") {
    check("the mark reaches the exported table, the significant-genes table and the hover text", {
      f <- tempfile(fileext = ".tsv"); .write_tsv(de_result_for_export(r, names(r$results)[1]), f); s <- standardise_de_table(read_table_auto(f))$data
      cl <- classify_degs(s, 0.05, 1, 0); t <- deg_display_table(significant_degs(cl))
      sum(has_no_reads(s)) == sum(flagged) && identical(t[["No reads in"]][t$Gene == "none_stim"], cons16$target[1]) && "no_reads_in" %in% colnames(de_full_table(cl)) &&
        !"No reads in" %in% colnames(deg_display_table(cl[!has_no_reads(cl), ])) &&
        (!requireNamespace("plotly", quietly = TRUE) || grepl("no reads in", paste(unlist(lapply(plotly::plotly_build(live_volcano(cl, .05, 1, DEG_COLOURS, character(0), default_style()))$x$data, `[[`, "text")), collapse = " "))) })
    check("the exported script writes the same mark", {
      z <- tempfile(fileext = ".zip"); write_de_bundle(r, z, qc = FALSE); ex <- tempfile(); dir.create(ex); utils::unzip(z, exdir = ex)
      owd <- setwd(ex); st <- system2(file.path(R.home("bin"), "Rscript"), "reproduce.R", stdout = FALSE, stderr = FALSE); setwd(owd)
      b <- utils::read.delim(list.files(file.path(ex, "reproduced"), paste0("^", names(r$results)[1], "\\."), full.names = TRUE), colClasses = c(no_reads_in = "character"))
      st == 0 && identical(b$no_reads_in[match(d$gene_id, b$gene_id)], d$no_reads_in) })
  }
}

# ---- 19. differential transcript usage (DTU) -------------------------------------------

# Planted isoform switches: 40 multi-isoform genes change their transcripts' shares in stim.
set.seed(11)
ng19 <- 400; niso19 <- sample(1:4, ng19, TRUE); gid19 <- sprintf("G%03d", seq_len(ng19))
rows19 <- rep(seq_len(ng19), niso19)
tx19 <- unlist(lapply(seq_len(ng19), function(i) sprintf("%sT%d", gid19[i], seq_len(niso19[i]))))
grp19 <- rep(c("mock", "stim"), each = 3); don19 <- rep(c("d1", "d2", "d3"), 2)
mu19 <- rgamma(ng19, 1.2, 1 / 300); dtu_true <- sample(which(niso19 >= 2), 40)
cnt19 <- matrix(0, length(tx19), 6, dimnames = list(tx19, paste0(don19, "_", grp19)))
for (i in seq_len(ng19)) {
  r <- which(rows19 == i); p0 <- rgamma(niso19[i], 2); p0 <- p0 / sum(p0)
  for (j in 1:6) {
    p <- p0
    if (i %in% dtu_true && grp19[j] == "stim") { p <- rev(p0); if (all(abs(p - p0) < 0.1)) { p <- p0; p[1:2] <- pmax(p0[2:1] + c(0.3, -0.3), 0.01); p <- p / sum(p) } }
    cnt19[r, j] <- rnbinom(length(r), mu = mu19[i] * p * runif(1, 0.8, 1.2), size = 20)
  }
}
od19 <- setNames(1 + 1.5 * (niso19[rows19] - 1) * runif(length(tx19), 0.5, 1.5), tx19)
len19 <- matrix(round(runif(length(tx19), 400, 3000)), length(tx19), 6, dimnames = dimnames(cnt19)) +
  matrix(sample(-5:5, length(cnt19), TRUE), nrow(cnt19))
map19 <- data.frame(transcript_id = tx19, gene_id = gid19[rows19], gene_name = paste0("SYM", rows19),
                    transcript_name = paste0("SYM", rows19, "-", 200 + sequence(niso19)), stringsAsFactors = FALSE)
ss19 <- data.frame(sample = colnames(cnt19), condition = grp19, donor = don19, stringsAsFactors = FALSE)
ty19 <- list(condition = "factor", donor = "factor")
cons19 <- data.frame(id = c("condition_stim_vs_mock", "condition_mock_vs_stim"), variable = "condition",
                     reference = c("mock", "stim"), target = c("stim", "mock"), stringsAsFactors = FALSE)
tx19_in <- list(tx2gene = map19, overdispersion = od19)

check("scaledTPM keeps each sample's total and follows tximport's formula", {
  x <- dtu_counts(cnt19, "scaledTPM", len19, NULL, map19$gene_id)
  ab <- cnt19 / len19; man <- t(t(ab) / colSums(ab) * colSums(cnt19))
  isTRUE(all.equal(x, man)) && isTRUE(all.equal(colSums(x), colSums(cnt19))) })
check("dtuScaledTPM gives every transcript of a gene its gene's median length", {
  x <- dtu_counts(cnt19, "dtuScaledTPM", len19, NULL, map19$gene_id)
  g <- map19$gene_id; med <- tapply(rowMeans(len19), g, median)
  ab <- cnt19 / len19 * as.numeric(med[g]); man <- t(t(ab) / colSums(ab) * colSums(cnt19))
  isTRUE(all.equal(x, man)) })
check("divided counts are counts / overdispersion", isTRUE(all.equal(dtu_counts(cnt19, "divided", NULL, od19), cnt19 / od19)))
check("count type falls back when lengths or resamples are missing, and says so", {
  a <- dtu_resolve_counts("dexseq", "auto", FALSE, TRUE); b <- dtu_resolve_counts("edger_dtu", "auto", TRUE, FALSE)
  identical(a$mode, "estimated") && grepl("lengths", a$note) && identical(b$mode, "estimated") && grepl("resamples", b$note) &&
    identical(dtu_resolve_counts("dexseq", "auto", TRUE, FALSE)$mode, "scaledTPM") &&
    identical(dtu_resolve_counts("limma_dtu", "auto", FALSE, TRUE)$mode, "divided") })
check("DRIMSeq-style filter: gene, transcript count and share rules; genes need two transcripts", {
  m <- rbind(a1 = c(50, 50, 50, 50), a2 = c(20, 20, 20, 20), a3 = c(1, 1, 1, 1),   # a3 too small
             b1 = c(100, 100, 100, 100), b2 = c(5, 5, 5, 5),                        # b keeps one -> dropped
             c1 = c(3, 3, 3, 3), c2 = c(3, 3, 3, 3))                                # gene below 10
  colnames(m) <- paste0("s", 1:4)
  k <- dtu_filter_drimseq(m, c("a", "a", "a", "b", "b", "c", "c"), 4, 10, 2, 10, 2, 0.1)
  identical(unname(k), c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)) })
if (requireNamespace("DRIMSeq", quietly = TRUE)) check("the filter matches DRIMSeq::dmFilter", {
  x <- dtu_counts(cnt19, "scaledTPM", len19, NULL, map19$gene_id)
  k <- dtu_filter_drimseq(x, map19$gene_id, 6, 10, 3, 10, 3, 0.1)
  d <- DRIMSeq::dmDSdata(counts = data.frame(gene_id = map19$gene_id, feature_id = tx19, x, check.names = FALSE),
                         samples = data.frame(sample_id = colnames(x), condition = grp19))
  d <- DRIMSeq::dmFilter(d, min_samps_gene_expr = 6, min_samps_feature_expr = 3, min_samps_feature_prop = 3,
                         min_gene_expr = 10, min_feature_expr = 10, min_feature_prop = 0.1)
  setequal(names(k)[k], DRIMSeq::counts(d)$feature_id) })
check("per-gene q-values: one per gene in [0, 1], ranked like the genes' smallest p", {
  set.seed(3); p <- runif(300)^2; g <- rep(sprintf("g%02d", 1:100), each = 3)
  q <- dtu_per_gene_qvalue(p, g); pm <- tapply(p, g, min)[names(q)]
  length(q) == 100 && all(q >= 0 & q <= 1) && cor(q, pm, method = "spearman") > 0.95 })
if (requireNamespace("DEXSeq", quietly = TRUE)) check("per-gene q-values equal DEXSeq's perGeneQValueExact", {
  set.seed(3); p <- runif(300)^2; g <- rep(sprintf("g%02d", 1:100), each = 3); g[1:30] <- rep(sprintf("h%02d", 1:15), each = 2)
  q <- dtu_per_gene_qvalue(p, g)
  gs <- split(seq_along(p), factor(g)); pG <- sapply(gs, function(i) min(p[i])); th <- unique(sort(pG))
  q2 <- pmin(1, DEXSeq:::perGeneQValueExact(pG, th, gs)[match(pG, th)])
  isTRUE(all.equal(unname(q[names(gs)]), unname(q2))) })

dtu_runs <- list()
for (eng in DTU_ENGINES) {
  if (!is.null(de_engine_missing(eng))) { cat("skip ", engine_label(eng), " is not installed\n", sep = ""); next }
  r <- tryCatch(run_de_analysis(cnt19, ss19, ss19$sample, "condition", "donor", ty19, cons19, eng,
                                list(feature_level = "dtu"), lengths = len19, transcripts = tx19_in),
                error = function(e) e)
  check(paste(engine_label(eng), "runs (DTU)"), !inherits(r, "error"))
  if (inherits(r, "error")) { cat("  ", conditionMessage(r), "\n"); next }
  dtu_runs[[eng]] <- r
  d1 <- r$results[[1]]; d2 <- r$results[[2]]
  check(paste(engine_label(eng), "results carry transcript, gene, usage and gene-level columns"),
        all(c("gene_id", "parent_gene_id", "gene_name", "transcript_name", "log2FoldChange", "pvalue", "padj",
              "gene_padj", "prop_reference", "prop_target", "delta_prop") %in% colnames(d1)) &&
          identical(r$level, "dtu") && all(table(d1$parent_gene_id) >= 2))
  check(paste(engine_label(eng), "uses its workflow's counts"),
        identical(r$dtu_counts, if (eng %in% c("edger_dtu", "limma_dtu")) "divided" else "scaledTPM"))
  sig <- unique(d1$parent_gene_id[!is.na(d1$gene_padj) & d1$gene_padj <= 0.05])
  cat(sprintf("     %s: %d genes called, %d planted of %d\n", engine_label(eng), length(sig), sum(sig %in% gid19[dtu_true]), length(dtu_true)))
  check(paste(engine_label(eng), "finds planted switches and few others"),
        if (eng == "saturn") length(sig) == 0 || mean(sig %in% gid19[dtu_true]) >= 0.7
        else sum(sig %in% gid19[dtu_true]) >= 10 && mean(sig %in% gid19[dtu_true]) >= 0.8)
  check(paste(engine_label(eng), "reversed comparison: same p-values, opposite share change"), {
    m <- match(d1$gene_id, d2$gene_id)
    !anyNA(m) && isTRUE(all.equal(d1$pvalue, d2$pvalue[m], tolerance = 1e-5)) &&
      isTRUE(all.equal(d1$delta_prop, -d2$delta_prop[m], tolerance = 1e-8)) &&
      cor(d1$log2FoldChange, -d2$log2FoldChange[m], use = "complete.obs") > 0.99 })
  if (requireNamespace("stageR", quietly = TRUE))
    check(paste(engine_label(eng), "stage-wise DTU columns: transcripts confirmed only in genes that pass the screen"),
          all(c("stageR_gene_padj", "stageR_tx_padj") %in% colnames(d1)) &&
            all(is.na(d1$stageR_tx_padj[!is.na(d1$stageR_gene_padj) & d1$stageR_gene_padj > 0.05])) &&
            (!any(d1$stageR_gene_padj <= 0.05, na.rm = TRUE) || any(!is.na(d1$stageR_tx_padj))))
  check(paste(engine_label(eng), "usage plot, QC figures and run record build"), {
    p <- dtu_usage_plot(r, names(r$results)[1], dtu_gene_choices(r, names(r$results)[1])[[1]])
    q <- lapply(c("library", "pca", "pvalues"), function(w) build_qc_figure(w, r))
    rec <- de_run_record(r)
    inherits(p, "ggplot") && any(grepl("differential transcript usage", rec)) && any(grepl("Genes with DTU", rec)) })
}
if (!is.null(dtu_runs$edger_dtu)) check("edgeR diffSplice log2FoldChange is on the log2 scale", {
  d <- dtu_runs$edger_dtu$results[[1]]
  if (exists("diffSplice.DGEGLM", envir = asNamespace("edgeR"), inherits = FALSE)) {
    # edgeR >= 4.6: relative to the gene's other transcripts, so for two-transcript
    # genes it is the log2 odds ratio of the shares
    two <- names(which(table(d$parent_gene_id) == 2))
    s <- d$parent_gene_id %in% two & d$padj < 0.01 & pmin(d$prop_reference, d$prop_target) > 0.05 &
      pmax(d$prop_reference, d$prop_target) < 0.95
    x <- log2(d$prop_target[s] / (1 - d$prop_target[s])) - log2(d$prop_reference[s] / (1 - d$prop_reference[s]))
  } else {
    s <- d$padj < 0.01 & d$prop_reference > 0.05 & d$prop_target > 0.05
    x <- log2(d$prop_target[s] / d$prop_reference[s])
  }
  b <- coef(lm(d$log2FoldChange[s] ~ x))[2]
  cat(sprintf("     slope %.3f over %d transcripts\n", b, sum(s)))
  sum(s) >= 6 && b > 0.8 && b < 1.25 })
if (is.null(de_engine_missing("edger_dtu"))) check("a DTU run without a transcript-to-gene map stops with an explanation", {
  e <- tryCatch(run_de_analysis(cnt19, ss19, ss19$sample, "condition", character(0), ty19, cons19[1, ], "edger_dtu",
                                list(feature_level = "dtu"), transcripts = list(tx2gene = NULL)), error = function(e) conditionMessage(e))
  grepl("transcript-to-gene map", e) })
if (length(dtu_runs)) check("DTU results reload as a transcript table and map to unique genes for enrichment", {
  r <- dtu_runs[[1]]; st <- standardise_de_table(de_result_for_export(r, names(r$results)[1]))$data
  g <- enrichment_ids(st, st$gene_id[1:40])
  "parent_gene_id" %in% colnames(st) && !anyDuplicated(g) && all(g %in% gid19) })
for (eng in names(dtu_runs)) {
  rr <- dtu_runs[[eng]]
  z <- tempfile(fileext = ".zip"); write_de_bundle(rr, z, qc = FALSE)
  ex <- tempfile(); dir.create(ex); utils::unzip(z, exdir = ex)
  owd <- setwd(ex); st <- system2(file.path(R.home("bin"), "Rscript"), "reproduce.R", stdout = FALSE, stderr = FALSE); setwd(owd)
  check(paste(engine_label(eng), "DTU script reproduces every comparison"), st == 0 && all(vapply(names(rr$results), function(id) {
    f <- file.path(ex, "reproduced", paste0(id, ".dtu.results.tsv"))
    if (!file.exists(f)) return(FALSE)
    b <- utils::read.delim(f, check.names = FALSE); a <- rr$results[[id]]; m <- match(a$gene_id, b$transcript_id)
    num <- function(x) suppressWarnings(as.numeric(x))
    !anyNA(m) && nrow(a) == nrow(b) &&
      all(vapply(intersect(c("log2FoldChange", "pvalue", "padj", "gene_padj", "delta_prop", "stageR_tx_padj"), colnames(a)),
                 function(cl) isTRUE(all.equal(a[[cl]], num(b[[cl]][m]), tolerance = 1e-8)), logical(1)))
  }, logical(1))))
}

if (!is.null(dtu_runs$saturn)) check("satuRn says what its choice of p-values does, and warns when the empirical ones hide the genes", {
  # half of the genes switch, in every replicate alike: the empirical null then takes the changes as normal
  set.seed(21); G <- 500; t2 <- data.frame(transcript_id = sprintf("U%04d", 1:(2 * G)), gene_id = rep(sprintf("GU%03d", 1:G), each = 2), gene_name = NA, transcript_name = NA, transcript_biotype = NA)
  sh <- runif(G, .3, .7); up <- sample(c(-1, 1), G, TRUE) * runif(G, .02, .25); ge <- runif(G, 500, 3000)
  mu <- function(p) as.vector(rbind(ge * p, ge * (1 - p))); x <- sapply(1:6, function(j) rnbinom(2 * G, mu = mu(if (j <= 3) sh else sh + up), size = 60)); dimnames(x) <- list(t2$transcript_id, paste0("s", 1:6))
  sh2 <- data.frame(sample = colnames(x), condition = rep(c("a", "b"), each = 3)); cn <- data.frame(id = "b_vs_a", variable = "condition", reference = "a", target = "b")
  f <- function(p) suppressWarnings(run_de_analysis(x, sh2, sh2$sample, "condition", contrasts = cn, types = list(condition = "factor"), engine = "saturn", options = list(feature_level = "dtu", saturn_pvalues = p), transcripts = list(tx2gene = t2)))
  e <- f("empirical"); r <- f("regular"); n <- function(r) dtu_gene_count(r$results[[1]], 0.05); cat("     satuRn, many switches: empirical", n(e), "regular", n(r), "of", G, "\n"); cat("    ", grep("^satuRn, b_vs_a", e$notes, value = TRUE), "\n")
  want <- sprintf("%d gene(s) at gene-level FDR 5%% with empirical p-values and %d with regular ones", n(e), n(r))
  any(grepl(want, e$notes, fixed = TRUE)) && any(grepl(want, r$notes, fixed = TRUE)) && !length(r$warnings) && n(r) > 100 && n(e) < n(r) / 10 &&
    length(e$warnings) == 1 && grepl("does not show that transcript usage is unchanged", e$warnings) && any(grepl("Check these results", de_run_record(e))) })

# ---- 20. interaction and time-course designs ------------------------------------------

quiet_run <- function(...) suppressWarnings(suppressMessages(run_de_analysis(...)))
#' Run a bundle's reproduce.R and compare every results table with the app's.
bundle_reproduces <- function(rr, cols = c("log2FoldChange", "pvalue", "padj")) {
  z <- tempfile(fileext = ".zip"); write_de_bundle(rr, z, qc = FALSE)
  ex <- tempfile(); dir.create(ex); utils::unzip(z, exdir = ex)
  owd <- setwd(ex); on.exit(setwd(owd))
  st <- system2(file.path(R.home("bin"), "Rscript"), "reproduce.R", stdout = "log.txt", stderr = "log.txt")
  if (st != 0) { cat(utils::tail(readLines("log.txt"), 5), sep = "\n"); return(FALSE) }
  all(vapply(names(rr$results), function(id) {
    b <- utils::read.delim(Sys.glob(file.path("reproduced", paste0(id, ".*.results.tsv")))[1], check.names = FALSE)
    a <- rr$results[[id]]; m <- match(a$gene_id, b[[1]])
    !anyNA(m) && nrow(a) == nrow(b) && all(vapply(intersect(cols, colnames(a)), function(cl)
      isTRUE(all.equal(as.numeric(a[[cl]]), as.numeric(b[[cl]][m]), tolerance = 1e-7)), logical(1)))
  }, logical(1)))
}
same <- function(a, b, tol = 1e-4) isTRUE(all.equal(unname(as.numeric(a)), unname(as.numeric(b)), tolerance = tol))

set.seed(20); G20 <- 800
ss20 <- expand.grid(rep = 1:3, treatment = c("ctrl", "drug"), genotype = c("WT", "KO"), stringsAsFactors = FALSE)
ss20$sample <- paste0("s", seq_len(nrow(ss20))); ss20$batch <- rep(c("b1", "b2"), length.out = 12)
ss20 <- ss20[, c("sample", "treatment", "genotype", "batch")]
ty20 <- list(treatment = "factor", genotype = "factor", batch = "factor")
L20 <- matrix(runif(G20, 5, 10), G20, 12)
drug <- ss20$treatment == "drug"; ko <- ss20$genotype == "KO"
L20[1:50, drug] <- L20[1:50, drug] + 1.5                     # the same effect in both genotypes
L20[51:90, drug & ko] <- L20[51:90, drug & ko] + 2.5         # an effect in the knockout only
cnt20 <- matrix(rnbinom(G20 * 12, mu = 2^L20, size = 20), G20, 12,
                dimnames = list(sprintf("g%04d", 1:G20), ss20$sample))
op20 <- list(design_type = "interaction", modifier = "genotype")
sp20 <- design_spec("treatment", "batch", op20)
cons20 <- rbind(model_contrast("interaction", sp20, "drug", "ctrl", "KO", "WT"),
                model_contrast("within", sp20, "drug", "ctrl", "KO"),
                model_contrast("within", sp20, "drug", "ctrl", "WT"))
cd20 <- as.data.frame(lapply(ss20, factor), row.names = ss20$sample)
cd20$genotype <- relevel(cd20$genotype, "WT")
cd20k <- cd20; cd20k$genotype <- relevel(cd20k$genotype, "KO")
f20 <- ~ batch + genotype * treatment
runs20 <- list()
for (eng in c("deseq2", "limma", "edger")) if (is.null(de_engine_missing(eng))) {
  r <- quiet_run(cnt20, ss20, ss20$sample, "treatment", "batch", ty20, cons20, eng, op20); runs20[[eng]] <- r
  x <- r$results[[1]]; hit <- x$gene_id[which(x$padj < 0.05)]
  check(paste(eng, "interaction finds genotype-specific effects and leaves shared effects out"),
        sum(sprintf("g%04d", 51:90) %in% hit) >= 32 && sum(sprintf("g%04d", 1:50) %in% hit) <= 4)
  k <- r$kept; mm <- model.matrix(f20, cd20); mk <- model.matrix(f20, cd20k)
  ref <- switch(eng,
    deseq2 = suppressMessages({
      d <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(cnt20[k, ], cd20, f20), quiet = TRUE)
      a <- DESeq2::results(d, name = "genotypeKO.treatmentdrug")
      b <- DESeq2::results(d, contrast = list(c("treatment_drug_vs_ctrl", "genotypeKO.treatmentdrug")))
      list(data.frame(lfc = a$log2FoldChange, p = a$pvalue, row.names = rownames(a)),
           data.frame(lfc = b$log2FoldChange, p = b$pvalue, row.names = rownames(b))) }),
    limma = lapply(list(mm, mk), function(m) {
      f <- limma::eBayes(limma::lmFit(limma::voom(edgeR::calcNormFactors(edgeR::DGEList(cnt20[k, ])), m), m))
      a <- limma::topTable(f, coef = if (identical(m, mm)) ncol(m) else "treatmentdrug", number = Inf, sort.by = "none")
      data.frame(lfc = a$logFC, p = a$P.Value, row.names = rownames(a)) }),
    edger = {
      y <- edgeR::estimateDisp(edgeR::calcNormFactors(edgeR::DGEList(cnt20[k, ])), mm, robust = TRUE)
      f <- edgeR::glmQLFit(y, mm, robust = TRUE); cv <- as.numeric(colnames(mm) %in% c("treatmentdrug", "genotypeKO:treatmentdrug"))
      lapply(list(edgeR::glmQLFTest(f, coef = ncol(mm)), edgeR::glmQLFTest(f, contrast = cv)), function(t) {
        a <- edgeR::topTags(t, n = Inf, sort.by = "none")$table; data.frame(lfc = a$logFC, p = a$PValue, row.names = rownames(a)) }) })
  check(paste(eng, "interaction and within-level tests equal the package called directly"), all(vapply(1:2, function(i) {
    b <- r$results[[i]]; m <- match(rownames(ref[[i]]), b$gene_id); same(ref[[i]]$lfc, b$log2FoldChange[m]) && same(ref[[i]]$p, b$pvalue[m]) }, NA)))
  check(paste(eng, "interaction script reproduces every comparison"), bundle_reproduces(r))
}
if (requireNamespace("DESeq2", quietly = TRUE)) for (s in c("ashr", "apeglm")) if (requireNamespace(s, quietly = TRUE)) {
  r <- quiet_run(cnt20, ss20, ss20$sample, "treatment", "batch", ty20, cons20[1:2, ], "deseq2", c(op20, shrink = s))
  check(paste("interaction fold changes are shrunken with", s, "and p-values kept"), {
    a <- r$results[[1]]; b <- runs20$deseq2$results[[1]]
    all(c("log2FoldChange_mle", "lfcSE_mle") %in% colnames(a)) && same(a$pvalue[match(b$gene_id, a$gene_id)], b$pvalue) &&
      sum(abs(a$log2FoldChange), na.rm = TRUE) < sum(abs(a$log2FoldChange_mle), na.rm = TRUE) })
}
if (is.null(de_engine_missing("limma"))) {
  pb <- ss20; pb$donor <- rep(paste0("d", 1:3), 4)
  r <- quiet_run(cnt20, pb, pb$sample, "treatment", "donor", c(ty20, donor = "factor"), cons20, "limma",
                 c(op20, limma_block = "donor", limma_voom = "quality"))
  check("limma interaction with a random block and quality weights", grepl("donor as a random block", r$formula) &&
          any(grepl("consensus correlation", r$notes)) && !is.null(r$qc$sample_weights) && bundle_reproduces(r))
}
# donors 1-3 are wild type and 4-6 knockout, each measured with and without the drug
ns20 <- ss20; ns20$donor <- paste0("d", ifelse(ko, 3, 0) + rep(1:3, 4)); tyn <- c(ty20, donor = "factor")
check("donors nested in the genotype are recognised", {
  v <- validate_model_design(ns20, ns20$sample, design_spec("treatment", "donor", op20), tyn, cons20); !length(v$errors) && any(grepl("nested", v$warnings)) })
for (eng in names(runs20)) {
  r <- quiet_run(cnt20, ns20, ns20$sample, "treatment", "donor", tyn, cons20, eng, op20)
  cdn <- data.frame(geno = factor(ns20$genotype, levels = c("WT", "KO")), n = factor(rep(1:3, 4)), trt = factor(ns20$treatment), row.names = ns20$sample)
  fn <- ~ geno + geno:n + geno:trt; mn <- model.matrix(fn, cdn); cv <- as.numeric(colnames(mn) == "genoKO:trtdrug") - as.numeric(colnames(mn) == "genoWT:trtdrug"); k <- r$kept
  p <- switch(eng,   # the parameterisation in the DESeq2 vignette ("individuals nested within groups") and the edgeR guide
    deseq2 = suppressMessages(DESeq2::results(DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(cnt20[k, ], cdn, fn), quiet = TRUE), contrast = list("genoKO.trtdrug", "genoWT.trtdrug")))$pvalue,
    edger = edgeR::glmQLFTest(edgeR::glmQLFit(edgeR::estimateDisp(edgeR::calcNormFactors(edgeR::DGEList(cnt20[k, ])), mn, robust = TRUE), mn, robust = TRUE), contrast = cv)$table$PValue,
    limma = NULL)
  check(paste(eng, "nested paired interaction", if (is.null(p)) "runs" else "equals the guide's nested model"), grepl("donor + treatment + genotype:treatment", r$formula, fixed = TRUE) &&
          (if (is.null(p)) sum(r$results[[1]]$padj < 0.05) > 25 else same(p, r$results[[1]]$pvalue[match(k, r$results[[1]]$gene_id)], 1e-3)) && bundle_reproduces(r))
}
len20 <- matrix(rep(runif(G20, 500, 3000), 12), G20, 12, dimnames = dimnames(cnt20)); len20[1:200, ko] <- len20[1:200, ko] * 1.5   # shorter transcripts in one genotype
t2g20 <- data.frame(transcript_id = rownames(cnt20), gene_id = sprintf("GENE%03d", rep(1:(G20 / 4), each = 4)), gene_name = NA, transcript_name = NA, transcript_biotype = NA, stringsAsFactors = FALSE)
for (eng in intersect(c("deseq2", "edger"), names(runs20))) check(paste(eng, "interaction with gene-length offsets runs and its script repeats it"), {
  r <- quiet_run(cnt20, ss20, ss20$sample, "treatment", "batch", ty20, cons20, eng, c(op20, length_offset = TRUE), lengths = len20)
  isTRUE(r$length_offset) && !isTRUE(all.equal(r$results[[1]]$pvalue, runs20[[eng]]$results[[1]]$pvalue)) && bundle_reproduces(r) })
if (requireNamespace("stageR", quietly = TRUE)) for (eng in names(runs20)[1:min(3, length(runs20))]) check(paste(eng, "transcript-level interaction with stage-wise testing"), {
  r <- quiet_run(cnt20, ss20, ss20$sample, "treatment", "batch", ty20, cons20[1:2, ], eng, c(op20, feature_level = "transcript"), transcripts = list(tx2gene = t2g20))
  x <- r$results[[1]]; r$level == "transcript" && all(c("stageR_gene_padj", "stageR_tx_padj", "parent_gene_id") %in% colnames(x)) && bundle_reproduces(r, c("log2FoldChange", "pvalue", "padj", "stageR_tx_padj")) &&
    length(gsea_ranking(standardise_de_table(de_result_for_export(r, names(r$results)[1]))$data)$scores) == length(unique(x$parent_gene_id[is.finite(x$pvalue)])) })
check("interaction comparisons survive a save and reload", {
  f <- tempfile(fileext = ".csv"); utils::write.csv(de_contrasts_table(cons20, "batch", sp20), f, row.names = FALSE)
  r <- read_design_contrasts(f)
  identical(r$contrasts$kind, cons20$kind) && identical(r$contrasts$level_ref, cons20$level_ref) &&
    r$design$type == "interaction" && r$design$with == "genotype" && r$blocking == "batch" })
check("an interaction without all combinations is refused", {
  v <- validate_model_design(ss20, ss20$sample[1:9], sp20, ty20, cons20); any(grepl("every combination", v$errors)) })
check("group comparisons do not fit an interaction design", {
  v <- validate_model_design(ss20, ss20$sample, sp20, ty20, data.frame(id = "a", variable = "treatment", reference = "ctrl", target = "drug"))
  any(grepl("another kind of design", v$errors)) })
check("EBSeq and DTU refuse interaction designs", all(vapply(c("ebseq", "edger_dtu"), function(e)
  any(grepl("need DESeq2, limma-voom or edgeR", engine_design_errors(e, character(0), ty20, op20))), NA)))

set.seed(21); ss21 <- expand.grid(rep = 1:3, time = c(0, 2, 6, 12, 24), group = c("WT", "KO"), stringsAsFactors = FALSE)
ss21$sample <- paste0("t", seq_len(nrow(ss21))); ss21$time <- as.character(ss21$time)
ss21 <- ss21[, c("sample", "group", "time")]; tt21 <- as.numeric(ss21$time) / 24; ko21 <- ss21$group == "KO"
L21 <- matrix(runif(600, 5, 10), 600, 30)
for (j in 1:30) {
  L21[1:50, j] <- L21[1:50, j] + 3 * sin(pi * tt21[j])               # up and down again in both groups
  L21[51:90, j] <- L21[51:90, j] + ko21[j] * 2.5 * tt21[j]           # rises in the knockout only
  L21[91:130, j] <- L21[91:130, j] + ko21[j] * 1.8                   # shifted at every time point
}
cnt21 <- matrix(rnbinom(600 * 30, mu = 2^L21, size = 20), 600, 30, dimnames = list(sprintf("g%04d", 1:600), ss21$sample))
ty21 <- list(group = "factor", time = "numeric")
op21 <- list(design_type = "timecourse", time_var = "time", spline_df = 3)
sp21 <- design_spec("group", character(0), op21)
cons21 <- rbind(model_contrast("time", sp21, level = "WT"), model_contrast("profile", sp21, "KO", "WT"),
                model_contrast("any", sp21, "KO", "WT"))
cd21 <- data.frame(group = factor(ss21$group, levels = c("WT", "KO")), row.names = ss21$sample)
b21 <- splines::ns(as.numeric(ss21$time), df = 3); for (j in 1:3) cd21[[paste0("s", j)]] <- b21[, j]
f21 <- ~ group * (s1 + s2 + s3); m21 <- model.matrix(f21, cd21)
genes21 <- function(i) sprintf("g%04d", i)
for (eng in c("deseq2", "limma", "edger")) if (is.null(de_engine_missing(eng))) {
  r <- quiet_run(cnt21, ss21, ss21$sample, "group", character(0), ty21, cons21, eng, op21); runs20[[paste0(eng, "_time")]] <- r
  hits <- lapply(r$results, function(x) x$gene_id[which(x$padj < 0.05)])
  check(paste(eng, "time course separates change over time, different profiles and constant shifts"),
        mean(genes21(1:50) %in% hits[[1]]) > 0.95 && mean(genes21(51:90) %in% hits[[2]]) > 0.85 &&
          sum(genes21(c(1:50, 91:130)) %in% hits[[2]]) <= 8 && mean(genes21(51:130) %in% hits[[3]]) > 0.9)
  k <- r$kept; b <- r$results[[2]]
  p <- switch(eng,
    deseq2 = suppressMessages(DESeq2::results(DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(cnt21[k, ], cd21, f21), test = "LRT",
                                              reduced = ~ group + s1 + s2 + s3, quiet = TRUE))$pvalue),
    limma = limma::topTable(limma::eBayes(limma::lmFit(limma::voom(edgeR::calcNormFactors(edgeR::DGEList(cnt21[k, ])), m21), m21)),
                            coef = 6:8, number = Inf, sort.by = "none")$P.Value,
    edger = { y <- edgeR::estimateDisp(edgeR::calcNormFactors(edgeR::DGEList(cnt21[k, ])), m21, robust = TRUE)
      edgeR::glmQLFTest(edgeR::glmQLFit(y, m21, robust = TRUE), coef = 6:8)$table$PValue })
  check(paste(eng, "time-profile test equals the package called directly"), same(p, b$pvalue[match(k, b$gene_id)], 1e-3))
  check(paste(eng, "fitted changes at each time point are right"), {
    e <- colMeans(b[b$gene_id %in% genes21(51:90), grep("^log2FC_time_", colnames(b))])
    s <- r$results[[3]]; s <- colMeans(s[s$gene_id %in% genes21(91:130), grep("^log2FC_time_", colnames(s))])
    length(e) == 5 && e[1] == 0 && abs(e[5] - 2.5) < 0.4 && all(abs(s - 1.8) < 0.4) })
  check(paste(eng, "time-course script reproduces every comparison"), bundle_reproduces(r, c("log2FoldChange", "pvalue", "padj", "stat")))
}
if (is.null(de_engine_missing("limma"))) {
  one <- ss21[ss21$group == "WT", ]; o1 <- design_spec("time", character(0), op21)
  r <- quiet_run(cnt21, one, one$sample, "time", character(0), list(time = "numeric"), model_contrast("time", o1), "limma", op21)
  check("time course in one group", r$formula == "~ ns(time, df = 3)" && sum(r$results[[1]]$padj < 0.05) >= 45)
  check("time-course results load into the explorer tables", {
    s <- standardise_de_table(r$results[[1]])$data; all(c("gene_id", "log2FoldChange", "padj") %in% colnames(s)) && nrow(s) == length(r$kept) })
  check("run record states the question and the curve", {
    x <- de_run_record(runs20$limma_time); any(grepl("Does the change over time differ between KO and WT", x)) && any(grepl("natural cubic spline, df = 3", x)) })
  for (p in list(runs20$limma, runs20$limma_time, r)) invisible(ggplot2::ggplotGrob(design_profile_plot(p, p$kept[1:2])))
  check("profile plots draw for each design", TRUE)
}
check("time points with units are read as numbers", identical(parse_time_values(c("0h", "6h", "", "24 h")), c(0, 6, NA, 24)) &&
        identical(parse_time_values(c("T1.5", "T2")), c(1.5, 2)) && is.null(parse_time_values(c("6h", "2d"))) && is.null(parse_time_values(c("early", "late"))))
if (is.null(de_engine_missing("limma"))) check("the simulated examples run and recover what was planted", {
  x <- simulate_design_example("interaction"); sp <- list(type = "interaction", main = "treatment", modifier = "genotype")
  r <- quiet_run(x$counts, x$sheet, x$sheet$sample, "treatment", character(0), x$types, model_contrast("interaction", sp, "drug", "control", "KO", "WT"), "limma", list(design_type = "interaction", modifier = "genotype"))$results[[1]]
  h <- r$gene_id[r$padj < 0.05]; y <- simulate_design_example("timecourse"); st <- y$sheet; st$time <- parse_time_values(st$time)
  q <- quiet_run(y$counts, st, st$sample, "group", character(0), list(group = "factor", time = "numeric"), model_contrast("profile", design_spec("group", character(0), op21), "treated", "control"), "limma", op21)$results[[1]]
  g <- q$gene_id[q$padj < 0.05]; n <- function(p, v) sum(startsWith(v, p))
  n("KOonly", h) > 75 && n("Lost", h) > 60 && n("Reversed", h) > 35 && n("Shared", h) <= 8 && n("Early", g) > 70 && n("Late", g) > 75 && n("Both", g) <= 10 && n("Level", g) <= 6 &&
    identical(x$counts, simulate_design_example("interaction")$counts) })
check("too flexible a curve is refused", any(grepl("at most 4", validate_model_design(
  ss21, ss21$sample, design_spec("group", character(0), modifyList(op21, list(spline_df = 5))), ty21, cons21)$errors)))
check("time given as a factor is refused with an explanation", any(grepl("must hold numbers", validate_model_design(
  ss21, ss21$sample, sp21, list(group = "factor", time = "factor"), cons21)$errors)))

# ---- 21. GSEA ------------------------------------------------------------------------------

if (requireNamespace("fgsea", quietly = TRUE)) {
  set.seed(22); g22 <- sprintf("GENE%04d", 1:2000); z22 <- rnorm(2000); z22[1:60] <- z22[1:60] + 1.2; z22[61:120] <- z22[61:120] - 1.2
  de22 <- data.frame(gene_id = g22, display_gene = g22, log2FoldChange = z22 / 3, pvalue = 2 * pnorm(-abs(z22)), baseMean = 100, stat = z22)
  de22$padj <- p.adjust(de22$pvalue, "BH")
  gmt22 <- tempfile(fileext = ".gmt")
  sets22 <- c(list(UP_SET = g22[1:60], DOWN_SET = g22[61:120], UP_COPY = g22[5:60]), setNames(lapply(1:40, function(i) sample(g22, 50)), paste0("RANDOM_", 1:40)))
  writeLines(vapply(names(sets22), function(n) paste(c(n, "test", tolower(sets22[[n]])), collapse = "\t"), ""), gmt22)
  gs22 <- run_gsea(de22, "CUSTOM", custom = read_gmt(gmt22))
  check("GSEA finds the planted sets with the right direction, matching genes whatever their case", {
    t <- gs22$table; t$ID[1:3] %in% c("UP_SET", "DOWN_SET", "UP_COPY") |> all() && t$NES[t$ID == "UP_SET"] > 1.5 && t$NES[t$ID == "DOWN_SET"] < -1.5 &&
      sum(t$p.adjust < 0.05) <= 5 && gs22$rank_by == "stat" })
  check("the running score reaches the enrichment score fgsea reports", all(vapply(1:5, function(i) {
    r <- gsea_running_score(gs22$stats, gs22$sets[[gs22$table$ID[i]]])$score; isTRUE(all.equal(r[which.max(abs(r))], gs22$table$enrichmentScore[i], tolerance = 1e-6)) }, NA)))
  check("GSEA equals fgsea called directly", { set.seed(42)
    d <- as.data.frame(fgsea::fgseaMultilevel(lapply(sets22, tolower), setNames(sort(z22, decreasing = TRUE), tolower(g22[order(-z22)])), minSize = 10, maxSize = 500, eps = 0, nPermSimple = 10000,
                                              BPPARAM = BiocParallel::SerialParam()))
    m <- match(d$pathway, gs22$table$ID); same(d$ES, gs22$table$enrichmentScore[m], 1e-8) && max(abs(d$NES - gs22$table$NES[m])) < 0.05 })
  check("a repeated set is marked", { t <- gs22$table; sum(t$independent[t$ID %in% c("UP_SET", "UP_COPY")]) == 1 && t$independent[t$ID == "DOWN_SET"] })
  check("ranking falls back to signed p-values without a signed statistic", {
    d <- de22; d$stat <- abs(d$stat); r <- gsea_ranking(d, "stat"); d$pvalue[1:3] <- 0; r0 <- gsea_ranking(d)
    r$by == "signed_p" && !is.null(r$note) && all(is.finite(r0$scores)) && all(names(r0$scores)[c(1:3, 1998:2000)] %in% g22) })
  check("transcript tables are ranked once per gene", {
    d <- de22[1:200, ]; d$parent_gene_id <- rep(sprintf("G%03d", 1:100), 2); r <- gsea_ranking(d); length(r$scores) == 100 && !anyDuplicated(names(r$scores)) })
  for (w in setdiff(GSEA_PLOTS, "pathway")) { f <- tempfile(fileext = ".png"); export_plot(build_gsea_figure(w, gs22, de22, ids = c("UP_SET", "DOWN_SET")), f, "png", 8, 6, 72) }
  check("GSEA figures draw", TRUE)
  check("GSEA script repeats the run", {
    z <- tempfile(fileext = ".zip"); write_gsea_bundle(gs22, de22, z); x <- tempfile(); dir.create(x); utils::unzip(z, exdir = x)
    o <- setwd(x); st <- system2(file.path(R.home("bin"), "Rscript"), "reproduce_gsea.R", stdout = FALSE, stderr = FALSE); r <- utils::read.csv("gsea_reproduced.csv"); setwd(o)
    st == 0 && same(r$pval[match(gs22$table$ID, r$pathway)], gs22$table$pvalue, 1e-8) })
  if (identical(go_release_sets()$t2g$ontology[1] %in% c("BP", "MF", "CC"), TRUE)) check("GSEA runs on the bundled GO release", {
    x <- apply_gene_annotation(standardise_de_table(plain_raw)$data, ann_map)$data
    r <- run_gsea(x, "GOREL_CC", symbol_map = enrichment_symbol_map(x)); nrow(r$table) > 300 && any(r$table$p.adjust < 0.05) && all(strsplit(r$table$geneID[1], "/")[[1]] %in% x$gene_id) })
}

# ---- 22. batch-corrected views and clusters ---------------------------------------------------

set.seed(23); m23 <- expand.grid(rep = 1:4, time = c("0h", "6h", "12h", "24h"), stringsAsFactors = FALSE)
m23$sample <- paste0("s", 1:16); m23$batch <- rep(c("b1", "b2"), 8); m23$condition <- m23$time; m23 <- m23[, c("sample", "time", "batch", "condition")]
x23 <- matrix(rnorm(400 * 16, 8, 0.25), 400, 16, dimnames = list(sprintf("g%03d", 1:400), m23$sample)); t23 <- match(m23$time, c("0h", "6h", "12h", "24h")) - 1
x23[1:80, ] <- x23[1:80, ] + rep(t23, each = 80); x23[81:140, ] <- x23[81:140, ] - rep(t23, each = 60)
x23b <- x23; x23b[, m23$batch == "b2"] <- x23b[, m23$batch == "b2"] + rnorm(400, 0, 1.5)
if (requireNamespace("limma", quietly = TRUE)) {
  check("batch correction removes the batch and keeps the time effect", {
    r <- remove_batch_log(x23b, m23$batch, m23$condition); d <- rowMeans(r[, m23$batch == "b1"]) - rowMeans(r[, m23$batch == "b2"])
    max(abs(d)) < 1e-8 && same(rowMeans(r[1:80, m23$time == "24h"]) - rowMeans(r[1:80, m23$time == "0h"]), rowMeans(x23b[1:80, m23$time == "24h"]) - rowMeans(x23b[1:80, m23$time == "0h"]), 1e-6) })
  check("a batch confounded with the groups is refused", inherits(try(remove_batch_log(x23, rep(c("a", "b"), each = 8), rep(c("a", "b"), each = 8)), silent = TRUE), "try-error"))
}
if (requireNamespace("sva", quietly = TRUE)) check("ComBat-seq returns counts with the batch removed", {
  cn <- matrix(rnbinom(400 * 16, mu = 2^x23b, size = 30), 400, 16, dimnames = dimnames(x23)); r <- remove_batch_counts(cn, m23$batch, m23$condition)
  f <- function(x) { l <- log2(t(t(x) / colSums(x)) * 1e6 + 1); median(abs(rowMeans(l[, m23$batch == "b1"]) - rowMeans(l[, m23$batch == "b2"]))) }
  all(r >= 0) && all(r == round(r)) && f(r) < f(cn) / 4 })
p23 <- cluster_profiles(x23, m23, rownames(x23)[1:140], "time")
k23 <- run_kmeans(p23, 2)
check("profiles follow the time order and k-means separates rising from falling genes",
      identical(colnames(p23$z), c("0h", "6h", "12h", "24h")) && all(k23$cluster[1:80] == 1) && all(k23$cluster[81:140] == 2))
check("two clusters are suggested", attr(suggest_k(p23$z, 2:5), "best") == 2)
check("with two groups the samples are the profile", { s <- m23$sample[m23$time %in% c("0h", "24h")]; p <- cluster_profiles(x23, m23[m23$sample %in% s, ], rownames(x23)[1:50], "time"); p$by_sample && ncol(p$z) == 8 })
check("cluster table and gene sets agree", { t <- cluster_table(k23); g <- cluster_gene_sets(k23); nrow(t) == 140 && identical(unname(lengths(g)), c(80L, 60L)) })
for (o in list(make_cluster_profiles(k23), make_cluster_heatmap(k23, x23, m23, "time"), make_k_plot(suggest_k(p23$z, 2:4)))) { f <- tempfile(fileext = ".png"); export_plot(o, f, "png", 7, 5, 72) }
check("cluster figures draw", TRUE)
if (requireNamespace("WGCNA", quietly = TRUE)) {
  w23 <- run_wgcna(x23, m23, n_genes = 400, min_module = 20)
  check("WGCNA finds the two co-expressed groups and leaves noise out", {
    a <- w23$cluster[sprintf("g%03d", 1:80)]; b <- w23$cluster[sprintf("g%03d", 81:140)]
    max(table(a)) >= 76 && max(table(b)) >= 57 && names(which.max(table(a))) != names(which.max(table(b))) && !exists("cor", envir = globalenv(), inherits = FALSE) })
  check("module eigengenes follow time", { d <- module_traits(w23, m23, "time"); nrow(d) >= 2 && max(abs(d$r)) > 0.95 })
  check("WGCNA script repeats the modules", { z <- tempfile(fileext = ".zip"); write_cluster_bundle(w23, x23, m23, NULL, z); x <- tempfile(); dir.create(x); utils::unzip(z, exdir = x)
    o <- setwd(x); st <- system2(file.path(R.home("bin"), "Rscript"), "reproduce_clusters.R", stdout = FALSE, stderr = FALSE); r <- utils::read.csv("clusters_reproduced.csv"); setwd(o)
    st == 0 && all(r$cluster == w23$cluster[r$gene_id]) })
  check("WGCNA with too few samples says so", inherits(e <- try(run_wgcna(x23[, 1:6], m23[1:6, ]), silent = TRUE), "try-error") && grepl("at least 8", e))
}

# ---- 23. isoform switches, interactive figures, SVG --------------------------------------------

if (is.null(de_engine_missing("edger_dtu"))) {
  set.seed(24); G24 <- 300; tx24 <- data.frame(transcript_id = sprintf("ENST%05d", 1:(3 * G24)), gene_id = rep(sprintf("ENSG%05d", 1:G24), each = 3),
    gene_name = rep(sprintf("SYM%d", 1:G24), each = 3), transcript_name = sprintf("SYM%d-20%d", rep(1:G24, each = 3), 1:3),
    transcript_biotype = rep(c("protein_coding", "retained_intron", "protein_coding"), G24), stringsAsFactors = FALSE)
  pr <- matrix(rep(c(0.6, 0.25, 0.15), G24), nrow = 3); pt <- pr; pt[1:2, 1:25] <- c(0.25, 0.6); ge <- 2^runif(G24, 7, 10)
  c24 <- sapply(1:8, function(j) rnbinom(3 * G24, mu = as.vector((if (j <= 4) pr else pt)) * rep(ge, each = 3), size = 25)); dimnames(c24) <- list(tx24$transcript_id, paste0("s", 1:8))
  s24 <- data.frame(sample = colnames(c24), condition = rep(c("ctrl", "treat"), each = 4), stringsAsFactors = FALSE)
  k24 <- data.frame(id = "treat_vs_ctrl", variable = "condition", reference = "ctrl", target = "treat", stringsAsFactors = FALSE)
  r24 <- quiet_run(c24, s24, s24$sample, "condition", character(0), list(condition = "factor"), k24, "edger_dtu", list(feature_level = "dtu"), transcripts = list(tx2gene = tx24))
  w24 <- isoform_switches(r24, "treat_vs_ctrl")
  check("isoform switches are found with the right transcripts", {
    true <- sprintf("ENSG%05d", 1:25); i <- w24$gene_id %in% true
    sum(i) >= 23 && sum(!i) <= 2 && all(grepl("-202$", w24$gains[i])) && all(grepl("-201$", w24$loses[i])) && all(w24$main_changes[i]) && all(w24$biotype_changes[i]) })
  check("no switch is called at an impossible threshold", nrow(isoform_switches(r24, "treat_vs_ctrl", min_change = 0.95)) == 0)
  check("switch table and figure", nrow(isoform_switch_display(w24, r24, "treat_vs_ctrl")) == nrow(w24) && inherits(ggplot2::ggplotGrob(make_switch_plot(r24, "treat_vs_ctrl")), "gtable"))
  check("the bundle holds the switch table", { z <- tempfile(fileext = ".zip"); write_de_bundle(r24, z, qc = FALSE); "results/treat_vs_ctrl.isoform_switches.tsv" %in% sub("^\\./", "", utils::unzip(z, list = TRUE)$Name) })
}
if (HAS_PLOTLY) check("interactive figures build and carry gene ids", {
  dd <- classify_degs(data.frame(gene_id = sprintf("g%d", 1:3000), display_gene = sprintf("S<%d>", 1:3000), log2FoldChange = rnorm(3000, 0, 1.5), padj = runif(3000)^3, baseMean = 2^runif(3000, 0, 12)))
  col <- list(up = "#D6604D", down = "#4393C3", ns = "#BFBFBF")
  b <- lapply(list(live_volcano(dd, 0.05, 1, col, "g1", default_style()), live_ma(dd, 1, col, "g1", default_style()),
                   live_scatter(data.frame(gene_id = dd$gene_id, x = runif(3000), y = runif(3000)), dd, col, "g1", default_style(), "a", "b", "log2 CPM")), plotly::plotly_build)
  n <- vapply(b, function(p) sum(vapply(p$x$data, function(t) length(t$key), 0L)), 0L)
  q <- plotly::plotly_build(live_pca(run_pca(x23), m23, "time", "batch")); all(n == 3000) && length(q$x$data) == 8 && !any(grepl("S<", unlist(b[[1]]$x$data[[1]]$text))) })
check("MSigDB names keep gene names in capitals", identical(pretty_msigdb_name(c("HALLMARK_E2F_TARGETS", "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_MYC_TARGETS_V1", "REACTOME_DNA_REPAIR", "REACTOME_RSV_HOST_INTERACTIONS", "REACTOME_COMPLEX_I_BIOGENESIS", "REACTOME_TRANSPORT_OF_MATURE_MRNAS", "REACTOME_G_ALPHA_I_SIGNALLING")),
  c("E2F targets", "Interferon alpha response", "MYC targets V1", "DNA repair", "RSV host interactions", "Complex I biogenesis", "Transport of mature mRNAs", "G alpha i signalling")))
check("hosted mode is off here and can be switched on", { old <- Sys.getenv("DEGEXPLORER_HOSTED"); a <- is_hosted(); Sys.setenv(DEGEXPLORER_HOSTED = "true"); b <- is_hosted() && max_upload_mb() == 300 && !is.null(hosting_notice())
  if (nzchar(old)) Sys.setenv(DEGEXPLORER_HOSTED = old) else Sys.unsetenv("DEGEXPLORER_HOSTED"); !a && b })
check("a public server runs without KEGG unless its owner has a licence", { v <- c("DEGEXPLORER_HOSTED", "DEGEXPLORER_KEGG"); old <- Sys.getenv(v, unset = NA); here <- kegg_enabled() && "KEGG" %in% without_kegg(ENRICH_DATABASES)
  Sys.setenv(DEGEXPLORER_HOSTED = "true"); Sys.unsetenv("DEGEXPLORER_KEGG")
  off <- !kegg_enabled() && !"KEGG" %in% without_kegg(ENRICH_DATABASES) && !"pathview" %in% without_kegg(GALLERY_FIGURES, "pathview") &&
    all(startsWith(c(enrichment_missing_packages("KEGG"), term_set_missing_packages("KEGG")), "# KEGG is switched off")) &&
    grepl("licence", tryCatch(render_pathview_map("hsa04110", c(CDK1 = 1)), error = conditionMessage))
  Sys.setenv(DEGEXPLORER_KEGG = "true"); on <- kegg_enabled()
  for (k in v) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, as.list(old[k])); here && off && on })
if (nzchar(Sys.which("zip"))) check("a zip with paths outside its folder is refused", { w <- tempfile(); dir.create(file.path(w, "in"), recursive = TRUE); writeLines("x", file.path(w, "evil.txt")); writeLines("y", file.path(w, "in", "ok.txt"))
  o <- setwd(file.path(w, "in")); utils::zip("../bad.zip", "../evil.txt", flags = "-q", zip = "zip"); utils::zip("../good.zip", "ok.txt", flags = "-q", zip = "zip"); setwd(o)
  e <- tryCatch(safe_unzip(file.path(w, "bad.zip"), tempfile()), error = conditionMessage); g <- tempfile(); safe_unzip(file.path(w, "good.zip"), g)
  is.character(e) && file.exists(file.path(g, "ok.txt")) })
check("a tx2gene table keeps the transcript biotypes", { f <- tempfile(fileext = ".tsv")
  .write_tsv(data.frame(transcript_id = c("T1", "T2"), gene_id = "G1", gene_name = "A", transcript_biotype = c("protein_coding", "retained_intron")), f)
  identical(merge_tx2gene(c("T1", "T2"), read_tx2gene(f))$transcript_biotype, c("protein_coding", "retained_intron")) })
check("figures export as SVG with text kept as text", { f <- tempfile(fileext = ".svg"); export_plot(ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point() + ggplot2::ggtitle("Label here"), f, "svg", 5, 4)
  x <- paste(readLines(f, warn = FALSE), collapse = " "); grepl("<svg", x) && (!requireNamespace("svglite", quietly = TRUE) || grepl("Label here", x)) })
check("labels sort by the numbers in them and references are guessed", identical(natural_sort(c("t12", "t2", "t0")), c("t0", "t2", "t12")) &&
        default_reference(c("KO", "WT")) == "WT" && default_reference(c("drug", "DMSO")) == "DMSO" && default_reference(c("a", "b")) == "a")

# ---- gene set methods, custom contrasts, help texts ---------------------------------------------
# Every method is compared with a direct call of the package it is based on, or with the formula.
x50 <- standardise_de_table(deseq_raw)$data; bg50 <- enrichment_background(x50); cl50 <- classify_degs(x50, .05, 1, 0); sig50 <- cl50$gene_id[cl50$status != "NS"]; map50 <- enrichment_symbol_map(x50)
gmt50 <- tempfile(fileext = ".gmt"); isg <- c("GBP1","GBP2","GBP3","GBP4","GBP5","CXCL9","CXCL10","CXCL11","JAK2","STAT1","IRF1","IDO1","CIITA","TAP1","TAP2","PSMB8","PSMB9","SOCS1","CD74","CD274")
set.seed(3); expr50 <- x50$display_gene[!is.na(x50$padj) & nzchar(x50$display_gene)]
writeLines(c(paste(c("ISG", "interferon genes", isg), collapse = "\t"), paste(c("RND", "", sample(expr50, 60)), collapse = "\t"), paste(c("RIBO", "ribosome", grep("^RP[LS][0-9]+[AX]?$", unique(expr50), value = TRUE)), collapse = "\t"), "", "BAD line"), gmt50)
own50 <- read_gmt(gmt50)

check("the catalogue holds 49 gene set databases, each with a label, a group and a description", length(GENE_SET_CATALOGUE) == 49 && !anyDuplicated(ENRICH_DATABASES) &&
  all(vapply(GENE_SET_CATALOGUE, function(d) nzchar(d$label) && nzchar(d$group) && nzchar(d$about) && d$min < d$max, NA)) &&
  all(c("BP", "MF", "CC", "KEGG", "REACTOME", "PANTHER", "BIOCARTA", "HALLMARK", "MSIG_C1", "MSIG_C8", "DO") %in% names(GENE_SET_CATALOGUE)))
check("a GMT file is read, and written back unchanged", { f <- tempfile(); write_gmt(own50, c(ISG = "interferon genes"), f); b <- read_gmt(f); identical(names(own50), c("ISG", "RND", "RIBO")) && identical(b, own50) && setequal(own50$ISG, isg) })
check("the default background is the genes with an adjusted p-value", setequal(bg50$ids, x50$gene_id[!is.na(x50$padj)]) && length(bg50$ids) == sum(!is.na(deseq_raw$padj)) && is.null(enrichment_background(x50, "database")$ids) &&
  identical(enrichment_background(x50, "custom", custom = c("a", "b", "a"))$ids, c("a", "b")) && grepl("Paste or upload", tryCatch(enrichment_background(x50, "custom"), error = conditionMessage)) &&
  length(enrichment_background(standardise_de_table(filt_raw)$data, "tested", count_ids = paste0("G", 1:9000), filtered = TRUE)$ids) == 9000)
if (has("clusterProfiler")) check("ORA with an uploaded GMT file is Fisher's exact test against every tested gene", { r <- run_enrichment(sig50, bg50$ids, "CUSTOM", 1, 1, map50, min_size = 2, custom = own50)
  k <- term_gene_sets("CUSTOM", bg50$ids, map50, NULL, own50); U <- unique(stats::na.omit(unname(k$key[bg50$ids]))); S <- unique(stats::na.omit(unname(k$key[sig50]))); G <- intersect(k$sets$ISG, U)
  p <- fisher.test(table(factor(U %in% G, c(TRUE, FALSE)), factor(U %in% S, c(TRUE, FALSE))), alternative = "greater")$p.value; dd <- as.data.frame(r)
  near(log10(dd["ISG", "pvalue"]), log10(p), 1e-6) && ora_background_size(r) == length(U) && !ALL_TESTED %in% dd$ID && !ALL_TESTED %in% names(r@geneSets) && dd["RND", "pvalue"] > .01 })
if (has("clusterProfiler")) check("the correction method and the set size limits are used", { a <- as.data.frame(run_enrichment(sig50, bg50$ids, "CUSTOM", 1, 1, map50, min_size = 2, custom = own50, p_adjust = "bonferroni"))
  b <- as.data.frame(run_enrichment(sig50, bg50$ids, "CUSTOM", 1, 1, map50, min_size = 25, custom = own50)); near(a$p.adjust, pmin(1, a$pvalue * nrow(a)), 1e-12) && !"ISG" %in% b$ID })
if (has("clusterProfiler", "org.Hs.eg.db", "GO.db")) check("GO enrichment equals enrichGO", { r <- as.data.frame(run_enrichment(sig50, bg50$ids, "MF", 1, 1, map50)); e2 <- entrez_pairs(bg50$ids, organism_info("human"), map50); q <- as.data.frame(clusterProfiler::enrichGO(unique(e2$key[e2$id %in% sig50]), "org.Hs.eg.db", "ENTREZID", "MF", 1, "BH", unique(e2$key), 1, 10, 500)); m <- match(r$ID, q$ID)
  setequal(r$ID, q$ID) && near(r$pvalue, q$pvalue[m]) && near(r$p.adjust, q$p.adjust[m]) && identical(r$BgRatio, q$BgRatio[m]) && identical(r$Description, q$Description[m]) })
if (has("goseq")) check("goseq lowers the weight of long genes, and tiny changes of the lengths do not matter", { set.seed(9); n <- 4000; id <- paste0("G", 1:n); len <- stats::setNames(round(exp(stats::rnorm(n, 7.5, .8))), id)
  de <- id[stats::runif(n) < .02 + .25 * rank(len) / n]; long <- names(sort(-len))[1:900]; S <- list(LONG = sample(long, 80), ANY = sample(id, 80)); a <- goseq_core(de, id, len, S)$table; q <- goseq_core(de, id, len + 1e-9, S)$table
  p <- function(z, s) z$over_represented_pvalue[z$category == s]; h <- stats::phyper(sum(S$LONG %in% de) - 1, 80, n - 80, length(de), lower.tail = FALSE); p(a, "LONG") > 5 * h && near(p(a, "ANY"), p(q, "ANY"), 1e-3) })

if (has("limma", "edgeR")) {
  cnt50 <- cnt_r$matrix; meta50 <- meta_ex; md50 <- manual_design(meta50, colnames(cnt50), "condition", "naive", "IFNg", "donor")
  st50 <- lapply(c(camera = "camera", fry = "fry", mroast = "mroast"), function(m) run_set_test(cnt50, md50, "CUSTOM", m, symbol_map = map50, custom = own50, nrot = 499))
  check("CAMERA, FRY and MROAST equal direct limma calls", { v <- st50$camera$voom; S <- st50$camera$sets; k <- md50$contrast; f <- function(x) x$table$pvalue[match(names(S), x$table$ID)]
    near(f(st50$camera), limma::camera(v, S, md50$design, contrast = k, sort = FALSE)$PValue) && near(f(st50$fry), limma::fry(v, S, md50$design, contrast = k, sort = "none")$PValue) &&
      { set.seed(42); near(f(st50$mroast), limma::mroast(v, S, md50$design, contrast = k, nrot = 499, sort = "none")$PValue) } })
  check("the interferon set is up in every test and ROAST tests one set", { r <- run_set_test(cnt50, md50, "CUSTOM", "roast", symbol_map = map50, custom = own50, roast_set = "ISG", nrot = 499)
    all(vapply(st50, function(x) x$table$Direction[x$table$ID == "ISG"] == "Up" && x$table$p.adjust[x$table$ID == "ISG"] < .05, NA)) && nrow(r$table) == 1 && r$table$Direction == "Up" && r$table$pvalue < .05 })
  check("groups that are confounded with a covariate are refused", { m <- meta50; m$batch <- m$condition; grepl("confounded", tryCatch(manual_design(m, colnames(cnt50), "condition", "naive", "IFNg", "batch"), error = conditionMessage)) })
  check("the exported script repeats the set test", { z <- tempfile(fileext = ".zip"); write_settest_bundle(st50$fry, cnt50, z); o <- tempfile(); safe_unzip(z, o); w <- setwd(o)
    s <- tryCatch(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "reproduce_gene_set_test.R"), stdout = FALSE, stderr = FALSE), finally = setwd(w)); a <- utils::read.csv(file.path(o, "gene_set_tests.csv")); b <- utils::read.csv(file.path(o, "reproduced.csv"))
    s == 0 && file.exists(file.path(o, "DATABASE.txt")) && near(a$pvalue, b$PValue[match(a$ID, b$X)]) })
  if (has("GSVA")) {
    gv50 <- lapply(c(gsva = "gsva", ssgsea = "ssgsea", zscore = "zscore", plage = "plage"), function(m) run_gsva(cnt50, md50, "CUSTOM", m, symbol_map = map50, custom = own50))
    check("GSVA and ssGSEA scores equal direct calls, and the z-score is the summed z-scores over the root of n", { e <- gv50$gsva$expr; S <- gv50$gsva$sets; z <- t(scale(t(e[S$ISG, ])))
      g <- suppressMessages(GSVA::gsva(GSVA::gsvaParam(e, S, minSize = 10, maxSize = 500), verbose = FALSE)); near(gv50$gsva$scores["ISG", ], g["ISG", ]) && near(gv50$zscore$scores["ISG", ], colSums(z) / sqrt(nrow(z)), 1e-8) })
    check("the interferon set scores higher after activation; PLAGE gives no direction", all(vapply(gv50[1:3], function(x) x$table$Direction[x$table$ID == "ISG"] == "Up", NA)) && all(gv50$plage$table$Direction == "not defined")) }
  check("figures of the set tests are drawn", { p <- list(make_settest_barplot(st50$camera, cutoff = 1), make_barcode_plot(st50$camera, "ISG")); f <- tempfile(fileext = ".png"); for (q in p) export_plot(q, f, "png", 7, 5, 60); file.size(f) > 2000 }) }

pw50 <- { set.seed(5); lapply(1:6, function(i) { g <- paste0("ENTREZID:", sample(1:400, 25)); e <- unique(data.frame(from = sample(25, 45, TRUE), to = sample(25, 45, TRUE), rel = sample(c("activation", "inhibition", "expression", "phosphorylation", "activation_phosphorylation"), 45, TRUE))); e <- e[e$from != e$to, ]
  list(title = paste("P", i), nodes = g, from = e$from, to = e$to, rel = e$rel) }) }
de50 <- { set.seed(6); stats::setNames(stats::rnorm(90), sample(1:400, 90)) }; sp50 <- spia_core(de50, as.character(1:400), pw50, nB = 200)
check("SPIA scores a small pathway as the published formula does", { g <- paste0("ENTREZID:", 1:3); de <- c("1" = 2, "2" = 1, "3" = -1); set.seed(2); r <- spia_core(c(de, stats::setNames(stats::rnorm(40), 11:50)), as.character(1:100), list(list(title = "T", nodes = g, from = c(1L, 1L), to = c(2L, 3L), rel = c("activation", "inhibition"))), nB = 100)
  nrow(r) == 1 && r$NDE == 3 && r$pSize == 3 && near(r$pNDE, stats::phyper(2, 3, 97, 43, lower.tail = FALSE)) && r$Status %in% c("Activated", "Inhibited") })
if (has("SPIA")) check("SPIA equals the SPIA package", { rel <- c("activation", "compound", "binding/association", "expression", "inhibition", "activation_phosphorylation", "phosphorylation", "inhibition_phosphorylation", "inhibition_dephosphorylation", "dissociation", "dephosphorylation",
    "activation_dephosphorylation", "state change", "activation_indirect effect", "inhibition_ubiquination", "ubiquination", "expression_indirect effect", "inhibition_indirect effect", "repression", "dissociation_phosphorylation", "indirect effect_phosphorylation", "activation_binding/association",
    "indirect effect", "activation_compound", "activation_ubiquination")
  path.info <- lapply(pw50, function(p) c(lapply(stats::setNames(rel, rel), function(k) { m <- matrix(0, 25, 25, dimnames = list(p$nodes, p$nodes)); m[cbind(p$from, p$to)[p$rel == k, , drop = FALSE]] <- 1; m }), list(title = p$title, nodes = p$nodes, NumberOfReactions = 0)))
  names(path.info) <- vapply(pw50, `[[`, "", "title"); dir <- tempfile(); dir.create(dir); save(path.info, file = file.path(dir, "toySPIA.RData")); utils::capture.output(r <- SPIA::spia(stats::setNames(de50, paste0("ENTREZID:", names(de50))), paste0("ENTREZID:", 1:400), organism = "toy", data.dir = paste0(dir, "/"), nB = 200))
  r <- r[match(sp50$Name, r$Name), ]; nrow(sp50) >= 4 && near(sp50$pNDE, r$pNDE) && near(sp50$tA, r$tA, 1e-6) && near(sp50$pPERT, r$pPERT, 1e-6) && near(sp50$pG, r$pG, 1e-6) })

if (has("clusterProfiler", "fgsea")) {
  cmp50 <- run_compare(list(A = x50, B = standardise_de_table(limma_raw)$data), "CUSTOM", "ora", min_size = 2, custom = own50); cmg50 <- run_compare(list(A = x50, B = standardise_de_table(limma_raw)$data), "CUSTOM", "gsea", min_size = 2, custom = own50)
  check("the comparison of several tables equals the single tests", { up <- cl50$gene_id[cl50$status == "Up"]; a <- as.data.frame(run_enrichment(up, bg50$ids, "CUSTOM", 1, 1, map50, min_size = 2, custom = own50)); t <- cmp50$table
    near(t$pvalue[t$Comparison == "A" & t$Direction == "Up" & t$ID == "ISG"], a["ISG", "pvalue"], 1e-30) && setequal(unique(t$Comparison), c("A", "B")) && all(cmg50$table$Direction[cmg50$table$ID == "ISG"] == "Up") })
  check("comparison figures and tables are written", { f <- tempfile(fileext = ".png"); export_plot(make_compare_dotplot(cmp50), f, "png", 7, 5, 60); z <- tempfile(fileext = ".zip"); write_compare_bundle(cmp50, z)
    file.size(f) > 2000 && all(c("all_comparisons.csv", "wide_table.csv", "significant_genes.csv", "SETTINGS.txt") %in% utils::unzip(z, list = TRUE)$Name) }) }
check("the UpSet plot counts genes that are in exactly the marked lists", { p <- make_upset_plot(list(A = letters[1:6], B = letters[4:9], C = "z")); f <- tempfile(fileext = ".png"); export_plot(p, f, "png", 7, 5, 60); dd <- unlist(lapply(if (inherits(p, "patchwork")) p$patches$plots else list(p), function(q) if (is.data.frame(q$data)) q$data$n))
  file.size(f) > 2000 && (is.null(dd) || all(c(3, 1) %in% dd)) })
check("a STRING answer is read into nodes and edges", { fake <- function(base, method, params = NULL) switch(method, version = data.frame(string_version = "12.5", stable_address = "https://version-12-5.string-db.org"),
    get_string_ids = data.frame(queryItem = c("MX1", "OAS1", "TP53"), preferredName = c("MX1", "OAS1", "TP53"), stringId = paste0("9606.P", 1:3)),
    network = data.frame(preferredName_A = c("MX1", "OAS1"), preferredName_B = c("OAS1", "MX1"), score = c(.99, .99), escore = 0, dscore = .9, tscore = .9, ascore = .8), ppi_enrichment = data.frame(p_value = 1e-4, expected_number_of_edges = 0))
  r <- run_string(c("MX1", "OAS1", "TP53", "NOPE"), c(MX1 = 3), organism_info("human"), call = fake); nrow(r$edges) == 1 && identical(r$nodes$Partners, c(1L, 1L, 0L)) && r$missing == "NOPE" && r$version == "STRING 12.5" && inherits(make_string_plot(r), "ggplot") })
if (has("org.Hs.eg.db", "AnnotationDbi")) check("gene ids are converted, also from a mixed list", { r <- convert_gene_ids(c("ENSG00000141510.18", "MX1", "NOTAGENE"), organism_info("human")); g <- r[r$Input != "NOTAGENE", ]; all(c("TP53", "MX1") %in% g[["Gene symbol"]]) && r$Status[r$Input == "NOTAGENE"] == "not found" })
if (has("babelgene")) check("orthologs are found and human sets can be used for mouse", { r <- convert_orthologs(c("Trp53", "ENSMUSG00000026104", "NOPE"), organism_info("mouse")); s <- sets_to_organism(list(A = c("TP53", "STAT1", "MX1")), organism_info("mouse")); identical(r[["Human symbol"]], c("TP53", "STAT1")) && all(c("Trp53", "Stat1") %in% s$A) })

check("custom contrasts are read as weights that add up to 0", { w <- parse_contrast("(A + B)/2 - C", c("A", "B", "C")); e <- function(f) tryCatch({ parse_contrast(f, c("A", "B", "C", "24 h")); "" }, error = conditionMessage)
  identical(unname(w[c("A", "B", "C")]), c(.5, .5, -1)) && near(parse_contrast("`24 h` - A", c("A", "24 h"))[["24 h"]], 1) && grepl("add up to 0", e("A + B - C")) && grepl("not a group", e("A - D")) && nzchar(e("A * B")) && nzchar(e("system('ls')")) && nzchar(e("")) && nzchar(e("(A - B")) })
if (has("limma", "edgeR")) check("a custom contrast equals limma's makeContrasts", { set.seed(4); g <- factor(rep(c("A", "B", "C"), each = 3)); m <- matrix(stats::rnbinom(9000, mu = 100, size = 10), 1000, dimnames = list(paste0("g", 1:1000), paste0("s", 1:9))); m[1:50, 1:6] <- m[1:50, 1:6] * 4L
  r <- run_de_analysis(m, data.frame(sample = colnames(m), group = as.character(g)), colnames(m), "group", contrasts = data.frame(id = "x", variable = "group", reference = CUSTOM_CONTRAST, target = "(A + B)/2 - C"), engine = "limma")$results[[1]]
  D <- stats::model.matrix(~ 0 + g); colnames(D) <- levels(g); y <- edgeR::DGEList(m[r$gene_id, ]); y <- edgeR::calcNormFactors(y); f <- limma::eBayes(limma::contrasts.fit(limma::lmFit(limma::voom(y, D), D), limma::makeContrasts((A + B)/2 - C, levels = D)))
  stats::cor(r$log2FoldChange, f$coefficients[, 1]) > .99999 && mean(r$padj[r$gene_id %in% paste0("g", 1:50)] < .05) > .95 })

hp <- read_glossary(); hr <- read_references()
check("every help entry has a short text, a definition, an example and a caution, and its papers exist", length(hp) > 140 && !anyDuplicated(names(hp)) && all(vapply(hp, function(x) all(nzchar(c(x$title, x$s, x$d, x$e, x$w))) && x$group %in% GLOSSARY_GROUPS, NA)) &&
  all(unlist(lapply(hp, `[[`, "r")) %in% hr$key) && !anyDuplicated(hr$key) && all(grepl("^10\\.[0-9]+/", hr$doi)) && all(nchar(vapply(hp, `[[`, "", "s")) < 260))
check("no control and no label is explained twice", !anyDuplicated(unlist(lapply(hp, `[[`, "i"))) && !anyDuplicated(tolower(unlist(lapply(hp, `[[`, "t")))))
check("the help reaches the page as valid JSON", { j <- jsonlite::fromJSON(help_json(), simplifyVector = FALSE); length(j$terms) == length(hp) && j$inputs$padj_cutoff == "padj" && j$text[["generatio"]] == "generatio" && length(j$suffix) > 20 })
if (has("shiny", "DT", "shinyjs", "colourpicker", "shinythemes")) check("every control of the app has an explanation", { e <- new.env(); app <- suppressPackageStartupMessages(source(file.path(root, "app.R"), chdir = TRUE, local = e)); u <- as.character(e$dex$app_ui())
  grab <- function(p) sub('.* id="([^"]+)".*', "\\1", unlist(regmatches(u, gregexpr(p, u))))   # plain patterns: older PCRE versions refuse look-behind of varying length
  id <- unique(c(grab('<(input|select|textarea) id="[^"]+"'), grab('<select class="shiny-input-select" id="[^"]+"'), grab('<div id="[^"]+" class="form-group shiny-input-(radio|checkbox)group')))
  k <- unlist(lapply(hp, `[[`, "i")); suf <- sub("^\\*", "", k[startsWith(k, "*")]); miss <- id[!id %in% k & !vapply(id, function(z) any(endsWith(z, suf)), NA)]; miss <- setdiff(miss, "dex-search"); if (length(miss)) cat("not explained:", miss, "\n"); length(id) > 300 && !length(miss) })

# The interface: quantification folders used for genes and for transcripts, with the design kept.
if (has("shiny", "DT", "shinyjs", "colourpicker", "shinythemes", "DESeq2")) check("Salmon folders give gene counts in the app once a map is loaded, and serve transcripts too", {
  e <- new.env(); suppressPackageStartupMessages(source(file.path(root, "app.R"), chdir = TRUE, local = e)); I <- shiny::isolate; res <- logical(0)
  up <- function(x) { f <- tempfile(fileext = ".tsv"); write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE); list(name = "file.tsv", size = 1, type = "", datapath = f) }
  sheet_file <- tempfile(fileext = ".csv"); utils::write.csv(ss_tx[, c("sample", "condition", "donor")], sheet_file, row.names = FALSE); con_file <- tempfile(fileext = ".csv"); utils::write.csv(cons16[1, ], con_file, row.names = FALSE)
  utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(e$dex$app_server, {
    av <- analysis_state$av
    session$setInputs(padj_cutoff = 0.05, lfc_cutoff = 1, basemean_cutoff = 0, a_level = "gene", a_engine = "deseq2", a_design = "groups", a_filter_mode = "group", a_min_abundance = 10, a_indep = TRUE, a_cooks = TRUE, a_shrink = "none")
    session$setInputs(a_quant_path = sal$gz, a_quant_read = 1)
    res["waits for a map"] <<- is.null(I(av$counts)) && identical(I(av$quant_as), "waiting") && grepl("need a transcript-to-gene map", output$a_quant_status$html)
    session$setInputs(a_tx2gene = up(tx_map))
    res["gene counts"] <<- isTRUE(all.equal(I(av$counts), q_g$counts)) && isTRUE(all.equal(I(av$len_file), q_g$lengths)) && identical(I(av$quant_as), "gene") && grepl("added up to genes", I(av$source))
    session$setInputs(a_load_sheet = list(name = "s.csv", size = 1, type = "", datapath = sheet_file)); session$setInputs(a_include = inc, a_main = "condition", a_covars = "donor", a_length_offset = TRUE)
    session$setInputs(a_load_contrasts = list(name = "c.csv", size = 1, type = "", datapath = con_file)); session$setInputs(a_run = 1); g <- I(av$result)
    direct <- run_de_analysis(q_g$counts, ss_tx, inc, "condition", "donor", ty, cons16[1, ], "deseq2", list(length_offset = TRUE), lengths = q_g$lengths)
    res["run equals the direct call"] <<- identical(g$level, "gene") && isTRUE(g$length_offset) && isTRUE(all.equal(g$results[[1]]$pvalue[order(g$results[[1]]$gene_id)], direct$results[[1]]$pvalue[order(direct$results[[1]]$gene_id)])) && any(grepl("as in tximport", g$notes))
    session$setInputs(a_level = "transcript")
    res["transcripts, design kept"] <<- isTRUE(all.equal(I(av$counts), q_gz$counts)) && nrow(I(av$contrasts)) == 1 && "donor" %in% colnames(I(av$sheet)) && identical(I(av$include), inc) && !is.null(I(av$result))
    session$setInputs(a_explore_cmp = cons16$id[1], a_explore = 1)
    res["the earlier gene run can still be explored"] <<- identical(rownames(I(rv$counts)), rownames(q_g$counts)) && identical(rownames(I(rv$lengths)), rownames(q_g$counts))
    session$setInputs(a_level = "gene"); res["back to genes"] <<- isTRUE(all.equal(I(av$counts), q_g$counts))
    f <- up(data.frame(gene_id = tx_map$gene_id, feature_id = tx_id, tx_cnt, check.names = FALSE)); session$setInputs(a_counts = f)
    res["a transcript table is not cut down to genes"] <<- identical(rownames(I(av$counts)), tx_id) && is.null(I(av$quant))
  }))))
  if (!all(res)) cat("     failed:", names(res)[!res], "\n"); length(res) == 7 && all(res) })

for (f in c("input_formats_test.R", "examples_test.R", "regression_test.R")) source(file.path(root, "tests", f), local = TRUE)

# runApp() would otherwise source R/*.R alphabetically before app.R, and
# annotation_sources.R needs organisms.R first.
check("Shiny's R/ autoloading is switched off (app.R sources the modules in order)",
      file.exists(file.path(root, "R", "_disable_autoload.R")))

cat(sprintf("\nAll %d checks passed.\n", ok))
