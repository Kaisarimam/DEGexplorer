# =============================================================================
# make_example_de_tables.R -- the results tables of the Data tab's examples, made
# from the count tables in data/example_studies/. Run from the repository root:
#
#   Rscript data-raw/make_example_de_tables.R gencode.v29.annotation.gtf.gz
#
# The GTF comes with the macrophage data (see make_example_studies.R) and gives
# the biotypes and positions. Writes to data/example_studies/:
#   macrophage_IFNg_vs_naive_DESeq2.tsv.gz  DESeq2 (Wald test, ashr-shrunken fold changes,
#                                           gene-length offsets), donor as covariate
#   macrophage_IFNg_vs_naive_limma.tsv.gz   limma-voom, the same model
#   macrophage_IFNg_vs_naive_vst.tsv.gz     DESeq2's VST of the same 10 samples (blind)
#   mouse_luminal_lactating_vs_pregnant_edgeR.tsv.gz   edgeR quasi-likelihood test
# The app makes the other two limma layouts (no symbols, significant genes only)
# from the limma table when they are chosen.
# =============================================================================
suppressMessages({ invisible(source("app.R")); attach(dex); library(DESeq2) })
dir <- "data/example_studies"; f <- function(x) file.path(dir, x)
gtf <- commandArgs(TRUE)[1]; stopifnot(!is.na(gtf), file.exists(gtf))
if (!requireNamespace("ashr", quietly = TRUE)) stop("Install ashr first: the fold changes are shrunken with it.")

write_gz <- function(df, name) {
  num <- vapply(df, is.numeric, NA); df[num] <- lapply(df[num], signif, 6)
  con <- gzfile(f(name), "wb", compression = 9); on.exit(close(con))
  utils::write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
count <- function(name, d, lfc, p) cat(sprintf("%s: %d genes in the table, %d up and %d down (adjusted p <= 0.05, |log2 FC| >= 1)\n",
  name, nrow(d), sum(p <= .05 & lfc >= 1, na.rm = TRUE), sum(p <= .05 & lfc <= -1, na.rm = TRUE)))
contrast <- function(variable, target, reference) data.frame(id = contrast_id(variable, target, reference), variable = variable,
                                                             reference = reference, target = target, stringsAsFactors = FALSE)

# ---- macrophages: IFN-gamma against naive, 5 donors ------------------------------------------

cnt <- read_matrix_auto(f("macrophage_gene_counts.tsv.gz")); len <- read_matrix_auto(f("macrophage_gene_lengths.tsv.gz"))$matrix
sheet <- read.csv(f("macrophage_samples.csv"), colClasses = "character")
sheet <- sheet[sheet$condition %in% c("naive", "IFNg"), c("sample", "donor", "condition")]
types <- list(donor = "factor", condition = "factor"); cn <- contrast("condition", "IFNg", "naive")
opts <- recommended_options()
run <- function(engine, o) run_de_analysis(cnt$matrix[, sheet$sample], sheet, sheet$sample, "condition", "donor", types, cn, engine, o, lengths = len[, sheet$sample])
ds <- run("deseq2", opts); lm <- run("limma", modifyList(opts, list(length_offset = FALSE)))

ann <- read_gtf_annotation(gtf); ann$gene_id <- sub("[.][0-9]+", "", ann$gene_id)
names(ann)[names(ann) == "gene_type"] <- "gene_biotype"
annotate <- function(d) cbind(d, ann[match(d$gene_id, ann$gene_id), c("gene_name", "gene_biotype", "chromosome", "start", "end")])

d <- ds$results[[1]]; d <- d[order(d$gene_id), ]
write_gz(annotate(d[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]), "macrophage_IFNg_vs_naive_DESeq2.tsv.gz")
count("DESeq2", d, d$log2FoldChange, d$padj)
l <- lm$results[[1]]; l <- l[order(l$gene_id), ]
write_gz(annotate(data.frame(gene_id = l$gene_id, logFC = l$log2FoldChange, AveExpr = l$AveExpr, t = l$stat, P.Value = l$pvalue,
                             adj.P.Val = l$padj, B = l$B)), "macrophage_IFNg_vs_naive_limma.tsv.gz")
count("limma", l, l$log2FoldChange, l$padj)
v <- ds$transformed[order(rownames(ds$transformed)), sheet$sample]
write_gz(data.frame(gene_id = rownames(v), round(v, 3), check.names = FALSE), "macrophage_IFNg_vs_naive_vst.tsv.gz")

# ---- mouse mammary gland: luminal cells, lactation against pregnancy --------------------------

cnt <- read_matrix_auto(f("mouse_gene_counts.tsv.gz")); sheet <- read.csv(f("mouse_samples.csv"), colClasses = "character")
m <- run_de_analysis(cnt$matrix, sheet[c("sample", "group")], sheet$sample, "group", character(0), list(group = "factor"),
                     contrast("group", "luminal_lactating", "luminal_pregnant"), "edger", de_default_options())
e <- m$results[[1]]; e <- e[order(e$pvalue), ]
sy <- cnt$annotation$gene_name[match(e$gene_id, cnt$annotation$gene_id)]
write_gz(data.frame(gene_id = e$gene_id, gene_name = sy, logFC = e$log2FoldChange, logCPM = e$logCPM, F = e$stat, PValue = e$pvalue, FDR = e$padj),
         "mouse_luminal_lactating_vs_pregnant_edgeR.tsv.gz")
count("edgeR", e, e$log2FoldChange, e$padj)
print(data.frame(file = list.files(dir), kB = round(file.size(list.files(dir, full.names = TRUE)) / 1000)), row.names = FALSE)
