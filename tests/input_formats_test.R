# =============================================================================
# input_formats_test.R -- every tool's output loads, with the right numbers.
#
# data/example_files holds tables written by the tools themselves on one simulated
# experiment. Each results table must give the same log2 fold changes as DESeq2
# (up to the method), whatever the tool calls its columns and whatever its scale.
# Sourced by smoke_test.R, which provides check(), root and app_file().
# =============================================================================

cat("\n-- files of other tools --\n")
ex <- function(...) file.path(root, "data", "example_files", ...)
load_de <- function(f, ...) standardise_de_table(read_table_auto(ex("results", f)), ...)
fails_with <- function(expr, text) { m <- tryCatch({ expr; "" }, error = conditionMessage); grepl(text, m) }
de2 <- load_de("DESeq2.csv")$data
# (scanpy gives about 27 for a gene without counts in one group: left out)
true_like <- function(d, sign = 1, tol = 0.15) {
  g <- if ("parent_gene_id" %in% colnames(d)) d$parent_gene_id else d$gene_id
  x <- de2$log2FoldChange[match(sub("\\..*$", "", g), de2$gene_id)]; ok <- is.finite(x) & abs(x) > 1 & is.finite(d$log2FoldChange) & abs(d$log2FoldChange) < 15
  sum(ok) > 25 && abs(stats::coef(stats::lm(d$log2FoldChange[ok] ~ x[ok]))[[2]] - sign) < tol && all(d$pvalue >= 0 & d$pvalue <= 1, na.rm = TRUE) && all(d$padj >= 0 & d$padj <= 1, na.rm = TRUE)
}

raw2 <- utils::read.csv(ex("results", "DESeq2.csv"), row.names = 1)
check("write.csv(): the row names are the gene ids and every value is unchanged",
      identical(de2$gene_id, rownames(raw2)) && identical(de2$log2FoldChange, raw2$log2FoldChange) && isTRUE(all.equal(de2$padj, raw2$padj)) && isTRUE(all.equal(de2$baseMean, raw2$baseMean)))
for (f in c("DESeq2_write.table.tsv", "DESeq2_spaces.txt", "DESeq2_decimal_comma.csv")) check(paste0(f, " gives the same table as write.csv()"), {
  d <- load_de(f)$data; isTRUE(all.equal(d[c("gene_id", "log2FoldChange", "pvalue", "padj", "baseMean")], de2[c("gene_id", "log2FoldChange", "pvalue", "padj", "baseMean")], tolerance = 1e-6)) })
check("the DESeq2 table of Galaxy without a header is recognised", {
  r <- load_de("Galaxy_DESeq2.tabular"); m <- match(de2$gene_id, r$data$gene_id); grepl("without header", r$pipeline) && isTRUE(all.equal(r$data$log2FoldChange[m], de2$log2FoldChange, tolerance = 1e-6)) && isTRUE(all.equal(r$data$padj[m], de2$padj, tolerance = 1e-6)) })

same_as_treated <- c("DESeq2_lfcShrink_ashr.csv" = "DESeq2", "DESeq2_apeglm_svalue.csv" = "DESeq2", edgeR.csv = "edgeR", edgeR_exactTest.csv = "edgeR", limma_voom.csv = "limma / limma-voom",
  limma_topTreat.csv = "limma / limma-voom", limma_write.fit.txt = "limma / limma-voom", dream.csv = "limma / limma-voom", EBSeq.csv = "EBSeq", TCC.csv = "TCC", DEGseq_output_score.txt = "DEGseq",
  ballgown_gene.csv = "ballgown", PyDESeq2.csv = "DESeq2", scanpy.csv = "scanpy", Seurat_FindMarkers.csv = "Seurat", Cuffdiff_gene_exp.diff = "Cuffdiff", sleuth_wald.csv = "sleuth (Wald test)", SAMseq_joined.csv = "generic / unknown")
for (f in names(same_as_treated)) check(paste0(f, " loads as ", same_as_treated[[f]], ", log2 of treated over control"), {
  r <- load_de(f); r$pipeline == same_as_treated[[f]] && true_like(r$data, tol = if (f %in% c("DESeq2_lfcShrink_ashr.csv", "DESeq2_apeglm_svalue.csv", "ballgown_gene.csv", "scanpy.csv")) 0.4 else 0.15) })
for (f in c("NOISeqBIO.csv", "NOISeq.csv", "ROTS.csv")) check(paste0(f, " is control over treated, is said to be, and can be reversed"), {
  r <- load_de(f); v <- load_de(f, reverse = TRUE); true_like(r$data, -1) && true_like(v$data, 1) && any(grepl("Reverse", r$notes)) && any(grepl("reversed", v$notes)) })
check("EBSeq: PPEE is the adjusted p-value", { r <- load_de("EBSeq.csv")$data; e <- utils::read.csv(ex("results", "EBSeq.csv"), row.names = 1); isTRUE(all.equal(r$padj, e$PPEE)) && isTRUE(all.equal(r$log2FoldChange, log2(e$PostFC))) })
check("sleuth: transcripts keep their gene, and b is converted from the natural logarithm", { r <- load_de("sleuth_wald.csv"); s <- utils::read.csv(ex("results", "sleuth_wald.csv")); i <- match(r$data$gene_id, s$target_id)
  isTRUE(all.equal(r$data$log2FoldChange, s$b[i] / log(2))) && identical(r$data$parent_gene_id, s$ens_gene[i]) && any(grepl("natural logarithm", r$notes)) })
check("DEXSeq: rows are transcripts of a gene", { r <- load_de("DEXSeq.csv")$data; all(grepl("^ENST", r$gene_id)) && all(grepl("^ENSG", r$parent_gene_id)) && !anyDuplicated(r$gene_id) })
check("ballgown transcripts use the transcript names", all(grepl("^ENST", load_de("ballgown_transcript.csv")$data$gene_id)))
check("an s-value table is not called filtered", !describe_de_table(read_table_auto(ex("results", "DESeq2_apeglm_svalue.csv")))$filtered)

check("a file with several comparisons offers them", { d <- read_table_auto(ex("results", "Seurat_FindAllMarkers.csv")); k <- de_comparisons(d); setequal(k$labels, c("control", "treated")) && true_like(standardise_de_table(d, comparison = "treated")$data) && true_like(standardise_de_table(d, comparison = "control")$data, -1) })
check("comparisons side by side stay apart", { d <- data.frame(Gene = de2$gene_id, `P-value (B vs A)` = de2$pvalue, `FDR step up (B vs A)` = de2$padj, `Fold change (B vs A)` = ifelse(de2$log2FoldChange < 0, -2^-de2$log2FoldChange, 2^de2$log2FoldChange),
    `P-value (C vs A)` = 0.5, `FDR step up (C vs A)` = 0.9, `Fold change (C vs A)` = 1, check.names = FALSE); k <- de_comparisons(d); a <- standardise_de_table(d); b <- standardise_de_table(d, comparison = k$labels[2])
  length(k$labels) == 2 && isTRUE(all.equal(a$data$log2FoldChange, de2$log2FoldChange)) && isTRUE(all.equal(a$data$padj, de2$padj)) && all(b$data$log2FoldChange == 0) && all(b$data$padj == 0.9) })
check("Cuffdiff with three groups: one comparison at a time, untested genes not counted", { d <- read_table_auto(ex("results", "Cuffdiff_gene_exp.diff")); e <- d; e$sample_2 <- "drug"; e$`log2(fold_change)` <- 0; r <- standardise_de_table(rbind(d, e))
  nrow(r$data) == nrow(d) && true_like(r$data) && sum(is.na(r$data$padj)) == sum(d$status != "OK") && length(de_comparisons(rbind(d, e))$labels) == 2 })
check("infinite fold changes are set to the largest finite one, with a note", { r <- standardise_de_table(data.frame(gene = paste0("g", 1:4), log2FC = c(1, -3, Inf, -Inf), pvalue = .01, padj = .02)); identical(r$data$log2FoldChange, c(1, -3, 3, -3)) && any(grepl("infinite", r$notes)) })
check("a ratio becomes log2, and a signed fold change too", { a <- standardise_de_table(data.frame(gene = c("a", "b", "c"), FoldChange = c(2, .5, 4), p = .01))$data; b <- standardise_de_table(data.frame(gene = c("a", "b", "c"), FoldChange = c(2, -2, 4), p = .01))$data
  isTRUE(all.equal(a$log2FoldChange, c(1, -1, 2))) && isTRUE(all.equal(b$log2FoldChange, c(1, -1, 2))) })
check("the scale can be chosen by the user", isTRUE(all.equal(standardise_de_table(data.frame(gene = c("a", "b"), logFC = c(1, -1), p = .01), scale = "log10")$data$log2FoldChange, c(1, -1) / log10(2))))
check("an Excel table with a title above it is read, and damaged gene names are reported", { r <- load_de("Own_table.xlsx"); any(grepl("changed into a date by Excel", r$notes)) && any(grepl("converted to log2", r$notes)) && nrow(r$data) == nrow(de2) && isTRUE(all.equal(sort(r$data$log2FoldChange), sort(de2$log2FoldChange), tolerance = 1e-6)) })
check("numeric gene ids stay whole", identical(standardise_de_table(data.frame(GeneID = c(100000, 7157), log2FoldChange = 1:2, pvalue = .1, padj = .1))$data$gene_id, c("100000", "7157")))
check("row numbers are not taken for genes", { f <- tempfile(fileext = ".csv"); utils::write.csv(data.frame(gene_id = c("a", "b"), logFC = 1:2, P.Value = .1, adj.P.Val = .1), f); identical(standardise_de_table(read_table_auto(f))$data$gene_id, c("a", "b")) })

for (x in list(c("sleuth_lrt.csv", "Wald test"), c("DRIMSeq_feature.csv", "Analysis tab"), c("satuRn.csv", "Analysis tab"), c("limma_F_test.csv", "one contrast at a time")))
  check(paste0(x[1], " is refused with advice"), fails_with(load_de(x[1]), x[2]))
check("percentages and -log10 values are refused as p-values", fails_with(standardise_de_table(data.frame(gene = "a", logFC = 1, pvalue = 12)), "between 0 and 1"))

# ---- counts
smp <- c(paste0("control_", 1:3), paste0("treated_", 1:3)); fc_raw <- utils::read.delim(ex("counts", "featureCounts.txt"), comment.char = "#", check.names = FALSE)
ref_counts <- as.matrix(fc_raw[-(1:6)]); dimnames(ref_counts) <- list(fc_raw$Geneid, smp)
like_ref <- function(m, tol = 0) { i <- rownames(ref_counts); rownames(m) <- sub("\\.[0-9]+$", "", rownames(m)); identical(colnames(m), smp) && setequal(rownames(m), i) && (if (tol == 0) all(m[i, ] == ref_counts) else stats::cor(c(log2(m[i, ] + 1)), c(log2(ref_counts + 1))) > tol) }
fc <- read_count_files(ex("counts", "featureCounts.txt"))
check("featureCounts: comment, position columns and BAM paths are handled, lengths kept", like_ref(fc$matrix) && identical(unname(fc$lengths[fc_raw$Geneid]), as.numeric(fc_raw$Length)))
six <- function(d, s) ex("counts", d, paste0(smp, s))
check("HTSeq: six files are joined and the summary rows left out", { r <- read_count_files(six("htseq", ".txt")); like_ref(r$matrix, .9999) && !any(grepl("^__", rownames(r$matrix))) && any(grepl("6 files", r$notes)) })
check("HTSeq: one file keeps its first gene and is named after the file", { r <- read_count_files(ex("counts", "htseq", "control_1.txt")); nrow(r$matrix) == nrow(ref_counts) && identical(colnames(r$matrix), "control_1") })
check("HTSeq with all samples in one table", { r <- read_count_files(ex("counts", "HTSeq_all_samples.tsv")); like_ref(r$matrix, .9999) && all(nzchar(r$annotation$gene_name)) })
check("STAR: the reverse column is found for this dUTP library", { r <- read_count_files(six("star", ".ReadsPerGene.out.tab")); like_ref(r$matrix, .9999) && any(grepl("reverse count column", r$notes)) })
check("STAR: the column can be chosen", { r <- read_count_files(six("star", ".ReadsPerGene.out.tab"), strand = "forward"); sum(r$matrix) == 0 })
check("RSEM: expected counts and one effective length per sample", { r <- read_count_files(six("rsem", ".genes.results")); like_ref(r$matrix, .999) && identical(dim(r$lengths), dim(r$matrix)) && identical(colnames(r$lengths), smp) })
check("RSEM matrix with file names as header", like_ref(read_count_files(ex("counts", "RSEM_generate_data_matrix.txt"))$matrix, .999))
check("Salmon and DRAGEN gene tables", like_ref(read_count_files(six("salmon", ".quant.genes.sf"))$matrix, .999) && is.na(quant_file_tool(six("salmon", ".quant.genes.sf"))))
check("GDC / TCGA: unstranded counts and symbols", { r <- read_count_files(six("gdc", ".rna_seq.augmented_star_gene_counts.tsv")); like_ref(r$matrix, .999) && "GAPDH" %in% r$annotation$gene_name && !any(grepl("^N_", rownames(r$matrix))) })
check("GCT of GTEx", { r <- read_count_files(ex("counts", "GTEx_style.gct")); like_ref(r$matrix) && "GAPDH" %in% r$annotation$gene_name })
check("StringTie: ids and symbols are split", { r <- read_count_files(ex("counts", "StringTie_gene_count_matrix.csv")); like_ref(r$matrix, .99) && all(grepl("^ENSG[0-9]+$", rownames(r$matrix))) && "GAPDH" %in% r$annotation$gene_name })
check("tximport counts and lengths written with write.csv()", { r <- read_count_files(ex("counts", "tximport_gene_counts.csv")); l <- read_matrix_auto(ex("counts", "tximport_gene_lengths.csv"), what = "lengths")$matrix; like_ref(r$matrix, .999) && identical(dimnames(l), dimnames(r$matrix)) })
check("a transcript count matrix is seen as transcripts", { m <- read_transcript_matrix(ex("counts", "StringTie_transcript_count_matrix.csv")); identical(colnames(m$matrix), smp) && all(grepl("^ENST", rownames(m$matrix))) })
check("files named quant.sf only are refused with advice", fails_with(quant_files_to_dir(c("a", "b"), c("quant.sf", "quant.sf"), "salmon"), "Rename the files"))
check("files of different programs are not joined", fails_with(read_count_files(c(ex("counts", "htseq", "control_1.txt"), ex("counts", "star", "control_2.ReadsPerGene.out.tab"))), "different programs"))
check("tables without counts are refused with advice", { f <- tempfile(fileext = ".tab"); writeLines(c("Gene ID\tGene Name\tReference\tStrand\tStart\tEnd\tCoverage\tFPKM\tTPM", "g1\tA\t1\t+\t1\t9\t1.5\t2.5\t3.5"), f); fails_with(read_matrix_auto(f), "prepDE") })
check("a gene_length column is not a sample, but is read as lengths", { f <- tempfile(fileext = ".tsv"); utils::write.table(data.frame(gene_id = c("a", "b"), length = c(1000, 2000)), f, sep = "\t", row.names = FALSE, quote = FALSE); m <- read_matrix_auto(f, what = "lengths")$matrix; identical(as.vector(m), c(1000, 2000)) })
check("TPM, log values and counts are told apart", { r <- ref_counts; tpm <- t(t(r / fc$lengths[rownames(r)]) / colSums(r / fc$lengths[rownames(r)])) * 1e6
  is.null(count_matrix_warning(r)) && grepl("one million", count_matrix_warning(tpm)) && grepl("log values", count_matrix_warning(log2(r + 1))) && is.null(count_matrix_warning(read_matrix_auto(ex("counts", "tximport_gene_counts.csv"))$matrix)) })
check("estimated counts of Salmon raise no warning", is.null(count_matrix_warning(read_matrix_auto(file.path(root, "data", "example_studies", "macrophage_gene_counts.tsv.gz"))$matrix)))
check("DRAGEN and Salmon files in one folder are found by name", { z <- tempfile(); dir.create(z); for (s in c("A", "B")) writeLines(c("Name\tLength\tEffectiveLength\tTPM\tNumReads", "ENST1\t100\t80\t5e5\t10", "ENST2\t100\t80\t5e5\t10"), file.path(z, paste0(s, ".quant.sf"))); q <- find_quant_dirs(z); identical(q$sample, c("A", "B")) && all(q$tool == "salmon") })
check("a sample sheet may have its sample column anywhere, and may come from Excel or a German CSV", { f <- tempfile(fileext = ".csv"); writeLines(c("condition;sample", "mock;S1", "stim;S2"), f); a <- read_sample_metadata(f); b <- read_design_samplesheet(f, c("S1", "S2")); identical(a$sample, c("S1", "S2")) && identical(b$sheet$condition, c("mock", "stim")) })

# ---- the table behind the help and the user guide
ft <- input_format_table(); guide <- paste(readLines(file.path(root, "docs", "user-guide.md"), warn = FALSE), collapse = "\n")
check("every program of the help has a file and an existing example", all(nzchar(ft$file)) && !anyDuplicated(ft$id) && all(file.exists(ex(ft$example[nzchar(ft$example)]))))
check("the user guide lists every program of the help", all(vapply(sub(" \\(.*$", "", ft$tool), grepl, logical(1), x = guide, fixed = TRUE)))
