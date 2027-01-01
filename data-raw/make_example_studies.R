# =============================================================================
# make_example_studies.R -- build the count tables in data/example_studies/ from
# three public studies. Run from the repository root:
#
#   Rscript data-raw/make_example_studies.R --macrophage DIR --spikein DIR --mouse DIR
#
# Give only the folders you have; the other studies are left as they are.
#
# Sources
#   --macrophage  Salmon output of 24 samples of Alasoo et al. 2018 (doi 10.1038/s41588-018-0046-7),
#                 made by Michael Love (Zenodo, doi 10.5281/zenodo.22982581):
#                   git clone --depth 1 --branch with-inf-reps https://github.com/mikelove/macrophage
#   --spikein     Salmon counts and spike-in concentrations of Dong et al. 2023
#                 (doi 10.1038/s41592-023-02026-3, GEO GSE172421). One folder with
#                   counts4DTU.tsv               github.com/XueyiDong/LongReadBenchmark, illumina/
#                   rnasequin_isoforms_2.4.tsv   github.com/XueyiDong/LongReadRNA, sequins/annotations/
#   --mouse       Counts of Fu et al. 2015 (doi 10.1038/ncb3117, GEO GSE60450). One folder with
#                   GSE60450_Lactation-GenewiseCounts.txt.gz   from the GEO record
#                   GSE60450_symbols.tsv         gene_id, gene_name: the current symbols of the
#                                                Entrez IDs in NCBI Gene (here MyGene.info, 1 January 2027)
#
# Afterwards run data-raw/make_example_de_tables.R and data-raw/make_example_enrichment.R.
# data/example_studies/README.md describes the files.
# =============================================================================
suppressMessages({ invisible(source("app.R")); attach(dex) })
args <- commandArgs(TRUE)
opt <- function(name) { i <- match(name, args); if (is.na(i)) NULL else normalizePath(args[i + 1]) }
out <- "data/example_studies"; dir.create(out, showWarnings = FALSE)

write_gz <- function(df, name) {
  con <- gzfile(file.path(out, name), "wb", compression = 9); on.exit(close(con))
  utils::write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
with_ids <- function(ids, m, digits) data.frame(ids, round(m, digits), check.names = FALSE, stringsAsFactors = FALSE)
say <- function(...) cat(sprintf(...), "\n")

# ---- macrophages: genes of 5 donors x 4 conditions, transcripts of 5 donors x 2 ---------------

src <- opt("--macrophage")
if (!is.null(src)) {
  src <- file.path(src, "inst", "extdata")
  cd <- read.csv(file.path(src, "coldata.csv"), colClasses = "character")
  # Donor qaqx is left out, as in the study: its RNA data are marked as not included in
  # Supplementary Table 1 (RNA_included = 0), and its samples agree least with the others.
  cd <- cd[cd$line_id != "qaqx_1", ]
  condition <- c(naive = "naive", IFNg = "IFNg", SL1344 = "Salmonella", IFNg_SL1344 = "IFNg_Salmonella")[cd$condition_name]
  donor <- sub("_[0-9]+$", "", cd$line_id)
  sheet <- data.frame(sample = paste(donor, condition, sep = "_"), donor = donor, condition = unname(condition),
                      ifng = ifelse(grepl("IFNg", condition), "primed", "unprimed"),
                      salmonella = ifelse(grepl("Salmonella", condition), "infected", "uninfected"),
                      biosample = cd$names, line = cd$line_id, stringsAsFactors = FALSE)
  stopifnot(nrow(sheet) == 20, all(table(sheet$donor, sheet$condition) == 1))

  read_samples <- function(s) {                        # the app's reader, on a folder with only these samples
    d <- tempfile("quants_"); dir.create(d); on.exit(unlink(d, recursive = TRUE))
    stopifnot(file.symlink(file.path(src, "quants", s$biosample), file.path(d, s$sample)))
    q <- read_quant_dirs(d)
    for (k in c("counts", "lengths", "abundance")) q[[k]] <- q[[k]][, s$sample]
    q
  }
  tx <- read_tx2gene(file.path(src, "gencode.v29.annotation.gtf.gz"))
  tx$gene_id <- sub("[.][0-9]+", "", tx$gene_id)       # ENSG00000000003.14 -> ENSG00000000003; _PAR_Y stays

  # Genes: sums over their transcripts and average transcript lengths, as tximport does.
  q <- read_samples(sheet)
  stopifnot(all(rownames(q$counts) %in% tx$transcript_id))
  g <- quant_to_genes(q$counts, q$abundance, q$lengths, tx)
  keep <- rowSums(g$counts) >= 10
  ids <- data.frame(gene_id = rownames(g$counts), gene_name = g$symbols$gene_name)
  write_gz(with_ids(ids[keep, ], g$counts[keep, ], 2), "macrophage_gene_counts.tsv.gz")
  write_gz(with_ids(ids[keep, "gene_id", drop = FALSE], g$lengths[keep, ], 1), "macrophage_gene_lengths.tsv.gz")
  write.csv(sheet, file.path(out, "macrophage_samples.csv"), row.names = FALSE, quote = FALSE)
  say("macrophage genes: %d of %d with at least 10 reads in the 20 samples; %.3f%% of the reads without a gene", sum(keep), length(keep), g$lost)

  # Transcripts: the 2,000 genes with the most reads among those with at least two expressed
  # transcripts (10 reads in 3 samples). Chosen on the sum of all samples, without the condition.
  two <- sheet[sheet$condition %in% c("naive", "IFNg"), ]
  q <- read_samples(two)
  stopifnot(!is.null(q$overdispersion))                # estimated from 20 Gibbs samples, on all transcripts
  t2g <- tx[match(rownames(q$counts), tx$transcript_id), ]
  several <- names(which(table(t2g$gene_id[rowSums(q$counts >= 10) >= 3]) >= 2))
  total <- rowsum(rowSums(q$counts), t2g$gene_id)[, 1]
  chosen <- names(sort(total[several], decreasing = TRUE))[1:2000]
  i <- t2g$gene_id %in% chosen & rowSums(q$counts) > 0
  info <- data.frame(t2g[i, c("transcript_id", "gene_id", "gene_name", "transcript_name", "transcript_biotype")],
                     overdispersion = round(unname(q$overdispersion[i]), 4), stringsAsFactors = FALSE)
  write_gz(with_ids(info, q$counts[i, ], 3), "macrophage_transcript_counts.tsv.gz")
  write_gz(with_ids(info["transcript_id"], q$lengths[i, ], 2), "macrophage_transcript_lengths.tsv.gz")
  say("macrophage transcripts: %d of %d genes, %.0f%% of all reads; median overdispersion %.2f",
      sum(i), length(chosen), 100 * sum(q$counts[i, ]) / sum(q$counts), median(info$overdispersion))
}

# ---- spike-ins with known concentrations, in two lung cancer cell lines ------------------------

src <- opt("--spikein")
if (!is.null(src)) {
  x <- read.delim(file.path(src, "counts4DTU.tsv"), check.names = FALSE)
  iso <- read.delim(file.path(src, "rnasequin_isoforms_2.4.tsv"))
  x <- x[match(iso$NAME, x$feature_id), ]; stopifnot(identical(x$feature_id, iso$NAME))
  m <- as.matrix(x[, 3:8]); stopifnot(all(grepl("^H1975", colnames(m)[1:3])), all(grepl("^HCC827", colnames(m)[4:6])), !anyNA(m))
  colnames(m) <- paste(rep(c("H1975", "HCC827"), each = 3), 1:3, sep = "_")
  gene <- x$gene_id; stopifnot(identical(gene, sub("_[0-9]+$", "", iso$NAME)))
  share <- function(v) v / ave(v, gene, FUN = sum)     # H1975 got mix A, HCC827 mix B
  truth <- data.frame(transcript_id = iso$NAME, gene_id = gene,
    true_log2FC_transcript = round(log2(iso$MIX_B / iso$MIX_A), 3),
    true_log2FC_gene = round(log2(ave(iso$MIX_B, gene, FUN = sum) / ave(iso$MIX_A, gene, FUN = sum)), 3),
    true_share_H1975 = round(share(iso$MIX_A), 3), true_share_HCC827 = round(share(iso$MIX_B), 3))
  write.table(data.frame(transcript_id = iso$NAME, gene_id = gene, m, check.names = FALSE), file.path(out, "spikein_transcript_counts.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(truth, file.path(out, "spikein_truth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.csv(data.frame(sample = colnames(m), cell_line = sub("_.*", "", colnames(m))), file.path(out, "spikein_samples.csv"), row.names = FALSE, quote = FALSE)
  say("spike-ins: %d transcripts of %d genes, %s reads per sample", nrow(m), length(unique(gene)), paste(format(round(range(colSums(m))), big.mark = ","), collapse = " to "))
}

# ---- mouse mammary gland: two cell types x three stages ------------------------------------------

src <- opt("--mouse")
if (!is.null(src)) {
  x <- read.delim(gzfile(file.path(src, "GSE60450_Lactation-GenewiseCounts.txt.gz")), check.names = FALSE)
  s <- read.delim(file.path(src, "GSE60450_symbols.tsv"), colClasses = "character", quote = "")
  stopifnot(identical(as.character(x$EntrezGeneID), s$gene_id))
  # Sample key from the GEO record: GSM accession, its file, cell population and stage.
  key <- data.frame(gsm = sprintf("GSM%d", 1480291:1480302), file = paste0("MCL1-", c("LA", "LB", "LC", "LD", "LE", "LF", "DG", "DH", "DI", "DJ", "DK", "DL")),
                    cell_type = rep(c("luminal", "basal"), each = 6), stage = rep(rep(c("virgin", "pregnant", "lactating"), each = 2), 2))
  key$group <- paste(key$cell_type, key$stage, sep = "_")
  key$sample <- paste(key$group, rep(1:2, 6), sep = "_")
  i <- match(key$file, sub("_.*", "", colnames(x))); stopifnot(!anyNA(i))
  m <- as.matrix(x[, i]); colnames(m) <- key$sample
  keep <- rowSums(m) >= 10
  write_gz(data.frame(gene_id = s$gene_id, gene_name = s$gene_name, length = x$Length, m, check.names = FALSE)[keep, ], "mouse_gene_counts.tsv.gz")
  write.csv(key[c("sample", "cell_type", "stage", "group", "gsm")], file.path(out, "mouse_samples.csv"), row.names = FALSE, quote = FALSE)
  say("mouse: %d of %d genes with at least 10 reads in the 12 samples, %d with a symbol", sum(keep), length(keep), sum(nzchar(s$gene_name[keep])))
}
print(data.frame(file = list.files(out), kB = round(file.size(list.files(out, full.names = TRUE)) / 1000)), row.names = FALSE)
