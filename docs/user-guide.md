# DEGexplorer user guide

This guide covers every tab, file format and setting. If you haven't installed the app yet, start with the [README](../README.md).

## Contents

- [How the app is laid out](#how-the-app-is-laid-out)
- [Loading your data](#loading-your-data)
- [Running a differential expression analysis](#running-a-differential-expression-analysis)
- [Interactions](#interactions)
- [Time courses](#time-courses)
- [Transcript expression (DTE)](#transcript-expression-dte)
- [Transcript usage (DTU)](#transcript-usage-dtu)
- [Quality control](#quality-control)
- [Saving and repeating an analysis](#saving-and-repeating-an-analysis)
- [Plots](#plots)
- [Batch effects in figures](#batch-effects-in-figures)
- [Clusters](#clusters)
- [Gene explorer](#gene-explorer)
- [Enrichment](#enrichment)
- [GSEA](#gsea)
- [Gene set tests on the counts](#gene-set-tests-on-the-counts)
- [Scores per sample](#scores-per-sample)
- [Pathway topology (SPIA)](#pathway-topology-spia)
- [Several comparisons](#several-comparisons)
- [Protein network (STRING)](#protein-network-string)
- [Enrichment gallery](#enrichment-gallery)
- [Gene ID converter](#gene-id-converter)
- [Gene intelligence](#gene-intelligence)
- [Organisms](#organisms)
- [Normalisation](#normalisation)
- [Exporting figures](#exporting-figures)
- [Optional packages](#optional-packages)
- [What to cite](#what-to-cite)
- [Repository layout](#repository-layout)

## How the app is laid out

The sidebar on the left holds the significance cutoffs (adjusted p-value, fold change and minimum mean expression) and the organism. These apply to every tab. Below them are the settings for the tab you're on.

There are two ways in. The **Data** tab loads results you already have. The **Analysis** tab runs the differential expression for you and passes the results to the other tabs.

The gene explorer, gene intelligence and the ID converter are under **Genes**. Everything about gene sets is under **Enrichment**. The **Help** tab explains the terms and methods.

The [online version](https://kaisarimam-degexplorer.share.connect.posit.cloud) is the same app on a small public server. It differs in four ways: uploads are limited to 300 MB, it can't read folders on a computer (upload a zip instead), KEGG is switched off, and it runs one analysis at a time. Use it to try the app, and run your own data on your own computer.

### Explanations in the app

Pause on a label, a menu entry, a tab or a table header, and a short explanation opens. **Read more** adds a definition in plain words, an example, what to watch out for, and papers with links. The small **?** icons open the full text at once, which also works on a touch screen. Press Esc to close it. The button at the top right switches the explanations off and on.

<img src="../man/figures/app_help.png" width="80%" alt="Explanation of the background genes, opened on the enrichment tab">

The **Help** tab lists all of them with a search box. The texts are in `data/help/glossary.txt` and the papers in `data/help/references.csv`, so you can edit them or translate them.

## Loading your data

DEGexplorer works with the output of any RNA-seq program or pipeline. You need one of two files:

- a results table, if the differential expression analysis is done already. Load it on the **Data** tab.
- a count table, if you want the app to run the analysis. Load it on the **Analysis** tab. The Data tab takes one too, next to your results, for the PCA, heatmaps and gene plots.

The next sections say which file each program writes, how to export it, and what to check first. The app has the same list: open *Which file does my program write?* under the upload field and choose your program. **Example files of every tool** on the Data tab downloads a small file from each one, so you can compare yours with it.

### Files the app can use

On the Data tab, only the first file is required. The others switch on more features.

| File | What it's for | Examples |
|---|---|---|
| Differential expression results | everything | the table of DESeq2, edgeR, limma, EBSeq, NOISeq, sleuth, PyDESeq2, Cuffdiff, Galaxy, GEO2R, CLC, Partek or a pipeline ([all programs](#results-tables)) |
| Raw or expected counts, genes × samples | scatter, PCA, all-genes heatmap, gene explorer, normalised matrices | `counts.txt` of featureCounts, HTSeq or STAR files, RSEM, `gene_count_matrix.csv` of StringTie, tximport, a pipeline, GEO, TCGA ([all programs](#count-tables)) |
| Gene lengths, genes × samples or one column | TPM and FPKM | `txi$length` of tximport, a table of gene ids and lengths; featureCounts and RSEM files already have them |
| A matrix you have already normalised | using your own values | VST or rlog of DESeq2, log2-CPM of edgeR or limma |
| Sample sheet | grouping the samples in every plot | a table with `sample,condition,donor` |
| Gene annotation | adding gene symbols when the results have none | the GTF or GFF3 of your alignment, a BioMart export, a table of ids and symbols |
| Unfiltered results | the enrichment background, when your results table is already filtered | the same table with every tested gene |

These formats are read, also when they are gzipped (`.gz`):

- text with tabs, commas, semicolons or spaces between the columns: `.txt`, `.tsv`, `.csv`, `.tab`, `.tabular`, `.diff`, `.out`, `.results`, `.sf`, `.gct`
- Excel `.xlsx`. The first sheet with a table is read, and a title above the table is skipped. Save an old `.xls` file as `.xlsx` first.

R's own files (`.rds`, `.RData`), `.h5ad`, `.loom`, BAM and PDF files can't be loaded. Export the table from them first. Uploads can be up to 2 GB.

### Results tables

#### What the table needs

One row per gene, and at least three columns: a gene id, a fold change and a p-value. The app finds the columns by their names. Capitals, dots, spaces, brackets and underscores don't matter: `adj.P.Val`, `adj_p_val` and `AdjPVal` are the same name.

| Column | Needed? | Names it recognises |
|---|---|---|
| gene id | yes | `gene_id`, `GeneID`, `ensembl`, `id`, `row`, `feature`, `gene`, the row names of an R table, or any column of `ENSG…` accessions |
| fold change | yes | log2: `log2FoldChange`, `logFC`, `log2FC`, `avg_log2FC`, `log2(fold_change)`, `Log2(Ratio)`, `lfc`, `m.value`. Plain ratio: `Fold change`, `fc`, `ratio`, `PostFC` |
| p-value | yes, this or the next | `pvalue`, `P.Value`, `PValue`, `pval`, `p_val`, `P-value` |
| adjusted p-value | better with | `padj`, `adj.P.Val`, `FDR`, `qvalue`, `qval`, `p_val_adj`, `FDR p-value`, `FDR step up` |
| mean expression | for the MA plot | `baseMean`, `AveExpr`, `logCPM`, `a.value`, `Max group mean` |
| gene symbol | better with | `gene_name`, `symbol`, `hgnc_symbol`, `external_gene_name`, `Gene.symbol` |

If the app picks a wrong column, open **Column mapping** and choose it yourself. Other columns, such as limma's `t` and `B` or DESeq2's `lfcSE` and `stat`, are kept and appear in the tables you export.

#### Before you export

1. Export every tested gene, not only the significant ones. A volcano plot needs the others, and an enrichment test needs them as its background. Some functions give only the top 10 genes unless you ask for all: `topTags(fit, n = Inf)`, `topTable(fit, number = Inf)`.
2. Keep the gene ids. In R they are usually the row names, so don't write `row.names = FALSE` unless the ids have a column of their own. In Python, keep the index.
3. Know the direction. The app reads a positive value as higher in the treated group. Most programs give the group you name first over the second; NOISeq and ROTS can give control over treated. Look at a gene you know. If it goes the wrong way, tick **Reverse the direction** under Column mapping.
4. Know the scale. The app works with log2. Ratios (2, 0.5), signed fold changes (2, -2) and natural logarithms are converted, and a note says so. If the app guesses wrong, set **Scale of the fold change**.
5. Export the raw p-value and the adjusted one. Don't round them to 0.00, and don't export -log10 values.
6. Export one comparison per file if you can. When a file holds several, the app asks which one you want.
7. Prefer Ensembl or Entrez ids to symbols, with the symbols in a second column. Symbols change between releases and are not always unique.
8. Don't open the file in Excel and save it again. Excel turns gene names such as SEPTIN2 (SEPT2) and MARCHF1 (MARCH1) into dates. The app reports names that look damaged.

A CSV file with a decimal comma (0,05), as Excel writes it in many countries, is read correctly.

After the upload, **How the app reads this file** shows the four genes with the smallest p-values as the app understands them, and lists everything it converted. Check it before you press **Load uploaded files**.

#### Which file from which program

A star (\*) means that the layout was taken from the program's documentation or source code. All others were tested with files that the program itself wrote, on a simulated experiment in which the true fold changes were known.
<!-- table:de -->

**R and Bioconductor packages**

| Program | File to upload | Keep in mind |
|---|---|---|
| DESeq2 | the table from `results()` or `lfcShrink()` | In `contrast`, the group named first is on top, so write the control last. Do not remove rows with `padj` NA: DESeq2 tested these genes but filtered them. A table from `lfcShrink(type = "apeglm", svalue = TRUE)` has s-values, which are used in place of p-values. |
| edgeR | the table from `topTags()` | Write `n = Inf`. Without it `topTags()` gives only the top 10 genes. Works for `exactTest`, `glmQLFTest`, `glmLRT` and `glmTreat`. With a factor design, the coefficient compares its level with the first level, so make the control the first level. |
| limma, limma-voom, limma-trend | the table from `topTable()` or `topTreat()` | Write `number = Inf`. Without it `topTable()` gives only the top 10 genes. Name one coefficient or contrast: with several at once limma does an F-test, which has no single fold change. A file from `write.fit()` also loads. |
| dream (variancePartition) | the table from `topTable()` | As for limma. |
| EBSeq | `GetPPMat()` together with `PostFC()` | EBSeq gives posterior probabilities. `PPEE` (probability of equal expression) is used as the adjusted p-value: PPEE of at most 0.05 is the same as PPDE of at least 0.95. `PostFC` is a ratio and is converted to log2. `PostFC(EBOut)$Direction` says which group is on top. Files of `rsem-run-ebseq` have the same columns. |
| NOISeq, NOISeqBIO | the table in `results` | NOISeq divides the first group by the second, in alphabetical order of the names, so "control" against "treated" gives control over treated. Tick **Reverse the direction**. Prefer NOISeqBIO: its `1 - prob` is a false discovery rate. In plain NOISeq, `prob` is not a p-value, and its authors suggest a cutoff of 0.8 (0.2 in the app). |
| ROTS | fold change, p-value and FDR put in one table | ROTS gives group 1 minus group 2, in the order of the numbers in `groups`. If the control has the lower number, tick **Reverse the direction**. The data given to ROTS must be log2 values. |
| TCC | the table from `getResult()` | `m.value` is the log2 fold change of group 2 over group 1, and `a.value` the mean log2 expression. |
| DEGseq | `output_score.txt` in the output folder | Use the file as it is. The normalised fold change (value1 over value2) is taken. DEGseq is made for data without replicates or with technical replicates, so its p-values are too small for biological replicates. |
| SAMseq (samr) | the up- and down-regulated genes joined | Run `SAMseq(..., fdr.output = 1)` to get all genes. SAMseq has no p-values, so the FDR is used for both. |
| baySeq \* | `topCounts()` with a fold change added by you | baySeq gives no fold change, and the app cannot draw a volcano plot without one. Choose the `FDR.DE` column as padj under Column mapping. `treated` and `control` are the names of your sample columns; use normalised counts. |
| ballgown | the table from `stattest()` | Write `getFC = TRUE`, or there is no fold change. `fc` is a ratio and is converted to log2. In our test with 3 + 3 samples, the fold changes were wrong with the default `libadjust = TRUE` (correlation 0.30 with the ratio of the mean FPKM) and right with `FALSE` (0.99), so compare a few genes with their FPKM. |
| DESeq (the first version) \* | the table from `nbinomTest()` | The fold change is condition B over condition A. |

**Python packages**

| Program | File to upload | Keep in mind |
|---|---|---|
| PyDESeq2 | `results_df` | Keep the index, which holds the gene names: do not write `index=False`. |
| scanpy | `rank_genes_groups_df()` | Give a `reference` in `rank_genes_groups`, or each group is compared with all other cells. For a comparison of conditions, add up the counts per sample first (pseudobulk) and use a bulk method: cells of one donor are not replicates. For a gene without counts in one group, scanpy reports a fold change of about 27 or -27. |

**Single-cell packages in R**

| Program | File to upload | Keep in mind |
|---|---|---|
| Seurat | `FindMarkers()` or `FindAllMarkers()` | `logfc.threshold = 0` and `min.pct = 0` keep all genes. `avg_log2FC` is log2; the older `avg_logFC` (before version 4) is a natural logarithm and is converted. A table of `FindAllMarkers()` holds one comparison per cluster, and you choose the cluster in the app. As for scanpy, pseudobulk is better for comparing conditions. |

**Command line programs**

| Program | File to upload | Keep in mind |
|---|---|---|
| Cuffdiff (Cufflinks) | `gene_exp.diff` | Use the file as it is. The fold change is sample_2 over sample_1, so give the control first to `cuffdiff -L control,treated`. With three or more groups the file holds every pair, and you choose one in the app. Genes without the status OK count as not tested. |
| Trinity (`run_DE_analysis.pl`) \* | `*.DESeq2.DE_results`, `*.edgeR.DE_results` or `*.voom.DE_results` | Use the files without `P..._C...` in their name; those hold only significant genes. The fold change is sampleA over sampleB. |

**Web servers and desktop programs**

| Program | File to upload | Keep in mind |
|---|---|---|
| Galaxy \* | the results table of the DESeq2, edgeR or limma tool | Download the table of all genes, not a filtered one. The DESeq2 tool can write its table without a header; the app recognises its seven columns. |
| GEO2R (NCBI) \* | **Download full table** | Do not copy the 250 genes on the screen. The fold change is the first group you defined over the second, so check one known gene. GEO2R gives Entrez ids (RNA-seq) or probe ids (microarrays) and the symbols. |
| CLC Genomics Workbench \* | the statistical comparison, exported as tab-delimited text or Excel | Export the columns Name, Max group mean, Log2 fold change, P-value and FDR p-value. Without the log2 column, the plain fold change is converted (-2 means down two-fold). |
| Partek Flow \* | the task report of GSA, ANOVA, DESeq2 or limma, saved with **Download** | Remove the filters first, so that all genes are in the file. Fold change and ratio are plain numbers and are converted to log2. If the report has several comparisons, you choose one in the app. |
| Illumina BaseSpace, DRAGEN Differential Expression \* | `*.deseq.res.csv` or the DESeq2 results table | The fold change is comparison over control. |
| iDEP, DEBrowser, Degust, NetworkAnalyst and other web apps \* | the full table of fold changes and p-values | Download the table for all genes. When it holds several comparisons side by side, you choose one in the app. Check the scale of the fold change, because some apps give a plain ratio. |
| Any other program, or your own table | one row per gene with a gene id, a fold change and a p-value | Any order of columns will do. If a name is not recognised, choose the column under **Column mapping**. |

<!-- end:de -->

#### Pipelines
<!-- table:de-pipelines -->

**Pipelines that end with a results table**

| Program | File to upload | Keep in mind |
|---|---|---|
| nf-core/differentialabundance \* | `*.deseq2.results.tsv`, `*.limma.results.tsv`, `*.dream.results.tsv`, or the same with `annotated` | The `annotated` file also has the gene symbols. `results_filtered` holds only the significant genes: add the `results` file as **Unfiltered results**. |
| snakemake-workflows/rna-seq-star-deseq2 \* | `results/diffexp/<contrast>.diffexp.tsv` | DESeq2 results with shrunken fold changes (ashr). |
| Other pipelines (SARTools, RASflow, ARMOR, bcbio, in-house pipelines) \* | the DESeq2, edgeR or limma table of all genes | Look for the complete table. SARTools, for example, writes `*.complete.txt` beside `*.up.txt` and `*.down.txt`. |

<!-- end:de-pipelines -->

#### Transcript results
<!-- table:de-transcripts -->

**Transcripts and transcript usage**

| Program | File to upload | Keep in mind |
|---|---|---|
| sleuth | `sleuth_results()` of the Wald test | Use the Wald test; the likelihood ratio test has no fold change. `b` is a natural logarithm and is converted to log2. Give `target_mapping` with the gene ids, which enrichment needs. |
| DESeq2, edgeR, limma or Cuffdiff on transcripts \* | the results table with a `gene_id` column; for Cuffdiff `isoform_exp.diff` | The transcript becomes the row and the gene is kept for enrichment. |
| DEXSeq | `DEXSeqResults` without its list columns | Run `estimateExonFoldChanges()` first, or there is no fold change. The value is a change in **usage** of the transcript or exon, not in expression. |
| DRIMSeq, satuRn, IsoformSwitchAnalyzeR | not loaded as a results table | These test transcript usage and give proportions or odds, not a fold change. Load the transcript counts and run DRIMSeq, satuRn, DEXSeq or diffSplice in the **Analysis** tab. |

<!-- end:de-transcripts -->

#### Export code

The names `dds`, `qlf`, `fit` and so on stand for the objects of your own analysis, and `"treated"` and `"control"` for your groups.
<!-- table:de-code -->

```r
# DESeq2
res <- results(dds, contrast = c("condition", "treated", "control"))
write.csv(as.data.frame(res), "DESeq2_results.csv")

# edgeR
write.csv(topTags(qlf, n = Inf)$table, "edgeR_results.csv")

# limma, limma-voom, limma-trend
write.csv(topTable(fit, coef = "treated", number = Inf), "limma_results.csv")

# dream (variancePartition)
write.csv(topTable(fit, coef = "conditiontreated", number = Inf), "dream_results.csv")

# EBSeq
write.csv(data.frame(GetPPMat(EBOut), PostFC = as.vector(PostFC(EBOut)$PostFC)), "EBSeq_results.csv")

# NOISeq, NOISeqBIO
write.csv(mynoiseqbio@results[[1]], "NOISeq_results.csv")

# ROTS
write.csv(data.frame(logfc = res$logfc, pvalue = res$pvalue, FDR = res$FDR), "ROTS_results.csv")

# TCC
write.csv(getResult(tcc, sort = TRUE), "TCC_results.csv", row.names = FALSE)

# SAMseq (samr)
tab <- samfit$siggenes.table
res <- as.data.frame(rbind(tab$genes.up, tab$genes.lo))
names(res) <- c("gene_id", "gene_name", "score", "foldChange", "q_percent")
res$FDR <- as.numeric(res$q_percent) / 100
write.csv(res[c("gene_id", "foldChange", "FDR")], "SAMseq_results.csv", row.names = FALSE)

# baySeq
tab <- topCounts(CD, group = "DE", number = nrow(CD))
tab$log2FoldChange <- log2(rowMeans(tab[, treated]) + 1) - log2(rowMeans(tab[, control]) + 1)
write.csv(tab, "baySeq_results.csv")

# ballgown
res <- stattest(bg, feature = "gene", covariate = "group", meas = "FPKM", getFC = TRUE, libadjust = FALSE)
write.csv(res, "ballgown_results.csv", row.names = FALSE)

# DESeq (the first version)
write.csv(res, "DESeq_results.csv", row.names = FALSE)

# Seurat
res <- FindMarkers(obj, ident.1 = "treated", ident.2 = "control", logfc.threshold = 0, min.pct = 0)
write.csv(res, "Seurat_results.csv")

# sleuth
so <- sleuth_wt(so, "conditiontreated")
write.csv(sleuth_results(so, "conditiontreated"), "sleuth_results.csv", row.names = FALSE)

# DESeq2, edgeR, limma or Cuffdiff on transcripts
res <- as.data.frame(results(dds))
res$transcript_id <- rownames(res)
res$gene_id <- tx2gene$gene_id[match(rownames(res), tx2gene$transcript_id)]
write.csv(res, "transcript_results.csv", row.names = FALSE)

# DEXSeq
res <- as.data.frame(DEXSeqResults(dxd))
res <- res[, !sapply(res, is.list)]
write.csv(res, "DEXSeq_results.csv")
```

```python
# PyDESeq2
ds = DeseqStats(dds, contrast=["condition", "treated", "control"])
ds.summary()
ds.results_df.to_csv("PyDESeq2_results.csv")

# scanpy
df = sc.get.rank_genes_groups_df(adata, group="treated")
df.to_csv("scanpy_results.csv", index=False)
```

<!-- end:de-code -->

#### What the app changes in a results table

It never changes your file. In its own copy it makes these changes, and shows a note for each:

- `AveExpr` (limma), `logCPM` (edgeR) and similar columns are on a log scale. They are converted to a linear scale for the MA plot.
- If there is no adjusted p-value, the app calculates Benjamini-Hochberg adjusted p-values from the raw ones. If there is no raw p-value, the adjusted one is used for both.
- Infinite fold changes (no reads in one group) are set to the largest finite value in the table, so that the gene stays on the plot.
- If a gene id occurs twice, the row with the smaller p-value is kept.

If your table has only significant genes, add the full table as **Unfiltered results**. Without it, enrichment would compare the list with itself, and the result would mean nothing. The app warns you if you try.

### Count tables

#### What the matrix must look like

Genes in rows, samples in columns, and the gene ids in the first column:

```
gene_id          gene_name  control_1  control_2  treated_1  treated_2
ENSG00000075624  ACTB            8123       7650       8460       9012
ENSG00000111640  GAPDH           5210       4988       5307       5764
```

- The numbers must be raw counts (reads per gene) or estimated counts (from Salmon, kallisto or RSEM, which have decimals). TPM, FPKM, RPKM, CPM, VST, rlog and log values can't be used for the analysis, because DESeq2, edgeR and limma-voom need to know how many reads a value stands for. The app warns you when the values don't look like counts.
- Don't filter, round or normalise the counts first. The app does what each method needs.
- Every sample needs its own column and a name of its own. Use letters, digits and underscores, and start with a letter: `control_1`, not `1-control`.
- Include all replicates, at least two per group and better three or more. Don't add replicates together, except for sequencing runs of the same library.
- A `gene_name` column is used for the symbols. Columns with the position, length or biotype of the gene are recognised and left out of the samples.
- Count every sample with the same annotation (GTF) and the same settings. For a stranded library, set the strandedness in the counting program: the wrong setting loses half of the reads or nearly all of them.

#### One file per sample

HTSeq, STAR, RSEM, Salmon and the GDC write one file per sample. Select all files at once in the upload field, and the app joins them. The samples are named after the files, so rename the files first if they are called `ERR188297.txt` or have long identifiers. Files from different programs can't be mixed.

To join HTSeq files in R instead:

```r
files <- list.files("htseq", "txt$", full.names = TRUE)
counts <- do.call(cbind, lapply(files, read.table, row.names = 1))
colnames(counts) <- sub(".txt", "", basename(files))
write.csv(counts, "counts.csv")
```

#### Which file from which program

A star (\*) again means that the layout was taken from the documentation or source code.
<!-- table:counts -->

**Programs that count reads per gene**

| Program | File to upload | Keep in mind |
|---|---|---|
| featureCounts (Subread) | the output file (`-o counts.txt`), one for all samples | Upload it as it is: the comment line, the position columns and the BAM paths are handled, and `Length` is used for TPM. Not the `.summary` file, and not a run with `-f` (exons). Set `-s` to the strandedness of your library. |
| featureCounts in R (Rsubread) \* | the matrix `fc$counts` | Row names must hold the gene ids. |
| HTSeq-count | one file per sample, all selected at once, or one file for all | The files have no header, so each file must be named after its sample. The last lines (`__no_feature`, `__ambiguous` ...) are left out. Set `-s`: the default `yes` is wrong for most Illumina kits. |
| STAR (`--quantMode GeneCounts`) | `*ReadsPerGene.out.tab`, one per sample, all selected at once | The file has three count columns: unstranded, forward and reverse. The app takes the one that fits your library and says which. You can change it. |
| summarizeOverlaps (GenomicAlignments) \* | the matrix `assay(se)` | Row names must hold the gene ids. |
| StringTie | `gene_count_matrix.csv` from `prepDE.py3` | Set `-l` to your read length. Ids like `ENSG00000075624\|ACTB` are split into id and symbol. `gene_abund.tab` and `t_data.ctab` have no counts. |
| Cufflinks | not usable | Cufflinks gives FPKM and no raw counts. Count the BAM files again with featureCounts, HTSeq or Salmon. |

**Programs that estimate transcript abundance**

| Program | File to upload | Keep in mind |
|---|---|---|
| Salmon | `quant.sf`: the folders as a .zip, or the files named after their samples | In the Analysis tab the transcripts are added up to genes; this needs a tx2gene table or a GTF. `quant.genes.sf` (from `-g genes.gtf`) also works, one file per sample. Do not use the TPM column as counts. |
| kallisto | `abundance.tsv`: the folders as a .zip, or the files named after their samples | As for Salmon. `abundance.h5` alone is not enough; keep the .tsv file. |
| RSEM | `*.genes.results`, one per sample, all selected at once, or the matrix of `rsem-generate-data-matrix` | The column `expected_count` is used, and `effective_length` gives the gene lengths. For transcripts take `*.isoforms.results`. |
| tximport, tximeta | the matrix `txi$counts`, and `txi$length` as gene lengths | Keep the default `countsFromAbundance = "no"` and upload both files. With `lengthScaledTPM`, upload only the counts and leave the length offsets off. `txi$abundance` is TPM and not a count. |
| DRAGEN RNA (Illumina) \* | `<sample>.quant.genes.sf`, one per sample, all selected at once | For transcripts take `<sample>.quant.sf`. Both have the layout of Salmon. |

**Long reads (Oxford Nanopore, PacBio)**

| Program | File to upload | Keep in mind |
|---|---|---|
| bambu \* | `counts_gene.txt`, or `counts_transcript.txt` for transcripts | Not the CPM file. |
| IsoQuant \* | `<sample>.gene_counts.tsv`, all selected at once, or the grouped counts as a matrix | Name the files after the samples. Not the TPM files. |
| Oarfish \* | `<sample>.quant`, one per sample, all selected at once | These are transcripts. For genes, add them up with `tximport(type = "oarfish")`. |
| FLAIR \* | `*.counts.tsv` from `flair quantify` | These are transcripts. The columns are named sample_condition_batch. |

**Single cells added up per sample**

| Program | File to upload | Keep in mind |
|---|---|---|
| Seurat, scanpy (pseudobulk) | the sum of the raw counts per sample and cell type | One column per donor or sample, never per cell. Use the raw counts, not the normalised layer. |

**Programs with a graphical interface**

| Program | File to upload | Keep in mind |
|---|---|---|
| Galaxy \* | the featureCounts or HTSeq files, or the table of **Column join** | Rename each file after its sample before you upload several. |
| CLC, Partek Flow, Geneious, BaseSpace \* | the table with **total counts** or raw counts per gene, as text or Excel | Choose raw or total counts, not RPKM, FPKM, TPM or normalised values. |

<!-- end:counts -->

#### Pipelines and public data

Most pipelines run one of the programs above and collect the counts of all samples in one table. Take that table.
<!-- table:count-pipelines -->

**Pipelines**

| Program | File to upload | Keep in mind |
|---|---|---|
| nf-core/rnaseq \* | `salmon.merged.gene_counts.tsv` or `rsem.merged.gene_counts.tsv` | Add `*.merged.gene_lengths.tsv` as gene lengths. Do not take the TPM files. For transcripts there are the same files with `transcript`. |
| snakemake-workflows/rna-seq-star-deseq2 \* | `results/counts/all.tsv` | Raw counts of STAR. |
| bcbio-nextgen \* | `counts/tximport-counts.csv` or `gene/counts/counts.csv.gz` | bcbio advises against `combined.counts` for the statistics. |
| ENCODE RNA-seq pipeline \* | `gene quantifications` (RSEM, .tsv), one per sample | The files are named by accession (ENCFF...). Rename them after your samples first. |
| GTEx / TOPMed pipeline (RNA-SeQC) \* | `*.gene_reads.gct.gz` | Not `gene_tpm.gct`. |
| Trinity (de novo assembly) \* | `*.gene.counts.matrix` or `*.isoform.counts.matrix` | Not the `TPM.not_cross_norm` or `TMM.EXPR` matrices. Enrichment needs an annotation of the assembled genes. |
| Any other pipeline | the file whose name says counts, raw counts or expected counts | Leave files alone that are called TPM, FPKM, RPKM, CPM, norm, vst, rlog or scaled. |

<!-- end:count-pipelines -->
<!-- table:count-databases -->

**Public data**

| Program | File to upload | Keep in mind |
|---|---|---|
| GEO, counts made by NCBI \* | `GSE..._raw_counts_GRCh38.p13_NCBI.tsv.gz` | Ids are Entrez GeneIDs and columns are GSM accessions. The annotation table on the same page gives the symbols. Not the `norm_counts` files. |
| GEO, files of the authors \* | the supplementary file with raw counts | Every study has its own format. Open the file first: many hold FPKM or normalised values, and the app warns when values do not look like counts. |
| TCGA and other projects at the GDC \* | `*.rna_seq.augmented_star_gene_counts.tsv`, one per sample, all selected at once | The `unstranded` column is used, as the GDC does. File names are UUIDs: rename the files with the sample sheet of the GDC, or make the matrix with TCGAbiolinks. |
| UCSC Xena \* | needs one step | Xena stores counts as log2(count + 1). Change them back before you upload. |
| recount3 \* | the matrix from `transform_counts()` | The stored values are sums of base coverage. They must be transformed first. |
| Expression Atlas \* | `E-...-raw-counts.tsv` | The Gene Name column is used for the symbols. |
| ARCHS4 \* | the count matrix exported from the HDF5 file | The ids are gene symbols. |

<!-- end:count-databases -->

#### Commands and export code
<!-- table:counts-code -->

```bash
# featureCounts (Subread)
featureCounts -p --countReadPairs -s 2 -a genes.gtf -o counts.txt *.bam

# HTSeq-count
htseq-count -s reverse control_1.bam genes.gtf > control_1.txt

# StringTie
stringtie -e -G genes.gtf -o control_1/control_1.gtf control_1.bam
prepDE.py3 -i . -l 150
```

```r
# featureCounts in R (Rsubread)
write.csv(fc$counts, "counts.csv")

# summarizeOverlaps (GenomicAlignments)
write.csv(assay(se), "counts.csv")

# tximport, tximeta
files <- list.files("salmon", "quant.sf$", recursive = TRUE, full.names = TRUE)
names(files) <- basename(dirname(files))
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
write.csv(txi$counts, "gene_counts.csv")
write.csv(txi$length, "gene_lengths.csv")

# bambu
writeBambuOutput(se, path = "bambu")

# Seurat, scanpy (pseudobulk)
pb <- AggregateExpression(obj, group.by = "sample", assays = "RNA")$RNA
write.csv(as.matrix(pb), "pseudobulk_counts.csv")

# UCSC Xena
m <- round(2^m - 1)

# recount3
assay(rse, "counts") <- transform_counts(rse)
write.csv(assay(rse, "counts"), "counts.csv")
```

<!-- end:counts-code -->

#### What the app changes in a count table

- Comment lines and summary rows (`__no_feature`, `N_unmapped`) are left out.
- BAM file names in the header are shortened to sample names: `/data/bam/control_1.sorted.bam` becomes `control_1`.
- Ids like `ENSG00000075624|ACTB` are split into id and symbol.
- If an id occurs twice, the row with more reads is kept.
- Of the three count columns of STAR, the app takes the one that fits the library: the reverse or the forward column if more than 80% of the stranded reads are in it, otherwise the unstranded one. You can change it.

### Sample sheet

```csv
sample,condition,donor
D1_naive,naive,D1
D1_IFNg,IFNg,D1
```

One row per sample. The sample names have to match the column names of the count matrix. The names go in the first column, or in a column called `sample`. The app looks for a grouping column called `condition`, `group`, `treatment`, `genotype` or similar. Any other columns, such as `donor`, `batch` or `sex`, can be used to colour the PCA and annotate the heatmap.

You don't have to upload one. Without a sample sheet, the app builds a table from the column names of your matrix, and you fill it in on screen. You can edit cells, set a value for several rows at once, add variables, or split the sample names into columns. The `condition` column sets the groups for the scatter, PCA and heatmap tabs.

The merged count file of a pipeline often contains every sample of the run, or of several studies. Under **Samples to keep**, tick only the ones in your comparison before you press **Load uploaded files**.

### Gene symbols from a GTF

If your table has only ids, add the `.gtf` or `.gtf.gz` your aligner used, or let the app download one. It reads the gene id, symbol, biotype and position, and adds them to your results. Symbols that are already there are never overwritten.

- GTF and GFF3 both work, gzipped or not. A two-column table of ids and symbols works too.
- If the file has no `gene` records, as with a StringTie assembly, the app uses the `transcript` records.
- Version suffixes are handled. `ENSG00000223972.5` in a GENCODE file matches `ENSG00000223972` in your table.

**Download a GTF** fetches one from Ensembl (any species) or GENCODE (human and mouse). You can take the current release or name one, for example Ensembl `115` or GENCODE `48` or `M37`. If you know which release your counts were made with, use that one. A human GTF is 125 to 140 MB, so the first download can take several minutes. After that, the app uses its saved copy, which is in the folder given by `tools::R_user_dir("DEGexplorer", "cache")`.

A GTF also gives gene lengths for TPM and FPKM: the total length of each gene's exons with overlaps counted once, which is the length featureCounts reports. If you supply a gene lengths file, or your count file has the lengths (featureCounts, RSEM), the app uses those instead.

### The examples

The examples come from three published studies and two simulations, so you can use them in teaching and figures. Please cite the study then; [its terms](../THIRD_PARTY_NOTICES.md) are listed too. Each example loads with its sample sheet, and on the Analysis tab with its design filled in, so you only press **Run analysis**.

| Tab | Example | What it shows |
|---|---|---|
| Data | Macrophages, IFN-gamma vs naive (DESeq2) | Results with counts, gene lengths and a VST matrix. The app opens with it. |
| Data | The same comparison from limma; without gene symbols; only the significant genes | How the app treats each kind of table. Symbols and the tested genes then come from separate files. |
| Data | Mouse mammary gland, lactating vs pregnant (edgeR) | Another organism, with NCBI gene ids |
| Analysis | Macrophages: IFN-gamma vs naive, 5 donors | A paired design, `~ donor + condition` |
| Analysis | Macrophages: IFN-gamma × Salmonella | An [interaction](#interactions): does IFN-gamma change the response to the bacteria? |
| Analysis | Mouse mammary gland: 2 cell types × 3 stages | One model for six groups, for several comparisons or [custom contrasts](#custom-contrasts) |
| Analysis | Macrophages: transcript expression, transcript usage | [DTE](#transcript-expression-dte) and [DTU](#transcript-usage-dtu) on the transcripts of 2,000 genes |
| Analysis | Spike-ins with known answers (DTE, DTU) | How many true differences a method finds |
| Analysis | Simulated interaction and time course | The gene names say what was planted. `KOonly_001`, for example, responds to the drug in the knockout only. |

The macrophages of five donors were left untreated (naive), treated with IFN-gamma, infected with *Salmonella*, or both ([Alasoo et al. 2018](https://doi.org/10.1038/s41588-018-0046-7)). The mouse study compares luminal and basal cells of virgin, pregnant and lactating mice ([Fu et al. 2015](https://doi.org/10.1038/ncb3117)). The spike-ins are artificial RNAs that were added to two cell lines in known amounts ([Dong et al. 2023](https://doi.org/10.1038/s41592-023-02026-3)). [The README of the studies](../data/example_studies/README.md) describes every file and how it was made.

The spike-ins let you check a method. The true value stands behind each name, and after the run the app counts how many of the true differences are significant, and how many of the transcripts without a difference are too. With the default settings, DESeq2 finds 61 of the 69 transcripts whose amounts differ, and wrongly calls 2 of the 55 whose amounts are equal. Run the example again with limma-voom or edgeR to compare them.

<img src="../man/figures/app_spikein.png" width="80%" alt="MA plot of the spike-in transcripts, each labelled with its true log2 fold change">

*The spike-in example in the MA plot. Each label gives the true log2 fold change, which you can compare with the measured one on the y axis.*

**Example files of every tool** on the Data tab is something else: a zip with small results and count files from more than 30 programs, made from simulated data. The files are in `data/example_files` too.

## Running a differential expression analysis

The Analysis tab goes from a count matrix to results in four steps.

1. Upload raw counts, genes in rows and samples in columns. The sample names come from the column headers. Add a GTF or an id-to-symbol table if you want gene symbols. **Load the example** fills in the counts and design of one of the [examples](#the-examples).
2. Describe the samples. Untick any sample you want to leave out. Add factors such as condition, donor or batch, or numeric covariates.
3. Set up the model. Choose the question first: compare groups, an [interaction](#interactions) or a [time course](#time-courses). Then choose the main variable and any covariates. The app shows the model formula, for example `~ donor + condition`. Add comparisons one at a time, or compare every level with a reference.
4. Choose the method and its options in the sidebar, then press **Run analysis**.

Before it runs, the app checks the design. It reports missing values, covariates that can't be separated from the main variable, factors with one level, and comparisons with no samples. It also shows how many genes will pass the filter.

The first comparison opens in the other tabs. To switch, choose another one and press **Explore this comparison**, or use **Comparison shown** in the sidebar, which is available on every tab.

### Gene counts from Salmon, kallisto or RSEM

You don't need a gene count table if you have the output folders of your quantification tool. Open *Or read the output of Salmon, kallisto or RSEM* under the count matrix, type the path of the folder or upload it as a `.zip`, and press **Read quantifications**. The app adds the transcripts up to genes.

Salmon and kallisto also need a transcript-to-gene map: a `tx2gene` table, or a GTF, which you can download in the app. RSEM files name the gene themselves. Use the annotation the quantification was made with. The app tells you how many transcripts, and what share of the reads, had no gene in the map.

The calculation is the one of tximport (Soneson, Love & Robinson 2015): the counts of a gene are the sum over its transcripts, and its length in each sample is the average of its transcripts' effective lengths, weighted by their abundance. The app switches on **Gene-length offsets**, so DESeq2 and edgeR correct for a change in transcript length between samples. Switch them off for 3' tag sequencing (such as QuantSeq), where the number of reads doesn't depend on the length. limma-voom doesn't use the offsets.

If you switch **Analysis** to transcripts afterwards, the app uses the same files for DTE and DTU and keeps your samples, variables and comparisons.

### The four methods

| Method | Test | Main options | Matrix used for PCA and heatmaps |
|---|---|---|---|
| DESeq2 | negative binomial GLM; Wald or likelihood-ratio test | dispersion fit, alpha, fold-change threshold, independent filtering, Cook's cutoff, shrinkage | VST or rlog |
| limma-voom | linear model with voom weights, moderated t | normalisation, sample quality weights, eBayes trend and robust, random block, fold-change threshold (TREAT) | voom log2-CPM |
| edgeR | quasi-likelihood F-test, or likelihood-ratio test | normalisation, robust dispersions, fold-change threshold (`glmTreat`) | log2-CPM (TMM) |
| EBSeq | empirical Bayes, posterior probabilities | EM iterations | log2 median-normalised counts |

Low counts are filtered the same way for all of them. You set a minimum count or CPM, and how many samples must reach it: the size of the smallest group, a fixed number, or a proportion.

DESeq2, limma and edgeR fit one model to all the samples you included and test every comparison against it. The results use the same column names whichever method you choose (`log2FoldChange`, `pvalue`, `padj`), plus the method's own columns.

On the macrophage example, the four methods agree closely on the strong interferon genes. IRF1, for example, has a log2 fold change of 5.6 in all of them. DESeq2, limma-voom and edgeR used the model `~ donor + condition`; EBSeq can't take the donor into account.

### Custom contrasts

Some questions need more than two groups. Open **Custom contrast: combine groups** under the comparisons and write a formula with the names of the groups:

| Question | Contrast |
|---|---|
| What do two drugs have in common, compared with the control? | `(drugA + drugB)/2 - control` |
| What is special about drug A? | `drugA - (drugB + drugC)/2` |
| Is the step from low to high dose larger than from none to low? | `(high - low) - (low - none)` |

The weights of the groups must add up to 0, and the app says so when they don't. Put names with spaces or signs between backticks, for example `` `24 h` - `0 h` ``. Custom contrasts work with DESeq2, limma-voom and edgeR, on genes and transcripts. The downloaded R script contains the weights.

An average can hide opposite effects. A gene that goes up with drug A and down with drug B gives 0 in the first example, so look at the single comparisons too.

### DESeq2 options

The likelihood-ratio test compares the full model with one that leaves out the main variable. The p-value asks whether the variable has any effect at all, so it's the same for every comparison. The fold changes still belong to each comparison.

Fold-change shrinkage is available with ashr, apeglm or normal. Genes with few counts often have large, unreliable fold changes. Shrinkage pulls these towards zero, which helps with ranking and plotting. The p-values don't change, and the original estimates are kept in `log2FoldChange_mle` and `lfcSE_mle`.

With apeglm, swapping the two groups doesn't give exactly the opposite result for genes with low counts. This is how apeglm works. If you need symmetric results, use ashr or normal.

Gene-length offsets work in DESeq2 and edgeR. If you load lengths measured per sample, such as `txi$length` of tximport or the effective lengths of RSEM or Salmon, the model accounts for them in the same way as tximport. A single length per gene cancels out of every comparison, so the app leaves it out and tells you.

### Genes without reads in one group

When a gene has no reads at all in one of the compared groups, the size of its fold change cannot be measured, because one side is zero. DESeq2 can then report a very large fold change with a small p-value, even if the reads come from only one or two samples.

The column `no_reads_in` in every results table names the empty group. If significant genes are affected, the app says so above the results of a DESeq2 run, under the volcano and MA plots, and in the run record. The other methods add a small number to zero counts, so their fold changes stay moderate; there the run notes mention it. Look at the counts in the Gene explorer before you use these genes. For an interaction, the column names every empty combination of the two factors. Time courses compare curves, not groups, and have no such column.

### Recommended settings

**Use recommended settings** sets up DESeq2 like this:

- keep a gene if it has at least 10 counts in at least one sample
- use the Wald test
- shrink fold changes with ashr
- use gene-length offsets, if per-sample lengths are loaded

The DESeq2 table of the macrophage example was made with these settings.

### Paired designs and blocking

For paired samples, such as treated and untreated cells from the same donor, add the donor as a covariate. With only a few donors, this is usually the better choice.

limma can also treat the block as a random effect. Tick the donor as a covariate, then choose it under **Random block**. The app takes it out of the fixed part of the model and reports the correlation within blocks. This answers a slightly different question and usually finds fewer genes.

### Reading EBSeq results

EBSeq reports the probability that a gene is differentially expressed (PPDE) instead of a p-value. So that the other tabs can use the results, `pvalue` and `padj` are both filled with 1 − PPDE. A cutoff of 0.05 therefore keeps genes with a PPDE of at least 0.95, which corresponds to a Bayesian false discovery rate of 5%.

EBSeq compares two groups at a time and can't use covariates.

## Interactions

An interaction asks whether the effect of one factor depends on another. Does the drug change expression more in the knockout than in the wild type? Comparing two lists of significant genes doesn't answer this, because a gene can pass the cutoff in one group and just miss it in the other. The interaction tests the difference directly.

Under **Question**, choose *Does an effect differ between groups?* and set:

- the main variable, whose effect you are asking about (treatment)
- the second factor, which may change that effect (genotype)
- the reference and target of the main variable, and the two levels of the second factor

You need samples, and preferably replicates, for every combination. The model is `~ covariates + genotype + treatment + genotype:treatment`.

There are two kinds of comparison. *Difference between effects* is the interaction itself. *Effect within one level* is the ordinary treatment effect in one genotype, taken from the same model. **Add all** adds both kinds for every level.

For an interaction, `log2FoldChange` is the difference between two log2 fold changes. If the drug raises a gene by 1 in the wild type and by 3 in the knockout, the value is 2. It is not a fold change between two groups. To see what happened, look at the plot under **Expression in each combination**: lines that aren't parallel show an interaction.

Paired designs work too. If donors 1 to 3 are wild type, donors 4 to 6 are knockout, and each donor has a treated and an untreated sample, add the donor as a covariate. The app sees that the donors are nested in the genotype and sets up the model for it.

DESeq2 uses a Wald test on the contrast, limma a moderated t-test and edgeR a quasi-likelihood F-test. Shrinkage with ashr or apeglm, fold-change thresholds, random blocks and quality weights all work here.

## Time courses

A time course can be analysed as many pairwise comparisons, but that ignores the order of the time points and splits the evidence. Here, time enters the model as a smooth curve (a natural cubic spline), and one test covers the whole course.

Under **Question**, choose *Does expression change over time?* and pick the time variable. Values such as `0`, `6h` or `day 3` are read as numbers, as long as the unit is the same for every sample. If you have two or more groups followed over time, choose the group variable too.

| Comparison | The question it answers |
|---|---|
| Change over time | Does expression change over time in this group? |
| Time profile differs between groups | Do the curves have different shapes? A constant shift between the groups doesn't count. |
| Any difference between groups | Do the groups differ at any time, in level or in shape? |

**Curve flexibility** sets the degrees of freedom of the spline. 1 is a straight line, which misses genes that rise and fall again. 3 suits most designs. One less than the number of time points lets every time point move freely, which is the same as treating time as a factor.

DESeq2 uses a likelihood-ratio test against the model without the tested terms, limma a moderated F-test, and edgeR a quasi-likelihood F-test. These tests have no direction, so the table adds what you need to interpret them:

| Column | Meaning |
|---|---|
| `log2FoldChange` | the largest fitted change along the curve |
| `largest_change_at_time` | when it happens |
| `log2FC_time_0`, `log2FC_time_6` ... | the fitted change at each time point, since the first one (or between the groups, for *Any difference*) |

The Clusters tab is a good next step: it sorts the significant genes by the shape of their profile.

<img src="../man/figures/timecourse_profiles.png" width="54%" alt="Three genes over time in control and treated samples"> <img src="../man/figures/clusters_profiles.png" width="44%" alt="Significant genes in four clusters by the shape of their profile">

If the same individuals were sampled at every time point, add the individual as a covariate. With groups, *Any difference between groups* can't be tested that way, because each individual belongs to one group; limma with the individual as a random block can test it.

## Transcript expression (DTE)

Set **Analysis** to *Transcript expression (DTE)* to test each transcript for a change in abundance. The app switches to this by itself when your ids look like transcripts. Designs, comparisons, quality control and downloads work as they do for genes.

### Input

The best input is the output folder of your quantification tool: Salmon (`quant.sf`) and kallisto (`abundance.tsv`) with one folder per sample, or RSEM (`*.isoforms.results`), in one folder or in several. Files ending in `.gz` are read too. Type the path to the folder, or upload it as a `.zip`.

From these files the app reads the counts and the effective length of each transcript in each sample. If you ran the quantification with resampling, it also reads how uncertain each transcript's count is. The options are `--numGibbsSamples 50` or `--numBootstraps` in Salmon and `-b` in kallisto. edgeR and limma work best with this information.

You can also upload a table with one row per transcript: from tximport with `txOut = TRUE`, `transcript_count_matrix.csv` of StringTie's `prepDE.py3`, `counts_transcript.txt` of bambu, or the transcript counts of a pipeline. Use the estimated counts, not TPM or scaled counts. The transcript column can be called `transcript_id`, `feature_id` (as in DRIMSeq), `isoform_id`, `target_id`, `TXNAME` or `tx`. With another name, the app takes the text column in which every value is unique.

The app has to know which gene each transcript belongs to. It takes this from the `gene_id` column of your counts, a GTF, or a two-column `tx2gene` table. Long GENCODE ids (`ENST…|ENSG…|…`) are split automatically.

### How each method is set up

| Method | What the app does | Reference |
|---|---|---|
| DESeq2 | Uses the estimated counts, with each sample's effective transcript lengths as offsets. Tick **Gene-length offsets**. | Soneson, Love & Robinson 2015; Love, Soneson & Patro 2018 |
| edgeR | Divides the counts by their quantification uncertainty, then filters, normalises with TMM and runs the quasi-likelihood F-test. | Baldoni et al. 2024 |
| limma-voom | Uses the same divided counts, then voom. | Baldoni et al. 2024 |
| EBSeq | Groups the transcripts by how uncertain they are and gives each group its own variance. | Leng et al. 2013 |

For EBSeq, *Isoforms per gene* groups transcripts by whether their gene has one, two, or three or more isoforms. *From a file* reads the output of `rsem-generate-ngvector`, which suits de novo transcriptomes.

### Stage-wise testing

A gene can have many transcripts, and their p-values are related. Stage-wise testing (stageR) handles this in two steps. It first finds the genes with any evidence of change, then tests the transcripts inside those genes only.

It adds two columns, `stageR_gene_padj` and `stageR_tx_padj`. Call a transcript significant when both are at or below your cutoff. EBSeq doesn't give p-values, so stage-wise testing isn't available for it.

### Results

The tables give the transcript id, parent gene, gene name, transcript name and biotype. In the plots, transcripts are labelled by name, for example `IFIT1-201`. In enrichment, each gene is counted once, however many of its transcripts changed.

Transcript results made elsewhere can be loaded on the Data tab too.

## Transcript usage (DTU)

DTE asks whether a transcript went up or down. DTU asks whether its share of the gene's output changed. A gene can keep the same total expression and still switch from one transcript to another, and only DTU will show that.

Set **Analysis** to *Transcript usage (DTU)*. The input is the same as for DTE, and the transcript-to-gene map is required.

### The five methods

| Method | Counts used | Filter | Test | Gene-level result | Reference |
|---|---|---|---|---|---|
| edgeR diffSplice (recommended) | divided | `filterByExpr` | quasi-likelihood model, `diffSplice` | Simes or F-test | Baldoni et al. 2025 |
| limma diffSplice | divided | `filterByExpr` | `voomLmFit`, `diffSplice` | Simes or F-test | Baldoni et al. 2025 |
| DEXSeq | scaledTPM | DRIMSeq `dmFilter` | `~sample + exon + condition:exon` against `~sample + exon` | per-gene q-value | Love, Soneson & Patro 2018 |
| DRIMSeq | scaledTPM | DRIMSeq `dmFilter` | Dirichlet-multinomial model | likelihood-ratio test | Nowicka & Robinson 2016; Love et al. 2018 |
| satuRn | scaledTPM | `filterByExpr` | quasi-binomial model, empirical p-values | per-gene q-value | Gilis et al. 2022 |

edgeR uses its newer `diffSplice` function from version 4.6, and `diffSpliceDGE` before that. DEXSeq and DRIMSeq fit each comparison on its own two groups. Covariates go into both DEXSeq models as `covariate:exon` terms.

### Which one should I use?

Use edgeR diffSplice unless you have a reason not to. In the benchmarks of Baldoni et al. (2025), only the edgeR and limma methods controlled the false discovery rate in every scenario, and edgeR with Simes p-values found the most true changes. DRIMSeq gave too many false positives, and so did DEXSeq with three samples per group. satuRn was cautious with fewer than about ten samples per group.

satuRn offers two kinds of p-values. The empirical ones, its default, are calibrated on the bulk of the transcripts, on the assumption that most do not change. When many transcripts change, or when the variance between replicates is underestimated, the calibration can remove real changes and leave no significant gene. The run notes give the number of genes for both kinds, and the app warns you when the empirical p-values find less than a tenth of the genes that the regular ones find. Regular p-values find more, but can give more false positives. If the two differ a lot, compare with edgeR diffSplice.

### Count types

- *Divided counts* are the estimated counts divided by how uncertain the assignment of reads to each transcript is. They need Salmon or kallisto resamples.
- *scaledTPM* rescales the abundances to each sample's library size, which removes the effect of transcript length differing between samples. It needs effective lengths, which are read from the quantification folders.
- *dtuScaledTPM* does the same with the median transcript length of the gene.

The app chooses the recommended type for each method. If your data don't allow it, the app uses another type and says so in the run notes.

### Filtering

The DRIMSeq filter follows Love et al. (2018). A gene needs 10 counts in every sample. A transcript needs 10 counts, and 10% of its gene's expression, in at least as many samples as the smallest group has. You can change all three numbers, or use edgeR's `filterByExpr`.

### Results

There is one row per transcript, for genes with more than one transcript.

| Column | Meaning |
|---|---|
| `log2FoldChange` | change in the transcript's usage (see below) |
| `pvalue`, `padj` | result for the transcript |
| `gene_pvalue`, `gene_padj` | result for the gene |
| `prop_reference`, `prop_target` | the transcript's mean share of its gene in each group |
| `delta_prop` | the difference between the two shares |
| `stageR_gene_padj`, `stageR_tx_padj` | stage-wise results, if switched on |

Each method defines the change in usage differently, so don't compare `log2FoldChange` between methods. In edgeR diffSplice it is the transcript's log2 fold change minus the mean of the gene's other transcripts. In limma it is relative to the mean of all the gene's transcripts. DEXSeq gives an exon-usage fold change, satuRn a log-odds ratio converted to log2, and DRIMSeq the ratio of the fitted shares. For a number you can read directly, look at `delta_prop`.

### Isoform switches

An isoform switch is a gene where one transcript takes over from another. The app lists a gene when it has DTU at your cutoff, one transcript gains at least 10% of the gene's expression and another loses at least as much, and at least one of the two is significant. You can change the 10%.

The table gives the two transcripts with their shares before and after, and says whether the gene's main transcript is a different one now. *Biotype changes* flags switches between classes, such as from a protein-coding transcript to a retained intron. The biotypes come from your annotation. The app doesn't predict what a switch does to the protein; for open reading frames and domains, use a dedicated tool such as IsoformSwitchAnalyzeR.

Click a row to see the gene in the **transcript usage plot** below. This plot shows each sample's share for every transcript of a gene, with the group means. Significant transcripts are marked with a star.

## Quality control

After a run, section 5 of the Analysis tab shows six figures. Each has a short note on what to look for.

- Library sizes, with the number of genes detected. A sample far below the others deserves a second look.
- Count distributions before and after normalisation.
- PCA, coloured and shaped by any variable.
- Distances between samples, drawn as a heatmap.
- The method's variance model: DESeq2 dispersions, the voom trend, edgeR's biological coefficient of variation or, for transcript usage, the model of the DTU method.
- P-value histograms for each comparison. EBSeq shows the distribution of PPDE instead.

Below the figures is a table with each sample's library size, genes detected and size factor, plus the voom quality weight if you asked for sample weights.

## Saving and repeating an analysis

You can save the design as two CSV files, one for the samples and one for the comparisons. Load them back into the Analysis tab to carry on later.

The run record lists the samples, model, filter, settings, number of significant genes and package versions. You can use it when you write your methods section.

The R script repeats the run with DESeq2, limma, edgeR, EBSeq or the DTU packages. It doesn't need DEGexplorer, but it does need the jsonlite package, which reads the saved numbers without rounding them.

**Everything (zip)** contains the results of every comparison, the normalised matrices, the quality control figures, the counts and design, the run record and the script. To repeat the analysis, unzip it and run this inside the folder:

```sh
Rscript reproduce.R
```

It writes the results to `reproduced/`. They match the app's results to floating-point precision, and the test suite checks this for every method.

## Plots

| Tab | What it shows |
|---|---|
| Volcano | log2 fold change against −log10 adjusted p-value |
| MA | log2 fold change against mean expression |
| Scatter | mean expression in one group against the other, in any normalisation |
| PCA | samples on any two components, and a scree plot of the variance explained |
| Clusters | genes grouped by their expression profile (see [Clusters](#clusters)) |
| Heatmap | the top genes, all significant genes, all genes, your own list, or the genes in a gene set or cluster |

### Interactive plots

Volcano, MA, scatter and PCA have two views. **Figure** is the one you export. **Interactive** shows a gene's or sample's details when you hover over it. Drag to zoom and double-click to go back. Click a gene to select it, then follow the link to see its expression in the gene explorer.

### Choosing which genes to label

In the volcano, MA and scatter plots you can label the top genes by significance or fold change, all significant genes, only the up- or down-regulated ones, genes you search for, a list you paste, or the genes in an enriched term, a GSEA leading edge or a cluster. Pasted lists can contain symbols or Ensembl ids, and the app tells you which ones it couldn't find.

### Changing how a plot looks

**Fonts, points & labels** sets the size of the text, gene labels and points. **Titles & axis labels** replaces the text. If you leave a field blank, the default is used.

### Heatmap tips

- To keep the controls on the left, choose the reference group and leave **Cluster samples** off. With clustering on, the dendrogram decides the order.
- *ALL genes in the matrix* includes genes that didn't change. To keep the app responsive, it draws only the most variable genes, up to a limit you can set.
- Row names are hidden when there are more than 120 rows.

### Downloading gene lists

The Volcano tab downloads the significant genes, all genes, or an Excel workbook with separate sheets for all, significant, up- and down-regulated genes and the cutoffs you used.

## Batch effects in figures

If samples group by batch or donor in the PCA, you can remove that effect to see what is left. In the sidebar of the PCA, Heatmap or Clusters tab, choose the variable under **Remove a batch effect**. The differences between your conditions are protected.

- *limma removeBatchEffect* works on log values and is fast.
- *ComBat-seq* (from the sva package) adjusts the counts.

This is for figures only. Differential expression should be tested on the original counts with the batch in the model, so add the batch as a covariate on the Analysis tab. If every batch contains only one condition, the two can't be separated, and the app refuses.

## Clusters

This tab groups genes that behave alike.

### k-means

k-means sorts genes by the shape of their profile. The app averages each group, scales every gene to mean 0 and standard deviation 1, and clusters the result. With only two groups it uses the samples themselves.

1. Choose the genes: the significant ones in the current comparison, in any comparison of the run, the most variable genes, or your own list.
2. Choose what goes on the x axis, for example time, and optionally a variable that splits the lines, for example genotype.
3. Press **Suggest k** if you don't know how many clusters to ask for. It plots the within-cluster sum of squares and the silhouette width for 2 to 12 clusters and fills in the number with the highest silhouette width. Treat it as a starting point.
4. Press **Find clusters**.

### WGCNA

WGCNA builds a network from the correlations between genes across all samples and cuts it into modules. It needs many samples: its authors recommend at least 15, and the app stops below 8. It uses the most variable genes, not the significant ones, as the authors advise.

The soft-thresholding power is the lowest one that gives a scale-free network (signed R² of at least 0.8). If none does, the app uses the value the authors suggest for your number of samples and tells you. You can set it yourself.

**Module and sample variables** shows how strongly each module's eigengene correlates with your variables. The gene table gives each gene's membership; the highest values are the hub genes of the module.

### Using the clusters

**Enriched terms per cluster** tests every cluster against the database you choose. Clusters also appear as gene sets in the other tabs, so you can label them in a volcano plot, draw them as a heatmap or test one under **Over-representation**. The zip download contains the table, the matrix and an R script that repeats the clustering.

## Gene explorer

This tab shows any gene in the count matrix, whether or not it changed.

Search by symbol or Ensembl id and plot up to 12 genes at once. You can show one bar per sample, or the group mean and standard error with the samples as points. Each panel gives the fold change, adjusted p-value and status.

The table below lists every gene with its statistics, its status, the mean of each group and the value in each sample. Genes marked *Not tested* were removed by filtering or are missing from the results. Click a row to plot that gene. The rows you see can be downloaded as CSV or Excel.

**Open in Gene intelligence** sends the selected genes to that tab.

## Enrichment

Enrichment methods turn a gene list into processes, pathways and regulators. They answer different questions, so the menu **Enrichment** has several tabs.

| Your question | Tab | Methods |
|---|---|---|
| Which gene sets are common among my significant genes? | Over-representation (ORA) | hypergeometric test (clusterProfiler), goseq |
| In which sets do many genes shift together, even a little? | [GSEA](#gsea) | fgsea on the ranked list of all genes |
| Do the sets change in the count data, allowing for correlated genes and covariates? | [Tests on the counts](#gene-set-tests-on-the-counts) | CAMERA, FRY, MROAST, ROAST |
| How active is a set in each sample? | [Scores per sample](#scores-per-sample) | GSVA, ssGSEA, combined z-score, PLAGE |
| Do the changes add up along a pathway's arrows? | [Pathway topology](#pathway-topology-spia) | SPIA |
| Which sets are shared between comparisons? | [Several comparisons](#several-comparisons) | ORA or GSEA on each comparison |
| Do the proteins work together? | [Protein network](#protein-network-string) | STRING |

If you have no preference, start with GSEA on the Hallmark sets, then use ORA with Reactome or Gene Ontology for detail.

### Databases

Every method uses the same menu of 49 gene set databases. The tab **Databases and versions** describes each one and shows the version you have.

| Group | Databases |
|---|---|
| Gene Ontology | BP, MF and CC, from the annotation package of your organism or from the GO release bundled with the app |
| Pathways | KEGG, KEGG MEDICUS, Reactome, WikiPathways, BioCarta, PID, PANTHER |
| MSigDB | Hallmark, C1 to C9, ImmuneSigDB and vaccine response |
| Transcription factors | GTRD, motif targets, ChEA 2022, TRRUST, ENCODE and ChEA consensus |
| miRNA targets | miRDB, seed motifs, miRTarBase |
| Disease and phenotype | Human Phenotype Ontology, Disease Ontology, DISEASES, DisGeNET, GWAS Catalog, MGI mouse phenotypes |
| Cell types and tissues | MSigDB C8, CellMarker 2024, PanglaoDB, GTEx, ARCHS4 |
| Drugs | LINCS L1000, DSigDB, GEO drug experiments (up and down) |

You can also choose **My gene sets (GMT file)** and upload your own. A GMT file has one gene set per line: a name, a description, then the genes, separated by tabs. The genes can be symbols or ids, as long as they match your table.

Most databases are downloaded the first time you use them and then kept on your computer. ChEA, CellMarker, LINCS and the other Enrichr libraries are free for non-profit use; companies should ask for a licence. The app downloads only the library and never sends your genes to Enrichr. Databases that hold human genes are translated to other organisms by orthology.

Transcription factor targets and tissue sets are large. For those databases the app raises the upper limit for the set size by itself.

### Two versions of GO

GO is updated often, and the version you use can change your results, so the app offers two:

- *GO (organism OrgDb)* uses the version inside the Bioconductor annotation package. It works for every supported organism.
- *GO release* uses one official Gene Ontology release, bundled with the app. Its date is in the menu. It is for human data only and matches genes by symbol.

To update the bundled release, download `go-basic.obo` and the human annotation file from `current.geneontology.org`, then run:

```sh
python3 data-raw/build_go_table.py go-basic.obo HUMAN-uniprot.gaf.gz /tmp/go_tables --app-dir data/go_release
```

### Over-representation analysis

Choose the up-regulated genes, the down-regulated genes, both, or a cluster from the Clusters tab. With both, the app tests each direction on its own unless you untick **Separate Up / Down panels**.

**Background genes** decides what your list is compared with:

- *Genes that were tested* is the default: every gene with an adjusted p-value. A gene without one could not have been significant. DESeq2 leaves genes with very few reads without an adjusted p-value, and they are not counted.
- *Every gene in the count matrix* was the rule in version 1.1.0 for tables loaded on the Data tab.
- *My own list* takes ids or symbols, pasted or from a file.
- *Every annotated gene* is only there for comparison with other tools. It makes sets that are typical for your tissue look enriched.

As usual with clusterProfiler, background genes that belong to no set of the database are left out of the test. The box above the table says how many genes were counted. For your own GMT file every tested gene counts, because a short file would otherwise shrink the background to the genes it happens to contain.

**Corrected for gene length (goseq)** accounts for the fact that long genes collect more reads and are called significant more easily. It needs gene lengths. The figure *Gene length bias* shows whether your data have this bias. If the curve is flat, use the standard test.

**Cutoffs, set sizes and correction** holds the p-value and q-value cutoffs, the smallest and largest set, and the correction for multiple testing: Benjamini-Hochberg (default), Benjamini-Yekutieli, Holm, Hochberg, Hommel, Bonferroni or none.

The figures are a dot plot, bar plot, gene-concept network, enrichment map, gene-term heatmap, UpSet plot and an expression heatmap of one term.

Each term lists its genes as symbols and as Ensembl ids, and for KEGG as Entrez ids too. Only the first three genes are shown. Click **+N more** to see the rest. Downloads always contain the full lists. The zip file has the results, the gene lists, the background, the gene sets, their version and an R script that repeats the test.

## GSEA

Gene set enrichment analysis ranks every tested gene from most up-regulated to most down-regulated and asks whether the genes of a set gather at one end. It finds pathways where many genes shift a little, which over-representation analysis can miss.

Choose the gene sets and press **Run GSEA**. The statistics come from the fgsea package.

**Rank genes by** decides the order:

- *Automatic* uses the test statistic when it has a direction (DESeq2's Wald statistic, limma's t). Otherwise it uses the p-value with the sign of the fold change.
- *Signed p-value* and *log2 fold change × −log10(p)* are used by many published studies. Choose them when you want to compare your results with one of these.
- *log2 fold change* ignores how reliable each change is. Use it with shrunken fold changes.

The normalised enrichment score (NES) is positive when the set's genes are mostly up-regulated and negative when they are mostly down-regulated. The leading edge is the group of genes that drives the score. Click a row in the table to draw the running score of that set.

Other figures show the fold changes of each set (ridge plot), the genes of the leading edges (heatmap, UpSet plot and network), sets that share genes (enrichment map) and the expression of one set in every sample.

<img src="../man/figures/app_gsea.png" width="80%" alt="GSEA tab with a dot plot of normalised enrichment scores">

GO contains many overlapping terms. With **Leave out sets that repeat a more significant one**, the figures skip a set when at least half of its leading-edge genes already belong to a more significant set with the same direction. The table always lists every set.

GSEA needs the full results table. If you load a table with only significant genes, the app warns you. The zip download has the ranked list, the gene sets and an R script that repeats the run.

## Gene set tests on the counts

These tests work on the count matrix instead of a gene list. They fit limma-voom with your design, so covariates such as the donor are taken into account, and they allow for the fact that genes of a set rise and fall together.

After a run on the Analysis tab, the app uses the design of that run and you only choose the comparison. If you loaded results from elsewhere, choose the groups and covariates from your sample sheet.

| Test | Asks | Use it for |
|---|---|---|
| CAMERA | Does the set change more than the other genes? | many sets, when you don't know what to expect |
| FRY | Does the set change at all? | many sets, few samples |
| MROAST | The same as FRY, with rotations, and reports the share of genes that go up and down | tens to hundreds of sets |
| ROAST | The same, for one set | one signature you had in mind before |

CAMERA assumes a correlation of 0.01 between the genes of a set, which is limma's default. You can have it estimated for every set instead; this is stricter and needs many samples. MROAST and ROAST cannot give a p-value below 1 divided by the number of rotations plus 1, so 1,999 rotations stop at 0.0005.

<img src="../man/figures/app_settest.png" width="80%" alt="CAMERA on the Hallmark gene sets, with sets that go up and down">

FRY, MROAST and ROAST test each set without looking at other genes. After a strong treatment, most sets pass. Use CAMERA when you want to know which sets stand out.

## Scores per sample

This tab turns the gene matrix into a gene set matrix, with one score per set and sample. You can draw the scores as a heatmap, look at one set across the groups, and download them for other analyses, such as a correlation with clinical data. limma then tests the scores between the groups with your covariates.

- GSVA compares each gene with its own distribution over all samples. It is the default.
- ssGSEA ranks the genes within each sample.
- The combined z-score adds up the standardised values of the genes.
- PLAGE takes the main pattern of the set. Its scores have no fixed sign, so the app doesn't report a direction.

The scores depend on the samples you include. With fewer than about 10 samples they are rough.

## Pathway topology (SPIA)

SPIA combines two questions. Does the pathway hold more significant genes than expected (`pNDE`)? Do their fold changes add up when they are passed along its activating and inhibiting arrows (`pPERT`)? The table gives both p-values, the combined one, and whether the pathway looks activated or inhibited.

The pathways come from Reactome, PANTHER, WikiPathways and KEGG through the graphite package. Reactome takes about a minute to prepare the first time.

The app calculates SPIA with one linear system per pathway, where the SPIA package solves one for every permutation. The results are the same and take seconds instead of minutes. The script in the zip file repeats the run and, if you have the SPIA package, checks ten pathways against it.

Only pathways with annotated activation or inhibition can be scored. Remember that the direction is predicted from mRNA. It isn't a measurement of protein activity.

## Several comparisons

Tick the comparisons of your last run, or add results tables from elsewhere, and press **Compare**. The app runs the same ORA or GSEA on each of them, with its own background.

The dot plot shows the top sets of every comparison in all of them. The UpSet plots show which significant genes, or which enriched sets, the comparisons share. The zip file also holds a wide table with one column per comparison.

<img src="../man/figures/app_compare.png" width="80%" alt="GSEA of three comparisons side by side">

*The macrophage interaction example: the response to* Salmonella *in cells that were treated with IFN-gamma before (primed), in cells that were not, and the difference between the two.*

A set that is significant in one comparison and not in another isn't proof of a difference between them. To test that, use an [interaction](#interactions).

## Protein network (STRING)

**Get network from STRING** sends the symbols of your most significant genes to [string-db.org](https://string-db.org) and draws the known and predicted links between their proteins. Don't use it when the gene list itself is confidential.

You choose the lowest confidence (0.40 is STRING's usual setting) and the type of link: functional (the proteins take part in the same process) or physical (they are part of the same complex). The box above the figure compares the number of links with the number expected for random proteins. The tables of proteins and links can be downloaded.

## Enrichment gallery

The gallery takes GO and KEGG results together and draws them as finished figures. It starts empty, and you can fill it in two ways:

- **Import my enrichment tables** reads `.xlsx`, `.csv` or `.tsv` files. clusterProfiler tables are read as they are, and DAVID and g:Profiler exports are recognised.
- **Run GO + KEGG on the current DEGs** runs clusterProfiler on the genes you have loaded, with the cutoffs in the sidebar.

When you import a table, the app works out the database from an ontology column, from the ids, or from the file name (`go.BP.all.xlsx`, `pathway.all.xlsx`). If none of these help, it uses your choice in the sidebar. Genes are coloured by the fold changes of the results you have loaded.

The gallery has its own significance setting, by adjusted p-value or p-value. The default is an adjusted p-value of 0.05.

### Figures

| Figure | What it shows | Extra packages |
|---|---|---|
| Enrichment-score bar plot | −log10 p for the top terms | none |
| Enrichment-score dot plot | the same terms, with dot size for gene count and colour for p | none |
| GO: three ontologies | top BP, CC and MF terms as horizontal bars | none |
| GO: BP / CC / MF three-in-one | the same as vertical bars, one frame per ontology | none |
| Sankey + dot plot | genes linked to their terms, beside a dot plot | none |
| KEGG pathway category summary | pathways grouped by KEGG class | none |
| Gene-concept network (circular) | terms and genes in a circle, coloured by fold change | none |
| Enrichment map | terms joined when they share genes | none |
| GO graph | the top terms in the GO hierarchy | enrichplot, GO.db, ggarchery |
| KEGG pathway map | the KEGG diagram, with genes coloured by fold change | pathview, and an internet connection |

<p>
<img src="../man/figures/gallery_go3_v.png" width="49%" alt="GO: BP / CC / MF three-in-one">
<img src="../man/figures/gallery_sankey.png" width="49%" alt="Sankey + dot plot">
<img src="../man/figures/gallery_kegg_class.png" width="49%" alt="KEGG pathway category summary">
<img src="../man/figures/gallery_go3_h.png" width="49%" alt="GO: three ontologies">
<img src="../man/figures/gallery_score_bar.png" width="49%" alt="Enrichment-score bar plot">
<img src="../man/figures/gallery_score_dot.png" width="49%" alt="Enrichment-score dot plot">
<img src="../man/figures/gallery_cnet.png" width="49%" alt="Gene-concept network (circular)">
<img src="../man/figures/gallery_emap.png" width="49%" alt="Enrichment map">
</p>

**Figure options** changes the colours (including the NPG, Lancet, NEJM and other journal palettes), the label length and angle, the values printed on bars, and the number of genes drawn.

A few details:

- The KEGG category plot needs KEGG ids such as `hsa04110`. Pathways without an id are grouped as *Unclassified*.
- The Sankey and network plots draw up to 100 genes by default, keeping the ones shared by the most terms. The subtitle says when genes were left out.
- The GO graph needs real GO ids in the `ID` column.

### Downloading everything

**Download bundle (.zip)** saves every table and figure for every database you loaded, sorted into `go/` and `pathway/` folders. If a figure can't be drawn, it is skipped and the reason is written to `bundle_log.txt`. KEGG pathway maps are included only if you tick the box, because each one has to be downloaded.

### Example tables

`data/example_enrichment/` holds three GO tables you can import, or use as a template for your own. The README in that folder describes every column. The tables come from the macrophage example: 2,861 significant genes (adjusted p ≤ 0.05 and |log2 fold change| ≥ 1) tested against all genes with an adjusted p-value. `SOURCE.txt` in the same folder gives the GO release.

There is no KEGG example, because KEGG doesn't allow its data to be redistributed. You can make one on your own computer:

```sh
Rscript data-raw/make_example_enrichment.R --bundled              # the GO tables of the example, offline
Rscript data-raw/make_example_enrichment.R                        # GO tables, latest release
Rscript data-raw/make_example_enrichment.R --release 2026-06-19   # a particular GO release
Rscript data-raw/make_example_enrichment.R --evidence experimental # experimental evidence only
Rscript data-raw/make_example_enrichment.R --kegg                 # also a local KEGG table
```

## Gene ID converter

Under **Genes**, the converter translates gene ids with the annotation package of your organism: symbols, Ensembl, NCBI Gene (Entrez), UniProt, RefSeq, old symbols and full names. Paste a list, or press **Use the significant genes**. It recognises the type of id, also in a mixed list. Ids that match several genes get one row for each match, and ids that aren't found are listed as such.

It also finds orthologs between human and your organism (HCOP predictions through the babelgene package). *Agreeing sources* says how many databases support the pair.

## Gene intelligence

Choose a set of genes, and the app builds a table of links to NCBI Gene, Ensembl, GeneCards, UniProt, Open Targets, STRING, GTEx, Human Protein Atlas, Reactome, KEGG, AlphaFold, PubMed and Europe PMC. You can add words such as `T cell, interferon` to narrow the literature search to your system.

**Build report** puts the results, links and study details into one HTML file that you can save or send.

If you tick **Fetch live gene descriptions & publications**, the report also includes gene summaries from [MyGene.info](https://mygene.info) and papers from [Europe PMC](https://europepmc.org). This needs an internet connection and is off by default. Without it, you still get all the links.

## Organisms

Differential expression and the plots don't depend on the organism. Enrichment, GTF downloads and gene links do. The app guesses the organism from your gene ids, and you can change it in the sidebar.

| Organism | Annotation package | KEGG code |
|---|---|---|
| Human | `org.Hs.eg.db` | `hsa` |
| Mouse | `org.Mm.eg.db` | `mmu` |
| Rat | `org.Rn.eg.db` | `rno` |
| Zebrafish | `org.Dr.eg.db` | `dre` |
| Chicken | `org.Gg.eg.db` | `gga` |
| Pig | `org.Ss.eg.db` | `ssc` |
| Cow | `org.Bt.eg.db` | `bta` |
| Dog | `org.Cf.eg.db` | `cfa` |
| Rhesus macaque | `org.Mmu.eg.db` | `mcc` |
| Fruit fly | `org.Dm.eg.db` | `dme` |
| *C. elegans* | `org.Ce.eg.db` | `cel` |
| Yeast | `org.Sc.sgd.db` | `sce` |
| *Arabidopsis* | `org.At.tair.db` | `ath` |

`install_dependencies.R --all` installs the human package. For another organism, install its package yourself, for example `BiocManager::install("org.Mm.eg.db")` for mouse.

For anything else, choose **Other** and give the annotation package and KEGG code. For GTF downloads, give the Ensembl name, such as `ovis_aries`. Ensembl Plants, Metazoa, Fungi and Protists are included. If your organism has no annotation package, you can still import enrichment tables, upload your own gene sets as a GMT file, or use MSigDB if `msigdbr` covers it.

GeneCards, GTEx, Human Protein Atlas and Open Targets links appear for human genes only.

## Normalisation

With raw counts loaded, the Data tab can calculate these matrices, show them, and save them as CSV or TSV.

| Method | How it's calculated | Needs gene lengths |
|---|---|---|
| CPM | count / library size × 10⁶ | no |
| TPM | count / length, then scaled so each sample adds up to 10⁶ | yes |
| FPKM / RPKM | count / (length in kb × library size in millions) | yes |
| DESeq2 | median-of-ratios size factors (Anders & Huber 2010) | no |
| edgeR TMM | trimmed mean of M-values (Robinson & Oshlack 2010) | no |

There is a log2 version of each one, calculated as log2(value + 1). The app does these calculations itself, so you don't need DESeq2 or edgeR installed. On the macrophage example, the DESeq2 values match DESeq2's own normalised counts exactly.

RSEM gives counts that aren't whole numbers. They are used as they are here, without rounding.

## Exporting figures

You set the width, height and resolution before you download. Every figure saves as PDF, SVG, PNG or TIFF. The default for most plots is about 7 × 6 inches at 300 dpi.

PDF and SVG are vector files, so they stay sharp at any size and you can edit them in Illustrator or Inkscape. With the svglite package installed, the text in an SVG stays as text. PNG and TIFF are images; TIFF files use LZW compression. If a figure can't be drawn, the file you download contains the reason, and a red message appears in the app.

## Optional packages

`Rscript install_dependencies.R --all` installs all of these. To pick and choose, use this table.

| You want | Install |
|---|---|
| Interactive plots, SVG with editable text | `install.packages(c("plotly", "svglite"))` |
| Excel files, stacked enrichment panels | `install.packages(c("openxlsx", "gridExtra"))` |
| Differential expression | `BiocManager::install(c("DESeq2", "limma", "edgeR", "EBSeq"))` |
| DESeq2 shrinkage | `install.packages("ashr")`, `BiocManager::install("apeglm")` |
| Transcript usage and stage-wise testing | `BiocManager::install(c("DEXSeq", "DRIMSeq", "satuRn", "stageR"))` |
| Enrichment | `BiocManager::install(c("clusterProfiler", "enrichplot", "org.Hs.eg.db"))` |
| GSEA | `BiocManager::install(c("fgsea", "GO.db"))` |
| Tests on the counts | `BiocManager::install(c("limma", "edgeR"))` |
| Scores per sample | `BiocManager::install("GSVA")` |
| Correction for gene length | `BiocManager::install("goseq")` |
| SPIA, PANTHER pathways | `BiocManager::install("graphite")`; `"SPIA"` only to check the results against the package |
| Disease Ontology, orthologs | `install.packages(c("RSQLite", "babelgene"))` |
| ComBat-seq and WGCNA | `BiocManager::install(c("sva", "WGCNA"))` |
| MSigDB gene sets | `install.packages("msigdbr")` |
| KEGG pathway maps, GO graph, zip bundles | `BiocManager::install("pathview")`, `install.packages(c("png", "ggarchery", "zip"))` |
| Live gene lookups | `install.packages(c("jsonlite", "curl"))` |

limma-voom needs edgeR as well as limma. If you don't have BiocManager yet, run `install.packages("BiocManager")` first.

## What to cite

Cite DEGexplorer, and cite the methods and databases you used:

- differential expression: DESeq2, limma/voom, edgeR or EBSeq, and the shrinkage method (ashr or apeglm) if you used one
- transcript expression: tximport for length offsets, Baldoni et al. 2024 for divided counts, stageR for stage-wise testing
- transcript usage: the method you ran, with Baldoni et al. 2025 for edgeR and limma, or Love et al. 2018 for DEXSeq and DRIMSeq
- enrichment: the method (clusterProfiler, goseq, fgsea, CAMERA, ROAST, GSVA, ssGSEA, SPIA) and the database you used, with its version from `DATABASE.txt` in the zip file
- networks and orthologs: STRING, or HCOP and babelgene
- clusters and batch views: WGCNA, limma (removeBatchEffect) or ComBat-seq, if you used them
- live lookups: MyGene.info and Europe PMC

The **Help** tab lists the papers of every method and database with their DOI.

For the Gene Ontology, cite Ashburner et al., *Nat Genet* 2000, 25:25-29, and the Gene Ontology Consortium, *Genetics* 2023, 224(1):iyad031. The GO data bundled with the app come from the 2026-07-26 release.

## Repository layout

```
DEGexplorer/
├── app.R                      # starts the app
├── install_dependencies.R     # installs the packages
├── renv.lock                  # package versions used for testing
├── R/
│   ├── ui.R, server.R         # the interface and what happens behind it
│   ├── input_formats.R        # reads the results and count tables of all tools
│   ├── utils_io.R             # reads GTF files and sample sheets
│   ├── utils_normalise.R      # CPM, TPM, FPKM, DESeq2 and TMM
│   ├── utils_theme.R          # shared plot style
│   ├── utils_export.R         # figure export and gene selection
│   ├── plots_de.R             # volcano, MA and scatter plots
│   ├── plots_qc.R             # PCA, scree plot and heatmap
│   ├── analysis_ui.R          # Analysis tab: layout
│   ├── analysis_server.R      # Analysis tab: logic
│   ├── de_analysis.R          # DESeq2, limma-voom, edgeR and EBSeq
│   ├── design_models.R        # interactions and time courses
│   ├── examples.R             # the public example studies
│   ├── transcripts.R          # reads Salmon, kallisto and RSEM output
│   ├── dtu.R                  # transcript usage methods
│   ├── de_qc.R                # quality control figures
│   ├── de_report.R            # run record, R script and zip bundle
│   ├── sheet_editor.R         # sample sheet editor
│   ├── annotation_sources.R   # GTF download and gene lengths
│   ├── organisms.R            # supported organisms
│   ├── gene_explorer.R        # Gene explorer tab
│   ├── gene_sets.R            # the gene set databases
│   ├── enrichment.R           # over-representation analysis
│   ├── gene_set_methods.R     # goseq, CAMERA, ROAST, GSVA, SPIA, STRING, id conversion
│   ├── gene_set_export.R      # zip files with inputs and R scripts
│   ├── enrichment_tabs.R      # the tabs for these methods
│   ├── gsea.R                 # gene set enrichment analysis
│   ├── clusters.R             # batch views, k-means and WGCNA
│   ├── gene_set_tabs.R        # GSEA and Clusters tabs
│   ├── interactive.R          # interactive plots
│   ├── hosting.R              # settings for a public server
│   ├── help.R                 # explanations on hover, Help tab
│   ├── enrichment_tables.R    # gallery: reading tables
│   ├── plots_enrichment.R     # gallery: figures
│   ├── gene_report.R          # gene links and HTML report
│   └── _disable_autoload.R    # keeps Shiny from loading R/ in the wrong order
├── data/                      # example studies, example files of all tools, the bundled GO release, help texts
├── deploy/, Dockerfile        # running the app on a server
├── data-raw/                  # scripts that rebuild the example data
├── docs/                      # this guide and the project web page
├── man/figures/               # images used in the documentation
└── tests/                     # checks the analysis code and every file format
```
