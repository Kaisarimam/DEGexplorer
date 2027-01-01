# DEGexplorer 1.4.0

## Examples from published studies
- Human macrophages with IFN-gamma and *Salmonella* (Alasoo et al. 2018), RNA spike-ins of known
  amounts (Dong et al. 2023) and the mouse mammary gland (Fu et al. 2015) replace the old example.
  The two simulated examples are still there.
- They cover a paired design, an interaction, six groups in one model, transcript expression,
  transcript usage and a second organism. Each one loads with its design filled in.
- After a run on the spike-ins, the app says how many of the known differences were found, and how
  many transcripts without a difference were called significant.
- `data/example_studies/README.md` says how each file was made. `THIRD_PARTY_NOTICES.md` lists the
  terms of all data that come with the app.
- The old example was made from an unpublished experiment and has been withdrawn. Its files and
  the figures drawn from them were taken out of the branches of this repository, back to the
  first commit, and the archives of versions 1.0.0 to 1.3.0 on Zenodo are closed. The code of
  these versions is unchanged. Without the files, they start with an empty Data tab.

## Corrections
- GSEA after **Reverse the direction** (new in 1.3.0): the fold changes were reversed, but not the
  test statistic that orders the genes, so the enrichment scores had the wrong sign. If you used
  both on a table with a test statistic, run GSEA again.
- GSEA on limma tables that you load orders the genes by limma's t, as the user guide says. Before,
  it used the p-value with the sign of the fold change.
- A results table with several comparisons is also split when the comparisons have no gene in
  common, for example lists of significant genes. Before, they were read as one list.
- Count tables without a header keep their first sample and their first gene.
- Count tables with two samples of the same name are refused with a message. Before, the second
  one was renamed silently.
- Several comparisons: comparisons whose names begin alike were drawn in one column of the dot
  plot. Gene symbols from a shared annotation now fill the gaps of every table, and the note says
  when a comparison returned no result.
- The gene descriptions in the gene report were missing, because the reply of MyGene.info was not
  read correctly.
- KEGG category figure: 23 pathways were in the wrong category, for example type I diabetes mellitus
  and platinum drug resistance. The categories are now those of KEGG.
- **Clear everything** also clears the Analysis tab, the gene report and the saved batch-corrected
  matrices. A gene report disappears when you change the data or settings it was made from.
- On Macs with Apple silicon, R could change the last digit of a decimal number when an exported
  script read the saved counts. The scripts now read every number exactly. They need the jsonlite
  package, which Shiny installs too.
- The zip file of Several comparisons includes the notes of the run.

# DEGexplorer 1.3.0

## Files of any program
- Results tables of DESeq2, edgeR, limma, dream, EBSeq, NOISeq, ROTS, TCC, DEGseq, SAMseq,
  ballgown, sleuth, DEXSeq, Cuffdiff, PyDESeq2, scanpy, Seurat, Galaxy, GEO2R, CLC, Partek and
  Illumina programs load without editing. Each was tested with a file from the program or, where
  that was not possible, with its published layout.
- Count tables of featureCounts, HTSeq, STAR, RSEM, StringTie, Salmon, DRAGEN, bambu, IsoQuant
  and tximport, and of GEO, GDC (TCGA) and GTEx, load without editing. Position columns,
  comment lines and summary rows are left out, and BAM file names become sample names.
- One file per sample: select them all, and the app joins them. For STAR it finds the column
  that fits the strandedness of the library.
- Excel files (.xlsx), files with a decimal comma, files separated by spaces, and tables without
  a header.
- Ratios, signed fold changes and natural logarithms are converted to log2.
- New under Column mapping: reverse the direction, set the scale, choose a comparison when a
  file holds several. A preview shows how the app reads the file.
- The app warns when values uploaded as counts look like TPM, CPM or log values, and when Excel
  has turned gene names into dates.
- "Which file does my program write?" on the Data and Analysis tabs, with export code and an
  example for each program. The user guide has the same list.
- Example files of every program, as a zip on the Data tab.

## Corrections
- A results table or count matrix written by R with row names was read wrongly or not at all.
  Tables from `write.csv()` stopped with an error or, for count matrices, lost the first sample.
  In tables from `write.table()` without `col.names = NA`, every column was read under the name
  of its neighbour, without a warning. If you loaded such a file in an earlier version, load it again.
- featureCounts output could not be read, and HTSeq files lost their first gene.
- EBSeq: with EBSeq 2 the app reported the raw fold change (RealFC) and not the posterior one
  (PostFC). They differ mainly for genes with low counts. The probabilities were right. On the
  bundled example, one of about 400 significant genes changes.
- A message at the start said that the bundled example could not be loaded, although it was.

# DEGexplorer 1.2.1

## Reading files
- Gene counts from the output folders of Salmon, kallisto or RSEM. The app adds the transcripts
  up to genes and uses the average transcript lengths as offsets, as tximport does. The same
  files then serve transcript expression and usage, and the design is kept.
- Quantification files ending in `.gz`, such as `quant.sf.gz`, are found and read, including
  Salmon's resamples.
- Transcript tables with the column `feature_id`, as DRIMSeq uses, are recognised. If the
  transcript column has another name, the app finds it by its unique values. The error message
  names the columns.
- RSEM output with all samples in one folder: every sample is read. Before, only the first one
  was read.
- A table with one row per transcript that is loaded for a gene analysis is recognised as a
  transcript table. Before, one transcript per gene was kept without a message.

## Results
- Genes without reads in one of the compared groups are marked in the new column `no_reads_in`.
  The size of their fold change cannot be measured, and DESeq2 can report a very large one with
  a small p-value. The app warns when significant genes are affected.
- satuRn: the run notes say how many genes the empirical and the regular p-values find, and the
  app warns when the empirical ones, the default, hide most of them.

## Other changes
- The exported DESeq2 script also runs to the end with fewer than 1,000 genes.
- Fold changes, p-values and all other columns are the same as in version 1.2.0.

# DEGexplorer 1.2.0

## New analyses
- Custom contrasts that combine groups, such as `(drugA + drugB)/2 - control`, with DESeq2,
  limma-voom and edgeR.
- 49 gene set databases in one menu for every method: Gene Ontology, KEGG, Reactome,
  WikiPathways, BioCarta, PID, PANTHER, all MSigDB collections, transcription factor and
  miRNA targets, disease, phenotype, cell type, tissue and drug sets. GMT files work with
  every method.
- goseq: over-representation analysis corrected for gene length.
- CAMERA, FRY, MROAST and ROAST on the counts, with the design of your analysis.
- GSVA, ssGSEA, combined z-score and PLAGE: a score per sample, tested between the groups.
- SPIA: pathway topology with Reactome, PANTHER, WikiPathways or KEGG.
- Several comparisons side by side, with UpSet plots of shared genes and gene sets.
- STRING protein networks.
- Gene ID converter and orthologs.
- GSEA: ridge plot, UpSet plot, enrichment map, gene-concept network, expression heatmap,
  and one more way to rank the genes.
- Choice of background genes, set size limits and correction for multiple testing.

## Help
- Pause on a label, menu entry or table header to see what it means. "Read more" gives an
  example, what to watch out for, and papers. The Help tab lists all explanations.

## Changed results
- The default background for over-representation analysis is now the genes with an adjusted
  p-value. Version 1.1.0 used every gene of the count matrix for tables loaded on the Data
  tab, and genes that DESeq2 had left out for low counts after a run on the Analysis tab. The
  numbers differ a little; on the example data the leading terms are the same.
- Sets of transcription factor targets with up to 5,000 genes are tested. With the limit of
  500 used before, about half of them were left out without a message.

## Other changes
- GO enrichment gives the same numbers as `enrichGO` in clusterProfiler 4.20, but is faster and
  needs about half the memory.
- Over-representation analysis, the tests on the counts, the sample scores and SPIA can be
  downloaded as a zip file with the inputs, the version of the database and an R script that
  repeats them, as GSEA already could. Several comparisons come with their tables and settings.
- The app is online at <https://kaisarimam-degexplorer.share.connect.posit.cloud>.
- A public server runs without KEGG, because KEGG asks public services for a licence. The
  app you run yourself still has it.
- `deploy/connect_cloud.R` writes the package list for Posit Connect Cloud.
- The app starts faster and with far less memory: optional packages are loaded when they are
  first used.
- The enrichment gallery describes its example files correctly.

# DEGexplorer 1.1.0

## New analyses
- Interactions: test whether the effect of one factor differs between the levels of
  another (for example, drug response in knockout against wild type), with DESeq2,
  limma-voom or edgeR, on genes or transcripts. Effects within one level come from
  the same model.
- Time courses: expression modelled as a natural spline over time. Test for change
  over time, for time profiles that differ between groups, or for any difference.
  Time points such as `0h`, `6h` and `24h` are read as numbers.
- Expression profiles across time points or factor combinations, for any gene.
- Gene set enrichment analysis (GSEA) on the full ranked gene list with fgsea: GO, KEGG,
  MSigDB or your own GMT file, with NES plots, running-score plots, leading-edge
  genes and an R script that repeats the run.
- Clusters tab: k-means on expression profiles, with help for choosing k, and WGCNA
  co-expression modules with module-trait correlations. Every cluster can be tested
  for enrichment or sent to the other plots.
- Isoform switches: genes where one transcript takes over from another, called from
  the DTU results, with a table, a plot and biotype changes.

## Figures and interface
- Interactive volcano, MA, scatter and PCA plots: hover, zoom, and click a gene to see
  its expression.
- Batch effects can be removed for the PCA, heatmap and clusters (limma
  removeBatchEffect or ComBat-seq). The statistical tests never use these values.
- Every figure downloads as PDF, SVG, PNG or TIFF.
- Switch between the comparisons of a run from the sidebar, on any tab.
- Tabs are grouped under Genes and Enrichment. Groups and time points are listed in
  their natural order, and control-like groups are chosen as the reference.
- The app can run on a public server (hosted mode, `Dockerfile`, `deploy/`).

## Fixes
- Transcript biotypes from a GTF or a transcript-to-gene table were lost on loading.
- The scatter plot and heatmap start with the two groups that were compared.
- The app names the missing packages when it can't start.
- Text in enrichment tables is escaped, and zip uploads are checked before unpacking.
- P-value columns sort by value. In some tables they were sorted as text.
- The app keeps its functions out of the R workspace, so your own objects are safe.
- The over-representation figure is above its table, as in the other tabs.

# DEGexplorer 1.0.0

First public release.

## Explore results
- Load DESeq2, limma or edgeR result tables (including nf-core/differentialabundance
  output) or any table with a fold change and a p-value; DEGs at your thresholds.
- Volcano, MA, expression-scatter, PCA + scree and heatmap figures with full
  typography and geometry control; TIFF and PDF export (PNG as well in some tabs).
- Gene explorer: every gene of the count matrix, plotted per sample or per group.
- Enrichment: GO (OrgDb or a bundled official GO release), KEGG and MSigDB with
  clusterProfiler, for human and 12 other organisms; an enrichment gallery of
  ready-made figures; gene intelligence (database links and literature).

## Run analyses (Analysis tab)
- DESeq2, limma-voom, edgeR and EBSeq from raw counts, with designs, covariates,
  comparisons, design checks, filtering, shrinkage, LRT, gene-length offsets and QC.
- Transcript-level DTE from Salmon / kallisto / RSEM: effective-length offsets
  (DESeq2), counts divided by quantification overdispersion (edgeR, limma),
  EBSeq Ng vectors, stageR stage-wise testing.
- Differential transcript usage (DTU): edgeR / limma diffSplice, DEXSeq, DRIMSeq
  and satuRn, each following its authors' workflow; isoform-usage plots.
- Every run exports a bundle with results, QC, a run record and an R script that
  reproduces the numbers exactly.

## Reproducibility
- `renv.lock` records the package versions DEGexplorer 1.0.0 was tested with
  (R 4.6.1, Bioconductor 3.23).
- `tests/smoke_test.R` checks the analysis code; it runs on every push.
