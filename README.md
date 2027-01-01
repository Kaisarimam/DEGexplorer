# DEGexplorer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24370298.svg)](https://doi.org/10.5281/zenodo.24370298)

DEGexplorer is an R Shiny app for RNA-seq differential expression analysis. You give it a count matrix, or a results table you already have, and work through the rest by clicking: choose the comparison, check the quality control plots, look at individual genes, find the pathways behind them, and export the figures.

**[Try it in your browser](https://kaisarimam-degexplorer.share.connect.posit.cloud)**, with nothing to install. For your own work, run it on your computer: your count data then aren't uploaded anywhere. You need R installed, but you don't need to write any R code.

<img src="man/figures/app_volcano.png" width="49%" alt="Volcano plot in DEGexplorer, an R Shiny app for RNA-seq"> <img src="man/figures/app_heatmap.png" width="49%" alt="Heatmap of the top differentially expressed genes">

*The example that the app opens with: human macrophages treated with IFN-gamma, compared with untreated cells of the same five donors (data of [Alasoo et al. 2018](https://doi.org/10.1038/s41588-018-0046-7)).*

## What it does

You can start from raw counts and run DESeq2, limma-voom, edgeR or EBSeq inside the app. Besides comparing two groups, you can test whether an effect differs between groups (an interaction) and follow expression over a time course. Custom contrasts such as `(drugA + drugB)/2 - control` answer questions that involve more than two groups. You can also skip that step and load results from any other program: DESeq2, edgeR, limma, EBSeq, NOISeq, sleuth, Cuffdiff, PyDESeq2, Galaxy, GEO2R, CLC, Partek, a pipeline, or any table with a fold change and a p-value. The [user guide](docs/user-guide.md#results-tables) says which file to take from each program and how to export it.

Either way, you can then:

- draw volcano, MA, scatter, PCA and heatmap figures, and set the fonts, colours, labels and size yourself. The first four also have an interactive version you can zoom and hover over
- plot any gene in the matrix, including the ones that didn't change
- group genes with similar expression profiles, with k-means or WGCNA
- test gene sets from 49 databases (GO, KEGG, Reactome, WikiPathways, MSigDB, transcription factor and miRNA targets, diseases, cell types, drug signatures) or your own GMT file
- choose the method that fits your question: over-representation analysis with or without gene length correction, GSEA, CAMERA, ROAST, GSVA, ssGSEA or SPIA
- compare the enrichment of several comparisons side by side, and draw a STRING protein network
- build a report on your genes of interest, with database links and recent papers

You can start from the count table of any program or pipeline (featureCounts, HTSeq, STAR, RSEM, StringTie, tximport, GEO, TCGA, GTEx [and others](docs/user-guide.md#count-tables)), from one count file per sample, or from the output folders of Salmon, kallisto or RSEM, which the app adds up to gene counts. With transcript-level counts, DEGexplorer can also test each transcript for a change in expression (DTE), or test whether a gene has switched which transcripts it uses (DTU). It lists the genes where one transcript takes over from another.

<img src="man/figures/timecourse_profiles.png" width="54%" alt="Expression of three genes over a time course in control and treated samples"> <img src="man/figures/clusters_profiles.png" width="44%" alt="Genes grouped into clusters by their expression profile over time">

*Left: three genes from a time course that respond late, early or by going down (simulated example). Right: the significant genes of that time course, sorted into clusters by the shape of their profile.*

New to these methods? Pause on any label, menu entry or table header to see what it means, with an example and papers to read. The **Help** tab lists all explanations.

<img src="man/figures/app_help.png" width="70%" alt="Explanation of the background genes, opened on the enrichment tab">

After an analysis you can download an R script that repeats it. The script calls DESeq2, limma, edgeR or the other packages directly, so you can check the numbers yourself, or pass the analysis on to someone who doesn't have the app.

## Try it

The quickest way is the [online version](https://kaisarimam-degexplorer.share.connect.posit.cloud). It opens with an example loaded. It runs on a small free server, so large analyses are slower there, uploads are limited to 300 MB, and KEGG is switched off because KEGG asks public services for a licence. Don't use it for unpublished or patient-derived data.

To try it on your own computer, install the packages the app needs to start:

```r
install.packages(c(
  "shiny", "ggplot2", "ggrepel", "pheatmap", "DT", "readr",
  "RColorBrewer", "matrixStats", "shinyjs", "shinythemes", "colourpicker"
))
```

Then start it straight from GitHub:

```r
shiny::runGitHub("DEGexplorer", "Kaisarimam")
```

The app opens with an example already loaded: macrophages from five donors, each with an untreated sample and one treated with IFN-gamma. So you can click through the tabs before using your own data.

The **Data** and **Analysis** tabs offer more examples from published studies:

| Example | Study | Shows |
|---|---|---|
| Human macrophages, IFN-gamma and *Salmonella* | [Alasoo et al. 2018](https://doi.org/10.1038/s41588-018-0046-7) | a paired design, an interaction, transcript expression and usage |
| RNA spike-ins in two cell lines | [Dong et al. 2023](https://doi.org/10.1038/s41592-023-02026-3) | how many known differences each method finds |
| Mouse mammary gland | [Fu et al. 2015](https://doi.org/10.1038/ncb3117) | another organism, six groups in one model |
| Simulated | | a time course and an interaction, with the answers in the gene names |

Please cite the study when you show its data. [This page](data/example_studies/README.md) says how each file was made.

## Install it properly

To use DEGexplorer regularly, keep a copy on your computer. Run this in a terminal:

```sh
git clone https://github.com/Kaisarimam/DEGexplorer.git
cd DEGexplorer
Rscript install_dependencies.R --all
```

If you don't use git, choose **Code > Download ZIP** at the top of this page and unzip it.

The last command installs everything, including the Bioconductor packages for differential expression, transcript analysis and enrichment. It can take a while the first time. Leave out `--all` if you only want to explore results you already have.

To start the app, open R in the `DEGexplorer` folder and run:

```r
shiny::runApp()
```

R 4.2 or newer is recommended. Version 1.4.0 was tested with R 4.6.2 and Bioconductor 3.23, and `renv.lock` lists the exact package versions. To install those same versions, run `renv::restore(lockfile = "renv.lock")`.

If a package for one of the analysis methods is missing, the **Analysis** tab shows the command that installs it.

## Your first analysis

### If you have raw counts

1. Open the **Analysis** tab and upload your count matrix (genes in rows, samples in columns). `salmon.merged.gene_counts.tsv`, `rsem.merged.gene_counts.tsv` and featureCounts output all work.
2. Describe your samples in the table: condition, donor, batch, or whatever applies. You don't need a sample sheet file.
3. Choose your question (compare groups, interaction or time course), the variable to compare and any covariates, then add your comparisons. The app checks the design and tells you if something can't be estimated.
4. Choose a method and press **Run analysis**. The results appear in the other tabs.
5. Look at the quality control plots at the bottom of the page before you interpret anything.

<img src="man/figures/app_analysis.png" width="70%" alt="Analysis tab with the results of a time course, downloads and expression profiles">

### If you already have results

1. Open the **Data** tab and upload your results table. The app finds the gene, fold change and p-value columns. If it gets one wrong, you can set it under **Column mapping**.
2. Add the raw counts and a sample sheet if you have them. PCA, heatmaps, scatter plots and the gene explorer need the counts.
3. Press **Load uploaded files**, then set your cutoffs in the sidebar. They apply to every tab.

## Which method should I use?

| Your question | Analysis setting | Methods |
|---|---|---|
| Which genes changed? | Gene expression (DGE) | DESeq2, limma-voom, edgeR, EBSeq |
| Which transcripts changed? | Transcript expression (DTE) | DESeq2, limma-voom, edgeR, EBSeq |
| Does the effect differ between two groups, such as wild type and knockout? | DGE or DTE, question *interaction* | DESeq2, limma-voom, edgeR |
| Does expression change over time, and does the pattern differ between groups? | DGE or DTE, question *time course* | DESeq2, limma-voom, edgeR |
| Did a gene switch between its transcripts? | Transcript usage (DTU) | edgeR diffSplice, limma diffSplice, DEXSeq, DRIMSeq, satuRn |

If you have no preference, press **Use recommended settings**. It picks DESeq2 for genes and transcripts, and edgeR diffSplice for transcript usage. EBSeq compares two groups and can't take covariates, so don't choose it for a paired design.

The [user guide](docs/user-guide.md#running-a-differential-expression-analysis) explains how each method is set up and which paper the settings come from.

## Which organisms?

Differential expression, clustering and the plots work for any organism. The enrichment methods also take your own gene sets as a GMT file. GO and KEGG enrichment are ready for 13: human, mouse, rat, zebrafish, chicken, pig, cow, dog, rhesus macaque, fruit fly, *C. elegans*, yeast and *Arabidopsis*. For another organism, choose **Other** and give the name of its Bioconductor annotation package.

## Enrichment figures

The **Enrichment gallery** tab draws GO and KEGG results as finished figures. It works from an enrichment run in the app or from tables you import, including clusterProfiler, DAVID and g:Profiler exports.

<p>
<img src="man/figures/gallery_go3_v.png" width="49%" alt="GO enrichment bar plot of biological process, cellular component and molecular function">
<img src="man/figures/gallery_sankey.png" width="49%" alt="Sankey and dot plot linking genes to enriched GO terms">
<img src="man/figures/gallery_cnet.png" width="49%" alt="Circular gene-concept network coloured by fold change">
<img src="man/figures/gallery_emap.png" width="49%" alt="Enrichment map of overlapping GO terms">
</p>

The [user guide](docs/user-guide.md#enrichment-gallery) shows all ten figure types.

## Before you interpret your results

- The sign of a fold change depends on the reference group. Check which group is the reference before you call a gene up or down.
- If you load a table that contains only significant genes, also load the unfiltered table. Enrichment has to compare your genes with every gene that was tested.
- GTF downloads, live gene lookups, STRING and KEGG need an internet connection. Most other gene set databases need it once and are then kept on your computer.
- Over-representation analysis compares your genes with the genes that were tested. If you change the background, say so in your methods section.
- If the app stops with an "invalid input" or "unable to translate" message, R isn't using UTF-8. Run `Sys.setlocale("LC_ALL", "en_US.UTF-8")` and start it again.

## Help and documentation

To put the app on a server for your group, see [deploy/README.md](deploy/README.md).

The [user guide](docs/user-guide.md) covers every tab, file format and setting. [NEWS.md](NEWS.md) lists what changed in each release.

If something breaks or isn't clear, please [open an issue](https://github.com/Kaisarimam/DEGexplorer/issues). Say what you clicked, copy the error message, and attach the run record if you have one.

## How to cite

If DEGexplorer helped with your work, please cite it:

> Imam, M. K. (2026). *DEGexplorer: an interactive workbench for RNA-seq differential expression, transcript expression and transcript usage* (version 1.3.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25720118

That DOI is for version 1.3.0. To cite the software in general, use [10.5281/zenodo.24370298](https://doi.org/10.5281/zenodo.24370298), which always leads to the latest version. The **Cite this repository** button on GitHub gives the same reference in APA and BibTeX.

Please also cite the methods and databases behind your results, such as DESeq2, clusterProfiler or MSigDB. They are listed in the [user guide](docs/user-guide.md#what-to-cite) and, with DOIs, in the **Help** tab.

## Author and licence

DEGexplorer was written by Md Kaisar Imam ([ORCID 0009-0002-2543-5513](https://orcid.org/0009-0002-2543-5513)) at the CSIR-Institute of Genomics and Integrative Biology, New Delhi.

The code is released under the [MIT licence](LICENSE). The example studies and the Gene Ontology data included with it have their own terms, listed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). No other gene set database is included. The app fetches them when you use them, under their own terms: [KEGG](https://www.kegg.jp/kegg/legal.html) is free for academic use, [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) is mostly under CC BY 4.0 with extra terms for its KEGG and BioCarta sets, the Enrichr libraries are free for non-profit use, and STRING is under CC BY 4.0.
