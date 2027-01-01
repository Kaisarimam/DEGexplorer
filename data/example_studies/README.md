# Public example studies

The examples of the Data and Analysis tabs come from three published studies. Everything here can be used and passed on under the terms listed for each study. Please cite the study when you show its data.

| Study | Shows | Files |
|---|---|---|
| Human macrophages with IFN-gamma and *Salmonella* | Gene expression in pairs, an interaction, transcript expression and transcript usage | `macrophage_*` |
| RNA spike-ins of known concentration in two cell lines | How many true differences in transcript expression and usage are found | `spikein_*` |
| Mouse mammary gland | A second organism, Entrez gene IDs, six groups | `mouse_*` |

The scripts are in the folder `data-raw`: `make_example_studies.R` builds the count tables from the original files, `make_example_de_tables.R` the tables of results.

## Human macrophages

Alasoo K, Rodrigues J, Mukhopadhyay S, et al. Shared genetic effects on chromatin and gene expression indicate a role for enhancer priming in immune response. *Nature Genetics* 2018;50:424-431. [doi:10.1038/s41588-018-0046-7](https://doi.org/10.1038/s41588-018-0046-7). Reads: European Nucleotide Archive, [PRJEB18997](https://www.ebi.ac.uk/ena/browser/view/PRJEB18997).

Macrophages were made from induced pluripotent stem cells of several donors. Each donor's cells were left untreated (naive), treated with IFN-gamma, infected with *Salmonella* Typhimurium SL1344, or both. Michael Love quantified the public reads of six donors with Salmon 0.12.0 and GENCODE 29, with 20 Gibbs samples each ([doi:10.5281/zenodo.22982581](https://doi.org/10.5281/zenodo.22982581)).

What was done for DEGexplorer:

- Donor qaqx was left out. Supplementary Table 1 of the study marks its RNA data as not included, and its samples agree least with the others. Five donors remain: diku, eiwy, fikt, ieki and podx.
- For the gene files, the transcript counts were added up to genes, and gene lengths are the average transcript lengths of each sample, as in tximport. Genes with fewer than 10 reads in all 20 samples together were left out, which keeps 27,828 genes. Counts are rounded to two decimals, lengths to one.
- The transcript files hold only the naive and IFN-gamma samples and 2,000 genes, to keep them small. The genes are those with the most reads among the genes with at least two transcripts of 10 reads in 3 samples. They were chosen on the sum of all samples, without looking at the condition. All their 21,943 transcripts with at least one read are kept, with 62% of all reads. The overdispersion was estimated from the Gibbs samples on all transcripts. Adjusted p-values hold for these genes, not for the whole transcriptome.

| File | Content |
|---|---|
| `macrophage_samples.csv` | The 20 samples: donor, condition, its two factors (IFN-gamma: primed or unprimed; *Salmonella*: infected or uninfected), BioSample accession and cell line |
| `macrophage_gene_counts.tsv.gz`, `macrophage_gene_lengths.tsv.gz` | Gene counts and gene lengths, 5 donors × 4 conditions |
| `macrophage_transcript_counts.tsv.gz`, `macrophage_transcript_lengths.tsv.gz` | Transcript counts with gene, name, biotype and overdispersion, and effective lengths, 5 donors × 2 conditions |
| `macrophage_IFNg_vs_naive_DESeq2.tsv.gz` | DESeq2, IFN-gamma against naive with the donor in the model: Wald test, fold changes shrunken with ashr, gene-length offsets. Genes with 10 reads in at least one sample |
| `macrophage_IFNg_vs_naive_limma.tsv.gz` | limma-voom, the same comparison and model |
| `macrophage_IFNg_vs_naive_vst.tsv.gz` | Variance-stabilised values of the same ten samples |

## Spike-ins with known answers

Dong X, Du MRM, Gouil Q, et al. Benchmarking long-read RNA-sequencing analysis tools using in silico mixtures. *Nature Methods* 2023;20:1810-1821. [doi:10.1038/s41592-023-02026-3](https://doi.org/10.1038/s41592-023-02026-3). Reads: Gene Expression Omnibus, [GSE172421](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172421). The spike-ins (sequins) are described by Hardwick SA, et al. *Nature Methods* 2016;13:792-798, [doi:10.1038/nmeth.3958](https://doi.org/10.1038/nmeth.3958).

The lung cancer cell lines NCI-H1975 and HCC827 were sequenced in triplicate. H1975 got spike-in mix A, HCC827 mix B. Both mixes hold the same 160 artificial transcripts of 76 artificial genes, in different known amounts. So the right answer of every test is known.

- `spikein_transcript_counts.tsv`: the authors' Salmon counts of the spike-ins in the six Illumina samples ([LongReadBenchmark](https://github.com/XueyiDong/LongReadBenchmark), file `illumina/counts4DTU.tsv`). The human transcripts were left out.
- `spikein_samples.csv`: the six samples.
- `spikein_truth.tsv`: for each transcript, the true log2 fold change (HCC827 against H1975) of the transcript and of its gene, and its true share of the gene in each cell line. Calculated from the published concentrations.

In the app, the true value stands behind each spike-in's name, and the results say how many true differences were found.

## Mouse mammary gland

Fu NY, Rios AC, Pal B, et al. EGF-mediated induction of Mcl-1 at the switch to lactation is essential for alveolar cell survival. *Nature Cell Biology* 2015;17:365-375. [doi:10.1038/ncb3117](https://doi.org/10.1038/ncb3117). Counts: Gene Expression Omnibus, [GSE60450](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60450).

Luminal and basal cells were sorted from the mammary glands of virgin, 18.5 day pregnant and 2 day lactating mice, two mice per stage.

- `mouse_gene_counts.tsv.gz`: the authors' gene counts with Entrez gene IDs and gene lengths. The samples were renamed by cell type and stage, and genes with fewer than 10 reads in all 12 samples together were left out, which keeps 18,418 genes. The current gene symbols come from NCBI Gene (through MyGene.info, 1 January 2027).
- `mouse_samples.csv`: the 12 samples with their GEO accessions.
- `mouse_luminal_lactating_vs_pregnant_edgeR.tsv.gz`: edgeR's quasi-likelihood test of luminal cells in lactation against pregnancy, in a model with all six groups.

## Terms

See [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md).
