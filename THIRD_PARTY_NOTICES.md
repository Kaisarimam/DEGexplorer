# Third-party data in DEGexplorer

The MIT licence in [LICENSE](LICENSE) covers the code of DEGexplorer. The repository also holds data made by others. This page names them, their terms, and what was changed. How each file was made is described in [data/example_studies/README.md](data/example_studies/README.md).

## Macrophage study (`data/example_studies/macrophage_*`)

- Study: Alasoo et al. 2018, [doi:10.1038/s41588-018-0046-7](https://doi.org/10.1038/s41588-018-0046-7). Reads: ENA PRJEB18997. All five cell lines used here are marked as open access by the authors.
- Quantification: *macrophage: with-inf-reps* by Michael Love, Hervé Pagès, Lori Kern and jwokaty, [doi:10.5281/zenodo.22982581](https://doi.org/10.5281/zenodo.22982581), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) on Zenodo. The same files are part of the Bioconductor package [macrophage](https://bioconductor.org/packages/macrophage/), whose description names GPL (>= 2).
- Changed: samples selected and renamed, transcripts added up to genes, a part of the transcripts selected, numbers rounded, and results calculated from the counts.
- Gene names, positions and biotypes: GENCODE release 29, [doi:10.1093/nar/gky955](https://doi.org/10.1093/nar/gky955). GENCODE offers its data with [open access](https://www.gencodegenes.org/pages/data_access.html).

The enrichment tables in `data/example_enrichment/` and the figures of the README, the user guide and the web page were made from these data too.

## Spike-in study (`data/example_studies/spikein_*`)

- Study: Dong et al. 2023, [doi:10.1038/s41592-023-02026-3](https://doi.org/10.1038/s41592-023-02026-3). Reads: GEO GSE172421. Spike-in design: Hardwick et al. 2016, [doi:10.1038/nmeth.3958](https://doi.org/10.1038/nmeth.3958).
- The counts are from the repository [XueyiDong/LongReadBenchmark](https://github.com/XueyiDong/LongReadBenchmark), under this licence:

> MIT License
>
> Copyright (c) 2024 Xueyi Dong
>
> Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

- Changed: spike-ins and six samples selected, samples renamed. The true fold changes and shares were calculated from the published concentrations.

## Mouse study (`data/example_studies/mouse_*`)

- Study: Fu et al. 2015, [doi:10.1038/ncb3117](https://doi.org/10.1038/ncb3117). Counts: GEO GSE60450. NCBI places no restrictions on the use or distribution of GEO data, and notes that submitters may hold rights in theirs ([GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)).
- Changed: samples renamed, genes with hardly any reads left out, gene symbols added from NCBI Gene, and results calculated from the counts.

## Gene Ontology (`data/go_release/`, `data/example_enrichment/`)

- Gene Ontology Consortium, release 2026-07-26, and the human GO annotation (UniProt-GOA), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [data/go_release/VERSION.txt](data/go_release/VERSION.txt).
- Changed: identifiers converted to gene symbols, obsolete terms and negated annotations removed, annotations passed on to the parent terms.

## Not included

Gene sets of other databases (MSigDB, Reactome, WikiPathways, KEGG and others) are downloaded when you choose them and keep their own terms. KEGG data are not part of this repository.
