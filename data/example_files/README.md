# Example files

What the output of common RNA-seq programs looks like. Compare your file with the one of your program before you load it in DEGexplorer.

All files come from one simulated experiment: 3 control and 3 treated samples, 1,000 genes with random sequences, 200 of them changed. The gene names are real, the numbers are not. The programs were run on these reads, and each file was then shortened to about 200 genes. Your own files should hold every gene.

- `results/` has tables of differential expression, one per program, always treated against control. NOISeq and ROTS report the opposite direction.
- `counts/` has count tables. The folders `htseq`, `star`, `rsem`, `salmon` and `gdc` hold one file per sample: select all six at once when you upload them.

Some files were put into the published layout by us and not written by the program: `counts/gdc/` (TCGA and other GDC projects), `counts/GTEx_style.gct` and `results/Galaxy_DESeq2.tabular`. `results/Own_table.xlsx` is an example of a table you make yourself, with a title above the header and a plain ratio as fold change. It also shows a gene name that Excel has turned into a date (SEPTIN2 became 2-Sep).
