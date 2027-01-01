# =============================================================================
# examples.R -- the public studies that come with the app, in data/example_studies/.
# Its README.md says where they come from, under which licences, and what was done
# to them. The scripts are data-raw/make_example_studies.R and make_example_de_tables.R.
#
#   macrophages  human macrophages, IFN-gamma and Salmonella, 5 donors (Alasoo et al. 2018)
#   spike-ins    RNA of known concentration in two cell lines (Dong et al. 2023)
#   mouse        mammary gland, 2 cell types x 3 stages (Fu et al. 2015)
# =============================================================================

#' Examples of the Data tab: a results table with its counts and sample sheet.
EXAMPLE_DATASETS <- c(
  "Macrophages, IFN-gamma vs naive (DESeq2)" = "deseq2",
  "The same comparison from limma" = "limma_annotated",
  "limma, without gene symbols" = "limma_results",
  "limma, only the significant genes" = "limma_filtered",
  "Mouse mammary gland, lactating vs pregnant (edgeR)" = "mouse_edger")

#' Examples of the Analysis tab: raw counts with a filled-in design.
DESIGN_EXAMPLES <- list(
  "Gene expression" = c(
    "Macrophages: IFN-gamma vs naive, 5 donors" = "paired",
    "Macrophages: IFN-gamma \u00d7 Salmonella (interaction)" = "macrophage_2x2",
    "Mouse mammary gland: 2 cell types \u00d7 3 stages" = "mouse"),
  "Transcripts" = c(
    "Macrophages: transcript expression (DTE)" = "macrophage_dte",
    "Macrophages: transcript usage (DTU)" = "macrophage_dtu",
    "Spike-ins with known answers (DTE)" = "spikein_dte",
    "Spike-ins with known answers (DTU)" = "spikein_dtu"),
  "Simulated" = c(
    "Interaction: 2 genotypes \u00d7 2 treatments" = "interaction",
    "Time course: 2 groups \u00d7 5 time points" = "timecourse"))

example_study_file <- function(f) app_file("data", "example_studies", f)
.example_sheet <- function(f, columns) {
  s <- utils::read.csv(example_study_file(f), colClasses = "character")
  s[, c("sample", columns), drop = FALSE]
}

# ---- Data tab ---------------------------------------------------------------------------

#' One example of the Data tab.
#' @return list(de = the table as read, file, ann, universe, counts, counts_ann, lengths, norm, meta,
#'   organism, groups = c(reference, target), label, extra = what else was loaded)
example_results <- function(which = "deseq2") {
  if (identical(which, "mouse_edger")) {
    cnt <- read_matrix_auto(example_study_file("mouse_gene_counts.tsv.gz"))
    meta <- .example_sheet("mouse_samples.csv", c("group", "cell_type", "stage"))
    names(meta)[2] <- "condition"
    f <- "mouse_luminal_lactating_vs_pregnant_edgeR.tsv.gz"
    return(list(de = read_table_auto(example_study_file(f)), file = f, counts = cnt$matrix, counts_ann = cnt$annotation, lengths = cnt$lengths,
                meta = meta, organism = "mouse", groups = c("luminal_pregnant", "luminal_lactating"),
                label = "mouse mammary gland (GSE60450), luminal cells, lactating vs pregnant, edgeR",
                extra = "the counts of all 12 samples, gene lengths and the sample sheet"))
  }
  limma <- startsWith(which, "limma")
  f <- if (limma) "macrophage_IFNg_vs_naive_limma.tsv.gz" else "macrophage_IFNg_vs_naive_DESeq2.tsv.gz"
  de <- read_table_auto(example_study_file(f)); ann <- universe <- NULL
  if (which %in% c("limma_results", "limma_filtered")) {       # the same table as other scripts would write it
    ann <- read_gene_annotation(example_study_file(f))
    de <- de[, c("gene_id", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
    if (which == "limma_filtered") { universe <- de$gene_id; de <- de[de$adj.P.Val <= 0.05 & abs(de$logFC) >= 1, ]; rownames(de) <- NULL }
    f <- if (which == "limma_filtered") "limma_significant.tsv" else "limma_results.tsv"
  }
  meta <- .example_sheet("macrophage_samples.csv", c("condition", "donor"))
  meta <- meta[meta$condition %in% c("naive", "IFNg"), ]; rownames(meta) <- NULL
  cnt <- read_matrix_auto(example_study_file("macrophage_gene_counts.tsv.gz"))
  list(de = de, file = f, ann = ann, universe = universe, counts = cnt$matrix[, meta$sample], counts_ann = cnt$annotation,
       lengths = read_matrix_auto(example_study_file("macrophage_gene_lengths.tsv.gz"))$matrix[, meta$sample],
       norm = read_matrix_auto(example_study_file("macrophage_IFNg_vs_naive_vst.tsv.gz"))$matrix, meta = meta,
       organism = "human", groups = c("naive", "IFNg"),
       label = paste0("human macrophages (PRJEB18997), IFN-gamma vs naive, 5 donors, ", switch(which, deseq2 = "DESeq2", limma_annotated = "limma",
                      limma_results = "limma without gene symbols", limma_filtered = "limma, significant genes only")),
       extra = "Salmon counts, gene lengths, a VST matrix and the sample sheet")
}

# ---- Analysis tab -------------------------------------------------------------------------

#' Salmon counts of the macrophage transcripts in the form read_quant_dirs() returns.
example_transcripts <- function() {
  rd <- function(f) as.data.frame(readr::read_tsv(example_study_file(f), progress = FALSE, show_col_types = FALSE))
  x <- rd("macrophage_transcript_counts.tsv.gz"); l <- rd("macrophage_transcript_lengths.tsv.gz")
  info <- c("transcript_id", "gene_id", "gene_name", "transcript_name", "transcript_biotype")
  m <- as.matrix(x[, setdiff(names(x), c(info, "overdispersion"))]); rownames(m) <- x$transcript_id
  len <- as.matrix(l[match(x$transcript_id, l$transcript_id), colnames(m)]); rownames(len) <- x$transcript_id
  rate <- m / len                                      # TPM within these transcripts
  list(counts = m, lengths = len, abundance = t(t(rate) / colSums(rate)) * 1e6, overdispersion = stats::setNames(x$overdispersion, x$transcript_id),
       tx2gene = x[, info], tool = "salmon", n_samples = ncol(m), note = NULL)
}

#' One example of the Analysis tab.
#' @return list(level, label, sheet, main, contrasts, covariates, and counts + annotation + lengths for genes,
#'   quant for transcripts with quantifications, counts + tx2gene + truth for the spike-ins; spec and
#'   design = the pending selections of an interaction or time course)
design_example <- function(kind) {
  pairs <- function(v, target, ref) data.frame(id = contrast_id(v, target, ref), variable = v, reference = ref, target = target, stringsAsFactors = FALSE)
  simulated <- kind %in% c("interaction", "timecourse")
  if (simulated) {
    x <- simulate_design_example(kind)
    inter <- kind == "interaction"
    sp <- if (inter) list(type = kind, main = "treatment", modifier = "genotype") else list(type = kind, main = "group", time = "time", df = 3)
    return(list(level = "gene", label = sprintf("simulated %s example", if (inter) "interaction" else "time-course"), counts = x$counts, sheet = x$sheet,
                design = if (inter) sp else list(type = kind, time = "time", group = "group", df = 3),
                contrasts = if (inter) rbind(model_contrast("interaction", sp, "drug", "control", "KO", "WT"), model_contrast("within", sp, "drug", "control", "WT"),
                                             model_contrast("within", sp, "drug", "control", "KO"))
                            else rbind(model_contrast("profile", sp, "treated", "control"), model_contrast("any", sp, "treated", "control"),
                                       model_contrast("time", sp, level = "control"), model_contrast("time", sp, level = "treated")),
                note = "Simulated example loaded with its design. Gene names say what was planted, for example KOonly_001. Press Run analysis."))
  }
  if (kind %in% c("paired", "macrophage_2x2")) {
    two <- kind == "macrophage_2x2"
    cnt <- read_matrix_auto(example_study_file("macrophage_gene_counts.tsv.gz"))
    len <- read_matrix_auto(example_study_file("macrophage_gene_lengths.tsv.gz"))$matrix
    sheet <- .example_sheet("macrophage_samples.csv", c("condition", "donor", "ifng", "salmonella"))
    sheet <- if (two) sheet[c("sample", "donor", "ifng", "salmonella")] else sheet[sheet$condition %in% c("naive", "IFNg"), c("sample", "condition", "donor")]
    out <- list(level = "gene", organism = "human", counts = cnt$matrix[, sheet$sample], annotation = cnt$annotation, lengths = len[, sheet$sample], sheet = sheet,
                covariates = "donor", label = sprintf("Human macrophages (PRJEB18997, Salmon), %s, 5 donors", if (two) "IFN-gamma and Salmonella" else "IFN-gamma vs naive"))
    if (!two) return(c(out, list(main = "condition", contrasts = pairs("condition", "IFNg", "naive"))))
    sp <- list(type = "interaction", main = "salmonella", modifier = "ifng")
    return(c(out, list(design = sp, contrasts = rbind(
      model_contrast("interaction", sp, "infected", "uninfected", "primed", "unprimed"), model_contrast("within", sp, "infected", "uninfected", "unprimed"),
      model_contrast("within", sp, "infected", "uninfected", "primed")),
      note = "Loaded with its design: does IFN-gamma (primed) change the response to Salmonella? Press Run analysis.")))
  }
  if (kind == "mouse") {
    cnt <- read_matrix_auto(example_study_file("mouse_gene_counts.tsv.gz"))
    return(list(level = "gene", organism = "mouse", counts = cnt$matrix, annotation = cnt$annotation, lengths = cnt$lengths,
                sheet = .example_sheet("mouse_samples.csv", c("group", "cell_type", "stage")), main = "group",
                contrasts = rbind(pairs("group", "luminal_lactating", "luminal_pregnant"), pairs("group", "basal_lactating", "basal_pregnant")),
                label = "Mouse mammary gland (GSE60450), luminal and basal cells, 3 stages, 2 mice each"))
  }
  level <- if (endsWith(kind, "_dtu")) "dtu" else "transcript"
  if (startsWith(kind, "macrophage")) {
    sheet <- .example_sheet("macrophage_samples.csv", c("condition", "donor"))
    return(list(level = level, organism = "human", quant = example_transcripts(), sheet = sheet, main = "condition", covariates = "donor",
                contrasts = pairs("condition", "IFNg", "naive"), label = "Human macrophages (PRJEB18997, Salmon), IFN-gamma vs naive, 5 donors, 2,000 genes",
                note = "These are the transcripts of 2,000 genes with many reads, so the adjusted p-values hold for these genes, not for the whole transcriptome."))
  }
  if (startsWith(kind, "spikein")) {
    x <- utils::read.delim(example_study_file("spikein_transcript_counts.tsv"), check.names = FALSE)
    m <- as.matrix(x[, -(1:2)]); rownames(m) <- x$transcript_id
    truth <- utils::read.delim(example_study_file("spikein_truth.tsv")); i <- match(x$transcript_id, truth$transcript_id)
    true <- if (level == "dtu") sprintf("%+.0f%%", 100 * (truth$true_share_HCC827 - truth$true_share_H1975)[i]) else sprintf("%+.1f", truth$true_log2FC_transcript[i])
    return(list(level = level, counts = m, sheet = .example_sheet("spikein_samples.csv", "cell_line"), main = "cell_line",
                contrasts = pairs("cell_line", "HCC827", "H1975"), label = "RNA spike-ins (sequins) in two cell lines (GSE172421, Salmon)",
                tx2gene = data.frame(transcript_id = x$transcript_id, gene_id = x$gene_id, gene_name = x$gene_id, stringsAsFactors = FALSE,
                                     transcript_name = sprintf("%s (true %s)", x$transcript_id, sub("^[+-]0(\\.0)?(%?)$", "0\\2", true)), transcript_biotype = "spike-in"),
                truth = truth, note = paste("The two cell lines got the same spike-in RNAs in known but different amounts. The number behind each name is the true",
                  if (level == "dtu") "change of the transcript's share of its gene, in percentage points." else "log2 fold change.",
                  "After the run, the results say how many of the true differences were found.")))
  }
  stop("Unknown example: ", kind)
}

#' Compare a run on the spike-ins with their known concentrations.
#' @param fdr cut-off for the adjusted p-value
#' @return one sentence, or NULL when the run is not about transcripts
spikein_check <- function(res, truth, fdr = 0.05) {
  if (is.null(truth) || !isTRUE(res$level %in% c("transcript", "dtu"))) return(NULL)
  d <- res$results[[1]]
  if (res$level == "dtu") {
    d <- d[!is.na(d$gene_padj), ]; d <- d[!duplicated(d$parent_gene_id), ]; id <- d$parent_gene_id; called <- d$gene_padj <= fdr
    moved <- tapply(abs(truth$true_share_HCC827 - truth$true_share_H1975), truth$gene_id, max) > 0.001; real <- unname(moved[id])
    what <- c("genes", "whose isoform shares differ", "whose shares are equal")
  } else {
    d <- d[!is.na(d$padj), ]; id <- d$gene_id; called <- d$padj <= fdr
    real <- abs(truth$true_log2FC_transcript[match(id, truth$transcript_id)]) > 0.001
    what <- c("transcripts", "whose amounts differ", "whose amounts are equal")
  }
  ok <- !is.na(real); if (!any(ok)) return(NULL)
  sprintf("Known answers: %d of the %d tested spike-in %s %s are significant (adjusted p \u2264 %g), and so are %d of the %d %s. The true values are in data/example_studies/spikein_truth.tsv.",
          sum(called & real & ok), sum(real & ok), what[1], what[2], fdr, sum(called & !real & ok), sum(!real & ok), what[3])
}
