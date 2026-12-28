# =============================================================================
# utils_io.R -- gene annotation (GTF, GFF3, id-symbol tables), sample sheets and
# writing of tables. Results tables and count matrices are read by input_formats.R.
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' The level most likely to be the reference: a control-like name when there is one.
default_reference <- function(lv) {
  k <- tolower(gsub("[^A-Za-z0-9]", "", lv))
  hit <- c(which(k %in% c("control", "ctrl", "ctl", "wt", "wildtype", "untreated", "vehicle", "dmso", "mock", "nt", "ntc", "scramble",
                          "scrambled", "shctrl", "sicontrol", "sham", "normal", "healthy", "baseline", "unstimulated", "parental")),
           grep("^(control|ctrl|wildtype|untreated|vehicle|mock|dmso)|(control|ctrl)$", k))
  if (length(hit)) lv[hit[1]] else lv[1]
}

#' Sort labels so that numbers inside them follow their value ("t2" before "t12").
natural_sort <- function(x) {
  x <- as.character(x)
  pieces <- gregexpr("[0-9]+", x)
  key <- x
  regmatches(key, pieces) <- lapply(regmatches(x, pieces), function(p) formatC(as.numeric(p), width = 12, format = "f", digits = 0, flag = "0"))
  x[order(tolower(key), x)]
}

#' The bundled example datasets offered on the Data tab.
EXAMPLE_DATASETS <- c(
  "DESeq2, all genes with symbols"            = "deseq2",
  "limma, all genes with symbols"             = "limma_annotated",
  "limma, all genes without symbols"          = "limma_results",
  "limma, only the significant genes"         = "limma_filtered"
)

# ---- GTF / GFF annotation ---------------------------------------------------

#' Open a text file, transparently handling gzip.
.open_text_conn <- function(path) {
  magic <- tryCatch(readBin(path, "raw", 2L), error = function(e) raw(0))
  if (length(magic) == 2L && magic[1] == as.raw(0x1f) && magic[2] == as.raw(0x8b)) {
    gzfile(path, "rt")
  } else file(path, "rt")
}

#' First non-comment, non-empty line of a file.
.first_data_line <- function(path, max_scan = 200L) {
  con <- .open_text_conn(path); on.exit(close(con), add = TRUE)
  for (i in seq_len(max_scan)) {
    ln <- readLines(con, n = 1L, warn = FALSE)
    if (!length(ln)) return(NA_character_)
    if (nzchar(trimws(ln)) && !startsWith(ln, "#")) return(ln)
  }
  NA_character_
}

#' Is this a GTF / GFF annotation rather than a delimited table?
#'
#' Decided from the content, because Shiny stores uploads under a temporary
#' name and the original extension cannot be relied on.
is_gtf_file <- function(path, filename = NULL) {
  nm <- tolower(basename(filename %||% path))
  if (grepl("\\.(gtf|gff|gff3)(\\.gz|\\.bgz)?$", nm)) return(TRUE)
  ln <- .first_data_line(path)
  if (is.na(ln)) return(FALSE)
  f <- strsplit(ln, "\t", fixed = TRUE)[[1]]
  length(f) == 9L && grepl('gene_id |gene_id=|ID=|gene_name |gene=', f[9])
}

#' GFF3 writes attributes as key=value, GTF as key "value".
.is_gff3 <- function(attrs) {
  s <- utils::head(attrs[nzchar(attrs)], 50)
  if (!length(s)) return(FALSE)
  mean(grepl("^[^;=\\s]+=", trimws(s))) > 0.5
}

#' Which attribute keys does this file actually carry?
.gtf_attr_keys <- function(attrs, gff3, n_sample = 500L) {
  toks <- unlist(strsplit(utils::head(attrs, n_sample), ";", fixed = TRUE))
  toks <- trimws(toks); toks <- toks[nzchar(toks)]
  keys <- if (gff3) sub("=.*$", "", toks) else sub("[ \t].*$", "", toks)
  keys <- keys[grepl("^[A-Za-z_][A-Za-z0-9_.:-]*$", keys)]
  names(sort(table(keys), decreasing = TRUE))
}

#' Pull one attribute out of a GTF / GFF attribute column.
#' Uses a single perl regexpr pass with a capture group, which stays fast
#' across the ~60,000 gene rows of a human annotation.
.gtf_attr <- function(attrs, key, gff3) {
  pat <- if (gff3) paste0("(?:^|;)[ \t]*", key, "=([^;]*)")
         else      paste0("(?:^|;)[ \t]*", key, "[ \t]+\"?([^\";]*)\"?")
  m <- regexpr(pat, attrs, perl = TRUE)
  out <- rep(NA_character_, length(attrs))
  hit <- m > 0L
  if (any(hit)) {
    cs <- attr(m, "capture.start")[hit, 1L]
    cl <- attr(m, "capture.length")[hit, 1L]
    out[hit] <- trimws(substring(attrs[hit], cs, cs + cl - 1L))
  }
  out[!is.na(out) & !nzchar(out)] <- NA_character_
  # GFF3 percent-encodes reserved characters, and "ID=gene:ENSG..." is common.
  if (gff3 && any(hit)) {
    out[hit] <- sub("^(gene|transcript):", "", out[hit])
    if (any(grepl("%", out[hit], fixed = TRUE)))
      out[hit] <- utils::URLdecode(out[hit])
  }
  out
}

#' Read gene-level annotation straight out of a GTF or GFF3.
#'
#' Removes the need for a separate id/symbol table: with the annotation that the
#' aligner used, every gene id, symbol, biotype and locus comes from one file.
#'
#' Only "gene" rows are kept (falling back to "transcript" rows, deduplicated,
#' for annotations that have none), and the file is streamed in chunks so a
#' full human GTF never has to sit in memory at once.
#'
#' @param max_extra how many additional attribute columns beyond the known set
#'   to carry through.
read_gtf_annotation <- function(path, max_extra = 10L) {
  cols <- readr::cols_only(
    X1 = readr::col_character(), X3 = readr::col_character(),
    X4 = readr::col_double(),    X5 = readr::col_double(),
    X7 = readr::col_character(), X9 = readr::col_character())

  grab <- function(types) {
    cb <- readr::DataFrameCallback$new(function(x, pos) {
      if (!nrow(x)) return(x[0, , drop = FALSE])
      x[!is.na(x$X3) & x$X3 %in% types, , drop = FALSE]
    })
    suppressWarnings(readr::read_tsv_chunked(
      path, cb, chunk_size = 2e5, col_names = FALSE, col_types = cols,
      comment = "#", progress = FALSE))
  }

  df <- grab(c("gene", "transcript"))
  if (is.null(df) || !nrow(df)) df <- grab("exon")
  if (is.null(df) || !nrow(df)) {
    stop("No gene, transcript or exon records found in ", basename(path),
         " -- is this really a GTF/GFF file?")
  }
  if (any(df$X3 == "gene")) df <- df[df$X3 == "gene", , drop = FALSE]

  attrs <- df$X9
  gff3  <- .is_gff3(attrs)
  keys  <- .gtf_attr_keys(attrs, gff3)

  id_key <- intersect(c("gene_id", "geneID", "ID", "gene"), keys)[1]
  if (is.na(id_key)) stop("No gene_id attribute found in ", basename(path), ".")
  gene_id <- .gtf_attr(attrs, id_key, gff3)

  name_keys <- intersect(c("gene_name", "gene", "Name", "gene_symbol", "symbol"), keys)
  name_keys <- setdiff(name_keys, id_key)
  gene_name <- rep(NA_character_, length(gene_id))
  for (k in name_keys) {
    todo <- is.na(gene_name)
    if (!any(todo)) break
    gene_name[todo] <- .gtf_attr(attrs[todo], k, gff3)
  }

  out <- data.frame(gene_id = gene_id, gene_name = gene_name,
                    chromosome = df$X1, start = df$X4, end = df$X5,
                    strand = df$X7, stringsAsFactors = FALSE)

  known <- c("gene_biotype", "gene_type", "biotype", "gene_version",
             "gene_source", "level", "hgnc_id", "havana_gene", "tag")
  extra <- c(intersect(known, keys),
             utils::head(setdiff(keys, c(known, id_key, name_keys,
                                         "transcript_id", "transcript_name",
                                         "transcript_version", "exon_id",
                                         "exon_number", "Parent", "ID", "Name")),
                         max_extra))
  for (k in unique(extra)) {
    v <- .gtf_attr(attrs, k, gff3)
    if (any(!is.na(v))) out[[k]] <- v
  }

  out <- out[!is.na(out$gene_id) & nzchar(out$gene_id), , drop = FALSE]
  out <- out[!duplicated(out$gene_id), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "source") <- if (gff3) "GFF3" else "GTF"
  attr(out, "n_symbols") <- sum(!is.na(out$gene_name))
  out
}

# ---- gene annotation --------------------------------------------------------

#' Read a gene annotation table and reduce it to the columns worth carrying.
#'
#' Accepts anything with a gene id column plus a symbol column: a two-column
#' id/symbol map, a BioMart export, an annotated results table of a pipeline,
#' or a GTF-derived table.
read_gene_annotation <- function(path, filename = NULL) {
  if (is_gtf_file(path, filename)) return(read_gtf_annotation(path))
  df  <- read_table_auto(path)
  map <- detect_de_columns(df)
  if (is.na(map$gene_id)) {
    stop("No gene id column found in ", basename(path), ".")
  }
  if (is.na(map$gene_name)) {
    stop("No gene symbol column (gene_name / symbol) found in ", basename(path),
         ". Columns present: ", paste(utils::head(colnames(df), 15), collapse = ", "))
  }
  keep <- c(map$gene_id, map$gene_name,
            intersect(colnames(df),
                      c("gene_biotype", "biotype", "chromosome", "description",
                        "gene_version", "entrezid", "entrez_id")))
  out <- df[, unique(keep), drop = FALSE]
  colnames(out)[1:2] <- c("gene_id", "gene_name")
  out$gene_id   <- as.character(out$gene_id)
  out$gene_name <- as.character(out$gene_name)
  out <- out[!is.na(out$gene_id) & out$gene_id != "", , drop = FALSE]
  out <- out[!duplicated(out$gene_id), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Match DE gene ids against annotation ids, tolerating version suffixes.
#'
#' GENCODE writes "ENSG00000223972.5" while Ensembl and most count pipelines
#' write "ENSG00000223972"; without this, a perfectly good GTF would silently
#' match nothing.
annotation_match <- function(ids, ann_ids) {
  idx  <- match(ids, ann_ids)
  miss <- is.na(idx)
  if (any(miss)) {
    strip <- function(x) sub("\\.[0-9]+$", "", x)
    idx[miss] <- match(strip(ids[miss]), strip(ann_ids))
  }
  idx
}

#' Fill in missing gene symbols on a canonical DE table from an annotation map.
#' Existing symbols win; only blanks are filled, so an annotated results file
#' is never overwritten by a sparser map.
#'
#' @return list(data = <de with symbols>, n_filled = <int>)
apply_gene_annotation <- function(de, ann) {
  if (is.null(de) || is.null(ann) || !nrow(ann)) return(list(data = de, n_filled = 0L))
  blank <- is.na(de$gene_name) | trimws(de$gene_name) %in% c("", "NA", "-")
  idx   <- annotation_match(de$gene_id, ann$gene_id)
  hit   <- ann$gene_name[idx]
  fill  <- blank & !is.na(hit) & trimws(hit) != ""
  de$gene_name[fill] <- hit[fill]

  extra <- setdiff(colnames(ann), c("gene_id", "gene_name"))
  for (cl in extra) {
    if (!cl %in% colnames(de)) de[[cl]] <- ann[[cl]][idx]
  }
  de$display_gene <- ifelse(
    is.na(de$gene_name) | trimws(de$gene_name) %in% c("", "NA", "-"),
    de$gene_id, de$gene_name)
  list(data = de, n_filled = sum(fill))
}

#' Gene ids to use as the statistical background for enrichment.
#' Prefers an explicitly supplied unfiltered table, then a count matrix, then
#' whatever the DE table itself holds.
enrichment_universe <- function(de, universe_ids = NULL, count_ids = NULL) {
  # Transcript-level results: the background is the genes of the tested transcripts.
  if ("parent_gene_id" %in% colnames(de)) {
    u <- de$parent_gene_id
    return(unique(as.character(u[!is.na(u) & u != ""])))
  }
  u <- universe_ids
  if (is.null(u) || !length(u)) u <- count_ids
  if (is.null(u) || !length(u)) u <- de$gene_id[!is.na(de$padj)]
  unique(as.character(u[!is.na(u) & u != ""]))
}

# ---- sample metadata --------------------------------------------------------

#' Read a sample sheet. First column = sample id; a `condition`-like column is
#' located case-insensitively and renamed to `condition`.
read_sample_metadata <- function(path) {
  df <- read_table_auto(path)
  k <- .norm_key(colnames(df)); i <- match(c("sample", "sampleid", "samplename", "samples"), k); i <- i[!is.na(i)][1]
  if (!is.na(i) && i > 1) df <- df[c(i, setdiff(seq_along(df), i))]      # the sample names need not stand first
  colnames(df)[1] <- "sample"
  df$sample <- as.character(df$sample)

  keys <- .norm_key(colnames(df))
  cand <- c("condition", "group", "treatment", "sampletype", "genotype",
            "status", "class", "arm")
  hit <- NA_character_
  for (cd in cand) { i <- which(keys == cd); if (length(i)) { hit <- colnames(df)[i[1]]; break } }
  if (is.na(hit)) {
    stop("The sample sheet needs a condition/group column (tried: ",
         paste(cand, collapse = ", "), "). Columns found: ",
         paste(colnames(df), collapse = ", "))
  }
  if (hit != "condition") colnames(df)[colnames(df) == hit] <- "condition"
  df$condition <- as.character(df$condition)
  df <- df[!is.na(df$sample) & df$sample != "", , drop = FALSE]
  rownames(df) <- NULL
  df
}

#' Build a plausible sample sheet from matrix column names when the user has
#' not supplied one: everything starts in a single "ungrouped" group so the
#' app still runs, and the user can edit groups in the UI.
scaffold_metadata <- function(sample_ids) {
  data.frame(sample = sample_ids,
             condition = rep("ungrouped", length(sample_ids)),
             stringsAsFactors = FALSE)
}

# ---- writing ----------------------------------------------------------------

#' Write a matrix (with a gene id column) as CSV or TSV.
write_matrix_file <- function(mat, file, format = c("csv", "tsv"),
                              id_name = "gene_id", annotation = NULL) {
  format <- match.arg(format)
  out <- data.frame(x = rownames(mat), stringsAsFactors = FALSE, check.names = FALSE)
  colnames(out) <- id_name
  if (!is.null(annotation)) {
    gn <- annotation$gene_name[match(rownames(mat), annotation$gene_id)]
    out$gene_name <- gn
  }
  out <- cbind(out, as.data.frame(mat, check.names = FALSE))
  if (format == "csv") {
    utils::write.csv(out, file, row.names = FALSE)
  } else {
    utils::write.table(out, file, sep = "\t", row.names = FALSE, quote = FALSE)
  }
  invisible(file)
}
