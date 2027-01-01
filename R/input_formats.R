# =============================================================================
# input_formats.R -- reads the tables that other tools write
#
# Two kinds of file come in: a table of differential expression results, and a
# table of counts. Every program writes them a little differently, so this file
#   1. finds out how a file is laid out (separator, comment lines, missing or
#      shifted header, decimal comma, Excel),
#   2. recognises which tool wrote a results table and brings it to one set of
#      columns: gene_id, gene_name, display_gene, baseMean, log2FoldChange,
#      pvalue, padj,
#   3. reads count tables, drops their annotation columns and summary rows, and
#      joins one-file-per-sample output into one matrix.
# Everything the app changes in a file is reported in `notes`.
# The layouts were checked against files written by the tools themselves; see
# inst/example-files and tests/input_formats_test.R.
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

.norm_key <- function(x) gsub("[^a-z0-9]", "", tolower(x))
.plural <- function(n, one, many = paste0(one, "s")) sprintf("%s %s", format(n, big.mark = ","), if (n == 1) one else many)

INPUT_NA <- c("", "NA", "NaN", "null", "None", ".", "?", "n/a", "N/A", "#N/A", "#NUM!", "#DIV/0!", "#VALUE!")
.NUM_RE <- "^[-+]?([0-9]+[.,]?[0-9]*|[.,][0-9]+)([eE][-+]?[0-9]+)?$"
.is_num_text <- function(x) grepl(.NUM_RE, trimws(x))

#' Text to numbers: thousands separators ("1,234.5"), "< 0.001" and "inf" are understood.
.to_num <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  x <- trimws(as.character(x))
  k <- grepl("^[-+]?[0-9]{1,3}(,[0-9]{3})+(\\.[0-9]+)?$", x)
  x[k] <- gsub(",", "", x[k], fixed = TRUE)
  suppressWarnings(as.numeric(sub("^[<>]=?\\s*", "", x)))
}

#' Ids as text. Numeric ids (Entrez) must not turn into "1e+05".
.id_text <- function(x) {
  if (!is.numeric(x)) return(trimws(as.character(x)))
  out <- rep(NA_character_, length(x)); ok <- is.finite(x)
  whole <- ok & x == floor(x)
  out[whole] <- formatC(x[whole], format = "f", digits = 0)
  out[ok & !whole] <- as.character(x[ok & !whole])
  out
}

# ---- how a text file is laid out ---------------------------------------------

.split_line <- function(line, delim) {
  tryCatch(suppressWarnings(scan(text = line, what = "", sep = if (delim == " ") "" else delim, quote = "\"", quiet = TRUE,
                                 na.strings = NULL, comment.char = "", strip.white = delim != " ")),
           error = function(e) character(0))
}

.ID_HEADER_RE <- paste0("^(x|rn|index|row.*|unnamed.*|.*gene.*|.*id|id.*|.*ids|.*symbol.*|.*name.*|.*transcript.*|.*isoform.*|",
                        ".*feature.*|.*probe.*|.*target.*|tx.*|ensembl.*|entrez.*|locus.*|orf|tag|accession)$")
.skeleton <- function(x) gsub("[0-9]+", "0", x)
# Words that stand above an id column. Any other text shaped like the ids below it is itself an id.
.ID_WORDS <- c("x", "rn", "index", "id", "ids", "name", "names", "symbol", "symbols", "gene", "genes", "geneid", "geneids", "genename",
               "genenames", "genesymbol", "genesymbols", "ensembl", "ensemblid", "ensemblgene", "ensemblgeneid", "entrez", "entrezid", "entrezgene",
               "entrezgeneid", "transcript", "transcripts", "transcriptid", "transcriptname", "isoform", "isoformid", "feature", "featureid", "target",
               "targetid", "probe", "probeid", "probeset", "probesetid", "trackingid", "locus", "locustag", "orf", "tag", "accession")
#' "geneA" above "geneB" and "geneC": the same start as all of them, and no longer or shorter than they are.
.id_like_others <- function(h, ids) {
  ids <- ids[nzchar(ids)]
  if (length(ids) < 2 || .norm_key(h) %in% .ID_WORDS) return(FALSE)
  n <- nchar(ids); k <- 0L
  while (k < min(n) && length(unique(substr(ids, 1, k + 1))) == 1) k <- k + 1L
  k >= 2 && substr(h, 1, k) == substr(ids[1], 1, k) && nchar(h) > k && nchar(h) >= min(n) && nchar(h) <= max(n)
}

#' Work out separator, first line of the table, header and decimal sign from the first lines.
#' @return list(delim, skip = lines before the data, names, decimal, shifted, headerless)
table_layout <- function(path, n_peek = 60L) {
  con <- .open_text_conn(path); on.exit(close(con), add = TRUE)
  raw <- tryCatch(suppressWarnings(readLines(con, n = n_peek, warn = FALSE)), error = function(e) character(0))
  raw <- sub("\r$", "", sub("^\xef\xbb\xbf", "", raw, useBytes = TRUE))
  raw[!validUTF8(raw)] <- iconv(raw[!validUTF8(raw)], "latin1", "UTF-8")
  if (!length(raw) || !any(nzchar(trimws(raw)))) stop("File appears to be empty: ", basename(path))
  if (any(grepl("^<(!doctype|html)", trimws(raw[1:min(5, length(raw))]), ignore.case = TRUE)))
    stop("This is a web page, not a table. Download the file itself (on GitHub: 'Raw', on GEO: the link of the supplementary file).")
  full <- which(nzchar(trimws(raw)))

  n_fields <- function(i, d) length(.split_line(raw[i], d))
  best <- function(rows) {                          # rows: header line first, then data lines
    score <- vapply(c("\t", ";", ",", " "), function(d) {
      n <- vapply(rows, n_fields, integer(1), d = d)
      r <- n[-1]; h <- n[1]
      if (!length(r)) return(if (h >= 2 && d != " ") h else 0)
      if (min(r) != max(r) || max(r) < 2 || !(max(r) - h) %in% 0:1) return(0)
      as.numeric(max(r))
    }, numeric(1))
    if (max(score[1:3]) > 0) return(c("\t", ";", ",")[which.max(score[1:3])])
    if (score[4] > 0) return(" ")
    n <- vapply(c("\t", ";", ","), function(d) n_fields(rows[1], d), integer(1))
    if (max(n) >= 2) c("\t", ";", ",")[which.max(n)] else NA_character_
  }

  # Lines before the table: comments (featureCounts, GDC), and the two lines of a GCT file.
  h <- full[1]
  gct <- grepl("^#1\\.[23]\\s*$", raw[h])
  if (gct) h <- full[full > h][2]
  hash_header <- FALSE
  while (!is.na(h) && !gct && grepl("^\"?#", raw[h])) {
    nxt <- full[full > h]; nxt <- nxt[!grepl("^\"?#", raw[nxt])]
    if (!length(nxt)) break
    d <- best(utils::head(nxt, 6))
    if (!is.na(d) && n_fields(h, d) >= 2 && n_fields(h, d) == n_fields(nxt[1], d)) { hash_header <- TRUE; break }   # "#feature_id<TAB>count"
    h <- full[full > h][1]
  }
  if (is.na(h)) stop("No table found in ", basename(path), ".")
  rows <- utils::head(full[full > h], 25)
  if (hash_header) raw[h] <- sub("#", "", raw[h], fixed = TRUE)
  delim <- best(c(h, rows))
  if (is.na(delim)) stop("Only one column was found in ", basename(path),
                         ". The table needs columns separated by tabs, commas or semicolons.")
  H <- .split_line(raw[h], delim)
  R <- lapply(raw[rows], .split_line, delim = delim)
  nr <- if (length(R)) max(lengths(R)) else length(H)

  shifted <- nr == length(H) + 1L                    # write.table() writes no name for the row names
  first <- vapply(R, function(x) x[1] %||% "", "")
  rest <- H[-1]
  headerless <- !shifted && length(R) > 0 && length(rest) >= 1 && nzchar(trimws(H[1])) &&
    mean(.is_num_text(rest) | rest %in% INPUT_NA) >= 0.5 && any(.is_num_text(rest)) &&
    (H[1] == "N_unmapped" || .skeleton(H[1]) %in% .skeleton(first) || !grepl(.ID_HEADER_RE, .norm_key(H[1])) || .id_like_others(H[1], first))
  # A header of numbers ("gene 1 2 3") keeps its name; numbers with decimals are data.
  names <- if (headerless) NULL else if (shifted) c("", H) else H

  cells <- unlist(lapply(R, function(x) x[-1]), use.names = FALSE)
  comma <- grepl("^[-+]?[0-9]+,[0-9]+([eE][-+]?[0-9]+)?$", cells)
  thousands <- grepl("^[-+]?[1-9][0-9]{0,2}(,[0-9]{3})+$", cells)
  dot <- grepl("^[-+]?[0-9]*\\.[0-9]+([eE][-+]?[0-9]+)?$", cells)
  decimal <- if (delim != "," && any(comma & !thousands) && !any(dot)) "," else "."

  list(delim = delim, skip = if (headerless) h - 1L else h, names = names, decimal = decimal,
       shifted = shifted, headerless = headerless, comments = h > full[1], gct = gct, n_fields = nr)
}

#' Is this a new-style Excel file (a zip) or an old one?
.excel_kind <- function(path) {
  m <- tryCatch(readBin(path, "raw", 4L), error = function(e) raw(0))
  if (length(m) == 4L && all(m == as.raw(c(0x50, 0x4b, 0x03, 0x04)))) "xlsx"
  else if (length(m) == 4L && all(m == as.raw(c(0xd0, 0xcf, 0x11, 0xe0)))) "xls" else ""
}

.read_excel_table <- function(path) {
  if (!requireNamespace("openxlsx", quietly = TRUE))
    stop('Reading Excel files needs the openxlsx package: install.packages("openxlsx"). Or save the sheet as CSV.')
  p <- path
  if (!grepl("\\.xls[xm]$", p, ignore.case = TRUE)) { p <- tempfile(fileext = ".xlsx"); file.copy(path, p); on.exit(unlink(p)) }
  sheets <- tryCatch(openxlsx::getSheetNames(p), error = function(e) stop("This file could not be opened as an Excel workbook. Save the sheet as CSV and upload that."))
  for (s in sheets) {
    x <- suppressWarnings(tryCatch(openxlsx::read.xlsx(p, sheet = s, colNames = FALSE, skipEmptyRows = TRUE, skipEmptyCols = TRUE), error = function(e) NULL))
    if (!is.null(x) && ncol(x) >= 2 && nrow(x) >= 2) break
    x <- NULL
  }
  if (is.null(x)) stop("No table with two or more columns was found in this Excel file.")
  x[] <- lapply(x, as.character)
  filled <- rowSums(!is.na(x[seq_len(min(20, nrow(x))), , drop = FALSE]))
  h <- which(filled >= max(filled) - 1L)[1]          # a title above the table is skipped; the first cell may be blank
  nm <- unlist(x[h, ], use.names = FALSE); nm[is.na(nm)] <- ""
  x <- x[-seq_len(h), , drop = FALSE]
  x[] <- lapply(x, function(v) { v[v %in% INPUT_NA] <- NA; utils::type.convert(v, as.is = TRUE) })
  colnames(x) <- nm; rownames(x) <- NULL
  attr(x, "input_notes") <- if (length(sheets) > 1) sprintf("The Excel file has %d sheets; sheet '%s' was read.", length(sheets), s)
  x
}

#' Read a table written by any tool: tab, comma, semicolon or space separated, gzipped or not, or .xlsx.
#'
#' Row names written by write.csv() or write.table() become the first column; comment lines above the
#' table are skipped; files without a header get the names V1, V2, ...
#' @return data.frame; attribute "input_notes" says what was done, "headerless" is TRUE without a header
read_table_auto <- function(path, n_max = Inf, matrix_input = FALSE) {
  kind <- .excel_kind(path)
  if (kind == "xls") stop("This is an old Excel file (.xls). Open it in Excel, save it as .xlsx or CSV, and upload that.")
  if (kind == "xlsx") {
    df <- .read_excel_table(path); notes <- attr(df, "input_notes"); headerless <- FALSE
    if (is.finite(n_max)) df <- utils::head(df, n_max)
  } else {
    l <- table_layout(path); headerless <- l$headerless; notes <- NULL
    if (l$delim == " ") {
      con <- .open_text_conn(path); on.exit(close(con), add = TRUE)
      df <- utils::read.table(con, sep = "", quote = "\"", header = FALSE, skip = l$skip, na.strings = INPUT_NA, dec = l$decimal,
                              comment.char = "", stringsAsFactors = FALSE, nrows = if (is.finite(n_max)) n_max else -1)
    } else {
      df <- suppressWarnings(readr::read_delim(
        path, delim = l$delim, col_names = FALSE, skip = l$skip, show_col_types = FALSE, progress = FALSE, n_max = n_max,
        na = INPUT_NA, name_repair = "minimal", guess_max = 10000, trim_ws = TRUE,
        locale = readr::locale(decimal_mark = l$decimal, grouping_mark = if (l$decimal == ",") "." else ",")))
      df <- as.data.frame(df, stringsAsFactors = FALSE)
    }
    if (!nrow(df)) stop("The table has a header but no rows: ", basename(path))
    nm <- l$names %||% paste0("V", seq_len(ncol(df)))
    length(nm) <- ncol(df); nm[is.na(nm)] <- ""
    colnames(df) <- nm
    if (l$decimal == ",") notes <- c(notes, "Numbers with a decimal comma (0,05) were read as decimals.")
  }
  nm <- trimws(colnames(df))
  empty <- vapply(df, function(x) all(is.na(x)), logical(1))
  drop <- !nzchar(nm) & empty                                     # trailing separators
  # A first column without a name (or with the name pandas and readr make up) holds the row names, or only row numbers.
  for (i in seq_len(min(2L, length(nm)))) {
    if (!(nm[i] %in% c("", "X", "index", "...1", "Unnamed: 0")) || empty[i]) break
    v <- df[[i]]; keys <- .norm_key(nm[-seq_len(i)]); unnamed <- nm[i] != "index" && nm[i] != "X"
    numbers <- is.numeric(v) && !anyNA(v) && all(v == floor(v)) && !anyDuplicated(v)
    if (numbers && (setequal(v, seq_along(v)) || setequal(v, seq_along(v) - 1) || (unnamed && any(keys %in% .norm_key(DE_ID_NAMES))))) { drop[i] <- TRUE; next }
    if (unnamed) nm[i] <- "row_names"
    break
  }
  blank <- which(!nzchar(nm) & !drop)
  for (i in blank) nm[i] <- if (i == which(!drop)[2] && !is.numeric(df[[i]]) && !"gene_name" %in% nm) "gene_name" else paste0("column_", i)
  colnames(df) <- nm
  # Subsetting a data frame can silently turn duplicate headers into A, A.1.
  # Check the actual header before that happens, including for Excel files.
  if (matrix_input && anyDuplicated(nm[!drop])) {
    dup <- unique(nm[!drop][duplicated(nm[!drop])])
    stop("Duplicate column names in ", basename(path), ": ", paste(dup, collapse = ", "),
         ". Give each sample and annotation column a unique name before uploading.")
  }
  df <- df[, !drop, drop = FALSE]
  if (ncol(df) < 2) stop("Only one column was found in ", basename(path), ". The table needs columns separated by tabs, commas or semicolons.")
  rownames(df) <- NULL
  attr(df, "input_notes") <- notes
  attr(df, "headerless") <- headerless
  df
}

#' Gene names that Excel turned into dates (SEPT2 -> 2-Sep, MARCH1 -> 1-Mar or 45352).
excel_damaged_names <- function(ids) {
  ids <- as.character(ids); m <- "(jan|feb|mar|apr|may|jun|jul|aug|sep|sept|oct|nov|dec)"
  bad <- grepl(sprintf("^[0-9]{1,4}[-/ ]%s$|^%s[-/ ][0-9]{1,4}$|^[0-9]{1,2}[-/ ]%s[-/ ][0-9]{2,4}$", m, m, m), ids, ignore.case = TRUE)
  serial <- grepl("^[34][0-9]{4}$", ids)
  if (mean(grepl("^[0-9]+$", ids)) < 0.05) bad <- bad | serial      # Entrez ids are numbers too
  which(bad)
}
.excel_note <- function(ids) {
  b <- excel_damaged_names(ids)
  if (length(b)) sprintf(paste("%s looks changed into a date by Excel (for example %s). Such genes cannot be recognised.",
                               "Export the table again and open it in Excel only through Data > From Text, or use Ensembl ids."),
                         .plural(length(b), "gene name"), paste(utils::head(as.character(ids)[b], 3), collapse = ", "))
}

# ---- results tables: column names ---------------------------------------------

DE_ID_NAMES <- c("gene_id", "geneid", "ensembl", "ensemblid", "ensemblgeneid", "ensemblgene", "id", "row", "rowname", "rownames",
                 "feature", "featureid", "names", "genenames", "gene", "probe", "probeid", "probesetid", "target_id",
                 # transcript-level tables (only when no gene id column exists)
                 "transcript_id", "transcriptid", "tx", "txid", "transcript", "isoform_id", "isoform")

# Column names per field, in order of priority. Capitals, dots, underscores, brackets and spaces do not matter:
# "adj.P.Val", "adj_p_val" and "AdjPVal" are the same name.
DE_SYNONYMS <- list(
  gene_id = DE_ID_NAMES,
  gene_name = c("gene_name", "genename", "symbol", "genesymbol", "hgncsymbol", "externalgenename", "extgene", "gene_symbol", "genenames",
                "mgisymbol", "name", "gene"),
  log2FoldChange = c("log2foldchange", "logfc", "log2fc", "avglog2fc", "log2foldchanges", "logfoldchanges", "logfoldchange",
                     "log2ratio", "shrunkenlog2ratio", "logratio", "fold_change_log2", "lfc", "mvalue", "coefficient", "estimate"),
  baseMean = c("basemean", "aveexpr", "logcpm", "averageexpression", "meanexpression", "baseexpr", "avgexpr", "abundance",
               "meanexpr", "expression", "amean", "meanobs", "exonbasemean", "maxgroupmean", "averagelogcpm", "avelogcpm", "avalue"),
  pvalue = c("pvalue", "p.value", "pval", "p", "praw", "rawp", "pvalues", "pvals", "nominalp", "rawpvalue", "nominalpvalue", "ppee"),
  padj = c("padj", "adj.p.val", "padjloc", "fdr", "qvalue", "q", "qval", "adjp", "adjpval", "adjpvalue", "adjustedpvalue", "padjusted", "pvaladj",
           "pvalsadj", "pvalueadj", "pvalueadjusted", "fdrpvalue", "fdrstepup", "correctedpvalue", "bh", "fdr_bh", "svalue", "bonferroni")
)
LINEAR_FC_NAMES <- c("foldchange", "fc", "linearfc", "linearfoldchange", "foldchangelinear", "ratio", "postfc", "realfc")
LN_FC_NAMES <- c("avglogfc", "lnfc", "logefc")                # Seurat before version 4 used the natural logarithm
# Names that may carry a comparison before or after them: "Log2(Ratio) (A vs B)", "A-B_log2FoldChange", "Coef.treated".
.AFFIX <- list(
  log2 = c("log2foldchange", "log2fold", "log2fc", "log2ratio", "logfoldchange", "logfc", "coef"),
  linear = c("foldchange", "ratio"),
  pvalue = c("pvalue", "pval"),
  padj = c("fdrstepup", "fdrpvalue", "pvalueadj", "pvaladj", "adjpvalue", "adjpval", "adjustedpvalue", "padj", "fdr", "qvalue", "qval")
)
.ADJ_RE <- "adj|fdr|qval|bonf|correct|holm|stepup|svalue"

#' Columns that match an affix name, with what is left of the name (the comparison).
.affix_hits <- function(keys, cands, exclude = NULL) {
  for (cd in cands) {
    i <- which((startsWith(keys, cd) | endsWith(keys, cd)) & if (is.null(exclude)) TRUE else !grepl(exclude, keys))
    if (cd == "coef") i <- i[startsWith(keys[i], "coef") & !grepl("intercept$|std|error", keys[i])]
    if (length(i)) return(data.frame(col = i, rest = ifelse(startsWith(keys[i], cd), substring(keys[i], nchar(cd) + 1L),
                                                           substr(keys[i], 1L, nchar(keys[i]) - nchar(cd))), stringsAsFactors = FALSE))
  }
  data.frame(col = integer(0), rest = character(0))
}

#' Which tool wrote this table? Decided from its column names.
#' @return one of the ids of DE_TOOLS, or "generic"
de_tool <- function(df) {
  k <- .norm_key(colnames(df)); has <- function(...) all(c(...) %in% k)
  if (isTRUE(attr(df, "headerless"))) return(if (.is_galaxy_deseq2(df)) "galaxy_deseq2" else "generic")
  if (has("sample1", "sample2", "value1", "value2", "status")) return("cuffdiff")
  if (has("ppee", "ppde") && !has("padj")) return("ebseq")
  if (has("prob", "m", "d")) return("noiseq")
  if (has("prob", "theta")) return("noiseqbio")
  if (has("value1", "value2") && any(startsWith(k, "log2foldchange"))) return("degseq")
  if (has("pval", "qval") && any(c("meanobs", "teststat") %in% k)) return(if (has("b", "seb")) "sleuth" else "sleuth_lrt")
  if (has("fc", "pval", "qval", "id")) return("ballgown")
  if (has("groupid", "featureid", "exonbasemean")) return("dexseq")
  if (has("featureid", "lr", "adjpvalue") || has("geneid", "lr", "df", "adjpvalue")) return("drimseq")
  if (has("estimates", "regularfdr")) return("saturn")
  if (has("pval", "pvaladj") && any(c("avglog2fc", "avglogfc") %in% k)) return("seurat")
  if (has("names", "scores", "logfoldchanges", "pvals")) return("scanpy")
  if (has("logfc", "d", "pvalue", "fdr") && !"logcpm" %in% k) return("rots")
  if (any(startsWith(k, "fdrstepup")) || (any(startsWith(k, "lsmean")) && any(startsWith(k, "pvalue")))) return("partek")
  if (any(endsWith(k, "maxgroupmean")) && any(endsWith(k, "fdrpvalue"))) return("clc")
  if (has("mvalue", "avalue", "pvalue")) return("tcc")
  if (has("likelihood") && any(startsWith(k, "fdr"))) return("bayseq")
  if (has("scored") && any(startsWith(k, "qvalue"))) return("samseq")
  if (has("log2foldchange", "basemean") || has("log2fc", "basemean", "waldstats")) return("deseq2")
  if (has("logfc", "logcpm")) return("edger")
  if (has("logfc", "aveexpr") || (has("aveexpr") && any(startsWith(k, "coef")))) return("limma")
  if (has("aveexpr", "f") || (has("f", "pvalue") && !any(c("logfc", "log2foldchange") %in% k))) return("limma_f")
  if ("adjpval" %in% k) return("limma")
  "generic"
}

DE_TOOLS <- c(deseq2 = "DESeq2", galaxy_deseq2 = "DESeq2 (table without header, as Galaxy writes it)", edger = "edgeR", limma = "limma / limma-voom",
              limma_f = "limma or edgeR F-test", ebseq = "EBSeq", noiseq = "NOISeq", noiseqbio = "NOISeqBIO", degseq = "DEGseq", cuffdiff = "Cuffdiff",
              sleuth = "sleuth (Wald test)", sleuth_lrt = "sleuth (likelihood ratio test)", ballgown = "ballgown", dexseq = "DEXSeq", drimseq = "DRIMSeq",
              saturn = "satuRn", seurat = "Seurat", scanpy = "scanpy", rots = "ROTS", partek = "Partek Flow", clc = "CLC Genomics Workbench",
              bayseq = "baySeq", samseq = "SAMseq", tcc = "TCC", generic = "generic / unknown")

#' Name of the tool a results table most likely came from (for display).
guess_de_pipeline <- function(df) unname(DE_TOOLS[[de_tool(df)]])

#' DESeq2 table without a header: id, mean, log2 fold change, SE, statistic, p, adjusted p.
.is_galaxy_deseq2 <- function(df) {
  if (ncol(df) != 7) return(FALSE)
  num <- vapply(df[-1], function(x) is.numeric(x) || all(is.na(x)), logical(1))
  in01 <- function(x) { x <- x[is.finite(x)]; length(x) > 0 && all(x >= 0 & x <= 1) }
  all(num) && in01(df[[6]]) && all(is.na(df[[7]]) | (df[[7]] >= 0 & df[[7]] <= 1)) && all(df[[2]] >= 0, na.rm = TRUE)
}

#' Give a table without a header the names of the columns it holds, where they can be known.
.name_headerless <- function(df) {
  if (isTRUE(attr(df, "headerless")) && .is_galaxy_deseq2(df))
    colnames(df) <- c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
  df
}

#' Work out which column supplies each field.
#' @return named list (field -> column name or NA), with attribute "lfc_scale" ("log2", "ln", "linear")
detect_de_columns <- function(df) {
  df <- .name_headerless(df)
  nm <- colnames(df); keys <- .norm_key(nm); tool <- de_tool(df)
  out <- stats::setNames(as.list(rep(NA_character_, length(DE_SYNONYMS))), names(DE_SYNONYMS))
  scale <- "log2"; used <- character(0)
  exact <- function(cands) {
    for (cd in .norm_key(cands)) { i <- which(keys == cd & !nm %in% used); if (length(i)) return(nm[i[1]]) }
    NA_character_
  }
  by_key <- function(k) nm[match(k, keys)]

  # Tools whose names would be misread by the general rules.
  if (tool == "dexseq")    { out$gene_id <- by_key("featureid"); out$log2FoldChange <- nm[startsWith(keys, "log2fold")][1] }
  if (tool == "sleuth")    { out$log2FoldChange <- by_key("b"); scale <- "ln" }
  if (tool == "noiseq")    out$log2FoldChange <- by_key("m")
  if (tool == "degseq")    out$log2FoldChange <- c(nm[grepl("^log2foldchangenorm", keys)], nm[startsWith(keys, "log2foldchange")])[1]
  if (tool == "ballgown" && all(c("transcriptnames", "geneids") %in% keys)) out$gene_id <- by_key("transcriptnames")   # its own ids are 1, 2, 3, ...
  if (tool == "seurat" && all(c("cluster", "gene") %in% keys)) out$gene_id <- by_key("gene")
  if (tool == "degseq")    out$padj <- nm[startsWith(keys, "qvalue")][1]
  used <- stats::na.omit(unlist(out, use.names = FALSE))

  for (field in names(DE_SYNONYMS)) {
    if (!is.na(out[[field]])) next
    hit <- exact(DE_SYNONYMS[[field]])
    if (is.na(hit) && field == "gene_id") {          # a column of accessions, else the first text column
      txt <- which(vapply(df, function(v) is.character(v) || is.factor(v), logical(1)) & !nm %in% used)
      acc <- txt[vapply(txt, function(j) any(grepl("^(ENS[A-Z]*[GT])[0-9]", utils::head(as.character(df[[j]]), 50))), logical(1))]
      hit <- if (length(acc)) nm[acc[1]] else if (1L %in% txt) nm[1] else NA_character_
    }
    if (!is.na(hit)) used <- c(used, hit)
    out[[field]] <- hit
  }

  # Names with a comparison in them. The p-value columns must belong to the same comparison as the fold change.
  rest <- NULL
  if (is.na(out$log2FoldChange)) {
    h <- .affix_hits(keys, .AFFIX$log2)
    if (nrow(h)) { out$log2FoldChange <- nm[h$col[1]]; rest <- h$rest[1] }
  }
  if (is.na(out$log2FoldChange)) {
    hit <- exact(LN_FC_NAMES)
    if (!is.na(hit)) { out$log2FoldChange <- hit; scale <- "ln" }
  }
  if (is.na(out$log2FoldChange)) {
    hit <- exact(LINEAR_FC_NAMES)
    if (is.na(hit)) { h <- .affix_hits(keys, .AFFIX$linear); if (nrow(h)) { hit <- nm[h$col[1]]; rest <- h$rest[1] } }
    if (!is.na(hit)) { out$log2FoldChange <- hit; scale <- "linear" }
  }
  if (!is.null(rest) && !is.na(rest)) for (f in c("pvalue", "padj")) if (is.na(out[[f]])) {
    h <- NULL
    for (cd in .AFFIX[[f]]) {
      x <- .affix_hits(keys, cd, if (f == "pvalue") .ADJ_RE else NULL); x <- x[!nm[x$col] %in% used & x$rest == rest, , drop = FALSE]
      if (nrow(x)) { h <- x; break }
    }
    if (!is.null(h)) { out[[f]] <- nm[h$col[1]]; used <- c(used, out[[f]]) }
  }
  if (!is.na(out$log2FoldChange) && identical(out$baseMean, out$log2FoldChange)) out$baseMean <- NA_character_
  attr(out, "lfc_scale") <- scale
  out
}

#' Several comparisons in one table: one per group of columns (Partek, CLC, iDEP, write.fit) or one per
#' block of rows (Cuffdiff with three groups, limma tables stacked in R, Seurat's FindAllMarkers).
#' @return NULL, or list(type = "columns" / "rows", labels, col)
de_comparisons <- function(df) {
  df <- .name_headerless(df); keys <- .norm_key(colnames(df))
  if (all(c("sample1", "sample2", "value1") %in% keys)) {
    lab <- paste(df[[match("sample2", keys)]], "over", df[[match("sample1", keys)]])
    if (length(unique(lab)) > 1) return(list(type = "rows", labels = unique(lab), value = lab))
  }
  i <- match(c("comparison", "contrast", "comparisonid", "contrastid", "contrastname", "cluster"), keys); i <- i[!is.na(i)][1]
  if (!is.na(i)) {
    v <- as.character(df[[i]]); v[!is.na(v) & trimws(v) %in% INPUT_NA] <- NA
    u <- unique(v[!is.na(v)]); id <- detect_de_columns(df)$gene_id
    blocks <- !is.na(id) && anyDuplicated(df[[id]]) > 0          # the same genes again for every comparison
    # Filtered lists may share no gene. Then the labels have to look like names of comparisons: words or a few
    # whole numbers, each with several genes. A cluster number per gene or a numeric contrast value is an annotation.
    number <- length(u) > 0 && all(.is_num_text(u))
    named <- keys[i] != "cluster" && length(u) <= nrow(df) / 2 && !(number && (length(u) > 20 || any(.to_num(u) %% 1 != 0)))
    if (length(u) > 1 && length(u) <= 500 && mean(!is.na(v)) > 0.5 && (blocks || named || identical(de_tool(df), "seurat")))
      return(list(type = "rows", labels = u, value = v))
  }
  if (!any(.norm_key(DE_SYNONYMS$log2FoldChange) %in% keys)) for (k in c("log2", "linear")) {
    h <- .affix_hits(keys, .AFFIX[[k]])
    if (nrow(h) > 1) return(list(type = "columns", labels = colnames(df)[h$col], value = NULL))
    if (nrow(h) == 1) break
  }
  NULL
}

.DE_HINTS <- c(
  sleuth_lrt = "This is a likelihood ratio test of sleuth, which has no fold change. Export the Wald test (sleuth_wt, then sleuth_results with the name of the coefficient).",
  drimseq = "DRIMSeq tests the transcript usage of a gene and gives no fold change. Run the transcript usage analysis in the Analysis tab instead, which includes DRIMSeq.",
  saturn = "satuRn tests transcript usage and gives log-odds, not a fold change of expression. Run the transcript usage analysis in the Analysis tab instead, which includes satuRn.",
  limma_f = "This is an F-test over several coefficients, which has no single fold change. Export one contrast at a time, for example topTable(fit, coef = 2, number = Inf).",
  bayseq = "topCounts() of baySeq gives no fold change. Add a column log2FoldChange, for example the difference of the mean log2-CPM of the two groups.",
  samseq = "SAMseq writes one table for the up- and one for the down-regulated genes, without p-values. See the user guide for how to join them.",
  ebseq = "The table of EBSeq has no fold change. Add the column PostFC from PostFC() to the table from GetPPMat().")

#' What a results table is, for the message shown after upload.
#' @return list(tool, pipeline, flavour, annotated, filtered, label, notes)
describe_de_table <- function(df, filename = NULL) {
  notes <- attr(df, "input_notes"); df <- .name_headerless(df)
  keys  <- .norm_key(colnames(df)); fname <- tolower(basename(filename %||% ""))
  tool  <- de_tool(df); map <- detect_de_columns(df)
  has_symbols <- !is.na(map$gene_name) && !identical(map$gene_name, map$gene_id)
  annotated <- sum(c("chromosome", "chr", "seqnames", "start", "end", "strand", "genebiotype", "biotype", "description", "genesource") %in% keys) >= 3 ||
    grepl("annotated", fname, fixed = TRUE)

  # Filtered tables are short and have no row that is not significant.
  p <- if (!is.na(map$padj)) .to_num(df[[map$padj]]) else NA_real_
  p <- if (identical(.norm_key(map$padj), "svalue")) numeric(0) else p[is.finite(p)]    # s-values stay small in a full table too
  filtered <- grepl("filtered", fname, fixed = TRUE) || (length(p) > 0 && nrow(df) < 5000 && max(p) <= 0.25)
  flavour <- if (filtered) "significant genes only" else if (annotated) "all genes, annotated" else "all genes"

  if (filtered) notes <- c(notes, paste0(
    sprintf("This table seems to hold only the genes that passed a cutoff (%s rows%s). ", format(nrow(df), big.mark = ","),
            if (length(p)) sprintf(", all adjusted p <= %.3g", max(p)) else ""),
    "Volcano and MA plots will show only these genes, and an enrichment test would compare them with themselves. ",
    "Export the table with every tested gene, or upload it as 'Unfiltered results' for the enrichment background."))
  ids <- if (is.na(map$gene_id)) character(0) else utils::head(as.character(df[[map$gene_id]]), 200)
  if (!has_symbols && length(ids) && mean(grepl("^(ENS|FBgn|WBGene|AT[1-5MC]G|[NX][MR]_|[0-9]+$)", ids)) > 0.5) notes <- c(notes, paste(
    "No gene symbols in this file, so plots and reports show the ids.",
    "Add a GTF or a table of ids and symbols as the gene annotation to get symbols."))
  list(tool = tool, pipeline = unname(DE_TOOLS[[tool]]), flavour = flavour, annotated = annotated, filtered = filtered,
       label = sprintf("%s, %s", sub(" \\(table without header, as Galaxy writes it\\)", " (Galaxy)", DE_TOOLS[[tool]]), flavour), notes = notes)
}

#' Which group is on top? Said only for tools that differ from "treated over control" or name the groups.
.direction_note <- function(df, tool) {
  k <- .norm_key(colnames(df))
  if (tool == "cuffdiff") return(sprintf("Cuffdiff reports sample_2 over sample_1: positive values are higher in %s than in %s.",
                                         df[[match("sample2", k)]][1], df[[match("sample1", k)]][1]))
  if (tool %in% c("noiseq", "noiseqbio")) {
    g <- colnames(df)[grepl("_mean$", colnames(df))]; g <- sub("_mean$", "", g)
    if (length(g) < 2) return(NULL)
    return(paste0(sprintf("NOISeq reports the first group over the second: positive values are higher in %s than in %s.", g[1], g[2]),
                  if (identical(default_reference(g[1:2]), g[1]) && default_reference(rev(g[1:2])) == g[1])
                    sprintf(" If %s is your control group, tick 'Reverse the direction' under Column mapping to get %s over %s.", g[1], g[2], g[1])))
  }
  if (all(c("samplea", "sampleb") %in% k))             # Trinity's run_DE_analysis.pl
    return(sprintf("The table reports sampleA over sampleB: positive values are higher in %s than in %s.", df[[match("samplea", k)]][1], df[[match("sampleb", k)]][1]))
  if (tool == "rots") return("ROTS reports group 1 minus group 2, in the order of the 'groups' numbers. If the control was the lower number, tick 'Reverse the direction' under Column mapping.")
  if (tool == "ballgown") return("ballgown gives the fold change as a ratio (converted to log2 here). It adjusts it for library size, which can be unstable with few samples; see the user guide.")
  NULL
}

#' Bring any supported results table to the app's columns.
#'
#' @param df         data frame from `read_table_auto()`
#' @param overrides  named list of columns chosen by the user, e.g. list(padj = "FDR")
#' @param scale      "auto", "log2", "ln", "log10" or "linear": the scale of the fold change column
#' @param reverse    TRUE to change the sign of the fold changes (control over treated -> treated over control)
#' @param comparison which comparison to take from a table that holds several (see `de_comparisons()`)
#' @return list(data, mapping, pipeline, notes)
standardise_de_table <- function(df, overrides = list(), scale = "auto", reverse = FALSE, comparison = NULL) {
  notes <- character(0); df <- .name_headerless(df); tool <- de_tool(df)
  cmp <- de_comparisons(df); keep_cols <- colnames(df)
  if (!is.null(cmp)) {
    pick <- if (!is.null(comparison) && comparison %in% cmp$labels) comparison else cmp$labels[1]
    if (cmp$type == "rows") df <- df[!is.na(cmp$value) & cmp$value == pick, , drop = FALSE]
    else {                                            # drop the columns of the other comparisons
      keys <- .norm_key(colnames(df)); h <- .affix_hits(keys, if (nrow(.affix_hits(keys, .AFFIX$log2))) .AFFIX$log2 else .AFFIX$linear)
      other <- h$rest[colnames(df)[h$col] != pick]; mine <- h$rest[match(pick, colnames(df)[h$col])]
      other <- other[nzchar(other) & other != mine]
      gone <- Reduce(`|`, lapply(other, function(o) (startsWith(keys, o) | endsWith(keys, o)) & !(endsWith(keys, mine) & nchar(mine) > nchar(o))), logical(length(keys)))
      df <- df[, !gone | colnames(df) == pick, drop = FALSE]
    }
    notes <- c(notes, sprintf("The file holds %d comparisons; this is '%s'. Choose another one under Column mapping.", length(cmp$labels), pick))
  }
  attr(df, "headerless") <- NULL
  mapping <- detect_de_columns(df); fc_scale <- attr(mapping, "lfc_scale")
  for (nm in names(overrides)) {
    v <- overrides[[nm]]
    if (!is.null(v) && !identical(v, "") && !identical(v, "(auto)") && v %in% colnames(df)) {
      if (nm == "log2FoldChange" && !identical(v, mapping[[nm]])) {
        k <- .norm_key(v)
        fc_scale <- if (k %in% LINEAR_FC_NAMES || (grepl("foldchange|ratio", k) && !grepl("log", k))) "linear" else if (k %in% LN_FC_NAMES) "ln" else "log2"
      }
      mapping[[nm]] <- v
    }
  }
  prob <- if (tool %in% c("noiseq", "noiseqbio")) colnames(df)[match("prob", .norm_key(colnames(df)))]

  need <- c("gene_id", "log2FoldChange", "pvalue")
  miss <- need[vapply(need, function(f) is.na(mapping[[f]]), logical(1))]
  if (!is.na(mapping$padj) || !is.null(prob)) miss <- setdiff(miss, "pvalue")
  if (tool == "samseq" && is.na(mapping$pvalue)) stop(.DE_HINTS[["samseq"]])
  if (length(miss) > 0) {
    stop("Could not identify required column(s): ", paste(miss, collapse = ", "),
         ".\nColumns found in the file: ", paste(utils::head(colnames(df), 40), collapse = ", "),
         if (tool %in% names(.DE_HINTS)) paste0("\n", .DE_HINTS[[tool]]),
         "\nUse the 'Column mapping' controls to point the app at the right columns.")
  }

  # Transcript-level tables: the transcript is the row, the gene becomes parent_gene_id (used for enrichment).
  if (!"parent_gene_id" %in% colnames(df)) {
    k <- .norm_key(colnames(df)); idk <- .norm_key(mapping$gene_id)
    tx_names <- .norm_key(c("transcript_id", "tx", "txid", "target_id", "isoform_id", "transcript", "feature_id"))
    parent <- if (tool == "dexseq") colnames(df)[match("groupid", k)] else if (tool == "ballgown") colnames(df)[match("geneids", k)] else if (idk %in% tx_names)
      colnames(df)[stats::na.omit(match(c("ensgene", "geneid", "ensemblgeneid", "gene"), k))][1] else NA_character_
    if (!is.na(parent) && parent != mapping$gene_id) {
      df$parent_gene_id <- .id_text(df[[parent]])
    } else if (anyDuplicated(df[[mapping$gene_id]])) {
      txc <- colnames(df)[match(tx_names, k)]
      txc <- txc[!is.na(txc) & txc != mapping$gene_id][1]
      if (!is.na(txc) && !anyDuplicated(df[[txc]])) {
        df$parent_gene_id <- .id_text(df[[mapping$gene_id]])
        mapping$gene_id <- txc
        notes <- c(notes, sprintf("Transcript-level table: rows are identified by '%s'; its gene column is kept as parent_gene_id.", txc))
      }
    }
  }

  # Fold changes: always log2.
  lfc <- .to_num(df[[mapping$log2FoldChange]])
  if (!identical(scale, "auto") && !is.null(scale)) fc_scale <- scale
  if (fc_scale == "linear") {
    fin <- lfc[is.finite(lfc)]
    if (any(fin < 0) && any(abs(fin) < 1 & fin != 0) && identical(scale %||% "auto", "auto")) {
      notes <- c(notes, sprintf("Column '%s' has negative values and values between -1 and 1, so it was taken as log2 fold change.", mapping$log2FoldChange))
    } else {
      lfc <- ifelse(lfc < 0, -1, 1) * log2(abs(lfc))      # -2 (down two-fold) and 0.5 both become -1
      notes <- c(notes, sprintf("Column '%s' is a ratio, not a logarithm; it was converted to log2 (2 becomes 1, 0.5 or -2 becomes -1).", mapping$log2FoldChange))
    }
  } else if (fc_scale == "ln") {
    lfc <- lfc / log(2); notes <- c(notes, sprintf("Column '%s' is a natural logarithm; it was converted to log2.", mapping$log2FoldChange))
  } else if (fc_scale == "log10") {
    lfc <- lfc / log10(2); notes <- c(notes, sprintf("Column '%s' is a log10 value; it was converted to log2.", mapping$log2FoldChange))
  }
  if (any(is.infinite(lfc))) {
    top <- max(abs(lfc[is.finite(lfc)]), 1); n_inf <- sum(is.infinite(lfc))
    lfc[is.infinite(lfc)] <- sign(lfc[is.infinite(lfc)]) * top
    notes <- c(notes, sprintf("%s an infinite fold change (no expression in one group); it was set to the largest finite value, %.1f.",
                              if (n_inf == 1) "1 gene has" else paste(format(n_inf, big.mark = ","), "genes have"), top))
  }
  if (isTRUE(reverse)) { lfc <- -lfc; notes <- c(notes, "The direction of the fold changes was reversed, as you chose.") }
  else notes <- c(notes, .direction_note(df, tool))

  out <- data.frame(gene_id = .id_text(df[[mapping$gene_id]]), log2FoldChange = lfc,
                    pvalue = if (!is.na(mapping$pvalue)) .to_num(df[[mapping$pvalue]]) else NA_real_, stringsAsFactors = FALSE)

  if (!is.null(prob) && is.na(mapping$pvalue)) {
    out$pvalue <- 1 - .to_num(df[[prob]]); out$padj <- out$pvalue
    notes <- c(notes, if (tool == "noiseqbio") "NOISeqBIO gives a probability of differential expression; 1 - prob is used as the adjusted p-value (its FDR) and as the p-value."
                      else "NOISeq gives a probability of differential expression, not a p-value; 1 - prob is used in its place. Its authors suggest prob > 0.8, so set the cutoff to 0.2, or use NOISeqBIO.")
  } else if (is.na(mapping$pvalue)) {
    out$pvalue <- .to_num(df[[mapping$padj]]); out$padj <- out$pvalue
    notes <- c(notes, sprintf("No raw p-value column found; '%s' is used for both the p-value and the adjusted p-value.", mapping$padj))
  } else if (tool == "ebseq") {
    out$padj <- out$pvalue
    notes <- c(notes, "EBSeq gives posterior probabilities; PPEE (the probability of equal expression) is used as the p-value and the adjusted p-value. PPEE <= 0.05 is PPDE >= 0.95.")
  } else if (!is.na(mapping$padj)) {
    out$padj <- .to_num(df[[mapping$padj]])
  } else {
    notes <- c(notes, "No adjusted p-value column found; Benjamini-Hochberg FDR was computed from the raw p-values.")
    out$padj <- p.adjust(out$pvalue, method = "BH")
  }
  if (any(out$pvalue < 0 | out$pvalue > 1, na.rm = TRUE) || any(out$padj < 0 | out$padj > 1, na.rm = TRUE))
    stop("The p-values must lie between 0 and 1. Columns used: ", mapping$pvalue, " and ", mapping$padj,
         ". A -log10(p) or a percentage must be converted first, or choose other columns under Column mapping.")
  if (tool == "cuffdiff") {
    st <- df[[match("status", .norm_key(colnames(df)))]]; un <- !is.na(st) & st != "OK"
    if (any(un)) { out$pvalue[un] <- NA; out$padj[un] <- NA
      notes <- c(notes, sprintf("%s not tested by Cuffdiff (status NOTEST, LOWDATA, HIDATA or FAIL); they count as not tested.", if (sum(un) == 1) "1 gene was" else paste(format(sum(un), big.mark = ","), "genes were"))) }
  }

  out$baseMean <- if (!is.na(mapping$baseMean)) {
    bm <- .to_num(df[[mapping$baseMean]])
    # AveExpr (limma), logCPM (edgeR) and mean_obs (sleuth) are logarithms; the MA plot needs a linear scale.
    key <- .norm_key(mapping$baseMean)
    if (tool == "sleuth" && key == "meanobs") {
      notes <- c(notes, "Column 'mean_obs' is a natural logarithm; converted to a linear scale for expression axes.")
      exp(bm)
    } else if (key %in% c("aveexpr", "logcpm", "averagelogcpm", "avelogcpm", "avalue") ||
        (all(is.finite(bm)) && max(bm, na.rm = TRUE) < 40 && any(bm < 0, na.rm = TRUE))) {
      notes <- c(notes, sprintf("Column '%s' looks log-scaled; converted to a linear scale for expression axes.",
                                mapping$baseMean))
      2^bm
    } else bm
  } else {
    k <- .norm_key(colnames(df))
    grp <- if (tool == "cuffdiff") match(c("value1", "value2"), k) else if (tool %in% c("noiseq", "noiseqbio")) grep("_mean$", colnames(df))[1:2] else
      if (tool == "degseq") match(c("value1", "value2"), k) else integer(0)
    if (length(grp) == 2 && !anyNA(grp)) {
      notes <- c(notes, sprintf("Mean expression is the mean of '%s' and '%s'.", colnames(df)[grp[1]], colnames(df)[grp[2]]))
      rowMeans(cbind(.to_num(df[[grp[1]]]), .to_num(df[[grp[2]]])))
    } else {
      notes <- c(notes, "No mean-expression column found; MA-plot x-axis will be unavailable unless a count matrix is loaded.")
      rep(NA_real_, nrow(out))
    }
  }

  out$gene_name <- if (!is.na(mapping$gene_name)) {
    as.character(df[[mapping$gene_name]])
  } else rep(NA_character_, nrow(out))
  notes <- c(notes, .excel_note(if (all(is.na(out$gene_name))) out$gene_id else out$gene_name))

  # carry through any extra annotation columns that are not already mapped
  taken <- unlist(mapping[!vapply(mapping, is.na, logical(1))], use.names = FALSE)
  extra <- setdiff(colnames(df), c(taken, if (tool != "generic") "row_names"))
  extra <- extra[!extra %in% colnames(out)]
  if (length(extra) > 0) out <- cbind(out, df[, extra, drop = FALSE])

  # Normalize a limma t column, including the selected write.fit coefficient.
  # A generic stat column can be an unsigned F or likelihood ratio, so only
  # use it as signed when there is evidence of direction before reversal.
  if (tool == "limma") {
    coef <- sub("^coef", "", .norm_key(mapping$log2FoldChange))
    candidates <- if (startsWith(.norm_key(mapping$log2FoldChange), "coef"))
      c(paste0("t", coef), "t") else "t"
    ti <- match(candidates, .norm_key(colnames(out)))
    ti <- ti[!is.na(ti)][1]
    if (!is.na(ti)) {
      out$stat <- .to_num(out[[ti]])
      attr(out, "signed_stat") <- TRUE
      if (isTRUE(reverse)) out[[ti]] <- -out$stat
    }
  }
  if ("stat" %in% names(out)) {
    out$stat <- .to_num(out$stat)
    if (isTRUE(attr(out, "signed_stat")) || isTRUE(attr(df, "signed_stat")) ||
        any(out$stat < 0, na.rm = TRUE)) {
      if (isTRUE(reverse)) out$stat <- -out$stat
      attr(out, "signed_stat") <- TRUE
    }
  }

  # "ENSG00000075624|ACTB" (StringTie) holds the id and the symbol.
  sp <- .split_piped_ids(out$gene_id)
  if (!is.null(sp)) { out$gene_id <- sp$gene_id; fill <- is.na(out$gene_name); out$gene_name[fill] <- sp$gene_name[fill] }

  out <- out[!is.na(out$gene_id) & out$gene_id != "", , drop = FALSE]
  # collapse duplicated gene ids, keeping the most significant row
  if (anyDuplicated(out$gene_id)) {
    n_dup <- sum(duplicated(out$gene_id))
    ord <- order(out$pvalue, na.last = TRUE)
    out <- out[ord, , drop = FALSE]
    out <- out[!duplicated(out$gene_id), , drop = FALSE]
    notes <- c(notes, sprintf("%d duplicated gene id(s) collapsed, keeping the most significant row for each.", n_dup))
  }

  out$display_gene <- ifelse(
    is.na(out$gene_name) | trimws(out$gene_name) %in% c("", "NA", "-"),
    out$gene_id, out$gene_name
  )
  # transcripts: label by transcript name (IFIT1-201) where there is one
  if ("parent_gene_id" %in% colnames(out) && "transcript_name" %in% colnames(out)) {
    tn <- as.character(out$transcript_name)
    ok <- !is.na(tn) & nzchar(tn) & tn != "NA"
    out$display_gene[ok] <- tn[ok]
  }
  rownames(out) <- NULL
  attr(mapping, "lfc_scale") <- NULL
  list(data = out, mapping = mapping, pipeline = unname(DE_TOOLS[[tool]]), notes = notes)
}

# ---- count tables ---------------------------------------------------------------

#' Split ids such as "ENSG00000075624|ACTB" (StringTie) or "ACTB|60" (old TCGA tables: symbol and Entrez id).
.split_piped_ids <- function(ids) {
  p <- grepl("^[^|]+\\|[^|]+$", ids)
  if (!length(ids) || mean(p) < 0.5) return(NULL)
  a <- sub("\\|.*$", "", ids); b <- ifelse(p, sub("^[^|]*\\|", "", ids), NA_character_)
  entrez <- !is.na(b) & grepl("^[0-9]+$", b)
  if (mean(entrez[p]) > 0.9) return(list(gene_id = ifelse(a == "?", b, a), gene_name = ifelse(a == "?", NA_character_, a)))
  list(gene_id = a, gene_name = b)
}

# Rows that counting programs add to the genes.
.SUMMARY_ROW_RE <- paste0("^(__.+|N_(unmapped|multimapping|noFeature|ambiguous)|no_feature|ambiguous|too_low_aQual|not_aligned|",
                          "alignment_not_unique|Unassigned_.+|Assigned)$")

# Columns that describe the gene and are not samples, whatever they contain.
.COUNT_ANNOTATION <- c("chr", "chrom", "chromosome", "seqname", "seqnames", "start", "end", "stop", "strand", "length", "genelength", "width",
                       "len", "effectivelength", "efflength", "genebiotype", "genetype", "biotype", "type", "description", "genedescription", "genename",
                       "genesymbol", "symbol", "hgncsymbol", "externalgenename", "entrezid", "entrez", "entrezgene", "ncbiid", "hgncid", "transcriptid",
                       "transcriptids", "transcriptidss", "locus", "exoncount", "source", "genesource", "nexons", "tssid", "class", "category")
.SYMBOL_KEYS <- c("genename", "genesymbol", "symbol", "hgncsymbol", "externalgenename", "extgene", "gene", "description")

# One-sample output of the counting programs: the id, the counts and the length column.
.ONE_SAMPLE <- list(
  "RSEM genes.results"        = list(need = c("geneid", "expectedcount", "effectivelength"), not = "isopct", id = "geneid", count = "expectedcount", length = "effectivelength"),
  "RSEM isoforms.results"     = list(need = c("transcriptid", "geneid", "expectedcount", "isopct"), id = "transcriptid", count = "expectedcount", quant = "rsem"),
  "Salmon quant.sf"           = list(need = c("name", "effectivelength", "tpm", "numreads"), id = "name", count = "numreads", length = "effectivelength", quant = "salmon"),
  "kallisto abundance.tsv"    = list(need = c("targetid", "efflength", "estcounts", "tpm"), id = "targetid", count = "estcounts", length = "efflength", quant = "kallisto"),
  "Oarfish .quant"            = list(need = c("tname", "len", "numreads"), id = "tname", count = "numreads"),
  "GDC / TCGA STAR counts"    = list(need = c("geneid", "unstranded", "strandedfirst", "strandedsecond"), id = "geneid", strand = c("unstranded", "strandedfirst", "strandedsecond"))
)
.NOT_COUNTS <- list(
  "a StringTie gene_abund.tab file, which has coverage, FPKM and TPM but no counts. Make the count matrix with StringTie's prepDE.py3 and upload gene_count_matrix.csv" = c("coverage", "fpkm", "tpm", "reference"),
  "a Cufflinks FPKM table, which has no counts. Count the BAM files with featureCounts or HTSeq" = c("trackingid", "classcode"),
  "a ballgown t_data.ctab file, which has coverage and FPKM but no counts. Make the count matrix with StringTie's prepDE.py3" = c("tid", "tname", "cov", "fpkm"),
  "the summary file of featureCounts (.summary). Upload the main output file instead" = c("status"))

#' Sample name from a file name: S1.ReadsPerGene.out.tab, S1_counts.txt.gz, S1.genes.results -> S1
.sample_from_file <- function(x) {
  x <- basename(gsub("\\", "/", x, fixed = TRUE)); old <- ""
  re <- paste0("([._-]?(gz|tsv|txt|csv|tab|xlsx|out|bam|sam|cram|sf|quant|results|genes|isoforms|gene|ReadsPerGene|counts?|htseq|htseq[._-]?counts?|",
               "featurecounts?|rna_seq\\.augmented_star_gene|augmented_star_gene|star|Aligned|sortedByCoord|toTranscriptome|sorted|sort|markdup|",
               "markdup\\.sorted|mkdup|dedup|umi_dedup|rmdup))$")
  strip <- function(v) sub(re, "", v, ignore.case = TRUE)
  for (i in 1:8) { y <- strip(x); y[!nzchar(y)] <- x[!nzchar(y)]; if (identical(y, x)) break; x <- y }
  sub("[._-]+$", "", x)
}

#' Column names that are BAM paths (featureCounts, HTSeq) or result files (RSEM) become sample names.
clean_sample_names <- function(x) {
  is_file <- grepl("[/\\\\]", x) | grepl("\\.(bam|sam|cram|genes\\.results|isoforms\\.results|sf|tsv|txt)$", x, ignore.case = TRUE)
  if (!all(is_file)) return(x)
  y <- .sample_from_file(x)
  if (!any(grepl("[/\\\\]", x)) && length(y) > 1) {     # R turned "bam/S1.bam" into "bam.S1.bam": drop the common folder part
    pre <- y[1]; while (nzchar(pre) && !all(startsWith(y, pre))) pre <- substr(pre, 1L, nchar(pre) - 1L)
    pre <- if (grepl(".", pre, fixed = TRUE)) sub("[^.]*$", "", pre) else ""
    z <- substring(y, nchar(pre) + 1L); if (all(nzchar(z)) && !anyDuplicated(z)) y <- z
  }
  if (anyDuplicated(y)) {                              # .../S1/quant.sf: the folder is the sample
    d <- basename(dirname(gsub("\\", "/", x, fixed = TRUE)))
    y <- if (!anyDuplicated(d) && all(nzchar(d) & d != ".")) d else x
  }
  y
}

#' Read a gene x sample table: any count matrix, normalised matrix or table of gene lengths.
#'
#' Annotation columns (symbol, position, length, biotype) and summary rows (__no_feature, N_unmapped)
#' are taken out, wherever they stand. The output of a program for one sample gives one column.
#' @param what "counts", or "lengths" to read gene lengths (then a Length column is wanted, not dropped)
#' @param strand for STAR and GDC files: "auto", "unstranded", "forward" or "reverse"
#' @return list(matrix, annotation = data.frame(gene_id, gene_name) or NULL, id_column, lengths = named
#'   numeric or NULL, notes, source = name of the one-sample layout or NULL)
read_matrix_auto <- function(path, what = "counts", strand = "auto") {
  df <- read_table_auto(path, matrix_input = TRUE)
  notes <- attr(df, "input_notes"); headerless <- isTRUE(attr(df, "headerless"))
  keys <- .norm_key(colnames(df))
  bad <- names(.NOT_COUNTS)[vapply(.NOT_COUNTS, function(k) all(k %in% keys) && (length(k) > 1 || "Assigned" %in% df[[1]]), logical(1))]
  if (length(bad) && what == "counts") stop("This is ", bad[1], ".")
  if (what == "counts" && all(c("geneid", "chr", "start", "end") %in% keys) && mean(duplicated(df[[match("geneid", keys)]])) > 0.3)
    stop("This table has one row per exon (featureCounts with -f). Count per gene instead: run featureCounts without -f.")
  num_col <- function(x) { v <- .to_num(x); !all(is.na(v)) || all(is.na(x)) }

  one <- NULL; strand_sums <- NULL
  if (headerless) {
    if (ncol(df) == 4 && any(df[[1]] == "N_unmapped")) {
      one <- "STAR ReadsPerGene.out.tab"; id <- 1L; cand <- 2:4
    } else if (ncol(df) == 2) { one <- "two columns without a header (HTSeq)"; id <- 1L; cols <- 2L }
    else { id <- 1L; cols <- setdiff(which(vapply(df, num_col, logical(1))), id)
           notes <- c(notes, "The table has no header, so the samples are called V2, V3, ... Add a first line with the sample names.") }
  } else if (what == "counts") {
    hit <- vapply(.ONE_SAMPLE, function(l) all(l$need %in% keys) && !any(l$not %in% keys), logical(1))
    if (any(hit)) {
      one <- names(.ONE_SAMPLE)[hit][1]; l <- .ONE_SAMPLE[[one]]; id <- match(l$id, keys)
      if (is.null(l$strand)) cols <- match(l$count, keys) else cand <- match(l$strand, keys)
    }
  }
  summary_row <- if (is.null(one) && what != "counts") rep(FALSE, nrow(df)) else grepl(.SUMMARY_ROW_RE, as.character(df[[if (is.null(one)) 1L else id]]))
  if (!is.null(one) && exists("cand", inherits = FALSE)) {
    strand_sums <- vapply(cand, function(j) sum(.to_num(df[[j]])[!summary_row], na.rm = TRUE), numeric(1))
    names(strand_sums) <- c("unstranded", "forward", "reverse")
    s <- if (strand != "auto") strand else if (startsWith(one, "GDC")) "unstranded" else {
      r <- strand_sums[["reverse"]] / max(sum(strand_sums[c("forward", "reverse")]), 1)
      if (r > 0.8) "reverse" else if (r < 0.2) "forward" else "unstranded"
    }
    cols <- cand[match(s, names(strand_sums))]
    notes <- c(notes, sprintf("%s has three count columns; the %s one was used (%s).", one, s,
      if (startsWith(one, "GDC") && strand == "auto") "GDC recommends it for comparing projects" else
        sprintf("%s reads forward, %s reverse", format(strand_sums[["forward"]], big.mark = ","), format(strand_sums[["reverse"]], big.mark = ","))))
  }

  if (is.null(one) && !headerless) {
    # The id is the first column, unless a named id column stands further right and the first is a symbol or a text.
    id <- 1L
    better <- match(c("geneid", "ensemblid", "ensemblgeneid", "ensembl"), keys); better <- better[!is.na(better)][1]
    if (!is.na(better) && better != 1L && !is.numeric(df[[better]]) && !anyDuplicated(df[[better]]) && keys[1] %in% c(.SYMBOL_KEYS, "rownames", "tid")) id <- better
    is_num <- vapply(df, num_col, logical(1)); is_num[id] <- FALSE
    ann_col <- keys %in% .COUNT_ANNOTATION; ann_col[id] <- FALSE
    if (what == "lengths") {
      l <- which(is_num & keys %in% c("length", "genelength", "effectivelength", "efflength", "width"))
      cols <- if (length(l) && any(c("chr", "start", "strand", "chromosome") %in% keys)) l[1] else which(is_num & !(ann_col & !keys %in% c("length", "genelength", "effectivelength", "efflength", "width")))
    } else {
      cols <- which(is_num & !ann_col)
      if (!length(cols)) cols <- which(is_num)
    }
  }
  if (!length(cols) || anyNA(cols)) stop("No numeric sample columns found in ", basename(path))

  ids <- .id_text(df[[id]])
  sym <- match(.SYMBOL_KEYS, keys); sym <- sym[!is.na(sym) & sym != id & !sym %in% cols][1]
  if (is.na(sym) && !headerless) {                    # a text column with an unusual name beside the ids
    t <- which(!vapply(df, num_col, logical(1)) & !keys %in% .COUNT_ANNOTATION); t <- setdiff(t, id); if (length(t)) sym <- t[1]
  }
  gene_name <- if (!is.na(sym)) as.character(df[[sym]])
  sp <- .split_piped_ids(ids)
  if (!is.null(sp)) { ids <- sp$gene_id; if (is.null(gene_name)) gene_name <- sp$gene_name }

  mat <- vapply(df[cols], .to_num, numeric(nrow(df)))
  if (!is.matrix(mat)) mat <- matrix(mat, nrow = nrow(df))
  colnames(mat) <- if (is.null(one)) clean_sample_names(colnames(df)[cols]) else .sample_from_file(path)
  if (is.null(one) && !identical(colnames(mat), colnames(df)[cols])) notes <- c(notes, "The file names in the header were shortened to sample names.")
  rownames(mat) <- ids
  li <- if (!is.null(one)) match(.ONE_SAMPLE[[one]]$length %||% "", keys) else match(c("length", "genelength"), keys)
  li <- li[!is.na(li) & !li %in% cols][1]
  lens <- if (!is.na(li)) .to_num(df[[li]])

  keep <- !is.na(ids) & ids != ""
  if (any(summary_row & keep)) {
    notes <- c(notes, sprintf("%s of the counting program (%s) %s left out.", .plural(sum(summary_row & keep), "summary row"),
                              paste(utils::head(ids[summary_row & keep], 2), collapse = ", "), if (sum(summary_row & keep) == 1) "was" else "were"))
    keep <- keep & !summary_row
  }
  mat <- mat[keep, , drop = FALSE]; ids <- ids[keep]; gene_name <- gene_name[keep]; lens <- lens[keep]
  if (!nrow(mat)) stop("No gene rows found in ", basename(path))
  if (anyDuplicated(ids)) {
    o <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE); o <- o[!duplicated(ids[o])]
    if (what == "counts") notes <- c(notes, sprintf("%s more than once; the row with the most reads was kept.",
                       if (sum(duplicated(ids)) == 1) "1 id occurs" else paste(format(length(ids) - length(o), big.mark = ","), "rows have an id that occurs")))
    mat <- mat[o, , drop = FALSE]; ids <- ids[o]; gene_name <- gene_name[o]; lens <- lens[o]
  }
  mat[!is.finite(mat)] <- NA_real_
  if (what == "counts") notes <- c(notes, .excel_note(if (is.null(gene_name) || all(is.na(gene_name))) ids else gene_name))
  list(matrix = mat, annotation = if (!is.null(gene_name)) data.frame(gene_id = ids, gene_name = gene_name, stringsAsFactors = FALSE),
       id_column = colnames(df)[id], lengths = if (!is.null(lens) && any(is.finite(lens))) stats::setNames(lens, ids), notes = notes,
       source = one, strand_sums = strand_sums)
}

#' Read one count matrix, or several files with one sample (or a few) each, and join them.
#'
#' @param paths files on disk; names their original names (Shiny stores uploads under other names)
#' @return as `read_matrix_auto()`; lengths is a matrix when every file had its own effective lengths
read_count_files <- function(paths, names = basename(paths), strand = "auto") {
  tmp <- tempfile("counts_"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  one <- lapply(seq_along(paths), function(i) {
    p <- file.path(tmp, i, basename(names[i])); dir.create(dirname(p))
    if (!isTRUE(suppressWarnings(file.symlink(normalizePath(paths[i]), p)))) file.copy(paths[i], p)
    tryCatch(read_matrix_auto(p, strand = strand), error = function(e) stop(if (length(paths) > 1) paste0(names[i], ": "), conditionMessage(e), call. = FALSE))
  })
  if (length(one) == 1L) return(one[[1]])
  # STAR: one strand for the whole experiment, from all samples together.
  st <- lapply(one, `[[`, "strand_sums")
  if (strand == "auto" && !any(vapply(st, is.null, logical(1))) && !any(startsWith(vapply(one, function(x) x$source, ""), "GDC"))) {
    s <- Reduce(`+`, st); r <- s[["reverse"]] / max(s[["forward"]] + s[["reverse"]], 1)
    return(read_count_files(paths, names, if (r > 0.8) "reverse" else if (r < 0.2) "forward" else "unstranded"))
  }
  src <- unique(vapply(one, function(x) x$source %||% "", ""))
  if (length(src) > 1) stop("The files come from different programs (", paste(ifelse(nzchar(src), src, "count table"), collapse = ", "), "). Upload the files of one program.")
  # One count column per file under the same heading ("count"): the file names are the samples.
  heads <- lapply(one, function(x) colnames(x$matrix))
  if (all(lengths(heads) == 1L) && anyDuplicated(unlist(heads))) for (i in seq_along(one)) colnames(one[[i]]$matrix) <- .sample_from_file(names[i])
  samples <- unlist(lapply(one, function(x) colnames(x$matrix)))
  if (anyDuplicated(samples)) stop("Several files give the same sample name (", paste(unique(samples[duplicated(samples)]), collapse = ", "),
                                   "). Rename the files after their samples, for example control_1.txt. Salmon and kallisto folders can be uploaded as a .zip in the Analysis tab.")
  ids <- unique(unlist(lapply(one, function(x) rownames(x$matrix))))
  common <- Reduce(intersect, lapply(one, function(x) rownames(x$matrix)))
  if (length(common) < 0.5 * length(ids)) stop(sprintf("Only %s of %s genes are in all files. The samples were probably counted with different annotations.",
                                                       format(length(common), big.mark = ","), format(length(ids), big.mark = ",")))
  mat <- matrix(0, length(ids), length(samples), dimnames = list(ids, samples))
  for (x in one) mat[rownames(x$matrix), colnames(x$matrix)] <- x$matrix
  ann <- do.call(rbind, lapply(one, `[[`, "annotation")); if (!is.null(ann)) ann <- ann[!duplicated(ann$gene_id), , drop = FALSE]
  len <- NULL
  if (all(vapply(one, function(x) !is.null(x$lengths), logical(1)))) {
    len <- sapply(one, function(x) unname(x$lengths[ids])); dimnames(len) <- list(ids, vapply(one, function(x) colnames(x$matrix)[1], ""))
    if (length(samples) != length(one)) len <- NULL else if (all(len == len[, 1], na.rm = TRUE)) len <- stats::setNames(len[, 1], ids)
  }
  notes <- unique(unlist(lapply(one, `[[`, "notes")))
  if (any(grepl("three count columns", notes))) notes <- c(grep("three count columns", notes, invert = TRUE, value = TRUE),
    sprintf("The %s count column was used for every sample.", sub(".*; the (\\w+) one.*", "\\1", grep("three count columns", notes, value = TRUE)[1])))
  notes <- unique(sub("^[0-9,]+ summary rows? of the counting program", "Summary rows of the counting program", notes))
  if (length(common) < length(ids)) notes <- c(notes, sprintf("%s missing from at least one file; the count is 0 there.",
    if (length(ids) - length(common) == 1) "1 gene is" else paste(format(length(ids) - length(common), big.mark = ","), "genes are")))
  list(matrix = mat, annotation = ann, id_column = one[[1]]$id_column, lengths = len, source = one[[1]]$source,
       notes = c(sprintf("%d files were joined to one matrix. The samples are named after the files.", length(paths)), notes))
}

#' Does a matrix look like raw counts? Says what it looks like instead.
#' @return NULL or one sentence
count_matrix_warning <- function(m) {
  m <- m[, colSums(is.finite(m)) > 0, drop = FALSE]; if (!length(m)) return(NULL)
  v <- m[is.finite(m) & m > 0]; if (length(v) < 50) return(NULL)
  s <- colSums(m, na.rm = TRUE); frac <- mean(abs(v - round(v)) > 1e-6)
  tail <- "Differential expression needs raw or estimated counts; upload those if you want to run the analysis."
  if (any(m < 0, na.rm = TRUE)) return(paste("The matrix has negative values, so it holds log values and not counts.", tail))
  if (all(abs(s / 1e6 - 1) < 0.01)) return(paste("Every sample adds up to one million, so these values look like TPM or CPM and not counts.", tail))
  if (frac > 0.5 && max(v) < 30) return(paste("The largest value is", signif(max(v), 3), "and most values have decimals, so these look like log values and not counts.", tail))
  if (frac > 0.95) return(paste("Almost all values have decimals. Estimated counts of tximport with countsFromAbundance look like this, but so do FPKM and normalised counts. Check that these are counts.", tail))
  NULL
}

#' Are these files the transcript tables of Salmon, kallisto or RSEM? Then they can be read like a folder of quantifications.
#' @return the tool, or NA
quant_file_tool <- function(paths, names = basename(paths)) {
  if (any(grepl("genes", names, ignore.case = TRUE))) return(NA_character_)          # quant.genes.sf holds genes
  t <- vapply(paths, function(p) {
    x <- tryCatch(read_table_auto(p, n_max = 5), error = function(e) NULL); k <- .norm_key(colnames(x))
    if (is.null(x) || all(grepl("^ENS[A-Z]*G[0-9]", x[[1]]))) return(NA_character_)
    for (l in .ONE_SAMPLE) if (!is.null(l$quant) && all(l$need %in% k)) return(l$quant)
    NA_character_
  }, "")
  if (anyNA(t) || length(unique(t)) != 1) NA_character_ else unname(t[1])
}

STRAND_CHOICES <- c("Found from the numbers" = "auto", "Unstranded" = "unstranded", "Forward (read 1 on the gene's strand)" = "forward",
                    "Reverse (dUTP, most Illumina stranded kits)" = "reverse")

# ---- which file does my program write? -------------------------------------------

#' The table behind the help in the app and the tables of the user guide (data/help/input_formats.tsv).
input_format_table <- function() {
  t <- utils::read.delim(app_file("data", "help", "input_formats.tsv"), quote = "", stringsAsFactors = FALSE, na.strings = character(0))
  t$export <- gsub("\\n", "\n", t$export, fixed = TRUE)
  t
}

#' "Which file do I need?": choose a program, read which file to use, how to export it and what to keep in mind.
format_help_ui <- function(id, kinds, label) {
  t <- input_format_table(); t <- t[t$kind %in% kinds, , drop = FALSE]
  ch <- lapply(split(seq_len(nrow(t)), factor(t$group, unique(t$group))), function(i) stats::setNames(as.list(t$id[i]), gsub("`", "", t$tool[i], fixed = TRUE)))
  tags$details(tags$summary(tags$strong(label)), div(class = "ctl-block",
    selectInput(id, "Program or source", c(list("Choose one" = ""), ch), selectize = FALSE), uiOutput(paste0(id, "_text"))))
}
format_help_server <- function(input, output, id) {
  output[[paste0(id, "_text")]] <- renderUI({
    t <- input_format_table(); r <- t[t$id == (input[[id]] %||% ""), , drop = FALSE]
    if (!nrow(r)) return(helpText("Shows which file to upload, how to export it, and what to keep in mind."))
    ex <- if (nzchar(r$example)) app_file("data", "example_files", r$example)
    lines <- if (!is.null(ex) && file.exists(ex) && !grepl("xlsx$", ex)) substr(readLines(ex, n = if (startsWith(r$example, "counts/star")) 7L else 4L, warn = FALSE), 1, 230)
    tagList(tags$p(tags$strong("File: "), help_code(r$file)), if (nzchar(r$export)) tags$pre(style = "font-size:.82em;white-space:pre-wrap", r$export),
            if (nzchar(r$keep)) tags$p(tags$strong("Keep in mind: "), help_code(r$keep)),
            if (length(lines)) tagList(tags$p(style = "margin-bottom:2px", tags$strong("It looks like this: "), tags$code(r$example)),
                                       tags$pre(style = "font-size:.78em;overflow-x:auto;white-space:pre", paste(lines, collapse = "\n"))))
  })
}
#' Text with `code` marks as HTML.
help_code <- function(x) {
  p <- strsplit(gsub("**", "", x, fixed = TRUE), "`", fixed = TRUE)[[1]]
  do.call(tagList, lapply(seq_along(p), function(i) if (i %% 2 == 0) tags$code(p[i]) else p[i]))
}

#' Put uploaded transcript tables into one folder per sample, as read_quant_dirs() expects them.
quant_files_to_dir <- function(paths, names, tool, root = tempfile("quant_files_")) {
  s <- .sample_from_file(names)
  if (anyDuplicated(s) || any(tolower(s) %in% c("quant", "abundance", "")))
    stop("The sample names cannot be read from the file names. Rename the files after their samples (control_1.quant.sf), or upload a .zip of the folders.")
  for (i in seq_along(paths)) {
    d <- file.path(root, s[i]); dir.create(d, recursive = TRUE)
    gz <- if (grepl("\\.gz$", names[i], ignore.case = TRUE)) ".gz" else ""
    file.copy(paths[i], file.path(d, paste0(switch(tool, salmon = "quant.sf", kallisto = "abundance.tsv", paste0(s[i], ".isoforms.results")), gz)))
  }
  root
}
