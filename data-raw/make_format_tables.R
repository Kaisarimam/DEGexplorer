# =============================================================================
# make_format_tables.R -- writes the tables of tools into docs/user-guide.md
#
#   Rscript data-raw/make_format_tables.R        (from the repository root)
#
# Source: data/help/input_formats.tsv, which the app shows under "Which file does
# my program write?". Edit that file, run this script, and both stay the same.
# =============================================================================
t <- utils::read.delim("data/help/input_formats.tsv", quote = "", stringsAsFactors = FALSE, na.strings = character(0))
esc <- function(x) gsub("|", "\\|", x, fixed = TRUE)
tables <- function(kinds) {
  x <- t[t$kind %in% kinds, ]
  unlist(lapply(unique(x$group), function(g) {
    y <- x[x$group == g, ]
    c("", paste0("**", g, "**"), "", "| Program | File to upload | Keep in mind |", "|---|---|---|",
      sprintf("| %s%s | %s | %s |", esc(y$tool), ifelse(y$checked == "doc", " \\*", ""), esc(y$file), esc(y$keep)))
  }))
}
code <- function(kinds, langs) {
  x <- t[t$kind %in% kinds & nzchar(t$export), ]; x$lang <- ifelse(grepl("Python", x$group) | grepl("^(ds|df) =", x$export), "python", ifelse(grepl("^(featureCounts|htseq|stringtie)", x$export), "bash", "r"))
  unlist(lapply(langs, function(l) { y <- x[x$lang == l, ]; if (!nrow(y)) return(NULL)
    c("", paste0("```", l), utils::head(unlist(Map(function(n, e) c(paste("#", n), strsplit(e, "\\n", fixed = TRUE)[[1]], ""), gsub("`", "", y$tool), y$export)), -1), "```") }))
}
blocks <- list("de" = tables("de"), "de-pipelines" = tables("de_pipeline"), "de-transcripts" = tables("de_tx"), "de-code" = code(c("de", "de_tx"), c("r", "python")),
               "counts" = tables("counts"), "count-pipelines" = tables("pipeline"), "count-databases" = tables("database"), "counts-code" = code(c("counts", "database"), c("bash", "r")))
f <- "docs/user-guide.md"; g <- readLines(f, encoding = "UTF-8")
for (b in names(blocks)) {
  i <- which(g == sprintf("<!-- table:%s -->", b)); j <- which(g == sprintf("<!-- end:%s -->", b)); stopifnot(length(i) == 1, length(j) == 1, j > i)
  g <- c(g[seq_len(i)], blocks[[b]], "", g[j:length(g)])
}
if (!interactive() && !"--check" %in% commandArgs(TRUE)) writeLines(g, f, useBytes = TRUE)
