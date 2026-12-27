# =============================================================================
# help.R -- explanations on hover
#
# The texts are in data/help/glossary.txt (plain text, one block per term) and the
# papers in data/help/references.csv. They are sent to the browser once, with the page,
# so an explanation opens at once even while R is busy with an analysis.
#
# Pausing on a term for about half a second opens a short explanation; "Read more" shows the
# definition, an example, what to watch out for, and papers. The Help tab lists every term.
# =============================================================================

#' Read the glossary: list(id = list(title, group, s, d, e, w, r, i, t)).
read_glossary <- function(path = app_file("data", "help", "glossary.txt")) {
  x <- readLines(path, encoding = "UTF-8", warn = FALSE); x <- x[!startsWith(x, "#")]
  b <- split(x, cumsum(startsWith(x, "@"))); b <- Filter(function(l) startsWith(l[1], "@"), b)
  out <- lapply(b, function(l) {
    h <- trimws(strsplit(sub("^@", "", l[1]), "|", fixed = TRUE)[[1]]); l <- l[-1][nzchar(trimws(l[-1]))]
    k <- substr(l, 1, 1); v <- trimws(substring(l, 3)); f <- function(n) if (n %in% k) v[match(n, k)] else ""
    words <- function(n, sep) { z <- trimws(strsplit(f(n), sep)[[1]]); as.list(z[nzchar(z)]) }
    list(id = h[1], title = h[2], group = h[3], s = f("s"), d = f("d"), e = f("e"), w = f("w"), r = words("r", " +"), i = words("i", " +"), t = words("t", ";"))
  })
  stats::setNames(out, vapply(out, `[[`, "", "id"))
}

read_references <- function(path = app_file("data", "help", "references.csv"))
  utils::read.csv(path, colClasses = "character", encoding = "UTF-8", check.names = FALSE)

GLOSSARY_GROUPS <- c("Statistics", "Data", "Differential expression", "Transcripts", "Expression values", "Figures", "Clusters", "Enrichment", "Databases")

#' Everything the page needs, as JSON.
help_json <- function() {
  g <- read_glossary(); r <- read_references()
  inputs <- unlist(lapply(g, function(x) stats::setNames(rep(x$id, length(x$i)), unlist(x$i)))); names(inputs) <- unlist(lapply(g, `[[`, "i"))
  text <- unlist(lapply(g, function(x) rep(x$id, length(x$t)))); names(text) <- tolower(unlist(lapply(g, `[[`, "t")))
  j <- jsonlite::toJSON(list(groups = GLOSSARY_GROUPS, terms = lapply(g, function(x) x[c("title", "group", "s", "d", "e", "w", "r")]),
    suffix = as.list(inputs[startsWith(names(inputs), "*")]), refs = stats::setNames(lapply(seq_len(nrow(r)), function(i) as.list(r[i, -1])), r$key), inputs = as.list(inputs), text = as.list(text)), auto_unbox = TRUE)
  gsub("</", "<\\/", j, fixed = TRUE)
}

#' An icon next to text that has no control of its own.
help_icon <- function(id) tags$span(class = "dex-q", role = "button", tabindex = "0", `data-help` = id, `aria-label` = "Explain", "?")

help_head <- function() {
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  tagList(tags$style(HTML(paste(readLines(app_file("data", "help", "help.css"), warn = FALSE), collapse = "\n"))),
          tags$script(HTML(paste0("window.DEXHELP=", help_json(), ";"))),
          tags$script(HTML(paste(readLines(app_file("data", "help", "help.js"), warn = FALSE), collapse = "\n"))))
}

help_tab_ui <- function() tagList(
  h4("Terms and methods explained"),
  helpText("Pause on a label, a menu entry or a table header anywhere in the app to see what it means. All explanations are listed here, with examples and papers to read."),
  tags$input(id = "dex-search", class = "form-control", type = "search", placeholder = "Search, for example: background, FDR, PCA", `aria-label` = "Search the explanations", style = "max-width:420px;margin-bottom:12px"),
  div(id = "dex-glossary"))
