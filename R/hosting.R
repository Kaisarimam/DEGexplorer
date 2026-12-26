# =============================================================================
# hosting.R -- which packages are installed; settings for a public or shared server
#
# On a personal computer nothing here changes the app. On a server set
#   DEGEXPLORER_HOSTED=true          no access to folders on the server, upload limit, notice
#   DEGEXPLORER_MAX_UPLOAD_MB=300    largest file a visitor can upload
#   DEGEXPLORER_KEGG=true            turn KEGG on; only with a KEGG licence for service providers
# Some hosting services are recognised without it, but set it to be sure.
# =============================================================================

.BASE_PACKAGES <- c("R", "base", "compiler", "datasets", "graphics", "grDevices", "grid", "methods", "parallel",
                    "splines", "stats", "stats4", "tcltk", "tools", "utils")
.pkg_found <- new.env(parent = emptyenv())

#' Is a package installed, with everything it imports? It is not loaded: loading all optional
#' packages at the start takes hundreds of MB and several seconds before they are needed.
#' Only a yes is remembered, so a package installed while the app runs is found.
has_pkg <- function(pkg, .open = character(0)) {
  if (isTRUE(.pkg_found[[pkg]]) || pkg %in% loadedNamespaces() || pkg %in% .open) return(TRUE)
  d <- suppressWarnings(utils::packageDescription(pkg, fields = c("Depends", "Imports")))
  if (!is.list(d)) return(FALSE)
  need <- unlist(strsplit(as.character(stats::na.omit(unlist(d, use.names = FALSE))), ","))
  need <- setdiff(gsub("[[:space:]]|\\(.*$", "", need), c(.BASE_PACKAGES, ""))
  for (p in need) if (!has_pkg(p, c(.open, pkg))) return(FALSE)
  .pkg_found[[pkg]] <- TRUE
  TRUE
}

is_hosted <- function() {
  v <- tolower(Sys.getenv("DEGEXPLORER_HOSTED", ""))
  if (nzchar(v)) return(v %in% c("1", "true", "yes"))
  # the branch that is published on Posit Connect Cloud carries an empty file named HOSTED
  if (exists("app_file", mode = "function") && file.exists(app_file("HOSTED"))) return(TRUE)
  Sys.getenv("R_CONFIG_ACTIVE") %in% c("shinyapps", "connect_cloud", "rsconnect") || any(nzchar(Sys.getenv(c("CONNECT_SERVER", "POSIT_PRODUCT", "SPACE_ID"))))
}

max_upload_mb <- function() {
  v <- suppressWarnings(as.numeric(Sys.getenv("DEGEXPLORER_MAX_UPLOAD_MB", "")))
  if (length(v) == 1 && is.finite(v) && v > 0) v else if (is_hosted()) 300 else 2048
}

#' KEGG lets academic users query it from their own computer, but asks anyone who offers a
#' service built on it for a licence (www.kegg.jp/kegg/legal.html). A public server therefore
#' runs without KEGG unless its owner has that licence and says so.
kegg_enabled <- function()
  !is_hosted() || tolower(Sys.getenv("DEGEXPLORER_KEGG", "")) %in% c("1", "true", "yes")

KEGG_OFF_NOTE <- paste("KEGG is switched off on this public server, because KEGG asks public services for a licence.",
                       "It works when you run DEGexplorer on your own computer. Reactome and WikiPathways are available here.")

#' Drops KEGG from a set of choices when it is switched off.
without_kegg <- function(x, drop = "KEGG") if (kegg_enabled()) x else x[!x %in% drop]

#' One line in the server's log when a visitor leaves: how much memory R holds.
log_memory <- function(what = "visitor left") {
  f <- "/proc/self/status"
  if (!is_hosted() || !file.exists(f)) return(invisible())
  mb <- function(k) round(as.numeric(gsub("[^0-9]", "", grep(k, readLines(f, warn = FALSE), value = TRUE)[1])) / 1024)
  message(sprintf("[DEGexplorer] %s; memory %s MB, highest %s MB", what, mb("^VmRSS"), mb("^VmHWM")))
}

hosting_notice <- function() {
  if (!is_hosted()) return(NULL)
  shiny::div(class = "note-warn", style = "font-size:.9em",
    shiny::strong("Public server. "), sprintf("Files are used only in your session and are deleted when you close the page; uploads are limited to %s MB. Analyses run one at a time, so if the page seems to wait, another visitor's analysis is probably running. ", format(max_upload_mb())),
    "For unpublished, patient-derived or very large data, and for KEGG pathways, run DEGexplorer on your own computer: ",
    shiny::a("github.com/Kaisarimam/DEGexplorer", href = "https://github.com/Kaisarimam/DEGexplorer", target = "_blank"), ".")
}

#' Unpack a user's zip into a new folder: no paths that leave the folder, and a cap on
#' the unpacked size (a small zip can expand to fill the disk).
safe_unzip <- function(zipfile, exdir, max_mb = 10 * max_upload_mb()) {
  l <- utils::unzip(zipfile, list = TRUE)
  if (!nrow(l)) stop("That zip file is empty.")
  n <- gsub("\\\\", "/", l$Name)
  if (any(grepl("^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)", n))) stop("That zip file holds paths outside its own folder, so it was not opened.")
  if (sum(as.numeric(l$Length)) > max_mb * 1024^2) stop(sprintf("Unpacked, that zip is larger than %s MB.", format(max_mb)))
  dir.create(exdir, showWarnings = FALSE, recursive = TRUE)
  utils::unzip(zipfile, exdir = exdir)
  invisible(exdir)
}
