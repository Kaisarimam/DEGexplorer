# =============================================================================
# hosting.R -- settings for a public or shared server
#
# On a personal computer nothing here changes the app. On a server set
#   DEGEXPLORER_HOSTED=true          no access to folders on the server, upload limit, notice
#   DEGEXPLORER_MAX_UPLOAD_MB=300    largest file a visitor can upload
# Some hosting services are recognised without it, but set it to be sure.
# =============================================================================

is_hosted <- function() {
  v <- tolower(Sys.getenv("DEGEXPLORER_HOSTED", ""))
  if (nzchar(v)) return(v %in% c("1", "true", "yes"))
  Sys.getenv("R_CONFIG_ACTIVE") %in% c("shinyapps", "connect_cloud", "rsconnect") || any(nzchar(Sys.getenv(c("CONNECT_SERVER", "SPACE_ID"))))
}

max_upload_mb <- function() {
  v <- suppressWarnings(as.numeric(Sys.getenv("DEGEXPLORER_MAX_UPLOAD_MB", "")))
  if (length(v) == 1 && is.finite(v) && v > 0) v else if (is_hosted()) 300 else 2048
}

hosting_notice <- function() {
  if (!is_hosted()) return(NULL)
  shiny::div(class = "note-warn", style = "font-size:.9em",
    shiny::strong("Public server. "), sprintf("Files are used only in your session and are deleted when you close the page; uploads are limited to %s MB. ", format(max_upload_mb())),
    "For unpublished, patient-derived or very large data, run DEGexplorer on your own computer: ",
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
