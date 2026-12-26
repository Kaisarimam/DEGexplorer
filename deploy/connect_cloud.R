# Make the package list for Posit Connect Cloud. Run from the repository folder:
#
#   Rscript deploy/connect_cloud.R [output file]        default: renv.lock, replaced
#
# Connect Cloud installs the packages listed in renv.lock. The one on the main branch
# records the computer the app was tested on, and two things in it don't suit the server:
#   - Connect Cloud knows R up to 4.6.0. With a newer version in the file it falls back to
#     R 4.0.5, where most of the packages don't install.
#   - pathview is only used for KEGG maps, and KEGG is off on a public server. SPIA is only
#     needed to check results against the package.
# Run this on the branch that Connect Cloud publishes from (connect-cloud), after merging main.

out <- c(commandArgs(trailingOnly = TRUE), "renv.lock")[1]
r_version <- "4.6.0"
drop <- c("pathview", "SPIA")
extra <- "org.Mm.eg.db"          # mouse, next to the human annotation in install_dependencies.R

lock <- jsonlite::read_json("renv.lock")
want <- new.env()
for (x in parse("install_dependencies.R"))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && as.character(x[[2]])[1] %in% c("required", "recommended", "bioc", "cran_extra")) eval(x, want)
top <- setdiff(c(unlist(mget(c("required", "recommended", "bioc", "cran_extra"), envir = want), use.names = FALSE), extra), drop)
if (length(m <- setdiff(top, names(lock$Packages)))) stop("Not in renv.lock: ", paste(m, collapse = ", "))

# the packages the app uses, and everything they need
needs <- function(p) {
  d <- unlist(lock$Packages[[p]][c("Depends", "Imports", "LinkingTo", "Requirements")], use.names = FALSE)
  intersect(unique(sub("[ (].*$", "", trimws(unlist(strsplit(as.character(d), ","))))), names(lock$Packages))
}
keep <- character(0); todo <- top
while (length(todo)) { keep <- c(keep, todo); todo <- setdiff(unique(unlist(lapply(todo, needs))), keep) }

fields <- c("Package", "Version", "Source", "Repository", "Depends", "Imports", "LinkingTo", "NeedsCompilation")
bioc <- lock$Bioconductor$Version
pk <- lapply(lock$Packages[sort(keep)], function(p) {
  p <- p[intersect(fields, names(p))]
  if (identical(p$Source, "Bioconductor")) p$Repository <- paste("Bioconductor", bioc)
  p
})
newer <- vapply(pk, function(p) {
  d <- unlist(strsplit(paste(unlist(p$Depends), collapse = ","), ","))
  r <- sub(".*>= *([0-9.]+).*", "\\1", grep("^\\s*R\\s*\\(", d, value = TRUE))
  length(r) > 0 && package_version(r[1]) > r_version
}, NA)
if (any(newer)) stop("These need a newer R than ", r_version, ": ", paste(names(pk)[newer], collapse = ", "))

lock$R$Version <- r_version
lock$R$Repositories <- lapply(lock$R$Repositories, function(r) {   # ready-built Linux packages
  if (identical(r$Name, "CRAN")) r$URL <- "https://packagemanager.posit.co/cran/latest"
  r
})
lock$Packages <- pk
jsonlite::write_json(lock, out, auto_unbox = TRUE, pretty = 2)
cat(sprintf("%s: %d packages for R %s and Bioconductor %s\n", out, length(pk), r_version, bioc))
