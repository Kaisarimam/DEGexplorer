# Prepare DEGexplorer for Posit Connect Cloud. Run from the repository folder, in RStudio.
#
# Connect Cloud publishes from a GitHub repository and installs the packages listed in
# manifest.json. This script writes that file from the packages on this computer, so run
# install_dependencies.R --all first. Then commit manifest.json, open connect.posit.cloud,
# choose Publish > Shiny, pick the repository, and set app.R as the primary file.
# Under the content's settings add the variable DEGEXPLORER_HOSTED = true.

if (!requireNamespace("rsconnect", quietly = TRUE)) install.packages("rsconnect")
options(repos = BiocManager::repositories())
rsconnect::writeManifest(
  appDir = ".",
  appFiles = c("app.R", "LICENSE", list.files("R", full.names = TRUE), list.files("data", recursive = TRUE, full.names = TRUE)),
  appPrimaryDoc = "app.R")
message("manifest.json written. Commit it and publish the repository on connect.posit.cloud.")
