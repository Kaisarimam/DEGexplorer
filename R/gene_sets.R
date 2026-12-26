# =============================================================================
# gene_sets.R -- one catalogue of gene set databases, used by every enrichment method
#
# Sources
#   orgdb    Gene Ontology from the organism's Bioconductor OrgDb
#   gorel    Gene Ontology, dated release bundled in data/go_release (human)
#   kegg     KEGG, read from KEGG when used
#   msigdb   MSigDB collections through msigdbr (other organisms by orthology)
#   graphite PANTHER pathways through the graphite package (human)
#   do       Disease Ontology with its genes, as prepared by the DOSE project
#   enrichr  gene set libraries published by Enrichr. Only the library is downloaded:
#            your genes are never sent, and the test runs here against your own background.
#   custom   a GMT file
#
# term_gene_sets() returns the sets of any database keyed to the ids of the loaded
# table, so ORA, GSEA, CAMERA/ROAST, GSVA and the rest all read the same sets.
# =============================================================================

.gs_db <- function(key, label, group, source, collection = NA, sub = NULL, library = NA, min = 5, max = 500, human_only = FALSE, about = "")
  list(key = key, label = label, group = group, source = source, collection = collection, sub = sub,
       library = library, min = min, max = max, human_only = human_only, about = about)

GENE_SET_GROUPS <- c("Gene Ontology", "Pathways", "MSigDB collections", "Transcription factors", "miRNA targets",
                     "Disease and phenotype", "Cell types and tissues", "Drugs and perturbations")

GENE_SET_CATALOGUE <- local({
  v <- go_release_version(); rel <- function(x) sprintf("GO release %s (human): %s", v, x)
  l <- c(list(
    .gs_db("BP", "GO (organism OrgDb): Biological Process", "Gene Ontology", "orgdb", min = 10, about = "What the gene products do together, for example 'mitotic nuclear division'."),
    .gs_db("MF", "GO (organism OrgDb): Molecular Function", "Gene Ontology", "orgdb", min = 10, about = "What a single gene product does, for example 'protein kinase activity'."),
    .gs_db("CC", "GO (organism OrgDb): Cellular Component", "Gene Ontology", "orgdb", min = 10, about = "Where in the cell the gene product is found.")),
    if (!is.na(v)) list(
      .gs_db("GOREL_BP", rel("Biological Process"), "Gene Ontology", "gorel", min = 10, human_only = TRUE, about = "Processes from one fixed release of the Gene Ontology that ships with the app, so results can be repeated later."),
      .gs_db("GOREL_MF", rel("Molecular Function"), "Gene Ontology", "gorel", min = 10, human_only = TRUE, about = "Molecular functions from the Gene Ontology release that ships with the app."),
      .gs_db("GOREL_CC", rel("Cellular Component"), "Gene Ontology", "gorel", min = 10, human_only = TRUE, about = "Places in the cell from the Gene Ontology release that ships with the app.")),
    list(
    .gs_db("KEGG", "KEGG pathway", "Pathways", "kegg", min = 10, about = "Manually drawn maps of metabolism, signalling and disease."),
    .gs_db("KEGG_MEDICUS", "MSigDB: KEGG MEDICUS networks", "Pathways", "msigdb", "C2", "CP:KEGG_MEDICUS", about = "Short KEGG networks, many of them disease or drug variants of a pathway."),
    .gs_db("REACTOME", "MSigDB: Reactome", "Pathways", "msigdb", "C2", c("CP:REACTOME", "REACTOME"), about = "Peer-reviewed human pathways, arranged from broad to narrow."),
    .gs_db("WIKIPATHWAYS", "MSigDB: WikiPathways", "Pathways", "msigdb", "C2", c("CP:WIKIPATHWAYS", "WIKIPATHWAYS"), about = "Pathways drawn and maintained by the research community."),
    .gs_db("BIOCARTA", "MSigDB: BioCarta", "Pathways", "msigdb", "C2", c("CP:BIOCARTA", "BIOCARTA"), about = "Short signalling pathways. No longer updated by BioCarta."),
    .gs_db("PID", "MSigDB: Pathway Interaction Database (PID)", "Pathways", "msigdb", "C2", c("CP:PID", "PID"), about = "Human signalling pathways curated by the NCI and Nature. No longer updated."),
    .gs_db("PANTHER", "PANTHER pathways", "Pathways", "graphite", library = "panther", human_only = TRUE, about = "Signalling pathways of the PANTHER classification system. Its small metabolic pathways carry no gene list in this source."),
    .gs_db("HALLMARK", "MSigDB: Hallmark", "MSigDB collections", "msigdb", "H", about = "50 refined sets, each for one well-defined process. A good first choice."),
    .gs_db("MSIG_C1", "MSigDB C1: chromosome position", "MSigDB collections", "msigdb", "C1", max = 2000, about = "Genes of one cytogenetic band. Enrichment points to gains, losses or regional regulation."),
    .gs_db("MSIG_CGP", "MSigDB C2: chemical and genetic perturbations", "MSigDB collections", "msigdb", "C2", "CGP", about = "Signatures from published experiments, such as a knockout or a treatment."),
    .gs_db("MSIG_CP", "MSigDB C2: all canonical pathways", "MSigDB collections", "msigdb", "C2", "^CP", about = "Reactome, WikiPathways, BioCarta, PID and others in one collection."),
    .gs_db("MSIG_C3", "MSigDB C3: all regulatory targets", "MSigDB collections", "msigdb", "C3", max = 5000, about = "Predicted targets of transcription factors and miRNAs."),
    .gs_db("MSIG_C4", "MSigDB C4: computational cancer sets", "MSigDB collections", "msigdb", "C4", about = "Cancer modules mined from large expression collections."),
    .gs_db("GOBP_MSIG", "MSigDB C5: GO Biological Process", "MSigDB collections", "msigdb", "C5", c("GO:BP", "BP"), about = "The MSigDB version of GO, with near-duplicate terms removed."),
    .gs_db("GOMF_MSIG", "MSigDB C5: GO Molecular Function", "MSigDB collections", "msigdb", "C5", c("GO:MF", "MF"), about = "Molecular functions, in the version of the MSigDB release."),
    .gs_db("GOCC_MSIG", "MSigDB C5: GO Cellular Component", "MSigDB collections", "msigdb", "C5", c("GO:CC", "CC"), about = "Cellular components, in the version of the MSigDB release."),
    .gs_db("MSIG_C6", "MSigDB C6: oncogenic signatures", "MSigDB collections", "msigdb", "C6", about = "Genes that respond when a cancer pathway is switched on or off."),
    .gs_db("IMMUNESIGDB", "MSigDB C7: ImmuneSigDB", "MSigDB collections", "msigdb", "C7", "IMMUNESIGDB", about = "Contrasts between immune cell states from published studies."),
    .gs_db("MSIG_VAX", "MSigDB C7: vaccine response", "MSigDB collections", "msigdb", "C7", "VAX", about = "Blood responses to vaccination."),
    .gs_db("MSIG_C9", "MSigDB C9: computational perturbation signatures", "MSigDB collections", "msigdb", "C9", about = "Effects of losing one gene, derived from large perturbation screens."),
    .gs_db("MSIG_C8", "MSigDB C8: cell type signatures", "Cell types and tissues", "msigdb", "C8", max = 2000, about = "Marker genes of cell types from single-cell studies."),
    .gs_db("TFT", "MSigDB: TF targets (GTRD, from ChIP-seq)", "Transcription factors", "msigdb", "C3", c("TFT:GTRD", "GTRD", "TFT"), max = 5000, about = "Genes with a ChIP-seq binding site of the factor in the promoter."),
    .gs_db("TFT_LEGACY", "MSigDB: TF targets (promoter motifs)", "Transcription factors", "msigdb", "C3", c("TFT:TFT_LEGACY", "TFT_LEGACY", "TFT_Legacy", "TFT:TFT_Legacy"), max = 5000, about = "Genes with a conserved binding motif near the transcription start site."),
    .gs_db("CHEA", "ChEA 2022 (published ChIP-seq studies)", "Transcription factors", "enrichr", library = "ChEA_2022", max = 5000, about = "Target genes reported by published ChIP studies."),
    .gs_db("TRRUST", "TRRUST 2019 (curated TF targets)", "Transcription factors", "enrichr", library = "TRRUST_Transcription_Factors_2019", max = 5000, about = "Human and mouse TF targets collected from the literature."),
    .gs_db("ENCODE_CHEA", "ENCODE and ChEA consensus TF targets", "Transcription factors", "enrichr", library = "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X", max = 5000, about = "Targets supported by both ENCODE and ChEA."),
    .gs_db("MIRDB", "MSigDB: miRNA targets (miRDB)", "miRNA targets", "msigdb", "C3", c("MIR:MIRDB", "MIRDB"), about = "High-confidence predictions of the MirTarget algorithm."),
    .gs_db("MIR_LEGACY", "MSigDB: miRNA targets (seed motifs)", "miRNA targets", "msigdb", "C3", c("MIR:MIR_LEGACY", "MIR_LEGACY", "MIR:MIR_Legacy", "MIR_Legacy"), about = "Genes that share a conserved miRNA seed match in the 3' UTR."),
    .gs_db("MIRTARBASE", "miRTarBase 2017 (experimentally supported)", "miRNA targets", "enrichr", library = "miRTarBase_2017", about = "miRNA targets with experimental evidence."),
    .gs_db("HPO", "MSigDB: Human Phenotype Ontology", "Disease and phenotype", "msigdb", "C5", "HPO", about = "Genes linked to an abnormality seen in patients, such as 'seizure'."),
    .gs_db("DO", "Disease Ontology", "Disease and phenotype", "do", human_only = TRUE, about = "Genes linked to human diseases, arranged as an ontology."),
    .gs_db("JENSEN", "DISEASES (Jensen lab, curated)", "Disease and phenotype", "enrichr", library = "Jensen_DISEASES_Curated_2025", about = "Curated gene-disease associations."),
    .gs_db("DISGENET", "DisGeNET", "Disease and phenotype", "enrichr", library = "DisGeNET", about = "Gene-disease associations from databases and the literature."),
    .gs_db("GWASCAT", "GWAS Catalog", "Disease and phenotype", "enrichr", library = "GWAS_Catalog_2025", about = "Genes reported for traits in genome-wide association studies."),
    .gs_db("MGI", "MGI mammalian phenotypes (knockout mice)", "Disease and phenotype", "enrichr", library = "MGI_Mammalian_Phenotype_Level_4_2024", about = "Phenotypes seen in mice that lack the gene."),
    .gs_db("CELLMARKER", "CellMarker 2024", "Cell types and tissues", "enrichr", library = "CellMarker_2024", max = 2000, about = "Cell type markers collected from the literature."),
    .gs_db("PANGLAO", "PanglaoDB 2021", "Cell types and tissues", "enrichr", library = "PanglaoDB_Augmented_2021", max = 2000, about = "Cell type markers from single-cell data."),
    .gs_db("GTEX", "GTEx tissues 2023", "Cell types and tissues", "enrichr", library = "GTEx_Tissues_V8_2023", about = "Genes that are high or low in one human tissue."),
    .gs_db("ARCHS4", "ARCHS4 tissues", "Cell types and tissues", "enrichr", library = "ARCHS4_Tissues", max = 3000, about = "Genes most specific for a tissue across public RNA-seq data."),
    .gs_db("LINCS", "LINCS L1000 drug signatures (consensus)", "Drugs and perturbations", "enrichr", library = "LINCS_L1000_Chem_Pert_Consensus_Sigs", about = "Genes that go up or down when cells are treated with a compound."),
    .gs_db("DSIGDB", "DSigDB drug signatures", "Drugs and perturbations", "enrichr", library = "DSigDB", about = "Genes linked to drugs and small molecules."),
    .gs_db("GEO_DRUG_UP", "GEO drug experiments: genes up", "Drugs and perturbations", "enrichr", library = "Drug_Perturbations_from_GEO_up", about = "Genes that increase in published drug experiments."),
    .gs_db("GEO_DRUG_DOWN", "GEO drug experiments: genes down", "Drugs and perturbations", "enrichr", library = "Drug_Perturbations_from_GEO_down", about = "Genes that decrease in published drug experiments.")))
  l <- l[order(match(vapply(l, `[[`, "", "group"), GENE_SET_GROUPS))]
  stats::setNames(l, vapply(l, `[[`, "", "key"))
})

CUSTOM_DATABASE <- c("My gene sets (GMT file)" = "CUSTOM")
ENRICH_DATABASES <- stats::setNames(names(GENE_SET_CATALOGUE), vapply(GENE_SET_CATALOGUE, `[[`, "", "label"))
MSIGDB_DATABASES <- names(Filter(function(d) d$source == "msigdb", GENE_SET_CATALOGUE))
ENRICHR_DATABASES <- names(Filter(function(d) d$source == "enrichr", GENE_SET_CATALOGUE))

database_label <- function(db) {
  if (is.null(db)) return("")
  all <- c(ENRICH_DATABASES, CUSTOM_DATABASE); i <- match(db, all)
  ifelse(is.na(i), db, names(all)[i])
}

#' Choices for a database selector, in groups; the custom GMT entry comes last.
database_choices <- function(custom = TRUE, drop = character(0)) {
  keys <- without_kegg(setdiff(names(GENE_SET_CATALOGUE), drop), c("KEGG", "KEGG_MEDICUS"))
  g <- lapply(GENE_SET_GROUPS, function(x) { k <- keys[vapply(GENE_SET_CATALOGUE[keys], `[[`, "", "group") == x]
    as.list(stats::setNames(k, vapply(GENE_SET_CATALOGUE[k], `[[`, "", "label"))) })
  names(g) <- GENE_SET_GROUPS
  g <- g[lengths(g) > 0]
  if (custom) g[["My own"]] <- as.list(CUSTOM_DATABASE)
  g
}

# ---- what a database needs ------------------------------------------------------------

#' What the gene sets of one database need. Lines that start with "#" are explanations.
term_set_missing_packages <- function(database, organism = NULL) {
  org <- organism %||% .default_organism()
  if (is.null(database) || identical(database, "CUSTOM")) return(character(0))
  if (database %in% c("KEGG", "KEGG_MEDICUS") && !kegg_enabled()) return(paste("#", KEGG_OFF_NOTE))
  d <- GENE_SET_CATALOGUE[[database]]; if (is.null(d)) return(paste("# Unknown database:", database))
  human <- identical(org$key, "human")
  need_orgdb <- function() { l <- organism_orgdb_missing(org)
    if (is.null(l)) character(0) else if (startsWith(l, "BiocManager")) l else paste("#", l, "Set its OrgDb package under Organism (Other).") }
  need <- function(p, how) if (has_pkg(p)) character(0) else sprintf('%s("%s")', how, p)
  if (d$source == "gorel" && !human)
    return(sprintf("# The bundled GO release is built from the human GAF; for %s choose a 'GO (organism OrgDb)' database.", org$label))
  if (d$human_only && !human) return(sprintf("# %s holds human genes only; for %s choose another database.", d$label, org$label))
  switch(d$source,
    orgdb = c(need_orgdb(), need("GO.db", "BiocManager::install")),
    gorel = character(0),
    kegg = c(need_orgdb(), need("clusterProfiler", "BiocManager::install")),
    msigdb = c(need("msigdbr", "install.packages"), if (!nzchar(org$msigdbr %||% "")) sprintf("# MSigDB has no gene sets for %s.", org$label)),
    graphite = c(need("graphite", "BiocManager::install"), need_orgdb()),
    do = c(need("RSQLite", "install.packages"), need_orgdb()),
    enrichr = if (!human) c(need("babelgene", "install.packages"), if (!nzchar(org$msigdbr %||% "")) sprintf("# %s holds human genes, and no orthologs are available for %s.", d$label, org$label)))
}

# ---- cache ----------------------------------------------------------------------------

.term_set_cache <- new.env(parent = emptyenv())
.msigdbr_cache <- new.env(parent = emptyenv())

gene_set_cache_dir <- function() {
  d <- file.path(tools::R_user_dir("DEGexplorer", "cache"), "gene_sets")
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  if (dir.exists(d) && file.access(d, 2) == 0) d else tempdir()
}

# ---- MSigDB ---------------------------------------------------------------------------

#' Fetch an MSigDB collection, tolerating the v10 rename of category/subcategory to
#' collection/subcollection. A subcollection that starts with "^" is a pattern.
fetch_msigdbr_raw <- function(collection, subcollection_options = NULL, species = "Homo sapiens") {
  try_one <- function(subcoll) {
    a1 <- list(species = species, collection = collection)
    if (!is.null(subcoll)) a1$subcollection <- subcoll
    r <- tryCatch(suppressMessages(do.call(msigdbr::msigdbr, a1)), error = function(e) e)
    if (inherits(r, "error") && !"collection" %in% names(formals(msigdbr::msigdbr))) {
      a2 <- list(species = species, category = collection)
      if (!is.null(subcoll)) a2$subcategory <- subcoll
      r <- tryCatch(do.call(msigdbr::msigdbr, a2), error = function(e) e)
    }
    r
  }
  slim <- function(r) {   # msigdbr returns about 25 columns; five are used
    r <- as.data.frame(r); s <- intersect(c("gs_subcollection", "gs_subcat"), colnames(r))[1]
    keep <- intersect(c("gs_name", "ensembl_gene", "human_ensembl_gene", "gene_symbol", "human_gene_symbol", "gs_subcollection", "gs_subcat", "gs_url", "gs_description"), colnames(r))
    v <- if ("db_version" %in% colnames(r)) as.character(r$db_version[1]) else NA_character_
    r <- r[, setdiff(keep, c("gs_url", "gs_description")), drop = FALSE]
    attr(r, "db_version") <- v; attr(r, "sub") <- s
    # msigdbr keeps every collection it reads; on a small server that memory is needed elsewhere
    if (is_hosted()) tryCatch({ e <- utils::getFromNamespace("pkg_env", "msigdbr"); rm(list = ls(e), envir = e) }, error = function(e) NULL)
    r
  }
  offline <- function(e) if (grepl("download|resolve|connect|timed out|HTTP", conditionMessage(e), ignore.case = TRUE))
    stop("MSigDB could not be downloaded. It needs the internet the first time. (", conditionMessage(e), ")", call. = FALSE)
  if (is.null(subcollection_options) || startsWith(subcollection_options[1], "^")) {
    r <- try_one(NULL)
    if (inherits(r, "error")) { offline(r); stop("msigdbr returned no gene sets for collection '", collection, "': ", conditionMessage(r)) }
    r <- slim(r)
    if (!is.null(subcollection_options)) { a <- attributes(r)[c("db_version", "sub")]
      r <- r[grepl(subcollection_options[1], r[[a$sub]]), , drop = FALSE]; attr(r, "db_version") <- a$db_version }
    if (!nrow(r)) stop("msigdbr returned no gene sets for collection '", collection, "'.")
    return(r)
  }
  for (sc in subcollection_options) {
    r <- try_one(sc)
    if (inherits(r, "error")) offline(r) else if (nrow(r) > 0) return(slim(r))
  }
  stop("Could not retrieve MSigDB collection '", collection, "'. ",
       "Check msigdbr::msigdbr_collections() for the names your version uses.")
}

fetch_msigdbr_cached <- function(collection, subcollection_options = NULL, species = "Homo sapiens") {
  key <- paste(species, collection, paste(subcollection_options, collapse = "|"), sep = "::")
  if (is.null(.msigdbr_cache[[key]])) .msigdbr_cache[[key]] <- fetch_msigdbr_raw(collection, subcollection_options, species)
  .msigdbr_cache[[key]]
}

pretty_msigdb_name <- function(x) {
  x <- gsub("^(HALLMARK_|REACTOME_|WP_|GOBP_|GOMF_|GOCC_|BIOCARTA_|PID_|HP_|KEGG_MEDICUS_|KEGG_)", "", x)
  # Sentence case, but gene names and abbreviations keep their capitals: "E2F targets". Words without
  # a vowel (TCF, RSV, PDGFR) and words with a digit are taken for abbreviations; the others are listed.
  caps <- c("DNA", "RNA", "OAS", "FASTK", "MYC", "CYP", "SYK", "LYN", "FYN", "TYK", "KRAS", "TNFA", "AKT", "MAPK", "ERK", "EGFR", "VEGF", "HIPPO", "NOTCH", "STAT", "JAK", "UV", "ATP", "ADP", "NAD", "NADPH", "TCA", "ER", "ROS", "COV", "SARS", "HIV", "RHO", "RAS", "RAF",
            "PI", "AMPK", "CREB", "GABA", "NMDA", "AMPA", "IGF", "INSR", "KIT", "ALK", "RET", "PTEN", "RUNX", "SUMO", "APC", "IFN", "IFNG", "IFNA", "IFNB", "PCNA", "MITF", "ACE", "ATM", "ATR", "PKA", "RAB", "ERBB",
            "EPH", "DAG", "PIP", "AURKA", "AIDS", "COVID", "UPR", "NER", "HDAC", "FOXO", "GLI", "HOX", "NANOG", "NEF", "NOD", "PARP", "PIWI", "PPAR", "SMAD", "SMO", "SNARE", "SOS", "SOX", "STING", "TRAF", "TRAIL", "TRIF",
            "TRKA", "TWEAK", "UPAR", "VIF", "EMT", "ECM", "EPO", "ERAD", "ESR", "GPI", "LDL", "MECP", "AXL", "CDC", "CAR", "TLR", "IL", "ISG", "MTOR", "FAS", "FGFR", "SREBP", "ROBO", "DUB", "SASP", "IKK", "RIG", "GO", "ID", "II", "III", "IV", "VI", "VII", "VIII", "IX", "XI")
  own <- c(MRNA = "mRNA", RRNA = "rRNA", TRNA = "tRNA", NCRNA = "ncRNA", MIRNA = "miRNA", LNCRNA = "lncRNA", SNRNA = "snRNA", SIRNA = "siRNA", PIRNA = "piRNA", GTPASE = "GTPase", ATPASE = "ATPase", NFKB = "NF-kB", CAMP = "cAMP", CGMP = "cGMP", COA = "CoA", VS = "vs", TH = "Th", DN = "down")
  word <- function(w) {   # one word in capitals
    if (w %in% names(own)) own[[w]] else if (grepl("[0-9]", w) || w %in% caps || grepl("^[BCDFGHJKLMNPQRSTVWXZ]+$", w)) {
      if (grepl("^[BCDFGHJKLMNPQRSTVWXZ]{3,}S$", w)) sub("S$", "s", w) else w
    } else if (endsWith(w, "S") && sub("S$", "", w) %in% c(names(own), caps)) paste0(word(sub("S$", "", w)), "s") else tolower(w)
  }
  one <- function(w) {
    v <- vapply(w, word, "", USE.NAMES = FALSE)
    v[w == "I" & c("", w[-length(w)]) %in% c("TYPE", "CLASS", "COMPLEX", "PHASE", "POLYMERASE", "FACTOR", "POL")] <- "I"
    if (length(v) && identical(v[1], tolower(w[1]))) substr(v[1], 1, 1) <- toupper(substr(v[1], 1, 1))
    paste(v, collapse = " ")
  }
  vapply(strsplit(x, "_", fixed = TRUE), one, "")
}

# Set names that are codes (miRNAs, factors, cytobands, study ids) read best as they are.
.MSIG_PLAIN <- c("MSIG_C1", "MSIG_CGP", "MSIG_C3", "MSIG_C4", "IMMUNESIGDB", "MSIG_VAX", "TFT", "TFT_LEGACY", "MIRDB", "MIR_LEGACY", "MSIG_C6")

msigdb_term2gene <- function(database, species = "Homo sapiens") {
  d <- GENE_SET_CATALOGUE[[database]]
  if (is.null(d) || d$source != "msigdb") stop("Unknown MSigDB database: ", database)
  raw <- fetch_msigdbr_cached(d$collection, d$sub, species)
  if (!kegg_enabled() && any(k <- startsWith(raw$gs_name, "KEGG_"))) { v <- attr(raw, "db_version"); raw <- raw[!k, , drop = FALSE]; attr(raw, "db_version") <- v }
  gcol <- intersect(c("ensembl_gene", "human_ensembl_gene"), colnames(raw))[1]
  if (is.na(gcol)) stop("msigdbr output has no Ensembl gene id column.")
  t2g <- unique(raw[, c("gs_name", gcol)])
  colnames(t2g) <- c("term", "gene")
  t2g <- t2g[!is.na(t2g$gene) & t2g$gene != "", , drop = FALSE]
  scol <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(raw))[1]
  t2s <- if (is.na(scol)) NULL else {
    x <- unique(raw[, c("gs_name", scol)]); colnames(x) <- c("term", "gene")
    x[!is.na(x$gene) & x$gene != "", , drop = FALSE]
  }
  u <- unique(t2g$term)
  t2n <- data.frame(term = u, name = if (database %in% .MSIG_PLAIN) gsub("_", " ", u) else pretty_msigdb_name(u), stringsAsFactors = FALSE)
  list(t2g = t2g, t2s = t2s, t2n = t2n, version = attr(raw, "db_version"))
}

# ---- Enrichr libraries ------------------------------------------------------------------

#' Download (once) and read one Enrichr library: list(sets, names, version).
enrichr_library <- function(library) {
  f <- file.path(gene_set_cache_dir(), paste0("enrichr_", library, ".gmt"))
  if (!file.exists(f) || file.size(f) < 1000) {
    if (!grepl("^[A-Za-z0-9_-]+$", library)) stop("Not a library name: ", library)
    tmp <- paste0(f, ".part"); o <- options(timeout = max(300, getOption("timeout"))); on.exit(options(o), add = TRUE)
    u <- paste0("https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=", library)
    r <- tryCatch({ utils::download.file(u, tmp, quiet = TRUE, mode = "wb"); NULL }, error = function(e) e, warning = function(w) w)
    if (!is.null(r) || !file.exists(tmp) || file.size(tmp) < 1000)
      stop("The library '", library, "' could not be downloaded from Enrichr. It needs the internet the first time.", if (!is.null(r)) paste0(" (", conditionMessage(r), ")"))
    file.rename(tmp, f)
  }
  p <- strsplit(readLines(f, warn = FALSE, encoding = "UTF-8"), "\t", fixed = TRUE); p <- p[lengths(p) >= 3]
  s <- lapply(p, function(v) { g <- sub(",[-0-9.eE]+$", "", trimws(v[-(1:2)])); unique(g[nzchar(g)]) })   # some libraries carry weights
  n <- make.unique(trimws(vapply(p, `[[`, "", 1))); names(s) <- n
  s <- s[lengths(s) > 0]
  list(sets = s, names = stats::setNames(names(s), names(s)),
       version = sprintf("%s, downloaded %s", library, format(as.Date(file.mtime(f)))))
}

#' Human symbols in a list of sets -> symbols of another organism, by orthology.
sets_to_organism <- function(sets, organism) {
  if (identical(organism$key, "human")) return(sets)
  o <- as.data.frame(babelgene::orthologs(unique(unlist(sets, use.names = FALSE)), species = organism$msigdbr, human = TRUE))
  m <- split(o$symbol, o$human_symbol)
  s <- lapply(sets, function(g) unique(unlist(m[intersect(g, names(m))], use.names = FALSE)))
  s[lengths(s) > 0]
}

# ---- pathways through graphite, Disease Ontology ------------------------------

#' Gene sets of one graphite database as symbols; conversion takes a while, so it is kept on disk.
graphite_sets <- function(library, species = "hsapiens") {
  v <- as.character(utils::packageVersion("graphite"))
  f <- file.path(gene_set_cache_dir(), sprintf("graphite_%s_%s_%s.rds", species, library, v))
  if (file.exists(f)) return(readRDS(f))
  p <- tryCatch(suppressMessages(graphite::pathways(species, library)),
                error = function(e) stop("The ", library, " pathways could not be downloaded. They need the internet the first time. (", conditionMessage(e), ")"))
  q <- graphite_convert(p, "SYMBOL")
  s <- lapply(as.list(q), function(x) sub("^SYMBOL:", "", grep("^SYMBOL:", graphite::nodes(x), value = TRUE)))
  id <- vapply(as.list(q), function(x) x@id, "")
  ok <- lengths(s) > 0; s <- s[ok]; id <- id[ok]; nm <- names(s)
  id[!nzchar(id) | is.na(id)] <- nm[!nzchar(id) | is.na(id)]; id <- make.unique(id); names(s) <- id
  r <- list(sets = s, names = stats::setNames(nm, id), version = sprintf("graphite %s, data of %s", v, format(as.Date(p@timestamp))))
  saveRDS(r, f); r
}

#' Disease Ontology: disease -> Entrez ids, including the genes of its more specific diseases.
#' The file is the one the DOSE package uses, from the project's own GitHub pages.
disease_ontology_sets <- function() {
  if (is.null(.term_set_cache$DO)) {
    f <- file.path(gene_set_cache_dir(), "HDO.sqlite")
    if (!file.exists(f)) {
      gz <- paste0(f, ".gz"); o <- options(timeout = max(300, getOption("timeout"))); on.exit(options(o), add = TRUE)
      u <- c("https://raw.githubusercontent.com/YuLab-SMU/DOSE/refs/heads/gh-pages/HDO.sqlite.gz", "https://yulab-smu.top/DOSE/HDO.sqlite.gz"); ok <- FALSE
      for (x in u) if (!ok) ok <- tryCatch({ utils::download.file(x, gz, quiet = TRUE, mode = "wb"); file.size(gz) > 1e5 }, error = function(e) FALSE, warning = function(w) FALSE)
      if (!ok) stop("The Disease Ontology file could not be downloaded. It needs the internet the first time.")
      i <- gzfile(gz, "rb"); b <- file(paste0(f, ".part"), "wb"); while (length(r <- readBin(i, "raw", 1e7))) writeBin(r, b); close(i); close(b); file.rename(paste0(f, ".part"), f); unlink(gz)
    }
    db <- DBI::dbConnect(RSQLite::SQLite(), f, flags = RSQLite::SQLITE_RO); on.exit(DBI::dbDisconnect(db), add = TRUE)
    g <- DBI::dbReadTable(db, "gene2allont"); n <- DBI::dbReadTable(db, "term")
    .term_set_cache$DO <- list(sets = lapply(split(as.character(g$gene), g$id), unique), names = stats::setNames(n$name, n$id),
                               version = sprintf("Human Disease Ontology, gene annotation of the DOSE project, downloaded %s", format(as.Date(file.mtime(f)))))
  }
  .term_set_cache$DO
}

# ---- GMT files ------------------------------------------------------------------------------

#' Read a GMT file (name <tab> description <tab> gene <tab> gene ...).
read_gmt <- function(path) {
  x <- readLines(path, warn = FALSE); x <- x[nzchar(trimws(x))]
  p <- strsplit(x, "\t", fixed = TRUE)
  ok <- lengths(p) >= 3
  if (!any(ok)) stop("No gene sets found. A GMT file has one set per line: name, description, then the genes, separated by tabs.")
  p <- p[ok]
  sets <- lapply(p, function(v) { g <- trimws(v[-(1:2)]); unique(g[nzchar(g)]) })
  names(sets) <- make.unique(vapply(p, function(v) trimws(v[1]), ""))
  sets <- sets[lengths(sets) > 0]
  if (!length(sets)) stop("The gene sets in that file are empty.")
  sets
}

write_gmt <- function(sets, names, file) {
  d <- names[base::names(sets)]; d[is.na(d)] <- base::names(sets)[is.na(d)]
  writeLines(sprintf("%s\t%s\t%s", base::names(sets), gsub("[\t\r\n]", " ", d), vapply(sets, paste, "", collapse = "\t")), file, useBytes = TRUE)
}

#' Genes of every GO term of one ontology, with the genes of its child terms (GOALL), from an OrgDb.
#'
#' The same sets as clusterProfiler::enrichGO() uses. Read with one query, because the usual
#' route through mapIds() takes half a minute and 1.6 GB for the human annotation.
orgdb_go_sets <- function(orgdb, keytype, ont) {
  db <- getExportedValue(orgdb, orgdb); con <- AnnotationDbi::dbconn(db); tb <- DBI::dbListTables(con)
  go <- DBI::dbGetQuery(AnnotationDbi::dbconn(GO.db::GO.db), "SELECT go_id, term, ontology FROM go_term"); go <- go[go$ontology == ont, ]
  col <- list(ENSEMBL = c("ensembl", "ensembl_id"), ENTREZID = c("genes", "gene_id"), SYMBOL = c("gene_info", "symbol"))[[keytype]]; all <- paste0("go_", tolower(ont), "_all")
  if (!is.null(col) && all(c(col[1], all) %in% tb)) {
    x <- DBI::dbGetQuery(con, sprintf("SELECT DISTINCT g.go_id AS term, k.%s AS gene FROM %s g JOIN %s k ON k._id = g._id WHERE k.%s IS NOT NULL", col[2], all, col[1], col[2]))
    x <- x[x$term %in% go$go_id, ]; s <- split(as.character(x$gene), x$term)
  } else {   # annotation packages with another layout, such as yeast
    s <- suppressMessages(AnnotationDbi::mapIds(db, keys = intersect(go$go_id, AnnotationDbi::keys(db, "GOALL")), column = keytype, keytype = "GOALL", multiVals = "list"))
    s <- lapply(s, function(g) unique(g[!is.na(g)])); s <- s[lengths(s) > 0]
  }
  list(sets = s, names = stats::setNames(go$term, go$go_id))
}

# ---- the sets of any database ------------------------------------------------------------------

#' Table ids -> NCBI Gene (Entrez) ids, through the organism's OrgDb.
ids_to_entrez <- function(ids, organism, symbol_map = NULL) {
  kt <- orgdb_keytype(organism$orgdb, ids, symbol_map)
  if (identical(kt$keytype, "ENTREZID")) return(kt$map)
  db <- getExportedValue(organism$orgdb, organism$orgdb)
  k <- unique(stats::na.omit(unname(kt$map)))
  m <- suppressMessages(AnnotationDbi::mapIds(db, keys = k, column = "ENTREZID", keytype = kt$keytype, multiVals = "first"))
  stats::setNames(unname(m[kt$map]), names(kt$map))
}

#' Gene sets of one database, keyed the way the database names its genes.
#'
#' @param ids        the table's gene ids
#' @param symbol_map names = ids, values = symbols
#' @param custom     named list of gene vectors (from read_gmt) for database "CUSTOM"
#' @return list(sets = term -> keys, names = term -> description, key = id -> key, version)
term_gene_sets <- function(database, ids, symbol_map = NULL, organism = NULL, custom = NULL) {
  org <- organism %||% .default_organism()
  ids <- unique(ids[!is.na(ids)])
  base <- function(x) sub("\\.[0-9]+$", "", x)
  sym <- if (is.null(symbol_map)) NULL else stats::setNames(unname(symbol_map[ids]), ids)

  if (identical(database, "CUSTOM")) {
    if (is.null(custom) || !length(custom)) stop("Load a GMT file with your gene sets first.")
    all <- unique(unlist(custom, use.names = FALSE)); up <- toupper(all)
    tries <- list(ids = stats::setNames(ids, ids), base = stats::setNames(base(ids), ids), symbol = sym)
    hit <- vapply(tries, function(k) if (is.null(k)) 0L else sum(toupper(k) %in% up, na.rm = TRUE), 0L)
    if (max(hit) < 10) stop("Fewer than 10 of the table's genes are in that GMT file. Its genes must use the same ids or symbols as the table.")
    k <- tries[[which.max(hit)]]
    i <- match(toupper(k), up)            # tolerate case differences between symbols
    k[!is.na(i)] <- all[i[!is.na(i)]]     # genes in no set stay in the ranking as background
    k[is.na(k)] <- ids[is.na(k)]
    return(list(sets = custom, names = stats::setNames(gsub("_", " ", names(custom)), names(custom)), key = k,
                version = attr(custom, "source") %||% "GMT file"))
  }
  miss <- term_set_missing_packages(database, org)
  if (length(miss)) stop(if (all(startsWith(miss, "#"))) paste(sub("^# ", "", miss), collapse = " ") else
    paste0("Required package(s) not installed. Run:\n", paste(miss, collapse = "\n")))
  d <- GENE_SET_CATALOGUE[[database]]
  by_symbol <- function(x) {
    if (is.null(sym) || !any(!is.na(sym) & nzchar(sym))) stop(d$label, " names genes by symbol, and the loaded table has no gene symbols.")
    c(x[c("sets", "names", "version")], list(key = sym))
  }

  if (d$source == "gorel") {
    if (is.null(symbol_map)) stop("Gene symbols are needed for the GO release databases.")
    s <- go_release_sets(); ont <- sub("^GOREL_", "", database)
    t <- s$t2g[s$t2g$ontology == ont, ]; n <- s$t2n[s$t2n$ontology == ont, ]
    return(list(sets = split(t$gene_symbol, t$go_id), names = stats::setNames(n$name, n$go_id), key = sym, version = paste("GO release", go_release_version())))
  }
  if (d$source == "orgdb") {
    kt <- orgdb_keytype(org$orgdb, ids, symbol_map)
    ck <- paste(org$orgdb, kt$keytype, database)
    if (is.null(.term_set_cache[[ck]])) {
      g <- orgdb_go_sets(org$orgdb, kt$keytype, database)
      .term_set_cache[[ck]] <- list(sets = g$sets, names = g$names, version = orgdb_version(org$orgdb))
    }
    return(c(.term_set_cache[[ck]], list(key = kt$map)))
  }
  if (d$source == "kegg") {
    if (!nzchar(org$kegg %||% "")) stop("No KEGG organism code is set for ", org$label, ".")
    key <- ids_to_entrez(ids, org, symbol_map)
    kegg_kt <- if (org$kegg %in% c("hsa", "mmu", "rno", "dre", "gga", "ssc", "bta", "cfa", "mcc")) "kegg" else "ncbi-geneid"
    ck <- paste("KEGG", org$kegg)
    if (is.null(.term_set_cache[[ck]])) {
      k <- tryCatch(clusterProfiler::download_KEGG(org$kegg, keggType = "KEGG", keyType = kegg_kt),
                    error = function(e) stop("KEGG could not be reached (", conditionMessage(e), "). It needs an internet connection."))
      a <- k$KEGGPATHID2EXTID; n <- k$KEGGPATHID2NAME
      .term_set_cache[[ck]] <- list(sets = split(as.character(a[[2]]), a[[1]]),
                                    names = stats::setNames(sub(" - [^-]*\\([^)]*\\)$", "", n[[2]]), n[[1]]),
                                    version = paste("KEGG, read", format(Sys.Date())))
    }
    return(c(.term_set_cache[[ck]], list(key = key)))
  }
  if (d$source == "graphite") return(by_symbol(graphite_sets(d$library)))
  if (d$source == "do") return(c(disease_ontology_sets(), list(key = ids_to_entrez(ids, org, symbol_map))))
  if (d$source == "enrichr") {
    ck <- paste(d$library, org$key)
    if (is.null(.term_set_cache[[ck]])) { x <- enrichr_library(d$library)
      if (!identical(org$key, "human")) { x$sets <- sets_to_organism(x$sets, org); x$version <- paste0(x$version, ", human genes mapped by orthology") }
      .term_set_cache[[ck]] <- x }
    return(by_symbol(.term_set_cache[[ck]]))
  }
  # MSigDB: match by Ensembl id, or by symbol when the ids are not Ensembl ids.
  t2 <- msigdb_term2gene(database, org$msigdbr)
  if (mean(base(ids) %in% t2$t2g$gene) >= 0.3) { key <- stats::setNames(base(ids), ids); t <- t2$t2g }
  else if (!is.null(sym) && !is.null(t2$t2s) && sum(sym %in% t2$t2s$gene) >= 10) { key <- sym; t <- t2$t2s }
  else if (sum(base(ids) %in% t2$t2g$gene) >= 10) { key <- stats::setNames(base(ids), ids); t <- t2$t2g }
  else stop("Few of the gene ids match MSigDB's ", org$label, " gene sets.")
  v <- t2$version
  list(sets = split(t$gene, t$term), names = stats::setNames(t2$t2n$name, t2$t2n$term), key = key,
       version = paste0("MSigDB ", if (is.null(v) || is.na(v)) "" else v, " (msigdbr ", utils::packageVersion("msigdbr"), ")",
                        if (!identical(org$key, "human")) ", human sets mapped by orthology" else ""))
}

#' Sets restricted to the genes that were measured, re-keyed to the table's ids, within size limits.
#' This is what the methods that need a list of sets per gene id (CAMERA, ROAST, GSVA) use.
sets_for_table <- function(database, ids, symbol_map = NULL, organism = NULL, custom = NULL, min_size = 10, max_size = 500) {
  ts <- term_gene_sets(database, ids, symbol_map, organism, custom)
  key <- ts$key[ids]; ok <- !is.na(key) & nzchar(key); back <- split(ids[ok], unname(key[ok]))
  g <- unlist(ts$sets, use.names = FALSE); i <- match(g, names(back)); hit <- !is.na(i)      # one join instead of a look-up per set
  term <- rep(seq_along(ts$sets), lengths(ts$sets))[hit]; x <- back[i[hit]]
  s <- split(unlist(x, use.names = FALSE), factor(rep(term, lengths(x)), levels = seq_along(ts$sets))); names(s) <- names(ts$sets)
  s <- lapply(s, unique); n <- lengths(s); s <- s[n >= min_size & n <= max_size]
  if (!length(s)) stop("No gene set has between ", min_size, " and ", max_size, " genes in the table.")
  list(sets = s, names = ts$names[names(s)], version = ts$version, n_mapped = sum(ok))
}

# ---- versions -----------------------------------------------------------------------------------

orgdb_version <- function(db) {
  v <- paste(db, utils::packageVersion(db))
  m <- tryCatch(AnnotationDbi::metadata(getExportedValue(db, db)), error = function(e) NULL)
  if (!is.null(m)) { i <- match("GOSOURCEDATE", m[[1]]); if (!is.na(i)) v <- paste0(v, ", GO of ", m[[2]][i]) }
  v
}

#' Every database of the catalogue with its version on this computer, for the versions table.
#' Nothing is downloaded: a database that has not been used yet says so.
gene_set_versions <- function(organism = NULL) {
  org <- organism %||% .default_organism()
  one <- function(d) {
    miss <- term_set_missing_packages(d$key, org)
    if (length(miss)) return(paste("not available:", sub("^# ", "", miss[1])))
    pv <- function(p) paste(p, utils::packageVersion(p))
    switch(d$source,
      orgdb = tryCatch(orgdb_version(org$orgdb), error = function(e) org$orgdb),
      gorel = paste("GO release", go_release_version()),
      kegg = "read live from KEGG",
      msigdb = { k <- ls(.msigdbr_cache); v <- if (length(k)) attr(.msigdbr_cache[[k[1]]], "db_version") else NA
        paste0(pv("msigdbr"), if (!is.na(v %||% NA)) paste0(", MSigDB ", v) else "") },
      graphite = pv("graphite"), do = { f <- file.path(gene_set_cache_dir(), "HDO.sqlite"); if (file.exists(f)) paste("downloaded", format(as.Date(file.mtime(f)))) else "not downloaded yet" },
      enrichr = { f <- file.path(gene_set_cache_dir(), paste0("enrichr_", d$library, ".gmt"))
        if (file.exists(f)) sprintf("%s, downloaded %s", d$library, format(as.Date(file.mtime(f)))) else paste0(d$library, ", not downloaded yet") })
  }
  k <- without_kegg(names(GENE_SET_CATALOGUE), c("KEGG", "KEGG_MEDICUS")); l <- GENE_SET_CATALOGUE[k]
  data.frame(Group = vapply(l, `[[`, "", "group"), Database = vapply(l, `[[`, "", "label"),
             Version = vapply(l, one, ""), About = vapply(l, `[[`, "", "about"), row.names = NULL, stringsAsFactors = FALSE)
}
