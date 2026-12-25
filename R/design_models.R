# =============================================================================
# design_models.R -- interaction and time-course models for the Analysis tab
#
# Two questions that a plain "target vs reference" comparison cannot answer:
#
#   interaction  Does the effect of the main variable differ between the levels
#                of a second factor?   ~ covariates + modifier + main + modifier:main
#   time course  Does expression change over time, and does the time profile
#                differ between groups?  Time enters as a natural cubic spline:
#                ~ covariates + group * ns(time, df)
#
# All three engines (DESeq2, limma-voom, edgeR) fit the same model matrix. An
# interaction is one contrast (a difference of differences); a time-course test
# asks whether a set of coefficients is zero, so it gives one p-value per gene
# for the whole curve (likelihood-ratio test in DESeq2, F-test in limma / edgeR).
#
# The dm_* functions use nothing from the rest of the app: the exported R script
# contains a copy of them, so it runs exactly the code the app ran.
# =============================================================================

DESIGN_TYPES <- c("Compare groups (target vs reference)" = "groups",
                  "Does an effect differ between groups? (interaction)" = "interaction",
                  "Does expression change over time? (time course)" = "timecourse")

#' Read time points such as "0", "6h", "day 3" or "T24" as numbers. The text around the
#' number must be the same for every sample; returns NULL when that is not so.
parse_time_values <- function(x) {
  x <- trimws(as.character(x)); ok <- !is.na(x) & nzchar(x)
  if (!any(ok)) return(NULL)
  num <- "-?[0-9]+(?:\\.[0-9]+)?"
  m <- regexpr(num, x[ok], perl = TRUE)
  if (any(m < 0)) return(NULL)
  rest <- tolower(gsub("[ _.]", "", sub(num, "#", x[ok], perl = TRUE)))
  if (length(unique(rest)) > 1 || grepl("[0-9]", rest[1])) return(NULL)
  out <- rep(NA_real_, length(x))
  out[ok] <- as.numeric(regmatches(x[ok], m))
  out
}

#' Kinds of comparison in each design, with the wording used in the interface.
DM_KINDS <- c(interaction = "Difference between effects (interaction)",
              within = "Effect within one level",
              time = "Change over time",
              profile = "Time profile differs between groups",
              any = "Any difference between groups (level or profile)")

#' The model specification held in the run settings. With limma, a covariate modelled
#' as a random block is taken out of the fixed part of the design.
design_spec <- function(main, covariates, options, engine = NULL) {
  type <- options$design_type %||% "groups"
  block <- options$limma_block %||% "(none)"
  block <- if (identical(engine, "limma") && nzchar(block) && block != "(none)") block else NULL
  list(type = type, main = main,
       modifier = if (identical(type, "interaction")) options$modifier else NULL,
       time = if (identical(type, "timecourse")) options$time_var else NULL,
       df = if (identical(type, "timecourse")) as.integer(options$spline_df %||% 3) else NULL,
       block = block,
       covariates = setdiff(covariates %||% character(0),
                            c(main, block, if (identical(type, "interaction")) options$modifier,
                              if (identical(type, "timecourse")) options$time_var)))
}

is_model_design <- function(options) isTRUE((options$design_type %||% "groups") %in% c("interaction", "timecourse"))

empty_model_contrasts <- function() {
  data.frame(id = character(0), variable = character(0), reference = character(0), target = character(0),
             kind = character(0), level = character(0), level_ref = character(0), stringsAsFactors = FALSE)
}

#' One comparison row for an interaction or time-course design, with an automatic name.
model_contrast <- function(kind, spec, target = "", reference = "", level = "", level_ref = "", id = NULL) {
  auto <- switch(kind,
    interaction = sprintf("%s_%s_vs_%s_in_%s_vs_%s", spec$main, target, reference, level, level_ref),
    within = sprintf("%s_%s_vs_%s_in_%s", spec$main, target, reference, level),
    time = if (nzchar(level)) sprintf("%s_change_in_%s", spec$time, level) else sprintf("%s_change", spec$time),
    profile = sprintf("%s_%s_vs_%s_%s_profile", spec$main, target, reference, spec$time),
    any = sprintf("%s_%s_vs_%s_any_%s", spec$main, target, reference, spec$time),
    stop("Unknown comparison type: ", kind))
  data.frame(id = make.names(if (is.null(id) || !nzchar(id)) auto else id),
             variable = if (kind == "time") spec$time else spec$main,
             reference = reference, target = target, kind = kind, level = level, level_ref = level_ref,
             stringsAsFactors = FALSE)
}

#' A comparison in words, for tables and the run record.
contrast_question <- function(cr, spec) {
  if (is.null(cr$kind) || is.na(cr$kind) || !nzchar(cr$kind)) return(sprintf("%s vs %s", cr$target, cr$reference))
  switch(cr$kind,
    interaction = sprintf("Is the effect of %s (%s vs %s) different in %s than in %s?",
                          spec$main, cr$target, cr$reference, cr$level, cr$level_ref),
    within = sprintf("Effect of %s (%s vs %s) in %s only", spec$main, cr$target, cr$reference, cr$level),
    time = if (nzchar(cr$level)) sprintf("Does expression change over %s in %s?", spec$time, cr$level)
           else sprintf("Does expression change over %s?", spec$time),
    profile = sprintf("Does the change over %s differ between %s and %s?", spec$time, cr$target, cr$reference),
    any = sprintf("Do %s and %s differ at any %s?", cr$target, cr$reference, spec$time))
}

#' The model as text.
design_label <- function(spec) {
  if (!is.null(spec$block)) {
    b <- spec$block; spec$block <- NULL
    return(sprintf("%s, with %s as a random block", design_label(spec), b))
  }
  if (identical(spec$type, "interaction"))
    return(paste("~", paste(c(spec$covariates, if (!isTRUE(spec$nested)) spec$modifier, spec$main,
                              paste0(spec$modifier, ":", spec$main)), collapse = " + ")))
  if (identical(spec$type, "timecourse")) {
    s <- sprintf("ns(%s, df = %d)", spec$time, spec$df)
    grp <- !identical(spec$main, spec$time)
    return(paste("~", paste(c(spec$covariates, if (!grp) s else if (isTRUE(spec$nested)) c(s, paste0(spec$main, ":", s)) else
      paste(spec$main, "*", s)), collapse = " + ")))
  }
  paste(deparse(design_formula(spec$main, spec$covariates)), collapse = "")
}

# ---- model matrices and contrasts (copied into the exported script) ------------------

#' Natural-spline basis of the time variable, always built from every sample so
#' that all groups share the same knots.
dm_spline <- function(time, df, at = time) {
  b <- splines::ns(time, df = df)
  x <- if (identical(at, time)) b else stats::predict(b, at)
  x <- matrix(as.numeric(x), ncol = df)
  colnames(x) <- paste0("time_s", seq_len(df))
  x
}

#' Model matrix. `base` / `base2` choose the reference level of the main variable
#' and of the modifier, which decides what each coefficient means.
dm_matrix <- function(cd, spec, base = NULL, base2 = NULL) {
  q <- function(v) paste0("`", v, "`")
  if (!is.null(base) && is.factor(cd[[spec$main]])) cd[[spec$main]] <- stats::relevel(cd[[spec$main]], ref = base)
  if (spec$type == "interaction") {
    if (!is.null(base2)) cd[[spec$modifier]] <- stats::relevel(cd[[spec$modifier]], ref = base2)
    f <- c(q(spec$covariates[nzchar(spec$covariates)]), q(spec$modifier), q(spec$main),
           paste0(q(spec$modifier), ":", q(spec$main)))
    if (!length(spec$covariates)) f <- f[-1]
  } else {
    s <- dm_spline(cd[[spec$time]], spec$df)
    for (j in colnames(s)) cd[[j]] <- s[, j]
    grp <- !identical(spec$main, spec$time)
    f <- c(if (length(spec$covariates)) q(spec$covariates), if (grp) q(spec$main), colnames(s),
           if (grp) paste0(q(spec$main), ":", colnames(s)))
  }
  mm <- stats::model.matrix(stats::as.formula(paste("~", paste(f, collapse = " + "))), cd)
  colnames(mm) <- gsub("`", "", colnames(mm), fixed = TRUE)
  if (isTRUE(spec$nested)) {   # donors nested in the second factor / group: its main effect is already in the donor terms
    v <- if (spec$type == "interaction") spec$modifier else spec$main
    mm <- mm[, !colnames(mm) %in% paste0(v, levels(cd[[v]])), drop = FALSE]
  }
  attr(mm, "assign") <- NULL; attr(mm, "contrasts") <- NULL
  mm
}

#' Are individuals (or another covariate) nested in the second factor or the time-course
#' group, for example donors 1-3 wild type and 4-6 knockout? Then that factor's main effect
#' cannot be separated from the individuals, but the interaction still can.
dm_nested <- function(cd, spec) {
  v <- if (spec$type == "interaction") spec$modifier else if (!identical(spec$main, spec$time)) spec$main else NULL
  if (is.null(v) || !length(spec$covariates)) return(FALSE)
  spec$nested <- FALSE; full <- dm_matrix(cd, spec); r <- qr(full)$rank
  if (r == ncol(full)) return(FALSE)
  spec$nested <- TRUE; part <- dm_matrix(cd, spec)
  qr(part)$rank == ncol(part) && ncol(part) == r
}

#' Contrast vector for an interaction-design comparison: (target - reference) in
#' `level`, minus the same difference in `level_ref` when the comparison is an interaction.
dm_contrast <- function(cd, spec, cr) {
  nd <- cd[rep(1, 4), , drop = FALSE]
  main <- c(cr$target, cr$reference, cr$target, cr$reference)
  other <- if (cr$kind == "interaction") cr$level_ref else cr$level
  mod <- c(cr$level, cr$level, other, other)
  nd[[spec$main]] <- factor(main, levels = levels(cd[[spec$main]]))
  nd[[spec$modifier]] <- factor(mod, levels = levels(cd[[spec$modifier]]))
  x <- dm_matrix(nd, spec)
  v <- if (cr$kind == "interaction") (x[1, ] - x[2, ]) - (x[3, ] - x[4, ]) else x[1, ] - x[2, ]
  stats::setNames(as.numeric(v), colnames(x))
}

#' The same model with reference levels chosen so that the comparison is one
#' coefficient; returns the matrix and the coefficient's name.
dm_as_coef <- function(cd, spec, cr) {
  inter <- cr$kind == "interaction"
  nm <- paste0(spec$main, cr$target)
  list(design = dm_matrix(cd, spec, base = cr$reference, base2 = if (inter) cr$level_ref else cr$level),
       coef = if (inter) paste0(spec$modifier, cr$level, ":", nm) else nm)
}

#' For a time-course comparison: the reference level to fit with, and the
#' coefficients that are zero when the answer to the question is "no".
dm_tested <- function(spec, cr) {
  s <- paste0("time_s", seq_len(spec$df))
  if (cr$kind == "time") return(list(base = if (nzchar(cr$level)) cr$level else NULL, coef = s))
  inter <- paste0(spec$main, cr$target, ":", s)
  list(base = cr$reference,
       coef = if (cr$kind == "profile") inter else c(paste0(spec$main, cr$target), inter))
}

#' Fitted log2 fold changes along the time course, from the model coefficients
#' (genes x coefficients, log2 scale). For "time" and "profile" the value at each
#' time is the change since the first time point (for "profile", the difference in
#' that change between the groups); for "any" it is the difference between the groups.
dm_time_effects <- function(beta, cd, spec, cr) {
  tm <- cd[[spec$time]]
  use <- if (cr$kind == "time") (if (nzchar(cr$level)) cd[[spec$main]] == cr$level else rep(TRUE, nrow(cd))) else
    cd[[spec$main]] %in% c(cr$target, cr$reference)
  grid <- sort(unique(tm[use]))
  b <- dm_spline(tm, spec$df, at = grid)
  s <- paste0("time_s", seq_len(spec$df))
  if (cr$kind == "any") {
    e <- beta[, paste0(spec$main, cr$target), drop = TRUE] +
      beta[, paste0(spec$main, cr$target, ":", s), drop = FALSE] %*% t(b)
  } else {
    cf <- if (cr$kind == "time") s else paste0(spec$main, cr$target, ":", s)
    e <- beta[, cf, drop = FALSE] %*% t(sweep(b, 2, b[1, ]))
  }
  colnames(e) <- paste0("log2FC_", spec$time, "_", format(grid, trim = TRUE))
  k <- max.col(replace(abs(e), is.na(e), -1), ties.method = "first")
  list(by_time = e, largest = e[cbind(seq_len(nrow(e)), k)], at = grid[k])
}

# ---- engines (copied into the exported script) ----------------------------------------

#' Library normalisation: TMM and relatives, or length offsets (tximport's recipe).
dm_normalise <- function(counts, method = "TMM", lengths = NULL) {
  norm <- if (exists("normLibSizes", envir = asNamespace("edgeR"), inherits = FALSE))
    getExportedValue("edgeR", "normLibSizes") else edgeR::calcNormFactors
  if (is.null(lengths)) {
    y <- norm(edgeR::DGEList(counts = counts), method = method)
    eff <- y$samples$lib.size * y$samples$norm.factors
    sf <- stats::setNames(eff / exp(mean(log(eff))), colnames(counts))
    return(list(y = y, size_factors = sf, normalised = t(t(counts) / sf)))
  }
  nm <- lengths / exp(rowMeans(log(lengths)))
  nc <- counts / nm
  el <- norm(edgeR::DGEList(nc), method = method)
  el <- el$samples$norm.factors * colSums(nc)
  y <- edgeR::scaleOffset(edgeR::DGEList(counts = counts), log(sweep(nm, 2, el, "*")))
  sf <- stats::setNames(el / exp(mean(log(el))), colnames(counts))
  list(y = y, size_factors = sf, normalised = nc / rep(sf, each = nrow(nc)))
}

dm_sorted <- function(df) {
  df <- df[order(df$pvalue, na.last = TRUE), , drop = FALSE]
  rownames(df) <- NULL
  df
}

#' Results table of a time-course test: the largest fitted change stands in for the
#' fold change, and the fitted change at every time point follows.
dm_time_table <- function(id, base_mean, eff, stat, pvalue, padj, time_name) {
  df <- data.frame(gene_id = id, baseMean = base_mean, log2FoldChange = eff$largest, stat = stat,
                   pvalue = pvalue, padj = padj, stringsAsFactors = FALSE)
  df[[paste0("largest_change_at_", time_name)]] <- eff$at
  cbind(df, as.data.frame(eff$by_time, check.names = FALSE))
}

dm_deseq2 <- function(counts, cd, spec, contrasts, opt, lengths = NULL, tick = function(f, d) NULL) {
  build <- function(x) {
    d <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(countData = counts, colData = cd, design = x))
    if (!is.null(lengths)) SummarizedExperiment::assay(d, "avgTxLength", withDimnames = FALSE) <- lengths
    d
  }
  wald <- spec$type == "interaction"
  x0 <- dm_matrix(cd, spec)
  dds <- NULL
  if (wald) {
    tick(0.25, "Size factors, dispersions and model fit")
    dds <- suppressMessages(DESeq2::DESeq(build(x0), test = "Wald", fitType = opt$fit_type, quiet = TRUE))
  }
  res <- list(); n <- nrow(contrasts)
  for (i in seq_len(n)) {
    cr <- contrasts[i, ]
    tick(0.35 + 0.5 * (i - 1) / n, paste("Testing", cr$id))
    if (wald) {
      cv <- dm_contrast(cd, spec, cr)
      r <- DESeq2::results(dds, contrast = unname(cv), alpha = opt$alpha, lfcThreshold = opt$lfc_threshold,
                           independentFiltering = opt$independent_filtering, cooksCutoff = opt$cooks_cutoff)
      df <- data.frame(gene_id = rownames(r), as.data.frame(r), stringsAsFactors = FALSE, check.names = FALSE)
      if (opt$shrink %in% c("ashr", "apeglm")) {
        if (opt$shrink == "ashr") {
          sr <- suppressMessages(DESeq2::lfcShrink(dds, contrast = unname(cv), res = r, type = "ashr", quiet = TRUE))
        } else {   # apeglm shrinks a coefficient, so refit with levels that make this comparison one
          co <- dm_as_coef(cd, spec, cr)
          x <- co$design; k <- match(co$coef, colnames(x))
          d2 <- dds; DESeq2::design(d2) <- x
          d2 <- suppressMessages(DESeq2::nbinomWaldTest(d2, betaPrior = FALSE, modelMatrix = x, quiet = TRUE))
          r2 <- DESeq2::results(d2, name = DESeq2::resultsNames(d2)[k])
          sr <- suppressMessages(DESeq2::lfcShrink(d2, coef = k, res = r2, type = "apeglm", quiet = TRUE))
        }
        df$log2FoldChange_mle <- df$log2FoldChange; df$lfcSE_mle <- df$lfcSE
        df$log2FoldChange <- as.numeric(sr$log2FoldChange); df$lfcSE <- as.numeric(sr$lfcSE)
      }
    } else {
      td <- dm_tested(spec, cr)
      x <- dm_matrix(cd, spec, base = td$base)
      d <- suppressMessages(DESeq2::DESeq(build(x), test = "LRT", reduced = x[, !colnames(x) %in% td$coef, drop = FALSE],
                                          fitType = opt$fit_type, quiet = TRUE))
      r <- DESeq2::results(d, alpha = opt$alpha, independentFiltering = opt$independent_filtering,
                           cooksCutoff = opt$cooks_cutoff)
      beta <- as.matrix(stats::coef(d)); colnames(beta) <- colnames(x)
      df <- dm_time_table(rownames(r), r$baseMean, dm_time_effects(beta, cd, spec, cr), r$stat, r$pvalue, r$padj, spec$time)
      if (is.null(dds)) dds <- d
    }
    res[[cr$id]] <- dm_sorted(df)
  }
  list(results = res, fit = dds)
}

dm_edger <- function(counts, cd, spec, contrasts, opt, lengths = NULL, tick = function(f, d) NULL) {
  nz <- dm_normalise(counts, opt$norm_method, lengths)
  base <- rowMeans(nz$normalised)
  x0 <- dm_matrix(cd, spec)
  tick(0.25, "Estimating dispersions")
  y <- edgeR::estimateDisp(nz$y, x0, robust = opt$edger_robust)
  ql <- opt$edger_test != "lrt"
  fit_with <- function(x) if (ql) edgeR::glmQLFit(y, x, robust = opt$edger_robust) else edgeR::glmFit(y, x)
  fit <- fit_with(x0)
  res <- list(); n <- nrow(contrasts)
  for (i in seq_len(n)) {
    cr <- contrasts[i, ]
    tick(0.45 + 0.4 * (i - 1) / n, paste("Testing", cr$id))
    if (spec$type == "interaction") {
      cv <- dm_contrast(cd, spec, cr)
      tr <- if (opt$edger_lfc > 0) edgeR::glmTreat(fit, contrast = cv, lfc = opt$edger_lfc) else
        if (ql) edgeR::glmQLFTest(fit, contrast = cv) else edgeR::glmLRT(fit, contrast = cv)
      tt <- edgeR::topTags(tr, n = Inf, sort.by = "none")$table
      st <- if (!is.null(tt$F)) tt$F else if (!is.null(tt$LR)) tt$LR else NA_real_
      df <- data.frame(gene_id = rownames(tt), baseMean = unname(base[rownames(tt)]), log2FoldChange = tt$logFC,
                       stat = st, pvalue = tt$PValue, padj = tt$FDR, logCPM = tt$logCPM, stringsAsFactors = FALSE)
    } else {
      td <- dm_tested(spec, cr)
      x <- dm_matrix(cd, spec, base = td$base)
      f <- fit_with(x)
      cf <- match(td$coef, colnames(x))
      tr <- if (ql) edgeR::glmQLFTest(f, coef = cf) else edgeR::glmLRT(f, coef = cf)
      tt <- edgeR::topTags(tr, n = Inf, sort.by = "none")$table
      beta <- f$coefficients / log(2); colnames(beta) <- colnames(x)
      df <- dm_time_table(rownames(tt), unname(base[rownames(tt)]), dm_time_effects(beta, cd, spec, cr),
                          if (!is.null(tt$F)) tt$F else tt$LR, tt$PValue, tt$FDR, spec$time)
    }
    res[[cr$id]] <- dm_sorted(df)
  }
  list(results = res, fit = fit, y = y, norm = nz)
}

dm_limma <- function(counts, cd, spec, contrasts, opt, lengths = NULL, tick = function(f, d) NULL) {
  nz <- dm_normalise(counts, opt$norm_method)
  base <- rowMeans(nz$normalised)
  x0 <- dm_matrix(cd, spec)
  vfun <- function(x, ...) if (opt$limma_voom == "quality") limma::voomWithQualityWeights(nz$y, x, ...) else limma::voom(nz$y, x, ...)
  tick(0.25, "voom: mean-variance trend and precision weights")
  v <- vfun(x0)
  b <- NULL; rho <- NULL
  if (!is.null(opt$limma_block) && nzchar(opt$limma_block) && opt$limma_block != "(none)") {
    tick(0.35, "duplicateCorrelation")
    b <- as.character(cd[[opt$limma_block]])
    rho <- limma::duplicateCorrelation(v, x0, block = b)$consensus.correlation
    v <- vfun(x0, block = b, correlation = rho)
    rho <- limma::duplicateCorrelation(v, x0, block = b)$consensus.correlation
  }
  fit_with <- function(x) if (is.null(b)) limma::lmFit(v, x) else limma::lmFit(v, x, block = b, correlation = rho)
  fit <- fit_with(x0)
  res <- list(); n <- nrow(contrasts)
  for (i in seq_len(n)) {
    cr <- contrasts[i, ]
    tick(0.5 + 0.35 * (i - 1) / n, paste("Testing", cr$id))
    if (spec$type == "interaction") {
      # Fitted with this comparison as a coefficient: contrasts.fit() is approximate
      # when precision weights differ between samples and the design is not orthogonal.
      co <- dm_as_coef(cd, spec, cr); k <- match(co$coef, colnames(co$design))
      f2 <- fit_with(co$design)
      if (opt$limma_lfc > 0) {
        f2 <- limma::treat(f2, lfc = opt$limma_lfc, trend = opt$limma_trend, robust = opt$limma_robust)
        tt <- limma::topTreat(f2, coef = k, number = Inf, sort.by = "none")
      } else {
        f2 <- limma::eBayes(f2, trend = opt$limma_trend, robust = opt$limma_robust)
        tt <- limma::topTable(f2, coef = k, number = Inf, sort.by = "none")
      }
      df <- data.frame(gene_id = rownames(tt), baseMean = unname(base[rownames(tt)]), log2FoldChange = tt$logFC,
                       lfcSE = as.numeric(f2$stdev.unscaled[, k] * sqrt(f2$s2.post)), stat = tt$t,
                       pvalue = tt$P.Value, padj = tt$adj.P.Val, AveExpr = tt$AveExpr, stringsAsFactors = FALSE)
    } else {
      td <- dm_tested(spec, cr)
      x <- dm_matrix(cd, spec, base = td$base)
      f <- limma::eBayes(fit_with(x), trend = opt$limma_trend, robust = opt$limma_robust)
      tt <- limma::topTable(f, coef = match(td$coef, colnames(x)), number = Inf, sort.by = "none")
      beta <- f$coefficients; colnames(beta) <- colnames(x)
      df <- dm_time_table(rownames(tt), unname(base[rownames(tt)]), dm_time_effects(beta, cd, spec, cr),
                          if (!is.null(tt$F)) tt$F else tt$t^2, tt$P.Value, tt$adj.P.Val, spec$time)
    }
    res[[cr$id]] <- dm_sorted(df)
  }
  list(results = res, fit = fit, v = v, norm = nz, correlation = rho)
}

dm_run <- function(engine, counts, cd, spec, contrasts, opt, lengths = NULL, tick = function(f, d) NULL) {
  switch(engine,
    deseq2 = dm_deseq2(counts, cd, spec, contrasts, opt, lengths, tick),
    edger = dm_edger(counts, cd, spec, contrasts, opt, lengths, tick),
    limma = dm_limma(counts, cd, spec, contrasts, opt, lengths, tick),
    stop("Interaction and time-course models need DESeq2, limma-voom or edgeR."))
}

#' Functions copied into the exported script (R/de_report.R).
DM_CORE_FUNS <- c("dm_spline", "dm_matrix", "dm_contrast", "dm_as_coef", "dm_tested", "dm_time_effects", "dm_normalise",
                  "dm_sorted", "dm_time_table", "dm_deseq2", "dm_edger", "dm_limma", "dm_run")

#' The engine settings dm_run() reads, with every value explicit.
dm_options <- function(o) {
  yn <- function(x) isTRUE(x)
  list(fit_type = o$fit_type, alpha = as.numeric(o$alpha), lfc_threshold = as.numeric(o$lfc_threshold),
       independent_filtering = yn(o$independent_filtering), cooks_cutoff = yn(o$cooks_cutoff),
       shrink = if ((o$shrink %||% "none") %in% c("ashr", "apeglm")) o$shrink else "none",
       norm_method = o$norm_method, edger_test = o$edger_test, edger_robust = yn(o$edger_robust),
       edger_lfc = as.numeric(o$edger_lfc), limma_voom = o$limma_voom, limma_trend = yn(o$limma_trend),
       limma_robust = yn(o$limma_robust), limma_block = o$limma_block %||% "(none)",
       limma_lfc = as.numeric(o$limma_lfc))
}

# ---- design checks ---------------------------------------------------------------------

#' Combination of group and second factor (or time point) each sample belongs to.
design_cells <- function(cd, spec) {
  if (identical(spec$type, "interaction")) return(droplevels(interaction(cd[[spec$main]], cd[[spec$modifier]], sep = " / ")))
  if (identical(spec$type, "timecourse")) {
    if (identical(spec$main, spec$time)) return(factor(cd[[spec$time]]))
    return(droplevels(interaction(cd[[spec$main]], cd[[spec$time]], sep = " / ")))
  }
  droplevels(as.factor(cd[[spec$main]]))
}

#' Check an interaction or time-course design. Same shape as validate_design().
validate_model_design <- function(sheet, included, spec, types, contrasts) {
  err <- character(0); wrn <- character(0)
  out <- function() list(errors = unique(err), warnings = unique(wrn))
  bad <- function(...) err <<- c(err, sprintf(...))
  inter <- identical(spec$type, "interaction")
  has_group <- !inter && !identical(spec$main, spec$time)
  if (length(included) < 2) { bad("Include at least 2 samples."); return(out()) }
  if (is.null(spec$main) || !nzchar(spec$main)) { bad("Choose the main variable."); return(out()) }
  if (inter && (is.null(spec$modifier) || !nzchar(spec$modifier))) {
    bad("Choose the second factor (for example genotype, when the main variable is treatment)."); return(out())
  }
  if (inter && identical(spec$modifier, spec$main)) { bad("The second factor must differ from the main variable."); return(out()) }
  if (!inter && (is.null(spec$time) || !nzchar(spec$time))) { bad("Choose the time variable."); return(out()) }
  vars <- unique(c(spec$covariates, spec$block, spec$modifier, spec$time, spec$main))
  if (length(miss <- setdiff(vars, colnames(sheet)))) { bad("Unknown variable(s): %s", paste(miss, collapse = ", ")); return(out()) }
  if (!inter && !identical(types[[spec$time]], "numeric")) {
    bad("The time variable '%s' must hold numbers (hours, days ...).", spec$time); return(out())
  }
  for (v in c(if (inter || has_group) spec$main, spec$modifier)) if (identical(types[[v]], "numeric"))
    bad("'%s' is numeric; it must be a factor here.", v)
  if (length(err)) return(out())

  cd <- design_coldata(sheet, included, vars, types)
  for (v in vars) if (n <- sum(is.na(cd[[v]]))) bad("'%s' has %d included sample(s) with no value%s.", v, n,
    if (identical(types[[v]], "numeric")) " (or a value that is not a number)" else "")
  if (length(err)) return(out())
  for (v in vars) if (is.factor(cd[[v]])) cd[[v]] <- droplevels(cd[[v]])
  for (v in vars) if (is.factor(cd[[v]]) && nlevels(cd[[v]]) < 2)
    bad("'%s' has only one level among the included samples%s.", v, if (v %in% spec$covariates) "; remove it" else "")
  if (length(err)) return(out())

  if (inter) {
    tab <- table(cd[[spec$main]], cd[[spec$modifier]])
    if (any(tab == 0)) {
      w <- which(tab == 0, arr.ind = TRUE)[1, ]
      bad("No samples for %s = %s with %s = %s. An interaction needs samples in every combination.",
          spec$main, rownames(tab)[w[1]], spec$modifier, colnames(tab)[w[2]])
    } else if (any(tab == 1)) wrn <- c(wrn, "Some combinations have a single sample; interaction tests will have little power there.")
  } else {
    nt <- length(unique(cd[[spec$time]]))
    if (nt < 2) { bad("'%s' has the same value for every sample.", spec$time); return(out()) }
    if (is.na(spec$df) || spec$df < 1) { bad("The curve needs at least 1 degree of freedom."); return(out()) }
    lim <- nt - 1L
    if (has_group) lim <- min(lim, min(tapply(cd[[spec$time]], cd[[spec$main]], function(x) length(unique(x)))) - 1L)
    if (spec$df > lim) bad("Curve flexibility (df) can be at most %d here: every group needs more time points than df.", max(lim, 0L))
    if (nt > 2 && spec$df == 1) wrn <- c(wrn, "With df = 1 the curve is a straight line, so genes that rise and then fall can be missed.")
  }
  if (length(err)) return(out())

  spec$nested <- dm_nested(cd, spec)
  if (spec$nested) {
    v <- if (inter) spec$modifier else spec$main
    wrn <- c(wrn, sprintf("A covariate is nested in '%s' (each of its levels occurs in one group only, as with different donors per genotype). The model handles this; only the overall difference between the %s levels cannot be tested.", v, v))
    if (!is.null(contrasts) && any(contrasts$kind == "any"))
      bad("'Any difference between groups' cannot be tested when individuals are nested in the groups. Use 'Time profile differs between groups', or limma with the individuals as a random block.")
  }
  mm <- dm_matrix(cd, spec)
  if (qr(mm)$rank < ncol(mm)) {
    bad("The design matrix is not full rank: some combination of variables is confounded. Remove a covariate or include more samples.")
  } else if (nrow(mm) - ncol(mm) < 1) {
    bad("No residual degrees of freedom: %d samples for %d model terms. Add replicates%s.", nrow(mm), ncol(mm),
        if (inter) "" else " or lower the curve's df")
  }

  if (is.null(contrasts) || !nrow(contrasts)) { bad("Add at least one comparison."); return(out()) }
  if (!all(c("kind", "level", "level_ref") %in% colnames(contrasts))) {
    bad("The comparisons were made for another kind of design. Clear them and add new ones."); return(out())
  }
  lv <- if (inter || has_group) levels(cd[[spec$main]]) else character(0)
  l2 <- if (inter) levels(cd[[spec$modifier]]) else character(0)
  ok_kind <- if (inter) c("interaction", "within") else if (has_group) c("time", "profile", "any") else "time"
  for (i in seq_len(nrow(contrasts))) {
    cr <- contrasts[i, ]
    if (!cr$kind %in% ok_kind || !identical(cr$variable, if (cr$kind == "time") spec$time else spec$main)) {
      bad("Comparison '%s' does not fit the current design; remove it.", cr$id); next
    }
    if (cr$kind == "time") {
      if (nzchar(cr$level) && !cr$level %in% lv) bad("Comparison '%s' uses a group with no included samples.", cr$id)
      if (!nzchar(cr$level) && has_group) bad("Comparison '%s' needs a group.", cr$id)
      next
    }
    if (!all(c(cr$reference, cr$target) %in% lv)) bad("Comparison '%s' uses a level with no included samples.", cr$id)
    else if (identical(cr$reference, cr$target)) bad("Comparison '%s' compares a level with itself.", cr$id)
    if (inter && !cr$level %in% l2) bad("Comparison '%s' uses a level of '%s' with no included samples.", cr$id, spec$modifier)
    if (cr$kind == "interaction" && (!cr$level_ref %in% l2 || identical(cr$level, cr$level_ref)))
      bad("Comparison '%s' needs two different levels of '%s'.", cr$id, spec$modifier)
  }
  if (anyDuplicated(contrasts$id)) bad("Two comparisons share the same name.")
  out()
}

# ---- the runner used by run_de_analysis() -------------------------------------------------

#' Fit an interaction or time-course model and return the same fields as the
#' plain engines (.run_deseq2 and friends), so every other tab works unchanged.
.run_model_design <- function(engine, mat, cd, spec, types, contrasts, options, tick, lens = NULL) {
  notes <- character(0)
  for (v in spec$covariates) if (identical(types[[v]], "numeric")) {
    cd[[v]] <- as.numeric(scale(cd[[v]]))
    notes <- c(notes, sprintf("Numeric covariate '%s' was centred and scaled.", v))
  }
  opt <- dm_options(options)
  inter <- identical(spec$type, "interaction")
  if (inter) notes <- c(notes, paste(
    "For an interaction, log2FoldChange is the difference between two log2 fold changes: if it is 1, the",
    "fold change is twice as large in the first level. It is not a fold change between two groups."))
  else {
    notes <- c(notes, sprintf(paste(
      "Time course: '%s' is modelled as a natural cubic spline with %d degree(s) of freedom. Each p-value tests the whole",
      "curve. log2FoldChange is the largest fitted change (largest_change_at_%s says when); the log2FC columns give the",
      "fitted change at every time point."), spec$time, spec$df, spec$time))
    if (engine == "deseq2" && options$lfc_threshold > 0 || engine == "limma" && options$limma_lfc > 0 ||
        engine == "edger" && options$edger_lfc > 0)
      notes <- c(notes, "The |log2 FC| test threshold does not apply to a test of a whole curve and was ignored.")
  }
  if (engine == "deseq2") {
    sh <- options$shrink %||% "none"
    if (sh == "normal") notes <- c(notes, "Normal shrinkage is not available for interaction models, so fold changes were not shrunken. Choose ashr or apeglm to shrink them.")
    if (!inter && sh != "none") notes <- c(notes, "Fold changes are not shrunken in a time course, because each test covers several coefficients.")
    if (inter && opt$shrink != "none") notes <- c(notes, sprintf(paste(
      "log2FoldChange and lfcSE are %s-shrunken; p-values are unchanged. The unshrunken estimates are kept as",
      "log2FoldChange_mle and lfcSE_mle."), opt$shrink))
  }
  if (!is.null(lens)) notes <- c(notes, "Gene-length offsets were used (tximport's recipe).")
  r <- dm_run(engine, mat, cd, spec, contrasts, opt, lens, tick)
  tick(0.88, "Preparing matrices for the plots")
  v <- function(p) as.character(utils::packageVersion(p))

  if (engine == "deseq2") {
    dds <- r$fit
    blind <- isTRUE(options$blind)
    rlog <- identical(options$transform, "rlog")
    tr <- if (rlog) DESeq2::rlog(dds, blind = blind) else if (nrow(dds) >= 1000) DESeq2::vst(dds, blind = blind) else
      DESeq2::varianceStabilizingTransformation(dds, blind = blind)
    mc <- S4Vectors::mcols(dds)
    sf <- DESeq2::sizeFactors(dds)
    if (is.null(sf)) { nf <- DESeq2::normalizationFactors(dds); sf <- exp(colMeans(log(nf))); sf <- sf / exp(mean(log(sf))) }
    vers <- c(DESeq2 = v("DESeq2")); if (inter && opt$shrink != "none") vers[opt$shrink] <- v(opt$shrink)
    return(list(engine = "DESeq2", results = r$results,
      qc = list(size_factors = sf, dispersion = data.frame(
        baseMean = mc$baseMean, gene_est = mc$dispGeneEst, fit = mc$dispFit, final = DESeq2::dispersions(dds),
        outlier = if ("dispOutlier" %in% colnames(mc)) mc$dispOutlier else FALSE, row.names = rownames(dds))),
      transformed = SummarizedExperiment::assay(tr), transform_label = if (rlog) "rlog" else "VST",
      normalised = DESeq2::counts(dds, normalized = TRUE), size_factors = sf, notes = notes, versions = vers))
  }
  nz <- r$norm
  if (engine == "edger") {
    y <- r$y
    return(list(engine = "edgeR", engine_label = "edgeR", results = r$results,
      transformed = edgeR::cpm(y, log = TRUE, prior.count = 2), transform_label = "log2-CPM (TMM)", normalised = nz$normalised,
      qc = list(size_factors = nz$size_factors, bcv = data.frame(
        AveLogCPM = y$AveLogCPM, tagwise = sqrt(y$tagwise.dispersion), trended = sqrt(y$trended.dispersion),
        common = sqrt(y$common.dispersion), row.names = rownames(y))),
      notes = c(notes, sprintf("edgeR %s; common BCV %.3f.", if (opt$edger_test == "lrt") "likelihood-ratio test" else
        "quasi-likelihood F-test", sqrt(y$common.dispersion))),
      versions = c(edgeR = v("edgeR"))))
  }
  if (!is.null(r$correlation)) notes <- c(notes, sprintf(
    "'%s' was modelled as a random block (duplicateCorrelation; consensus correlation %.2f).", opt$limma_block, r$correlation))
  if (opt$limma_voom == "quality") notes <- c(notes, "Sample quality weights were estimated (voomWithQualityWeights).")
  vq <- limma::voom(nz$y, dm_matrix(cd, spec), save.plot = TRUE)
  sw <- if (opt$limma_voom == "quality") (r$v$targets$sample.weights %||% r$v$sample.weights) else NULL
  list(engine = "limma", engine_label = "limma-voom", results = r$results, transformed = r$v$E,
       transform_label = "voom log2-CPM", normalised = nz$normalised,
       qc = list(size_factors = nz$size_factors,
                 voom = list(x = vq$voom.xy$x, y = vq$voom.xy$y, line_x = vq$voom.line$x, line_y = vq$voom.line$y),
                 sample_weights = if (is.null(sw)) NULL else stats::setNames(as.numeric(sw), colnames(r$v$E))),
       notes = notes, versions = c(limma = v("limma"), edgeR = v("edgeR")))
}

# ---- simulated examples -------------------------------------------------------------------

DESIGN_EXAMPLES <- c("Two groups, paired donors (bundled data)" = "paired",
                     "Interaction: 2 genotypes \u00d7 2 treatments (simulated)" = "interaction",
                     "Time course: 2 groups \u00d7 5 time points (simulated)" = "timecourse")

#' Small simulated count matrices for trying the interaction and time-course designs.
#' Negative binomial counts for 3,000 made-up genes; the gene names say what was planted
#' ("KOonly_001" responds in the knockout only), so the result can be checked by eye.
simulate_design_example <- function(kind) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  set.seed(if (kind == "interaction") 101 else 102)
  G <- 3000; base <- stats::runif(G, 3, 11)
  if (kind == "interaction") {
    s <- expand.grid(rep = 1:3, treatment = c("control", "drug"), genotype = c("WT", "KO"), stringsAsFactors = FALSE)
    s$sample <- paste(s$genotype, s$treatment, s$rep, sep = "_")
    drug <- s$treatment == "drug"; ko <- s$genotype == "KO"
    eff <- list(Shared = list(n = 150, f = 1.6 * drug), KOonly = list(n = 100, f = 2.2 * (drug & ko)), Lost = list(n = 80, f = 2 * (drug & !ko)),
                Reversed = list(n = 40, f = 1.5 * drug * ifelse(ko, -1, 1)))
    sheet <- s[, c("sample", "genotype", "treatment")]; types <- list(genotype = "factor", treatment = "factor")
  } else {
    s <- expand.grid(rep = 1:3, time = c(0, 2, 6, 12, 24), group = c("control", "treated"), stringsAsFactors = FALSE)
    s$sample <- sprintf("%s_%gh_%d", s$group, s$time, s$rep); s$h <- paste0(s$time, "h")
    u <- sqrt(s$time / 24); tr <- s$group == "treated"
    eff <- list(Early = list(n = 90, f = tr * 3 * u * exp(1 - 3 * u) * 2.6), Late = list(n = 90, f = tr * 2.6 * u^3), Down = list(n = 80, f = -tr * 2.8 * u),
                Both = list(n = 120, f = 2 * u), Level = list(n = 60, f = 1.5 * tr))
    sheet <- data.frame(sample = s$sample, group = s$group, time = s$h, stringsAsFactors = FALSE); types <- list(group = "factor", time = "factor")
  }
  L <- matrix(base, G, nrow(s)); ids <- sprintf("Gene_%04d", seq_len(G)); i <- 0
  for (k in names(eff)) { r <- i + seq_len(eff[[k]]$n); L[r, ] <- L[r, ] + rep(eff[[k]]$f, each = length(r)); ids[r] <- sprintf("%s_%03d", k, seq_along(r)); i <- max(r) }
  lib <- stats::runif(nrow(s), 0.75, 1.3)
  m <- matrix(stats::rnbinom(length(L), mu = t(t(2^L) * lib), size = 12), G, nrow(s), dimnames = list(ids, s$sample))
  list(counts = m, sheet = sheet, types = types)
}

# ---- figures ------------------------------------------------------------------------------

#' Expression of single genes over time (points per sample, fitted-looking mean line),
#' or across the combinations of an interaction design.
design_profile_plot <- function(res, genes, labels = NULL, style = default_style()) {
  st <- resolve_style(style)
  spec <- res$spec
  m <- res$transformed
  genes <- intersect(genes, rownames(m))
  if (!length(genes)) stop("Those genes were not tested in this run.")
  cd <- res$coldata
  inter <- identical(spec$type, "interaction")
  grp <- !inter && !identical(spec$main, spec$time)
  lab <- if (is.null(labels)) genes else unname(labels[genes]); lab[is.na(lab)] <- genes[is.na(lab)]
  df <- do.call(rbind, lapply(seq_along(genes), function(i) data.frame(
    gene = lab[i], sample = cd$sample, value = as.numeric(m[genes[i], cd$sample]),
    x = if (inter) cd[[spec$main]] else cd[[spec$time]],
    group = if (inter) as.character(cd[[spec$modifier]]) else if (grp) as.character(cd[[spec$main]]) else "all samples",
    stringsAsFactors = FALSE)))
  df$gene <- factor(df$gene, levels = unique(lab))
  pal <- stats::setNames(group_palette(length(unique(df$group))), natural_sort(unique(df$group)))
  pos <- if (inter) ggplot2::position_dodge(width = 0.15) else ggplot2::position_identity()
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = value, colour = group, group = group)) +
    ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 0.9, position = pos) +
    ggplot2::geom_point(size = st$point_size + 0.6, alpha = 0.75, position = pos) +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    ggplot2::scale_colour_manual(values = pal, name = if (inter) spec$modifier else if (grp) spec$main else NULL) +
    deg_theme(st) +
    ggplot2::labs(x = if (inter) spec$main else spec$time, y = paste("Expression,", res$transform_label))
  if (!inter && !grp) p <- p + ggplot2::guides(colour = "none")
  p
}
