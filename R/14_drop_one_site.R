## =============================================================================
## LDscnR-multi/R/14_drop_one_site.R
##
## DROP-ONE-SITE CHECK. Is an outlier region supported by more than one
## population? Each population (input/population.rds) is removed in turn and the
## EMMAX scan repeated on the rest; a region is kept only if it is confirmed
## every time.
##
## CONFIRMED means: one of the region's units passes BH among the units that
## were significant in the full data (column `kept`). Requiring genome-wide
## significance again (column `kept_genomewide`) is too strict to use as the
## rule: with fewer individuals all q-values can slip just past alpha
## together. On the 3sp positive control, dropping one site of 6 leaves no unit
## at q <= 0.05 (lowest 0.063), although 98 of the 100 hits keep p < 0.05.
## The retest is not independent evidence -- the units were chosen on data
## that include the remaining individuals -- so passing is not a replication.
##
## Why: when one population has an extreme phenotype (typically one site with
## an extreme climate), every locus that differs strongly in that population
## correlates with the phenotype, and neither the GRM nor latent factors can
## separate the two. On the RepAdapt A. halleri set (10 sites), one site of 3
## individuals accounted for every bio7 outlier unit.
##
## A region that fails is not shown to be false: dropping a population also
## loses power, most of all the one that gives the phenotype its range. It
## fails because the data support it from one population only.
##
## Stage 1 is not repeated: the LD units, and the GRM restricted to the
## remaining individuals, come from the full data. EMMAX only: external
## p-values (external_pvalues/*.rds) cannot be recomputed here.
## =============================================================================

DROP_ONE_ENGINES <- c(emmax_unit = "unit", emmax_simes = "simes")

## p-values divided by their own genomic inflation factor (never < 1), F scale.
.gc_f <- function(p, df2) {
  gif <- stats::qf(stats::median(p, na.rm = TRUE), 1, df2, lower.tail = FALSE) / stats::qf(0.5, 1, df2)
  if (!is.finite(gif) || gif <= 1) return(p)
  stats::pf(stats::qf(p, 1, df2, lower.tail = FALSE) / gif, 1, df2, lower.tail = FALSE)
}

## p-value of every tested unit with the individuals in `keep` only.
.drop_one_scan <- function(X, GRM, y, covariate, cov_method, keep, test_units) {
  y <- y[keep]
  if (length(unique(y)) < 2L) return(NULL)              # no phenotype left to test
  cv <- if (!is.null(covariate)) covariate[keep]
  if (!is.null(cv) && length(unique(cv)) < 2L) cv <- NULL
  covar <- if (!is.null(cv) && cov_method == "gls") factor(cv)
  prep <- emmax_setup(.impute_mean(X[keep, , drop = FALSE]), .psd_grm(GRM[keep, keep], quiet = TRUE), covar = covar)
  p <- emmax_fast(prep, adjust_phenotype(y, if (cov_method == "residualise") cv))
  test_units(as.numeric(p), prep$df2)
}

#' Drop-one-site check for one EMMAX engine
#'
#' @param dataset_dir Dataset folder (or variable view) with run_stage_B() output.
#' @param engine "emmax_unit" or "emmax_simes".
#' @param cfg Resolved config; reads alpha, size_floor, unit_repr,
#'   covariate_method and drop_one_gc (TRUE: unit p-values get unit-based
#'   genomic control, in the full data and in every drop).
#' @return list(units, regions, drops), also written to
#'   output/drop_one_site/<engine>/ as CSV; NULL when there are fewer than
#'   three populations.
run_drop_one_site <- function(dataset_dir, engine, cfg = resolve_config(dataset_dir), force = FALSE) {
  stopifnot(engine %in% names(DROP_ONE_ENGINES))
  pop_f <- ds_path(dataset_dir, "input", "population.rds")
  if (!file.exists(pop_f)) return(NULL)
  statistic <- DROP_ONE_ENGINES[[engine]]
  stageB <- file.path(dataset_dir, "output", paste0("stageB_", engine))
  out_dir <- file.path(dataset_dir, "output", "drop_one_site", engine)
  out_f <- file.path(out_dir, "drop_one_site.rds")
  inputs <- c(file.path(stageB, "outlier_test.rds"), pop_f,
              ds_path(dataset_dir, "input", "phenotype.rds"),
              receipt_path(ds_path(dataset_dir, "cache")))
  cv_f <- ds_path(dataset_dir, "input", "covariate.rds")
  if (file.exists(cv_f)) inputs <- c(inputs, cv_f)
  params <- list(size_floor = cfg$size_floor, alpha = cfg$alpha, unit_repr = cfg$unit_repr,
                 covariate_method = cfg$covariate_method, gc = isTRUE(cfg$drop_one_gc))
  if (!force && !stage_stale(out_dir, inputs, params, label = paste0("drop_one_site:", engine)))
    return(readRDS(out_f))

  s1 <- build_stage1(dataset_dir, cfg)
  d <- read_dataset(dataset_dir, need_phenotype = TRUE)
  ids <- rownames(s1$genotypes)
  pop <- as.character(readRDS(pop_f)[ids])
  if (anyNA(pop)) stop(pop_f, ": population names do not cover the genotyped individuals.")
  pops <- sort(unique(pop))
  if (length(pops) < 3L) return(NULL)
  y <- stats::setNames(as.numeric(d$phenotype), ids)
  cov_method <- match.arg(cfg$covariate_method, c("gls", "residualise"))

  ## What is scanned: the unit matrix, or for Simes the units' own markers.
  base <- LDscnR:::.ld_outlier_units(s1$stage1, s1$map, cfg$size_floor)
  if (statistic == "unit") {
    X <- ld_unit_matrix(s1$genotypes, s1$stage1, s1$map, size_floor = cfg$size_floor, repr = cfg$unit_repr)
    as_p <- function(p) p
  } else {
    idx <- sort(unique(unlist(base$member_idx)))
    X <- s1$genotypes[, idx, drop = FALSE]
    as_p <- function(p) { full <- rep(NA_real_, nrow(s1$map)); full[idx] <- p; full }
  }
  ## A unit that cannot be tested after a drop (monomorphic) is not confirmed.
  bh_sig <- function(p) { p[is.na(p)] <- 1; stats::p.adjust(p, "BH") <= cfg$alpha }
  test_units <- function(p, df2) {
    up <- LDscnR:::.ld_outlier_tested_units(s1$stage1, s1$map, as_p(p), statistic, cfg$size_floor,
                                            cfg$alpha, units = data.table::copy(base))$p
    if (params$gc) .gc_f(up, df2) else up
  }

  ## The full-data result being checked: Stage B's, or Stage B's units after GC.
  full <- readRDS(file.path(stageB, "outlier_test.rds"))
  units <- data.table::copy(full$units)
  stopifnot(nrow(units) == nrow(base), identical(units$unit_id, base$unit_id))
  if (params$gc) {
    n_lev <- if (!is.null(d$covariate) && cov_method == "gls") length(unique(d$covariate)) else 1L
    units[, significant := bh_sig(.gc_f(p, length(ids) - n_lev - 1L))]
  }
  hit <- which(units$significant)
  regions <- data.table::copy(full$regions)
  ## A region's units: the significant ones inside its span (as in n_units).
  members <- lapply(seq_len(nrow(regions)), function(i)
    units[, which(significant & Chr == regions$Chr[i] & from >= regions$from[i] & to <= regions$to[i])])
  keep_r <- lengths(members) > 0L
  regions <- regions[keep_r]; members <- members[keep_r]
  regions <- cbind(region_id = sprintf("R%d", which(keep_r)), regions)

  say("    [drop one site:%s] %d region(s), %d populations\n", engine, nrow(regions), length(pops))
  pvals <- if (nrow(regions)) lapply(stats::setNames(pops, pops), function(k)
    .drop_one_scan(X, s1$GRM, y, d$covariate, cov_method, pop != k, test_units)) else list()
  testable <- !vapply(pvals, is.null, TRUE)
  ## units x drops: confirmed among the full-data hits (S), or significant
  ## genome-wide again (G).
  as_mat <- function(f) if (length(pvals))
    vapply(pvals, function(p) if (is.null(p)) rep(FALSE, nrow(units)) else f(p), logical(nrow(units)))
    else matrix(logical(), nrow(units), 0L)
  S <- as_mat(function(p) { x <- rep(FALSE, length(p)); x[hit] <- bh_sig(p[hit]); x })
  G <- as_mat(bh_sig)

  ## Region x drop: any of the region's units.
  by_region <- function(M) matrix(vapply(seq_len(ncol(M)), function(k)
    vapply(members, function(m) any(M[m, k]), TRUE), logical(length(members))),
    nrow = length(members), dimnames = list(NULL, colnames(M)))
  R <- by_region(S); Rg <- by_region(G)
  lost <- function(M) apply(M, 1L, function(x) paste(colnames(M)[!x], collapse = ";"))
  units <- units[hit]
  Su <- S[hit, , drop = FALSE]; Gu <- G[hit, , drop = FALSE]
  units[, `:=`(n_drops_lost = rowSums(!Su), kept = rowSums(!Su) == 0L, kept_genomewide = rowSums(!Gu) == 0L, lost_without = lost(Su))]
  regions[, `:=`(n_drops_lost = rowSums(!R), kept = rowSums(!R) == 0L, kept_genomewide = rowSums(!Rg) == 0L, lost_without = lost(R))]
  drops <- data.table::data.table(population = colnames(S), n_individuals = as.integer(table(pop)[colnames(S)]),
                                  testable = unname(testable), n_units_confirmed = colSums(S),
                                  n_regions_confirmed = colSums(R), n_regions_genomewide = colSums(Rg))
  res <- list(units = units, regions = regions, drops = drops, n_populations = length(pops))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (n in c("units", "regions", "drops")) data.table::fwrite(res[[n]], file.path(out_dir, paste0(n, ".csv")))
  saveRDS(res, out_f)
  write_receipt(out_dir, inputs = inputs, params = params,
                outputs = c(out_f, file.path(out_dir, paste0(c("units", "regions", "drops"), ".csv"))))
  say("    [drop one site:%s] %d of %d region(s) confirmed whichever population is dropped\n",
      engine, sum(regions$kept), nrow(regions))
  res
}
