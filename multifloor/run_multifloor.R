## =============================================================================
## LDscnR-multi/multifloor/run_multifloor.R
##
## Driver for multifloor_stability_test() (R/12_multifloor_stability.R) on one
## dataset folder, with the floor set from multifloor_floor_set()'s defaults
## (2 x 2^k, up to the last floor with >= 100 Stage-1 units; MF_ANCHOR =
## "density" uses round(F * 2^k) from F/4 instead).
## Times each step: Stage 1, each floor's consensus EMMAX scan + permutations,
## the shared Simes marker scan + permutations (simes_floor = lowest floor),
## and the multi-floor aggregation over permutations (consensus, Simes).
## Permutation b is the same label shuffle at every floor (set.seed(b) in
## .emmax_perm_matrix()); checked here by comparing each floor's consensus
## p-values with the lowest floor's, matched by core_snp.
##
##   Rscript multifloor/run_multifloor.R <dataset_dir> <cores> [tests]
## tests: "consensus" (default) or "consensus,simes". The Simes arm adds a
## marker-level permutation scan and a slower per-permutation aggregation.
## Environment:
##   MF_METHOD     "fast" (default) or "full" -- multifloor_stability_test()'s method.
##   MF_UNIT_SCAN  "lowest" (default): one consensus scan + permutations at the
##                 lowest floor; higher floors take its p-values matched by
##                 core_snp (a unit's EMMAX p does not depend on the other units
##                 tested). "per_floor": one scan per floor, plus a check that
##                 they equal the lowest floor's.
##   MF_ANCHOR     "units" (default) or "density" -- multifloor_floor_set()'s anchor.
##   MF_MIN_FLOOR  optional lowest floor (multifloor_floor_set()'s min_floor), e.g. 1.
##   MF_STREAM     "1": compute each permutation's lowest-floor p-values on the fly
##                 (same seeds) instead of storing a units x B matrix.
##   MF_TAG        optional suffix for the output folder.
## Outputs go to output/multifloor (fast) or output/multifloor_full, plus _<MF_TAG>.
##
## LDscnR: the version LDSCNR_PIN names; put a library holding it first with
## LDSCNR_LIB, and check it with LDSCNR_DEV_LOAD_ALL=1 LDSCNR_REPO=<checkout>.
## Outputs: <dataset_dir>/output/multifloor/.
## =============================================================================
args <- commandArgs(TRUE)
ds <- normalizePath(args[1]); cores <- as.integer(if (length(args) > 1) args[2] else 1L)
tests <- strsplit(if (length(args) > 2) args[3] else "consensus", ",")[[1]]
stopifnot(all(tests %in% c("consensus", "simes")), "consensus" %in% tests)
method <- match.arg(Sys.getenv("MF_METHOD", "fast"), c("fast", "full"))
anchor <- match.arg(Sys.getenv("MF_ANCHOR", "units"), c("units", "density"))
tag <- Sys.getenv("MF_TAG")
min_floor <- if (nzchar(Sys.getenv("MF_MIN_FLOOR"))) as.integer(Sys.getenv("MF_MIN_FLOOR")) else NULL
unit_scan <- match.arg(Sys.getenv("MF_UNIT_SCAN", "lowest"), c("lowest", "per_floor"))
if (nzchar(Sys.getenv("LDSCNR_LIB"))) .libPaths(c(Sys.getenv("LDSCNR_LIB"), .libPaths()))
suppressMessages(library(LDscnR))
here <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
for (f in sort(list.files(file.path(here, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
pin <- check_ldscnr()

cfg <- resolve_config(ds); cfg$cores <- cores
out_dir <- file.path(ds, "output", paste0(if (method == "fast") "multifloor" else "multifloor_full",
                                          if (nzchar(tag)) paste0("_", tag))); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
timing <- list()
tick <- function(step, expr) {
  t <- system.time(v <- force(expr))[["elapsed"]]
  timing[[length(timing) + 1L]] <<- data.table(step = step, cores = cores, seconds = round(t, 1))
  say("  [time] %s: %.1f s\n", step, t); v
}
s1 <- tick("stage1", build_stage1(ds, cfg))
cl <- data.table::as.data.table(s1$stage1$clusters)
FLOORS <- multifloor_floor_set(cfg$size_floor, n_loci = if ("n_loci" %in% names(cl)) cl$n_loci else cl$n_snps,
                               anchor = anchor, min_floor = min_floor)
floor_set <- data.table(floor = as.integer(FLOORS), n_units = attr(FLOORS, "n_units"), rule = attr(FLOORS, "rule"))
FLOORS <- as.integer(FLOORS)
say("LDscnR %s (pin ok = %s), cores = %d, F = %d, floors %s (%s); units %s\n", pin$version, pin$ok, cores,
    cfg$size_floor, paste(FLOORS, collapse = ","), floor_set$rule[1], paste(floor_set$n_units, collapse = ","))
fwrite(floor_set, file.path(out_dir, "floor_set.csv"))

stream <- identical(Sys.getenv("MF_STREAM"), "1")
core_of <- function(fl) LDscnR:::.ld_outlier_units(s1$stage1, s1$map, fl)$core_snp
c0 <- core_of(min(FLOORS))
if (stream) {
  ## MF_STREAM=1: no stored permutation matrix. Permutation b's consensus
  ## p-values at the lowest floor are computed when first needed, exactly as
  ## .emmax_perm_matrix() does (set.seed(b); perm_fun(b, y); emmax_fast), and
  ## cached for that b only -- for floors with many units (e.g. floor 1, all
  ## singletons) where a units x B matrix would not fit comfortably in memory.
  d <- read_dataset(ds, need_phenotype = TRUE)
  if (!is.null(d$covariate)) stop("MF_STREAM=1 does not handle input/covariate.rds.")
  perm_fun <- resolve_perm_fun(ds)
  stream_prep <- tick(sprintf("unit_setup_floor%d (ld_unit_matrix + emmax_setup)", min(FLOORS)), {
    um <- ld_unit_matrix(s1$genotypes, s1$stage1, s1$map, size_floor = min(FLOORS), repr = cfg$unit_repr)
    emmax_setup(um, s1$GRM)
  })
  p0 <- tick(sprintf("unit_emmax_floor%d observed", min(FLOORS)), as.numeric(emmax_fast(stream_prep, d$phenotype)))
  stopifnot(length(p0) == length(c0))
  t_perm <- 0; cache_b <- -1L; cache_p <- NULL
  perm_p <- function(b) {
    if (b != cache_b) {
      t <- proc.time()[["elapsed"]]
      set.seed(b); cache_p <<- as.numeric(emmax_fast(stream_prep, perm_fun(b, d$phenotype))); cache_b <<- b
      t_perm <<- t_perm + proc.time()[["elapsed"]] - t
    }
    cache_p
  }
} else {
  scan_floors <- if (unit_scan == "lowest") min(FLOORS) else FLOORS
  for (fl in scan_floors)
    tick(sprintf("unit_emmax_floor%d (scan + %d perms)", fl, cfg$b_unit),
         run_stage_A(ds, utils::modifyList(cfg, list(size_floor = fl, statistics = "unit")),
                     engine_suffix = sprintf("_floor%d", fl), permute = TRUE))
  d0 <- file.path(ds, "output", "pvalues", sprintf("emmax_unit_floor%d", min(FLOORS)))
  p0 <- as.numeric(readRDS(file.path(d0, "p_obs.rds"))); P0 <- unname(readRDS(file.path(d0, "p_perm.rds")))
  stopifnot(length(c0) == length(p0), nrow(P0) == length(p0))
  perm_p <- function(b) P0[, b]
}
idx <- lapply(stats::setNames(FLOORS, FLOORS), function(fl) match(core_of(fl), c0))
stopifnot(!anyNA(unlist(idx)))
if (unit_scan == "per_floor") {
  consistency <- rbindlist(lapply(FLOORS[-1], function(fl) {
    d <- file.path(ds, "output", "pvalues", sprintf("emmax_unit_floor%d", fl)); i <- idx[[as.character(fl)]]
    data.table(floor = fl, max_abs_diff_obs = max(abs(as.numeric(readRDS(file.path(d, "p_obs.rds"))) - p0[i])),
               max_abs_diff_perm = max(abs(readRDS(file.path(d, "p_perm.rds")) - P0[i, ])))
  }))
  print(consistency); fwrite(consistency, file.path(out_dir, "unit_floor_consistency.csv"))
}

if ("simes" %in% tests) {
  tick(sprintf("simes_emmax (scan + %d perms, simes_floor = %d)", cfg$b_simes, min(FLOORS)),
       run_stage_A(ds, utils::modifyList(cfg, list(size_floor = min(FLOORS), statistics = "simes")),
                   simes_floor = min(FLOORS)))
  sd <- file.path(ds, "output", "pvalues", "emmax_simes")
  simes_obs <- readRDS(file.path(sd, "p_obs.rds"))
  simes_perm <- .simes_perm_accessor(readRDS(file.path(sd, "p_perm_compact.rds")), s1$map)
  stopifnot(identical(names(simes_obs), s1$map$marker))
}

res <- list()
res$unit <- tick(sprintf("aggregate_unit_%s (%d perms x %d floors)", method, cfg$b_unit, length(FLOORS)),
  multifloor_stability_test(s1, cfg, B = cfg$b_unit, statistic = "unit", cores = cores, method = method, anchor = anchor, min_floor = min_floor,
    get_p = function(b, fl) { i <- idx[[as.character(fl)]]; if (b == 0L) p0[i] else perm_p(b)[i] }))
if (stream) timing[[length(timing) + 1L]] <- data.table(step = sprintf("  of which streamed permutation scans at floor %d (%d perms)", min(FLOORS), cfg$b_unit), cores = cores, seconds = round(t_perm, 1))
if ("simes" %in% tests)
  res$simes <- tick(sprintf("aggregate_simes_%s (%d perms x %d floors)", method, cfg$b_simes, length(FLOORS)),
    multifloor_stability_test(s1, cfg, B = cfg$b_simes, statistic = "simes", cores = cores, method = method, anchor = anchor, min_floor = min_floor,
      get_p = function(b, fl) if (b == 0L) unname(simes_obs) else simes_perm(b)))
stopifnot(all(vapply(res, function(r) identical(r$floors, FLOORS), TRUE)))

summ <- rbindlist(lapply(res, function(r) data.table(method = r$method,
  floors = paste(r$floors, collapse = ","), floor_rule = r$floor_rule,
  units_per_floor = paste(r$per_floor$n_units_tested, collapse = ","),
  floors_with_regions = paste(r$floors_with_regions, collapse = ","), base_floor = r$base_floor,
  min_floors = r$min_floors, B = r$B, observed = r$observed, null_mean = round(r$null_mean, 3),
  null_max = max(r$null), n_null_ge_obs = sum(r$null >= r$observed), p = signif(r$p, 4))), idcol = "statistic")
timing <- rbindlist(timing)
fwrite(summ, file.path(out_dir, "summary.csv"))
fwrite(rbindlist(lapply(res, `[[`, "loci"), fill = TRUE), file.path(out_dir, "loci.csv"))
fwrite(rbindlist(lapply(res, `[[`, "regions_by_floor"), idcol = "statistic"), file.path(out_dir, "regions_by_floor.csv"))
fwrite(rbindlist(lapply(res, `[[`, "sig_units_by_floor"), idcol = "statistic"), file.path(out_dir, "sig_units_by_floor.csv"))
fwrite(rbindlist(lapply(res, `[[`, "per_floor")), file.path(out_dir, "per_floor.csv"))
fwrite(rbindlist(lapply(res, `[[`, "null_detail"), idcol = "statistic"), file.path(out_dir, "null_detail.csv"))
fwrite(timing, file.path(out_dir, sprintf("timing_cores%d.csv", cores)))
prof <- rbindlist(lapply(res, function(r) as.data.table(as.list(round(r$profile, 1)))), idcol = "statistic")
fwrite(prof, file.path(out_dir, "aggregation_profile.csv")); print(prof)
saveRDS(res, file.path(out_dir, "multifloor_result.rds"))
print(summ); print(rbindlist(lapply(res, `[[`, "per_floor"))); print(timing)
say("total %.1f s; wrote %s\n", sum(timing$seconds), out_dir)
