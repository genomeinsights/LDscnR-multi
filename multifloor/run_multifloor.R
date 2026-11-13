## =============================================================================
## LDscnR-multi/multifloor/run_multifloor.R
##
## Driver for multifloor_stability_test() (R/12_multifloor_stability.R) on one
## dataset folder, with the floor set from multifloor_floor_set()'s defaults
## (round(F * 2^k) from F/4, up to the last floor with >= 100 Stage-1 units).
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
##
## LDscnR: the version LDSCNR_PIN names; put a library holding it first with
## LDSCNR_LIB, and check it with LDSCNR_DEV_LOAD_ALL=1 LDSCNR_REPO=<checkout>.
## Outputs: <dataset_dir>/output/multifloor/.
## =============================================================================
args <- commandArgs(TRUE)
ds <- normalizePath(args[1]); cores <- as.integer(if (length(args) > 1) args[2] else 1L)
tests <- strsplit(if (length(args) > 2) args[3] else "consensus", ",")[[1]]
stopifnot(all(tests %in% c("consensus", "simes")), "consensus" %in% tests)
if (nzchar(Sys.getenv("LDSCNR_LIB"))) .libPaths(c(Sys.getenv("LDSCNR_LIB"), .libPaths()))
suppressMessages(library(LDscnR))
here <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
for (f in sort(list.files(file.path(here, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
pin <- check_ldscnr()

cfg <- resolve_config(ds); cfg$cores <- cores
out_dir <- file.path(ds, "output", "multifloor"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
timing <- list()
tick <- function(step, expr) {
  t <- system.time(v <- force(expr))[["elapsed"]]
  timing[[length(timing) + 1L]] <<- data.table(step = step, cores = cores, seconds = round(t, 1))
  say("  [time] %s: %.1f s\n", step, t); v
}
s1 <- tick("stage1", build_stage1(ds, cfg))
cl <- data.table::as.data.table(s1$stage1$clusters)
FLOORS <- multifloor_floor_set(cfg$size_floor, n_loci = if ("n_loci" %in% names(cl)) cl$n_loci else cl$n_snps)
floor_set <- data.table(floor = as.integer(FLOORS), n_units = attr(FLOORS, "n_units"), rule = attr(FLOORS, "rule"))
FLOORS <- as.integer(FLOORS)
say("LDscnR %s (pin ok = %s), cores = %d, F = %d, floors %s (%s); units %s\n", pin$version, pin$ok, cores,
    cfg$size_floor, paste(FLOORS, collapse = ","), floor_set$rule[1], paste(floor_set$n_units, collapse = ","))
fwrite(floor_set, file.path(out_dir, "floor_set.csv"))

for (fl in FLOORS)
  tick(sprintf("unit_emmax_floor%d (scan + %d perms)", fl, cfg$b_unit),
       run_stage_A(ds, utils::modifyList(cfg, list(size_floor = fl, statistics = "unit")),
                   engine_suffix = sprintf("_floor%d", fl), permute = TRUE))
pu <- lapply(stats::setNames(FLOORS, FLOORS), function(fl) {
  d <- file.path(ds, "output", "pvalues", sprintf("emmax_unit_floor%d", fl))
  list(obs = as.numeric(readRDS(file.path(d, "p_obs.rds"))), perm = readRDS(file.path(d, "p_perm.rds")))
})
core_of <- function(fl) LDscnR:::.ld_outlier_units(s1$stage1, s1$map, fl)$core_snp
c0 <- core_of(min(FLOORS))
consistency <- rbindlist(lapply(FLOORS[-1], function(fl) {
  i <- match(core_of(fl), c0)
  data.table(floor = fl, max_abs_diff_obs = max(abs(pu[[as.character(fl)]]$obs - pu[[1]]$obs[i])),
             max_abs_diff_perm = max(abs(pu[[as.character(fl)]]$perm - pu[[1]]$perm[i, ])))
}))
print(consistency); fwrite(consistency, file.path(out_dir, "unit_floor_consistency.csv"))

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
res$unit <- tick(sprintf("aggregate_unit (%d perms x %d floors)", cfg$b_unit, length(FLOORS)),
  multifloor_stability_test(s1, cfg, B = cfg$b_unit, statistic = "unit", cores = cores,
    get_p = function(b, fl) { x <- pu[[as.character(fl)]]; if (b == 0L) x$obs else x$perm[, b] }))
if ("simes" %in% tests)
  res$simes <- tick(sprintf("aggregate_simes (%d perms x %d floors)", cfg$b_simes, length(FLOORS)),
    multifloor_stability_test(s1, cfg, B = cfg$b_simes, statistic = "simes", cores = cores,
      get_p = function(b, fl) if (b == 0L) unname(simes_obs) else simes_perm(b)))
stopifnot(all(vapply(res, function(r) identical(r$floors, FLOORS), TRUE)))

summ <- rbindlist(lapply(res, function(r) data.table(
  floors = paste(r$floors, collapse = ","), floor_rule = r$floor_rule,
  units_per_floor = paste(r$per_floor$n_units_tested, collapse = ","),
  floors_with_regions = paste(r$floors_with_regions, collapse = ","), base_floor = r$base_floor,
  min_floors = r$min_floors, B = r$B, observed = r$observed, null_mean = round(r$null_mean, 3),
  null_max = max(r$null), n_null_ge_obs = sum(r$null >= r$observed), p = signif(r$p, 4))), idcol = "statistic")
timing <- rbindlist(timing)
fwrite(summ, file.path(out_dir, "summary.csv"))
fwrite(rbindlist(lapply(res, `[[`, "loci"), fill = TRUE), file.path(out_dir, "loci.csv"))
fwrite(rbindlist(lapply(res, `[[`, "regions_by_floor"), idcol = "statistic"), file.path(out_dir, "regions_by_floor.csv"))
fwrite(rbindlist(lapply(res, `[[`, "per_floor")), file.path(out_dir, "per_floor.csv"))
fwrite(rbindlist(lapply(res, `[[`, "null_detail"), idcol = "statistic"), file.path(out_dir, "null_detail.csv"))
fwrite(timing, file.path(out_dir, sprintf("timing_cores%d.csv", cores)))
saveRDS(res, file.path(out_dir, "multifloor_result.rds"))
print(summ); print(rbindlist(lapply(res, `[[`, "per_floor"))); print(timing)
say("total %.1f s; wrote %s\n", sum(timing$seconds), out_dir)
