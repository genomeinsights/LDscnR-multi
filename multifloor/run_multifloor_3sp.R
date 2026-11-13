## =============================================================================
## LDscnR-multi/multifloor/run_multifloor_3sp.R
##
## Driver for multifloor_stability_test() (R/12_multifloor_stability.R) on the
## batch-QC filtered three-spined stickleback panel. Times each step:
## Stage 1, each floor's consensus EMMAX scan + permutations, the shared Simes
## marker scan + permutations, and the multi-floor aggregation over
## permutations (consensus, Simes).
##
##   Rscript multifloor/run_multifloor_3sp.R <dataset_dir> <cores>
##
## <dataset_dir> needs input/ as built for the batch-QC "filtered" run
## (EpiSel dryad_batchQC/3sp/output/runs/filtered/input, plus genotypes.rds
## regenerated from the full panel minus output/exclusion_snps_p5e-8.csv).
## LDscnR: the version LDSCNR_PIN names (release-0.9.3, ce05906); put a
## library holding it first with LDSCNR_LIB, and check it with
## LDSCNR_DEV_LOAD_ALL=1 LDSCNR_REPO=<checkout at that commit>.
## Outputs: <dataset_dir>/output/multifloor/.
## =============================================================================
args <- commandArgs(TRUE)
ds <- normalizePath(args[1]); cores <- as.integer(if (length(args) > 1) args[2] else 1L)
if (nzchar(Sys.getenv("LDSCNR_LIB"))) .libPaths(c(Sys.getenv("LDSCNR_LIB"), .libPaths()))
suppressMessages(library(LDscnR))
here <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
for (f in sort(list.files(file.path(here, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
pin <- check_ldscnr()

FLOORS <- c(2L, 4L, 8L, 16L)
cfg <- resolve_config(ds); cfg$cores <- cores
stopifnot(cfg$size_floor == 8L)
out_dir <- file.path(ds, "output", "multifloor"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
timing <- list()
tick <- function(step, expr) {
  t <- system.time(v <- force(expr))[["elapsed"]]
  timing[[length(timing) + 1L]] <<- data.table(step = step, cores = cores, seconds = round(t, 1))
  say("  [time] %s: %.1f s\n", step, t); v
}
say("LDscnR %s (pin ok = %s), cores = %d, floors %s\n", pin$version, pin$ok, cores, paste(FLOORS, collapse = ","))

s1 <- tick("stage1", build_stage1(ds, cfg))

## Consensus: one Stage-A run per floor, each with b_unit permutations seeded
## set.seed(b), so permutation b is the same label shuffle at every floor.
for (fl in FLOORS)
  tick(sprintf("unit_emmax_floor%d (scan + %d perms)", fl, cfg$b_unit),
       run_stage_A(ds, utils::modifyList(cfg, list(size_floor = fl, statistics = "unit")),
                   engine_suffix = sprintf("_floor%d", fl), permute = TRUE))
pu <- lapply(stats::setNames(FLOORS, FLOORS), function(fl) {
  d <- file.path(ds, "output", "pvalues", sprintf("emmax_unit_floor%d", fl))
  list(obs = as.numeric(readRDS(file.path(d, "p_obs.rds"))), perm = readRDS(file.path(d, "p_perm.rds")))
})
## Check: a unit's p-value does not depend on which other units are tested,
## so each floor's p-values equal the floor-2 run's, matched by core_snp.
core_of <- function(fl) LDscnR:::.ld_outlier_units(s1$stage1, s1$map, fl)$core_snp
c2 <- core_of(min(FLOORS))
consistency <- rbindlist(lapply(FLOORS[-1], function(fl) {
  i <- match(core_of(fl), c2)
  data.table(floor = fl, max_abs_diff_obs = max(abs(pu[[as.character(fl)]]$obs - pu[[1]]$obs[i])),
             max_abs_diff_perm = max(abs(pu[[as.character(fl)]]$perm - pu[[1]]$perm[i, ])))
}))
print(consistency); fwrite(consistency, file.path(out_dir, "unit_floor_consistency.csv"))

## Simes: one marker scan, permutations over markers in units clearing the
## lowest floor (a superset of every higher floor's).
tick(sprintf("simes_emmax (scan + %d perms, simes_floor = %d)", cfg$b_simes, min(FLOORS)),
     run_stage_A(ds, utils::modifyList(cfg, list(size_floor = min(FLOORS), statistics = "simes")),
                 simes_floor = min(FLOORS)))
sd <- file.path(ds, "output", "pvalues", "emmax_simes")
simes_obs <- readRDS(file.path(sd, "p_obs.rds"))
simes_perm <- .simes_perm_accessor(readRDS(file.path(sd, "p_perm_compact.rds")), s1$map)
stopifnot(identical(names(simes_obs), s1$map$marker))

res <- list()
res$unit <- tick(sprintf("aggregate_unit (%d perms x %d floors)", cfg$b_unit, length(FLOORS)),
  multifloor_stability_test(s1, cfg, B = cfg$b_unit, statistic = "unit", floors = FLOORS, cores = cores,
    get_p = function(b, fl) { x <- pu[[as.character(fl)]]; if (b == 0L) x$obs else x$perm[, b] }))
res$simes <- tick(sprintf("aggregate_simes (%d perms x %d floors)", cfg$b_simes, length(FLOORS)),
  multifloor_stability_test(s1, cfg, B = cfg$b_simes, statistic = "simes", floors = FLOORS, cores = cores,
    get_p = function(b, fl) if (b == 0L) unname(simes_obs) else simes_perm(b)))

summ <- rbindlist(lapply(res, function(r) data.table(
  floors = paste(r$floors, collapse = ","), floor_rule = r$floor_rule,
  units_per_floor = paste(r$per_floor$n_units_tested, collapse = ","), base_floor = r$base_floor, min_floors = r$min_floors, B = r$B,
  observed = r$observed, null_mean = round(r$null_mean, 3), null_max = max(r$null),
  n_null_ge_obs = sum(r$null >= r$observed), p = signif(r$p, 4))), idcol = "statistic")
timing <- rbindlist(timing)
fwrite(summ, file.path(out_dir, "summary.csv"))
fwrite(rbindlist(lapply(res, `[[`, "loci"), fill = TRUE), file.path(out_dir, "loci.csv"))
fwrite(rbindlist(lapply(res, `[[`, "per_floor")), file.path(out_dir, "per_floor.csv"))
fwrite(rbindlist(lapply(res, `[[`, "null_detail"), idcol = "statistic"), file.path(out_dir, "null_detail.csv"))
fwrite(timing, file.path(out_dir, sprintf("timing_cores%d.csv", cores)))
saveRDS(res, file.path(out_dir, "multifloor_result.rds"))
print(summ); print(rbindlist(lapply(res, `[[`, "per_floor"))); print(rbindlist(lapply(res, `[[`, "loci"), fill = TRUE)); print(timing)
say("total %.1f s; wrote %s\n", sum(timing$seconds), out_dir)
