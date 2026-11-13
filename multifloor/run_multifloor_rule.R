## =============================================================================
## LDscnR-multi/multifloor/run_multifloor_auto.R
##
## The multi-floor rule with the floor set chosen by a rule rather than fixed:
## `rule` = "default" (doubling from min_floor while >= min_units = 100
## Stage-1 units are eligible) or "auto" (doubling until no unit is left), run after multifloor/run_multifloor_3sp.R on the
## same dataset folder: reuses its Stage 1 and the lowest floor's consensus
## scan and Simes marker scan. Higher floors' consensus p-values are the
## lowest floor's, matched by core_snp (checked equal in that driver's
## unit_floor_consistency.csv), so no new EMMAX fits are needed.
##
##   Rscript multifloor/run_multifloor_rule.R <dataset_dir> <cores> <default|auto> [min_floor]
## Outputs: <dataset_dir>/output/multifloor_<rule>/.
## =============================================================================
args <- commandArgs(TRUE)
ds <- normalizePath(args[1]); cores <- as.integer(if (length(args) > 1) args[2] else 1L)
rule <- match.arg(if (length(args) > 2) args[3] else "default", c("default", "auto"))
min_floor <- if (length(args) > 3) as.integer(args[4]) else NULL
if (nzchar(Sys.getenv("LDSCNR_LIB"))) .libPaths(c(Sys.getenv("LDSCNR_LIB"), .libPaths()))
suppressMessages(library(LDscnR))
here <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
for (f in sort(list.files(file.path(here, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
pin <- check_ldscnr()

cfg <- resolve_config(ds); cfg$cores <- cores
out_dir <- file.path(ds, "output", paste0("multifloor_", rule)); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
s1 <- build_stage1(ds, cfg)
cl <- data.table::as.data.table(s1$stage1$clusters)
floors <- multifloor_floor_set(cfg$size_floor, min_floor = min_floor,
                               max_floor = if (rule == "auto") "auto" else NULL,
                               n_loci = if ("n_loci" %in% names(cl)) cl$n_loci else cl$n_snps)
f0 <- min(floors)
say("floors (%s): %s\nunits per floor: %s\n", attr(floors, "rule"), paste(floors, collapse = ","),
    paste(attr(floors, "n_units"), collapse = ","))
floors <- as.integer(floors)

d0 <- file.path(ds, "output", "pvalues", sprintf("emmax_unit_floor%d", f0))
p0 <- as.numeric(readRDS(file.path(d0, "p_obs.rds"))); P0 <- readRDS(file.path(d0, "p_perm.rds"))
core0 <- LDscnR:::.ld_outlier_units(s1$stage1, s1$map, f0)$core_snp
stopifnot(length(core0) == length(p0), nrow(P0) == length(p0))
idx <- lapply(stats::setNames(floors, floors), function(fl)
  match(LDscnR:::.ld_outlier_units(s1$stage1, s1$map, fl)$core_snp, core0))
stopifnot(!anyNA(unlist(idx)))
sd <- file.path(ds, "output", "pvalues", "emmax_simes")
stopifnot(readRDS(file.path(sd, "params.rds"))$simes_floor <= f0)
simes_obs <- unname(readRDS(file.path(sd, "p_obs.rds")))
simes_perm <- .simes_perm_accessor(readRDS(file.path(sd, "p_perm_compact.rds")), s1$map)

timing <- list(); res <- list()
t <- system.time(res$unit <- multifloor_stability_test(s1, cfg, B = ncol(P0), statistic = "unit",
  min_floor = min_floor, max_floor = if (rule == "auto") "auto" else NULL, cores = cores,
  get_p = function(b, fl) { i <- idx[[as.character(fl)]]; if (b == 0L) p0[i] else P0[i, b] }))[["elapsed"]]
timing$unit <- data.table(step = sprintf("aggregate_unit_%s (%d perms x %d floors)", rule, ncol(P0), length(floors)), cores = cores, seconds = round(t, 1))
B_s <- readRDS(file.path(sd, "params.rds"))$b
t <- system.time(res$simes <- multifloor_stability_test(s1, cfg, B = B_s, statistic = "simes",
  min_floor = min_floor, max_floor = if (rule == "auto") "auto" else NULL, cores = cores,
  get_p = function(b, fl) if (b == 0L) simes_obs else simes_perm(b)))[["elapsed"]]
timing$simes <- data.table(step = sprintf("aggregate_simes_%s (%d perms x %d floors)", rule, B_s, length(floors)), cores = cores, seconds = round(t, 1))

summ <- rbindlist(lapply(res, function(r) data.table(
  floors = paste(r$floors, collapse = ","), floor_rule = r$floor_rule,
  units_per_floor = paste(r$per_floor$n_units_tested, collapse = ","), floors_with_regions = paste(r$floors_with_regions, collapse = ","),
  base_floor = r$base_floor, min_floors = r$min_floors, B = r$B, observed = r$observed,
  null_mean = round(r$null_mean, 3), null_max = max(r$null), n_null_ge_obs = sum(r$null >= r$observed),
  p = signif(r$p, 4))), idcol = "statistic")
timing <- rbindlist(timing)
fwrite(summ, file.path(out_dir, "summary.csv"))
fwrite(rbindlist(lapply(res, `[[`, "loci"), fill = TRUE), file.path(out_dir, "loci.csv"))
fwrite(rbindlist(lapply(res, `[[`, "per_floor")), file.path(out_dir, "per_floor.csv"))
fwrite(rbindlist(lapply(res, `[[`, "null_detail"), idcol = "statistic"), file.path(out_dir, "null_detail.csv"))
fwrite(timing, file.path(out_dir, sprintf("timing_cores%d.csv", cores)))
saveRDS(res, file.path(out_dir, "multifloor_result.rds"))
print(summ); print(rbindlist(lapply(res, `[[`, "per_floor"))); print(timing)
stopifnot(identical(res$unit$floors, floors), identical(res$simes$floors, floors))
