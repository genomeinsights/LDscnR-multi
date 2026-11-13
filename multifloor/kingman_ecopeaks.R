## =============================================================================
## LDscnR-multi/multifloor/kingman_ecopeaks.R
##
## Compares the multi-floor stable loci (>= 2 floors; consensus test) of a
## Kingman et al. 2021 cohort with the single-floor result at the density-rule
## floor F, against Kingman's Global-specific EcoPeaks (autosomal; chrXIX
## dropped), as EpiSel/ldscnr_kingman/03_ecopeak_rotation.R does for the
## single-floor run: ld_region_rotation(scheme = "within", 10,000 relocations,
## seed 1) and EcoPeak recall (fraction of EcoPeaks overlapped by any region).
## Run after multifloor/run_multifloor.R on the same dataset folder.
##
##   Rscript multifloor/kingman_ecopeaks.R <dataset_dir> <truth.rds> [result_dir] [reference_dir]
## result_dir: the multifloor output folder (default <dataset_dir>/output/multifloor).
## reference_dir: a multifloor output folder whose regions_by_floor.csv has
##   floor F, used for the single-floor reference when F is not in this run's
##   floor set (default result_dir).
## Outputs: <result_dir>/ecopeaks_*.csv
## =============================================================================
args <- commandArgs(TRUE); ds <- normalizePath(args[1]); truth <- path.expand(args[2])
if (nzchar(Sys.getenv("LDSCNR_LIB"))) .libPaths(c(Sys.getenv("LDSCNR_LIB"), .libPaths()))
suppressMessages({ library(data.table); library(LDscnR) })
od <- if (length(args) > 2) normalizePath(args[3]) else file.path(ds, "output", "multifloor")
ref_dir <- if (length(args) > 3) normalizePath(args[4]) else od
res <- readRDS(file.path(od, "multifloor_result.rds"))$unit
Fl <- res$base_floor; top <- max(res$floors)

ROMAN <- as.character(as.roman(1:21))
tr <- readRDS(truth)
EP <- tr$peaks[set == "eco_specific", .(Chr = paste0("Chr", match(sub("^chr", "", Chr), ROMAN)), from = start, to = end)][Chr != "Chr19" & Chr != "ChrNA"]
map <- as.data.table(readRDS(file.path(ds, "input", "map.rds")))
LEN <- map[, .(chr = Chr, len = Pos)][, .(len = max(len)), by = chr]
ov <- function(X, Y) if (!nrow(X) || !nrow(Y)) logical(nrow(X)) else
  X[, mapply(function(ch, a, b) any(Y$Chr == ch & Y$to >= a & Y$from <= b), Chr, from, to)]

loci <- copy(res$loci)
loci[, `:=`(span_kb = (to - from) / 1e3, lowest_floor = as.integer(sub(",.*", "", floors)))]
regF <- if (Fl %in% res$floors) res$regions_by_floor[floor == Fl, .(Chr, from, to)] else
  fread(file.path(ref_dir, "regions_by_floor.csv"))[statistic == "unit" & floor == Fl, .(Chr, from, to)]
stopifnot(nrow(regF) > 0)
stable <- loci[stable == TRUE, .(Chr, from, to)]
anyfloor <- loci[, .(Chr, from, to)]
loci[, `:=`(in_floorF = ov(.SD, regF), on_ecopeak = ov(.SD, EP)), .SDcols = c("Chr", "from", "to")]

sets <- list(sprintf("single floor F = %d", Fl), "multi-floor stable (>= 2 floors)", "any floor (incl. 1-floor loci)")
sets <- setNames(list(regF, stable, anyfloor), sets)
tab <- rbindlist(lapply(names(sets), function(k) {
  R <- sets[[k]]
  rot <- ld_region_rotation(copy(R), EP[, .(chr = Chr, start = from, end = to)], LEN, scheme = "within", n_rotations = 10000L, seed = 1L)
  data.table(set = k, n_regions = nrow(R), span_Mb = round(sum(R$to - R$from) / 1e6, 2),
             median_span_kb = round(median(R$to - R$from) / 1e3, 1),
             on_ecopeak = rot$observed, fold = round(rot$fold, 2), rotation_p = signif(rot$p, 3),
             ecopeaks_hit = sum(ov(EP, R)), ecopeak_recall = round(mean(ov(EP, R)), 3))
}))
tab[, n_ecopeaks := nrow(EP)]

new <- loci[stable == TRUE & in_floorF == FALSE]
lost <- regF[!ov(regF, stable)]
ep_new <- EP[ov(EP, stable) & !ov(EP, regF)]
q <- function(x) if (length(x)) paste(round(quantile(x, c(0, .25, .5, .75, 1)), 1), collapse = " / ") else "-"
extra <- data.table(
  item = c("stable loci", "stable loci not overlapping a floor-F region (new)", "new loci on an EcoPeak",
           "new loci span kb (min/q1/median/q3/max)", "stable loci overlapping floor-F regions: span kb",
           "floor-F regions not in any stable locus (lost)", "lost regions on an EcoPeak",
           "EcoPeaks hit by stable loci but not by floor-F regions",
           "EcoPeaks hit by floor-F regions but not by stable loci",
           sprintf("loci found only at the top floor (%d)", top),
           "stable loci whose lowest floor is the top floor's neighbour"),
  value = c(nrow(stable), nrow(new), sum(new$on_ecopeak), q(new$span_kb),
            q(loci[stable == TRUE & in_floorF == TRUE, span_kb]), nrow(lost), sum(ov(lost, EP)),
            nrow(ep_new), sum(ov(EP, regF) & !ov(EP, stable)),
            nrow(loci[floors == as.character(top)]),
            nrow(loci[stable == TRUE & lowest_floor >= sort(res$floors, decreasing = TRUE)[2]])))
floors_hist <- loci[, .N, by = .(floors, stable)][order(-stable, floors)]

fwrite(tab, file.path(od, "ecopeaks_summary.csv")); fwrite(extra, file.path(od, "ecopeaks_new_loci.csv"))
fwrite(loci, file.path(od, "ecopeaks_loci.csv")); fwrite(floors_hist, file.path(od, "ecopeaks_floor_patterns.csv"))
options(width = 200); print(tab); print(extra); print(floors_hist)
