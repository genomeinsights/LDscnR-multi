## =============================================================================
## LDscnR-multi/R/12_multifloor_stability.R
##
## CALIBRATED MULTI-FLOOR STABILITY RULE. Given a pre-set floor set (e.g.
## {F/4, F/2, F, 2F} around the density-rule floor F), a locus is a candidate
## when it is BH-significant (q < alpha) at >= `min_floors` floors. The rule is
## calibrated by applying it, unchanged, inside every permutation: the same
## perm_fun and seeds (permutation b is the same label shuffle at every floor,
## because .emmax_perm_matrix() seeds each draw with set.seed(b)), BH within
## each floor, Stage-2 assembly, then the same cross-floor matching and count.
##
## MATCHING ACROSS FLOORS reuses run_floor_profile()'s rule (R/11_floor_profile.R):
## two outlier regions at different floors are the same locus when they
## overlap physically AND share a significant Stage-1 unit (matched by
## core_snp, which does not depend on the floor). run_floor_profile() applies
## this from one reported floor outwards; here it is applied between every
## pair of floors, and loci are the connected components of that graph, so no
## floor is privileged. A locus "hits" a floor when it contains a region
## assembled at that floor.
## =============================================================================

## Significant units (with core_snp) and Stage-2 regions at one floor for one
## p-value vector. `units_base` is .ld_outlier_units() for that floor, built
## once per floor and reused by every replicate. Assembly (the costly part) is
## only run when at least one unit is significant.
.mf_one_floor <- function(p, fl, units_base, s1, cfg, statistic) {
  p <- unname(p)   # positional by contract (units order or map order); names may come from another floor
  u <- LDscnR:::.ld_outlier_tested_units(s1$stage1, s1$map, p, statistic, fl, cfg$alpha,
                                         units = units_base)
  sig <- u[significant == TRUE, .(Chr, from, to, core_snp)]
  if (!nrow(sig)) return(list(sig = sig, regions = data.table::data.table(Chr = character(), from = numeric(), to = numeric())))
  t <- ld_outlier_test(s1$stage1, s1$map, p, statistic = statistic, size_floor = fl,
                       alpha = cfg$alpha, assembly = cfg$assembly, GTs = s1$genotypes,
                       LD_decay = s1$LD_decay, score_threshold = cfg$score_threshold,
                       distance_threshold = cfg$distance_threshold, gap = cfg$gap)
  stopifnot(sum(t$units$significant) == nrow(sig))
  list(sig = sig, regions = data.table::as.data.table(t$regions)[, .(Chr, from, to)])
}

## Loci from per-floor results (named list by floor): connected components of
## regions linked across floors by overlap + a shared significant core_snp.
.mf_loci <- function(per_floor) {
  nodes <- data.table::rbindlist(lapply(names(per_floor), function(f) {
    r <- per_floor[[f]]$regions
    if (!nrow(r)) return(NULL)
    s <- per_floor[[f]]$sig
    data.table::data.table(floor = as.integer(f), Chr = r$Chr, from = r$from, to = r$to,
      cores = lapply(seq_len(nrow(r)), function(i)
        s[Chr == r$Chr[i] & to >= r$from[i] & from <= r$to[i], core_snp]))
  }))
  if (is.null(nodes) || !nrow(nodes))
    return(data.table::data.table(Chr = character(), from = numeric(), to = numeric(),
                                  floors = character(), n_floors = integer()))
  parent <- seq_len(nrow(nodes))
  find <- function(i) { while (parent[i] != i) i <- parent[i]; i }
  for (i in seq_len(nrow(nodes))) for (j in seq_len(nrow(nodes))) {
    if (j <= i || nodes$floor[i] == nodes$floor[j] || nodes$Chr[i] != nodes$Chr[j]) next
    if (nodes$to[i] >= nodes$from[j] && nodes$from[i] <= nodes$to[j] &&
        length(intersect(nodes$cores[[i]], nodes$cores[[j]]))) {
      a <- find(i); b <- find(j); if (a != b) parent[b] <- a
    }
  }
  nodes[, locus := vapply(seq_len(.N), find, 0L)]
  loci <- nodes[, .(Chr = Chr[1], from = min(from), to = max(to),
                    floors = paste(sort(unique(floor)), collapse = ","),
                    n_floors = data.table::uniqueN(floor)), by = locus]
  data.table::setorder(loci, -n_floors, Chr, from)
  loci[, locus := NULL][]
}

#' Floor set for the multi-floor rule
#'
#' Precedence: an explicit `floors` vector; else a doubling ladder -- from
#' `min_floor` when given, otherwise anchored on F (the density-rule floor
#' `base_floor`, normally cfg$size_floor) as round(F * 2^k), k = -2, -1, 0,
#' 1, ... (rounded half up, at least 1), so F itself is always in the set
#' (F = 8: 2, 4, 8, 16, ...; F = 10: 3, 5, 10, 20, ...) -- up to an explicit `max_floor`; else
#' (the default) up to the highest doubling floor that still has at least
#' `min_units` eligible Stage-1 units (units with n_loci >= floor). The default
#' upper floor depends only on Stage-1 unit sizes, never on the phenotype, so
#' it is fixed before any scan and the same in every permutation.
#' `max_floor = "auto"` doubles up to the largest Stage-1 unit (a floor with no
#' significant unit adds no region, so this equals "until every region has
#' disappeared").
#' @param n_loci Stage-1 unit sizes (stage1$clusters$n_loci); needed for the
#'   default and "auto" rules, and to report units per floor.
#' @return Sorted unique integer floors, with attributes `rule` (which rule set
#'   the range) and `n_units` (eligible units at each floor; NA without n_loci).
multifloor_floor_set <- function(base_floor, floors = NULL, min_floor = NULL, max_floor = NULL,
                                 n_loci = NULL, min_units = 100L) {
  n_at <- function(f) if (is.null(n_loci)) rep(NA_integer_, length(f)) else vapply(f, function(x) sum(n_loci >= x), 0L)
  out <- function(f, rule) structure(as.integer(f), rule = rule, n_units = n_at(f))
  if (!is.null(floors)) return(out(sort(unique(as.integer(floors))), "explicit floors"))
  anchored <- is.null(min_floor)
  if (anchored) min_floor <- max(1L, as.integer(floor(base_floor / 4 + 0.5)))
  min_floor <- as.integer(min_floor)
  if (is.null(n_loci) && (is.null(max_floor) || identical(max_floor, "auto")))
    stop("the default and \"auto\" max_floor rules need n_loci (Stage-1 unit sizes).")
  from_txt <- if (anchored) sprintf("F = %d x 2^k from F/4", as.integer(base_floor)) else sprintf("min_floor %d", min_floor)
  ladder <- function(mx) {
    k <- 0:max(0, ceiling(log2(mx / min_floor)) + 1)
    f <- if (anchored) pmax(1L, as.integer(floor(base_floor * 2^(k - 2) + 0.5))) else as.integer(min_floor * 2^k)
    unique(f[f <= mx])
  }
  if (is.null(max_floor)) {
    fl <- ladder(max(n_loci))
    fl <- fl[n_at(fl) >= min_units]
    if (!length(fl)) stop("min_floor = ", min_floor, " already has fewer than min_units = ", min_units, " units.")
    return(out(fl, sprintf("%s, doubling while >= %d units (min_units)", from_txt, min_units)))
  }
  if (identical(max_floor, "auto"))
    return(out(ladder(max(n_loci)), sprintf("%s, doubling to the largest unit (auto)", from_txt)))
  stopifnot(min_floor >= 1, max_floor >= min_floor)
  out(ladder(max_floor), sprintf("%s, explicit max_floor %d", from_txt, as.integer(max_floor)))
}

#' Calibrated multi-floor stability test
#'
#' Counts loci that are BH-significant at >= `min_floors` of `floors`, and
#' calibrates that count by applying the identical rule (per-floor BH, Stage-2
#' assembly, cross-floor matching) to every permutation.
#'
#' @param s1 build_stage1() result (stage1, map, genotypes, LD_decay).
#' @param cfg Resolved config (alpha, assembly, score_threshold,
#'   distance_threshold, gap).
#' @param floors,min_floor,max_floor The floor set, resolved by
#'   multifloor_floor_set() around F = cfg$size_floor: an explicit `floors`
#'   vector, or doubling steps from `min_floor` (default round(F * 2^k) from
#'   F/4, so F is in the set) up to
#'   `max_floor` (default: the highest floor with >= `min_units` Stage-1
#'   units; see multifloor_floor_set()). The floors, the rule that set them
#'   and the units per floor are recorded in the result, with
#'   `floors_with_regions` (floors where the observed data has a region).
#' @param min_units Minimum eligible units for the default upper floor.
#' @param statistic "unit" (consensus) or "simes".
#' @param get_p function(b, floor) returning the p-value vector for replicate b
#'   at that floor: b = 0 is the observed phenotype, b = 1..B permutation b.
#'   "unit": one value per unit in .ld_outlier_units() order at that floor;
#'   "simes": one value per marker, in map order (the same vector at every floor).
#' @param B Number of permutations.
#' @param min_floors A locus is stable when it hits at least this many floors.
#' @param cores Forked workers over permutations.
#' @return list(floors, floor_rule, floors_with_regions, base_floor, observed, null (length-B count vector), null_mean, p =
#'   (1 + #null >= observed) / (1 + B), loci (observed loci with the floors
#'   each hits), regions_by_floor (observed Stage-2 regions at each floor), per_floor (observed and null-mean significant-unit and region
#'   counts per floor), null_detail (per permutation, per floor counts)).
multifloor_stability_test <- function(s1, cfg, get_p, B, statistic = c("unit", "simes"),
                                      floors = NULL, min_floor = NULL, max_floor = NULL,
                                      min_units = 100L, min_floors = 2L, cores = 1L) {
  statistic <- match.arg(statistic)
  cl <- data.table::as.data.table(s1$stage1$clusters)
  floors <- multifloor_floor_set(cfg$size_floor, floors, min_floor, max_floor,
                                 n_loci = if ("n_loci" %in% names(cl)) cl$n_loci else cl$n_snps,
                                 min_units = min_units)
  floor_rule <- attr(floors, "rule"); floors <- as.integer(floors)
  if (length(floors) < min_floors) stop("floor set ", paste(floors, collapse = ","), " has fewer than min_floors = ", min_floors, " floors.")
  units_base <- stats::setNames(lapply(floors, function(fl) LDscnR:::.ld_outlier_units(s1$stage1, s1$map, fl)),
                                floors)
  one <- function(b) {
    pf <- stats::setNames(lapply(floors, function(fl)
      .mf_one_floor(get_p(b, fl), fl, units_base[[as.character(fl)]], s1, cfg, statistic)), floors)
    loci <- .mf_loci(pf)
    list(n_stable = sum(loci$n_floors >= min_floors), loci = loci,
         n_sig = vapply(pf, function(x) nrow(x$sig), 0L), n_reg = vapply(pf, function(x) nrow(x$regions), 0L),
         regions = if (b == 0L) data.table::rbindlist(lapply(names(pf), function(f)
           if (nrow(pf[[f]]$regions)) cbind(floor = as.integer(f), pf[[f]]$regions))))
  }
  obs <- one(0L)
  reps <- if (cores > 1L) parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.preschedule = FALSE)
          else lapply(seq_len(B), one)
  bad <- vapply(reps, function(x) !is.list(x), TRUE)
  if (any(bad)) stop(sum(bad), " permutation(s) failed, e.g.: ", as.character(reps[[which(bad)[1]]]))
  null <- vapply(reps, `[[`, 0L, "n_stable")
  detail <- data.table::rbindlist(lapply(seq_len(B), function(b)
    data.table::data.table(b = b, floor = floors, n_sig = reps[[b]]$n_sig, n_regions = reps[[b]]$n_reg,
                           n_stable = reps[[b]]$n_stable)))
  per_floor <- data.table::data.table(statistic = statistic, floor = floors,
                                      n_units_tested = vapply(units_base, nrow, 0L),
                                      obs_sig = obs$n_sig, obs_regions = obs$n_reg)
  per_floor[detail[, .(null_mean_sig = mean(n_sig), null_mean_regions = mean(n_regions)), by = floor],
            on = "floor", `:=`(null_mean_sig = i.null_mean_sig, null_mean_regions = i.null_mean_regions)]
  loci <- obs$loci[, `:=`(statistic = statistic, stable = n_floors >= min_floors)]
  list(floors = floors, floor_rule = floor_rule, floors_with_regions = floors[obs$n_reg > 0], base_floor = as.integer(cfg$size_floor), observed = obs$n_stable, null = null, null_mean = mean(null),
       p = (1 + sum(null >= obs$n_stable)) / (1 + B), B = B, min_floors = min_floors,
       loci = loci, regions_by_floor = obs$regions, per_floor = per_floor, null_detail = detail)
}
