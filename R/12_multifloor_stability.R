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

## Significant units (with core_snp) at one floor for one p-value vector.
## `units_base` is .ld_outlier_units() for that floor, built once per floor and
## reused by every replicate.
.mf_sig <- function(p, fl, units_base, s1, cfg, statistic) {
  u <- LDscnR:::.ld_outlier_tested_units(s1$stage1, s1$map, unname(p), statistic, fl, cfg$alpha,
                                         units = units_base)
  u[significant == TRUE, .(Chr, from, to, core_snp, n_markers)]
}

## Stage-1 object and map cut down to the units clearing floor `fl` (same
## units, same order, so the same unit_id), for ld_outlier_test(): it rebuilds
## its unit table from the whole Stage-1 object on every call, which dominated
## the per-permutation assembly cost. Region spans come from member-marker
## positions only, so they are unchanged; only the `occupancy` column (markers
## in span) would differ, and it is not used here. `midx` maps the reduced map
## back to the full one (for Simes' marker-level p-values).
.mf_floor_context <- function(s1, fl) {
  cl <- data.table::as.data.table(s1$stage1$clusters)
  nl <- if ("n_loci" %in% names(cl)) cl$n_loci else cl$n_snps
  cl <- cl[nl >= fl]
  mk <- unlist(cl$members, use.names = FALSE)
  map <- data.table::as.data.table(s1$map)
  midx <- sort(match(mk, map$marker))
  st <- s1$stage1
  st$clusters <- cl; st$pruned <- cl$core_snp
  st$map_snp <- data.table::as.data.table(st$map_snp)[marker %chin% mk]
  list(stage1 = st, map = map[midx], midx = midx)
}

## Stage-2 regions at one floor (ld_outlier_test(), the same call as
## run_stage_B()); none when no unit is significant. `ctx`: the floor's
## .mf_floor_context(), or NULL for the whole Stage-1 object.
.mf_regions <- function(p, fl, sig, s1, cfg, statistic, ctx = NULL) {
  if (!nrow(sig)) return(data.table::data.table(Chr = character(), from = numeric(), to = numeric()))
  p <- unname(p)
  st <- s1$stage1; map <- s1$map
  if (!is.null(ctx)) { st <- ctx$stage1; map <- ctx$map; if (statistic == "simes") p <- p[ctx$midx] }
  t <- ld_outlier_test(st, map, p, statistic = statistic, size_floor = fl,
                       alpha = cfg$alpha, assembly = cfg$assembly, GTs = s1$genotypes,
                       LD_decay = s1$LD_decay, score_threshold = cfg$score_threshold,
                       distance_threshold = cfg$distance_threshold, gap = cfg$gap)
  stopifnot(sum(t$units$significant) == nrow(sig))
  data.table::as.data.table(t$regions)[, .(Chr, from, to)]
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
#' Precedence: an explicit `floors` vector; else a doubling ladder up to an
#' explicit `max_floor`, or (the default) up to the highest floor that still
#' has at least `min_units` eligible Stage-1 units (units with n_loci >=
#' floor). The ladder starts from:
#' - anchor = "units" (default): `min_floor` (default 2, the pipeline's hard
#'   minimum floor; 1 includes singleton units), min_floor * 2^k. The floor set
#'   then depends only on Stage-1 unit sizes, not on the density-rule floor F.
#' - anchor = "density": round(F * 2^k) from F/4 (rounded half up, at least 1),
#'   so F (`base_floor`, normally cfg$size_floor) is in the set (F = 8: 2, 4, 8,
#'   16, ...; F = 10: 3, 5, 10, 20, ...); an explicit `min_floor` overrides the start.
#' Neither depends on the phenotype, so the set is fixed before any scan and
#' the same in every permutation. `max_floor = "auto"` doubles up to the
#' largest Stage-1 unit (a floor with no significant unit adds no region, so
#' this equals "until every region has disappeared").
#' @param n_loci Stage-1 unit sizes (stage1$clusters$n_loci); needed for the
#'   default and "auto" upper floors, and to report units per floor.
#' @return Sorted unique integer floors, with attributes `rule` (which rule set
#'   the range) and `n_units` (eligible units at each floor; NA without n_loci).
multifloor_floor_set <- function(base_floor = NULL, floors = NULL, min_floor = NULL, max_floor = NULL,
                                 n_loci = NULL, min_units = 100L, anchor = c("units", "density")) {
  anchor <- match.arg(anchor)
  n_at <- function(f) if (is.null(n_loci)) rep(NA_integer_, length(f)) else vapply(f, function(x) sum(n_loci >= x), 0L)
  out <- function(f, rule) structure(as.integer(f), rule = rule, n_units = n_at(f))
  if (!is.null(floors)) return(out(sort(unique(as.integer(floors))), "explicit floors"))
  dens <- anchor == "density" && is.null(min_floor)
  if (dens && is.null(base_floor)) stop('anchor = "density" needs base_floor (the density-rule floor F).')
  if (is.null(min_floor)) min_floor <- if (dens) max(1L, as.integer(floor(base_floor / 4 + 0.5))) else 2L
  min_floor <- as.integer(min_floor)
  if (is.null(n_loci) && (is.null(max_floor) || identical(max_floor, "auto")))
    stop("the default and \"auto\" max_floor rules need n_loci (Stage-1 unit sizes).")
  from_txt <- if (dens) sprintf("F = %d x 2^k from F/4", as.integer(base_floor)) else sprintf("min_floor %d x 2^k", min_floor)
  ladder <- function(mx) {
    k <- 0:max(0, ceiling(log2(mx / min_floor)) + 1)
    f <- if (dens) pmax(1L, as.integer(floor(base_floor * 2^(k - 2) + 0.5))) else as.integer(min_floor * 2^k)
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
#' @param floors,min_floor,max_floor,anchor The floor set, resolved by
#'   multifloor_floor_set(): an explicit `floors` vector, or doubling steps
#'   from `min_floor` (default 2; anchor = "density" starts at F/4 of
#'   F = cfg$size_floor and keeps F in the set) up to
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
#' @param method "fast" (default) assembles Stage-2 regions in a permutation
#'   only at floors holding a unit significant at >= 2 floors, and skips
#'   permutations with none; exact, because floors are linked only through
#'   such units. It also gives ld_outlier_test() a Stage-1 object reduced to
#'   each floor's units (same regions; avoids rebuilding the genome-wide unit
#'   table per call). "full" assembles every floor with a significant unit,
#'   from the whole Stage-1 object.
#' @return list(floors, floor_rule, floors_with_regions, base_floor, observed, null (length-B count vector), null_mean, p =
#'   (1 + #null >= observed) / (1 + B), loci (observed loci with the floors
#'   each hits), regions_by_floor (observed Stage-2 regions at each floor),
#'   sig_units_by_floor (observed significant units at each floor, with size), per_floor (observed and null-mean significant-unit and region
#'   counts per floor), null_detail (per permutation, per floor counts), method,
#'   profile (seconds over all permutations in BH, Stage-2 assembly and
#'   cross-floor matching, and the number of floor assemblies run)).
multifloor_stability_test <- function(s1, cfg, get_p, B, statistic = c("unit", "simes"),
                                      floors = NULL, min_floor = NULL, max_floor = NULL,
                                      min_units = 100L, anchor = c("units", "density"),
                                      min_floors = 2L, cores = 1L,
                                      method = c("fast", "full")) {
  statistic <- match.arg(statistic); method <- match.arg(method)
  cl <- data.table::as.data.table(s1$stage1$clusters)
  floors <- multifloor_floor_set(cfg$size_floor, floors, min_floor, max_floor,
                                 n_loci = if ("n_loci" %in% names(cl)) cl$n_loci else cl$n_snps,
                                 min_units = min_units, anchor = match.arg(anchor))
  floor_rule <- attr(floors, "rule"); floors <- as.integer(floors)
  if (length(floors) < min_floors) stop("floor set ", paste(floors, collapse = ","), " has fewer than min_floors = ", min_floors, " floors.")
  units_base <- stats::setNames(lapply(floors, function(fl) LDscnR:::.ld_outlier_units(s1$stage1, s1$map, fl)),
                                floors)
  ## method = "fast" also passes ld_outlier_test() a Stage-1 object cut down to
  ## each floor's units (.mf_floor_context()), observed data included.
  ctx <- if (method == "fast") lapply(floors, function(fl) .mf_floor_context(s1, fl)) else vector("list", length(floors))
  ## method = "fast" (permutations only): two regions at different floors are
  ## linked only through a core_snp significant at both floors (see .mf_loci()),
  ## so a permutation with no core_snp significant at >= 2 floors has no
  ## multi-floor locus and needs no Stage-2 assembly; otherwise only floors
  ## holding such a shared core_snp can contribute a link, and only those are
  ## assembled. Exact, not an approximation; n_regions is NA for floors not
  ## assembled. The observed data (b = 0) always takes the full path.
  one <- function(b) {
    t0 <- proc.time()[["elapsed"]]
    ps <- lapply(floors, function(fl) get_p(b, fl))
    sig <- stats::setNames(lapply(seq_along(floors), function(i)
      .mf_sig(ps[[i]], floors[i], units_base[[i]], s1, cfg, statistic)), floors)
    t1 <- proc.time()[["elapsed"]]
    todo <- rep(TRUE, length(floors))
    if (method == "fast" && b > 0L) {
      cnt <- table(unlist(lapply(sig, `[[`, "core_snp"), use.names = FALSE))
      shared <- names(cnt)[cnt >= 2L]
      todo <- vapply(sig, function(x) any(x$core_snp %in% shared), TRUE)
    }
    reg <- lapply(seq_along(floors), function(i)
      if (todo[i]) .mf_regions(ps[[i]], floors[i], sig[[i]], s1, cfg, statistic, ctx[[i]]) else NULL)
    t2 <- proc.time()[["elapsed"]]
    pf <- stats::setNames(lapply(seq_along(floors), function(i)
      list(sig = sig[[i]], regions = if (todo[i]) reg[[i]] else data.table::data.table(Chr = character(), from = numeric(), to = numeric()))), floors)
    loci <- .mf_loci(pf)
    t3 <- proc.time()[["elapsed"]]
    list(n_stable = sum(loci$n_floors >= min_floors), loci = loci,
         n_sig = vapply(sig, nrow, 0L),
         n_reg = vapply(seq_along(floors), function(i) if (todo[i]) nrow(reg[[i]]) else NA_integer_, 0L),
         prof = c(bh = t1 - t0, assembly = t2 - t1, matching = t3 - t2,
                  n_assembly = sum(todo & vapply(sig, nrow, 0L) > 0)),
         regions = if (b == 0L) data.table::rbindlist(lapply(names(pf), function(f)
           if (nrow(pf[[f]]$regions)) cbind(floor = as.integer(f), pf[[f]]$regions))),
         sig_units = if (b == 0L) data.table::rbindlist(lapply(names(sig), function(f)
           if (nrow(sig[[f]])) cbind(floor = as.integer(f), sig[[f]]))))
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
  per_floor[detail[, .(null_mean_sig = mean(n_sig), null_mean_regions = mean(n_regions)), by = floor],   # NA under "fast"
            on = "floor", `:=`(null_mean_sig = i.null_mean_sig, null_mean_regions = i.null_mean_regions)]
  loci <- obs$loci[, `:=`(statistic = statistic, stable = n_floors >= min_floors)]
  list(floors = floors, floor_rule = floor_rule, floors_with_regions = floors[obs$n_reg > 0], base_floor = as.integer(cfg$size_floor), observed = obs$n_stable, null = null, null_mean = mean(null),
       p = (1 + sum(null >= obs$n_stable)) / (1 + B), B = B, min_floors = min_floors,
       loci = loci, regions_by_floor = obs$regions, sig_units_by_floor = obs$sig_units, per_floor = per_floor, null_detail = detail,
       method = method, profile = rowSums(vapply(reps, `[[`, numeric(4), "prof")))
}
