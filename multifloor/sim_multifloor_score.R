## =============================================================================
## LDscnR-multi/multifloor/sim_multifloor_score.R
##
## Scores the multi-floor rule (loci significant at >= 2 floors) on the
## LDscnR paper's simulations (module_sim_3sp53, primary c = 1 runs: 600 =
## 3 V cells x 2 tags x 10 reps x 10 envs), from STORED outputs only, against
## the paper's current rules:
##   (a) all regions at floor 2 (call set all_ge1);
##   (b) floor-2 regions recovered at floor 1 or 4 (tier >= 2), and tier 3/3;
##   (c) multi-floor loci: regions at the floors of a ladder are linked when
##       they share a Stage-1 unit (member_units core_snp) and overlap -- the
##       paper's match_region_sets() rule, applied between every pair of
##       floors -- and a locus (connected component) is called when it hits
##       >= 2 (or >= 3) floors. A locus is TP when any member region is TP; its
##       recovered QTN are the union of its regions' linked_qtn.
## Ladders: {1,2,4} (results/floor_stability_density_half_double_region_details.rds),
## {2,4,8} (..._density_x2_...), and {2,4,8} capped per run at floors with
## >= 100 eligible Stage-1 units (the LDscnR-multi default; unit counts from
## out_final_v1/02_build_ld_units/<combo>/ld_units.rds).
## Precision = pooled TP / calls; recall = recovered detectable QTN / all
## detectable QTN; 95% CIs by the paper's rep-cluster bootstrap
## (bootstrap_rep_matrix(), B = 2000, seed 41; contrasts paired).
##
##   Rscript multifloor/sim_multifloor_score.R <final_analysis_dir> <out_dir>
## =============================================================================
suppressMessages(library(data.table))
args <- commandArgs(TRUE)
FA <- path.expand(if (length(args)) args[1] else "~/gitlab/LDscnR-paper/module_sim_3sp53/final_analysis")
OUT <- path.expand(if (length(args) > 1) args[2] else file.path(FA, "scratch_multifloor"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
t_start <- proc.time()[["elapsed"]]
B <- 2000L; SEED <- 41L; REPS <- 1:10; MIN_UNITS <- 100L
bootstrap_rep_matrix <- function(m, B, seed) {   # verbatim from helpers_stage2_truth.R
  m <- as.matrix(m); n <- nrow(m); set.seed(seed)
  draws <- matrix(sample.int(n, size = n * B, replace = TRUE), nrow = n, ncol = B)
  out <- crossprod(apply(draws, 2, tabulate, nbins = n), m); colnames(out) <- colnames(m); out
}
ciq <- function(x) stats::quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)

R <- file.path(FA, "results")
meta <- fread(file.path(R, "floor_stability_density_half_double_combo_meta.tsv"))
hd <- readRDS(file.path(R, "floor_stability_density_half_double_region_details.rds"))
x2 <- readRDS(file.path(R, "floor_stability_density_x2_region_details.rds"))
tiers <- fread(file.path(R, "floor_stability_density_half_double_summary.tsv"))

## per-run eligible-unit counts at floors 2, 4, 8, 16 (for the capped ladder)
t0 <- proc.time()[["elapsed"]]
units_n <- rbindlist(lapply(meta$combo_id, function(cid) {
  f <- file.path(FA, "out_final_v1", "02_build_ld_units", cid, "ld_units.rds")
  cl <- as.data.table(readRDS(f)$stage1$clusters)
  nl <- if ("n_loci" %in% names(cl)) cl$n_loci else cl$n_snps
  data.table(combo_id = cid, floor = c(2L, 4L, 8L, 16L), n_units = vapply(c(2, 4, 8, 16), function(f) sum(nl >= f), 0L))
}))
t_units <- proc.time()[["elapsed"]] - t0
fwrite(units_n, file.path(OUT, "units_per_floor_per_run.tsv"), sep = "\t")

## loci from one combo x method's regions over a floor set
loci_of <- function(d) {
  n <- nrow(d); if (!n) return(NULL)
  parent <- seq_len(n); find <- function(i) { while (parent[i] != i) i <- parent[i]; i }
  for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    if (d$floor[i] == d$floor[j] || d$Chr[i] != d$Chr[j]) next
    if (d$from[i] <= d$to[j] && d$from[j] <= d$to[i] && any(d$member_units[[i]] %chin% d$member_units[[j]])) {
      a <- find(i); b <- find(j); if (a != b) parent[b] <- a
    }
  }
  d[, locus := vapply(seq_len(n), find, 0L)]
  d[, .(Chr = Chr[1], from = min(from), to = max(to), n_floors = uniqueN(floor),
        floors = paste(sort(unique(floor)), collapse = ","), has_floor2 = any(floor == 2L),
        TP = any(TP), linked_qtn = list(unique(unlist(linked_qtn[TP])))), by = locus]
}
build_loci <- function(regs) {
  rbindlist(lapply(split(regs, by = c("combo_id", "method"), keep.by = TRUE), function(d) {
    l <- loci_of(copy(d)); if (is.null(l)) return(NULL)
    cbind(d[1, .(combo_id, method, tag, cell, rep)], l)
  }))
}
t0 <- proc.time()[["elapsed"]]
L124 <- build_loci(hd)
L248 <- build_loci(x2)
cap <- units_n[floor %in% c(2L, 4L, 8L) & n_units >= MIN_UNITS, .(combo_id, floor)]
x2c <- merge(x2, cap, by = c("combo_id", "floor"))
L248c <- build_loci(x2c)
t_loci <- proc.time()[["elapsed"]] - t0

## floor-2 regions with the paper's tier (recovered at floor 1 / floor 4)
f2 <- hd[floor == 2L]
side_hit <- function(sidefloor) {
  s <- hd[floor == sidefloor]
  f2[, mapply(function(cid, m, ch, a, b, mu) {
    z <- s[combo_id == cid & method == m & Chr == ch & from <= b & to >= a]
    nrow(z) > 0 && any(vapply(z$member_units, function(u) any(u %chin% mu), TRUE))
  }, combo_id, method, Chr, from, to, member_units)]
}
f2[, tier := 1L + side_hit(1L) + side_hit(4L)]

## call sets: data.tables with combo_id, method, TP, linked_qtn
calls <- list(
  "a: floor 2 (all)"                     = f2,
  "b: tier >= 2 (floor 2 + floor 1 or 4)" = f2[tier >= 2],
  "b: tier 3/3"                          = f2[tier == 3],
  "c: {1,2,4} >= 2 floors"               = L124[n_floors >= 2],
  "c: {1,2,4} >= 3 floors"               = L124[n_floors >= 3],
  "c: {2,4,8} >= 2 floors"               = L248[n_floors >= 2],
  "c: {2,4,8} >= 3 floors"               = L248[n_floors >= 3],
  "c: {2,4,8} capped >= 100 units, >= 2 floors" = L248c[n_floors >= 2])

pool <- function(d, scope) {
  pc <- d[, .(TP = sum(TP), FP = sum(!TP), n_rec = length(unique(unlist(linked_qtn[TP])))), by = combo_id]
  pc <- merge(scope[, .(combo_id, rep)], pc, by = "combo_id", all.x = TRUE)
  pc[is.na(TP), `:=`(TP = 0L, FP = 0L, n_rec = 0L)]
  ra <- pc[, .(TP = sum(TP), FP = sum(FP), n_rec = sum(n_rec)), by = rep][match(REPS, rep)]
  ra[is.na(TP), `:=`(TP = 0L, FP = 0L, n_rec = 0L)]
  bs <- bootstrap_rep_matrix(as.matrix(ra[, .(TP, FP, n_rec)]), B, SEED)
  ndq <- sum(scope$n_detectable_qtn)
  list(row = data.table(n_calls = sum(pc$TP + pc$FP), TP = sum(pc$TP), FP = sum(pc$FP),
                        precision = sum(pc$TP) / max(1, sum(pc$TP + pc$FP)),
                        precision_lo = ciq(bs[, "TP"] / pmax(bs[, "TP"] + bs[, "FP"], 1))[1],
                        precision_hi = ciq(bs[, "TP"] / pmax(bs[, "TP"] + bs[, "FP"], 1))[2],
                        recall = sum(pc$n_rec) / ndq, recall_lo = ciq(bs[, "n_rec"] / ndq)[1],
                        recall_hi = ciq(bs[, "n_rec"] / ndq)[2]),
       prec_b = bs[, "TP"] / pmax(bs[, "TP"] + bs[, "FP"], 1), rec_b = bs[, "n_rec"] / ndq)
}

strata <- c(list(pooled = meta), split(meta, by = "cell"), split(meta, by = "tag"))
res <- list(); boots <- list()
for (m in c("emmax_consensus", "emmax_simes", "lfmm_simes")) for (s in names(strata)) for (k in names(calls)) {
  sc <- strata[[s]]
  p <- pool(calls[[k]][method == m & combo_id %in% sc$combo_id], sc)
  res[[length(res) + 1]] <- cbind(data.table(method = m, stratum = s, rule = k), p$row)
  boots[[paste(m, s, k)]] <- p
}
res <- rbindlist(res)
## check: (a) and (b) reproduce the paper's tier summary (pooled)
chk <- merge(res[stratum == "pooled" & rule %in% c("a: floor 2 (all)", "b: tier >= 2 (floor 2 + floor 1 or 4)", "b: tier 3/3")],
             tiers[call_set %in% c("all_ge1", "ge2", "eq3"),
                   .(method, rule = c(all_ge1 = "a: floor 2 (all)", ge2 = "b: tier >= 2 (floor 2 + floor 1 or 4)",
                                      eq3 = "b: tier 3/3")[call_set], paper_n = n_regions,
                     paper_precision = precision, paper_recall = recall)], by = c("method", "rule"))
chk[, ok := n_calls == paper_n & abs(precision - paper_precision) < 1e-9 & abs(recall - paper_recall) < 1e-9]

## paired contrasts against (b) tier >= 2 and (a)
con <- rbindlist(lapply(c("emmax_consensus", "emmax_simes", "lfmm_simes"), function(m)
  rbindlist(lapply(grep("^c:", names(calls), value = TRUE), function(k)
    rbindlist(lapply(c("b: tier >= 2 (floor 2 + floor 1 or 4)", "b: tier 3/3", "a: floor 2 (all)"), function(ref) {
      x <- boots[[paste(m, "pooled", k)]]; y <- boots[[paste(m, "pooled", ref)]]
      data.table(method = m, rule = k, vs = ref,
                 d_precision = x$row$precision - y$row$precision,
                 d_precision_lo = ciq(x$prec_b - y$prec_b)[1], d_precision_hi = ciq(x$prec_b - y$prec_b)[2],
                 d_recall = x$row$recall - y$row$recall,
                 d_recall_lo = ciq(x$rec_b - y$rec_b)[1], d_recall_hi = ciq(x$rec_b - y$rec_b)[2])
    }))))))
## locus composition for the consensus {1,2,4} rule
comp <- L124[method == "emmax_consensus", .N, by = .(floors, stable = n_floors >= 2, TP)][order(-stable, floors, TP)]

fwrite(res, file.path(OUT, "precision_recall_by_rule.tsv"), sep = "\t")
fwrite(con, file.path(OUT, "contrasts_vs_paper_rules.tsv"), sep = "\t")
fwrite(chk, file.path(OUT, "check_reproduces_paper.tsv"), sep = "\t")
fwrite(comp, file.path(OUT, "consensus_124_locus_floor_patterns.tsv"), sep = "\t")
tim <- data.table(step = c("unit counts from 600 Stage-1 objects", "locus building (3 ladders x 3 methods)", "total"),
                  seconds = round(c(t_units, t_loci, proc.time()[["elapsed"]] - t_start), 1))
fwrite(tim, file.path(OUT, "timing.tsv"), sep = "\t")
options(width = 250, digits = 3)
print(chk[, .(method, rule, n_calls, paper_n, precision, paper_precision, recall, paper_recall, ok)])
print(res[method == "emmax_consensus"]); print(con[method == "emmax_consensus"]); print(comp)
print(res[stratum == "pooled" & method != "emmax_consensus"])
print(units_n[, .(runs_ge100 = sum(n_units >= MIN_UNITS), median_units = median(n_units)), by = floor]); print(tim)
