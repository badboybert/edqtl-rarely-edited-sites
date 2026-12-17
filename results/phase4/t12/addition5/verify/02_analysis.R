# Addition 5 re-derivation. Step 2: outputs 1 and 2, supplementary rows, diagnostics.
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition5/verify")
suppressMessages(library(data.table))
PE <- fread(file.path(root, "results/phase4/t12/addition2/verify/pairs_entering.tsv"), quote = "")
fs <- list.files(file.path(out, "ckpt"), full.names = TRUE); stopifnot(length(fs) == 9)
L <- lapply(fs, readRDS)
RES <- rbindlist(lapply(L, `[[`, "res")); DG <- rbindlist(lapply(L, `[[`, "diag"))
RES[, rho0 := round(rho0, 10)]; RES[, rhoNA := round(rhoNA, 10)]; DG[, rho0_drop := round(rho0_drop, 10)]
cat("pairs in table", nrow(PE), "pairs processed", uniqueN(RES[, paste(tissue, site)]), "\n")
for (l in L) cat(l$counts$tissue, "pairs", l$counts$pairs, "processed", l$counts$pairs_processed,
                 "matrix samples without TPM", l$counts$no_tpm_samples, "\n")
PE[, cls := ifelse(median == 0, "rare", "other")]
PE[, band := cut(zero_share, c(-Inf, 0.5, 0.8, 0.95, Inf), right = FALSE, labels = c("Z1", "Z2", "Z3", "Z4"))]
stopifnot(all(PE$band == PE$Z))
D <- merge(RES, PE[, .(tissue, site, host, lead, ed_slope, eq_slope, block, cls, band, zero_share, median)],
           by = c("tissue", "site"))
D[, unit := paste(tissue, host, cls)]
fwrite(D, file.path(out, "per_pair_verify.tsv"), sep = "\t")
fwrite(DG, file.path(out, "per_pair_diag_primary.tsv"), sep = "\t")

sh <- function(k, n) if (n < 20) sprintf("%d/%d (too few)", k, n) else sprintf("%d/%d = %.4f", k, n, k / n)
out1 <- function(d, col = "rho0", ncol = "n0") {
  d <- copy(d); d[, rho := get(col)]; d[, nn := get(ncol)]
  e <- d[nn >= 10 & !is.na(rho)]
  u <- e[, .(v = median(rho)), by = unit]
  list(pairs_total = nrow(d), pairs_under10 = sum(d$nn < 10), pairs_undefined = sum(d$nn >= 10 & is.na(d$rho)),
       pairs = nrow(e), units = nrow(u), units_neg = sum(u$v < 0), units_zero = sum(u$v == 0),
       unit_share = sh(sum(u$v < 0), nrow(u)), unit_median = median(u$v),
       pairs_neg = sum(e$rho < 0), pair_share = sh(sum(e$rho < 0), nrow(e)),
       n_exact_pm1 = sum(abs(abs(e$rho) - 1) < 1e-12))
}
out2 <- function(d) {
  d <- copy(d)
  drop_r <- sum(is.na(d$r) | d$r == 0); drop_s <- sum(d$ed_slope == 0 | d$eq_slope == 0)
  e <- d[!is.na(r) & r != 0 & ed_slope != 0 & eq_slope != 0]
  e[, pred := r * eq_slope]; e[, agree := sign(pred) == sign(ed_slope)]
  u <- e[, .(a = sum(agree), n = .N), by = unit]; u <- u[2 * a != n]
  list(pairs_total = nrow(d), dropped_r0_or_NA = drop_r, dropped_slope0 = drop_s, pairs = nrow(e),
       pairs_agree = sum(e$agree), pair_share = sh(sum(e$agree), nrow(e)),
       units = nrow(u), units_agree = sum(2 * u$a > u$n), unit_share = sh(sum(2 * u$a > u$n), nrow(u)),
       r_neg = sum(e$r < 0), r_neg_share = mean(e$r < 0), median_r = median(e$r), median_abs_r = median(abs(e$r)),
       opp = sum(sign(e$ed_slope) != sign(e$eq_slope)), opp_share = mean(sign(e$ed_slope) != sign(e$eq_slope)),
       agree_given_rneg = sh(sum(e$agree & e$r < 0), sum(e$r < 0)),
       agree_given_rpos = sh(sum(e$agree & e$r > 0), sum(e$r > 0)),
       median_obs_over_pred = median(e$ed_slope / e$pred),
       median_abs_obs = median(abs(e$ed_slope)), median_abs_pred = median(abs(e$pred)))
}
tab <- function(lst) rbindlist(lapply(names(lst), function(n) data.table(row = n, as.data.table(lst[[n]]))), fill = TRUE)
show <- function(title, x) { cat("\n=====", title, "=====\n"); print(x, nrows = 200); invisible(x) }
options(width = 250)

P <- D[combo == "clip_median_int"]
A <- list()
A$out1_primary <- show("OUTPUT 1 primary", tab(list(rare = out1(P[cls == "rare"]), other = out1(P[cls == "other"]))))
A$out2_primary <- show("OUTPUT 2 primary", tab(list(rare = out2(P[cls == "rare"]), other = out2(P[cls == "other"]))))
cb <- unique(D$combo)
A$out1_combos <- show("OUTPUT 1 by combination", rbindlist(lapply(cb, function(k) rbindlist(lapply(c("rare", "other"), function(cl)
  data.table(combo = k, cls = cl, as.data.table(out1(D[combo == k & cls == cl])))))))[, .(combo, cls, pairs, units, units_neg, unit_share, pair_share, n_exact_pm1)])
A$out2_combos <- show("OUTPUT 2 by combination", rbindlist(lapply(cb, function(k) rbindlist(lapply(c("rare", "other"), function(cl)
  data.table(combo = k, cls = cl, as.data.table(out2(D[combo == k & cls == cl])))))))[, .(combo, cls, pairs, pairs_agree, pair_share, units, units_agree, unit_share, r_neg_share, median_r, median_abs_r, median_obs_over_pred)])
# bands, classes pooled: unit = tissue x host (x band)
PB <- copy(P); PB[, unit := paste(tissue, host, band)]
A$out1_band <- show("OUTPUT 1 by band (classes pooled; unit = host x tissue within band)",
  rbindlist(lapply(levels(PE$band), function(z) data.table(band = z, as.data.table(out1(PB[band == z]))))))
A$out2_band <- show("OUTPUT 2 by band", rbindlist(lapply(levels(PE$band), function(z) data.table(band = z, as.data.table(out2(PB[band == z]))))))
A$out1_na <- show("OUTPUT 1 among samples below 20 reads (primary)",
  tab(list(rare = out1(P[cls == "rare"], "rhoNA", "nNA"), other = out1(P[cls == "other"], "rhoNA", "nNA"))))
ex <- data.table(site = c("chr1_2561775", "chr10_73637911", "chr16_3678761"),
                 tissue = c("Pancreas", "Heart-Atrial-Appendage", "Adipose-Subcutaneous"))
E <- merge(ex, P, by = c("site", "tissue"), all.x = TRUE); E[, pred := r * eq_slope]
E <- merge(E, DG, by = c("site", "tissue"), all.x = TRUE)
A$examples <- show("EXAMPLES", E[, .(site, tissue, host, cls, zero_share, n = n.x, n0 = n0.x, nNA = nNA.x, nnz, b, r, eq_slope, pred,
                                    ed_slope, ratio = ed_slope / pred, rho0, rhoNA, r_drop, r_meas_only, c_zero, c_na, c_nz)])

# ---- diagnostics ----
cat("\n===== DIAGNOSTICS (primary) =====\n")
Q <- merge(P, DG, by = c("tissue", "site"))
e <- Q[n0.x >= 10 & !is.na(rho0)]
cat("output 1: pairs with |rho0| exactly 1:", sum(abs(abs(e$rho0) - 1) < 1e-12), "of", nrow(e),
    "; rho0 == -sign(b):", sum(e$rho0 == -sign(e$b)), "of", nrow(e), "\n")
cat("  pairs with tied TPM among zero samples:", sum(e$tpm_ties0 > 0), "\n")
for (cl in c("rare", "other")) {
  q <- Q[cls == cl & !is.na(r) & r != 0 & ed_slope != 0 & eq_slope != 0]
  cat("\n--", cl, " pairs", nrow(q), "\n")
  cat("  b > 0 share (pairs):", mean(q$b > 0), "; sign(r) == -sign(b):", mean(sign(q$r) == -sign(q$b)), "\n")
  cat("  r: median", median(q$r), " IQR", quantile(q$r, .25), quantile(q$r, .75), " share negative", mean(q$r < 0), "\n")
  cat("  r_log (Pearson of processed value with log2(TPM+1), after ranking): median", median(q$r_log), "\n")
  cat("  Spearman(processed, TPM) all samples: median", median(q$rs), "\n")
  cat("  contributions to r (sum = r): median zero", median(q$c_zero), " below-20", median(q$c_na), " non-zero", median(q$c_nz), "\n")
  cat("  mean contributions: zero", mean(q$c_zero), " below-20", mean(q$c_na), " non-zero", mean(q$c_nz), " mean r", mean(q$r), "\n")
  cat("  sample counts median: n", median(q$n.x), " zero", median(q$n0.x), " below-20", median(q$nNA.x), " non-zero", median(q$nnz), "\n")
  opp <- sign(q$ed_slope) != sign(q$eq_slope)
  agree <- sign(q$r * q$eq_slope) == sign(q$ed_slope)
  cat("  opposite-sign share (the 'always opposite' predictor):", sum(opp), "/", nrow(q), "=", mean(opp), "\n")
  cat("  agreement of the r-based predictor:", sum(agree), "/", nrow(q), "=", mean(agree), "\n")
  cat("  2x2 r<0 vs opposite:\n"); print(table(r_neg = q$r < 0, opposite = opp))
  cat("  pairs where the two predictors differ (r > 0):", sum(q$r > 0), "; of these, r-based right:", sum(agree & q$r > 0), "\n")
  # fill sensitivity: drop the below-20 samples
  k <- q[!is.na(r_drop) & r_drop != 0]
  ad <- sign(k$r_drop * k$eq_slope) == sign(k$ed_slope)
  cat("  below-20 samples DROPPED: pairs", nrow(k), " r_drop<0 share", mean(k$r_drop < 0), " agreement", sum(ad), "/", nrow(k), "=", mean(ad),
      " median r_drop", median(k$r_drop), " sign(r_drop)==sign(r):", mean(sign(k$r_drop) == sign(k$r)), "\n")
  ud <- k[, .(a = sum(sign(r_drop * eq_slope) == sign(ed_slope)), n = .N), by = unit][2 * a != n]
  cat("     unit agreement (dropped):", sh(sum(2 * ud$a > ud$n), nrow(ud)), "\n")
  k1 <- q[n0.x >= 10 & !is.na(rho0_drop)]
  u1 <- k1[, .(v = median(rho0_drop)), by = unit]
  cat("     output 1 (dropped): pairs", nrow(k1), "neg", sum(k1$rho0_drop < 0), " units", sh(sum(u1$v < 0), nrow(u1)), "\n")
  k <- q[!is.na(r_rand) & r_rand != 0]; ar <- sign(k$r_rand * k$eq_slope) == sign(k$ed_slope)
  cat("  below-20 samples filled by RANDOM measured values: r_rand<0 share", mean(k$r_rand < 0), " agreement", sum(ar), "/", nrow(k), "=", mean(ar), "\n")
  cat("  r within measured samples only (same processed values):  median", median(q$r_meas_only, na.rm = TRUE),
      " negative share", mean(q$r_meas_only < 0, na.rm = TRUE), "\n")
  cat("  r within zero samples only: median", median(q$r_zero_only, na.rm = TRUE), " negative share", mean(q$r_zero_only < 0, na.rm = TRUE), " n", sum(!is.na(q$r_zero_only)), "\n")
  cat("  r within below-20 samples only: median", median(q$r_na_only, na.rm = TRUE), " negative share", mean(q$r_na_only < 0, na.rm = TRUE), " n", sum(!is.na(q$r_na_only)), "\n")
  cat("  r within non-zero samples only: median", median(q$r_nz_only, na.rm = TRUE), " negative share", mean(q$r_nz_only < 0, na.rm = TRUE), " n", sum(!is.na(q$r_nz_only)), "\n")
  cat("  Spearman(raw level, TPM) among measured: median", median(q$rho_lev_tpm_meas, na.rm = TRUE), " positive share", mean(q$rho_lev_tpm_meas > 0, na.rm = TRUE), "\n")
  cat("  non-zero samples have higher mean log2(TPM+1) than zero samples: share", mean(q$mean_tpm_nz > q$mean_tpm_z, na.rm = TRUE), "\n")
  cat("  levels strictly between 0 and 0.001: pairs with any", sum(q$n_tiny > 0), "\n")
  cat("  |obs/pred| quantiles:", quantile(abs(q$ed_slope / (q$r * q$eq_slope)), c(.1, .25, .5, .75, .9)), "\n")
  cat("  |r| quantiles:", quantile(abs(q$r), c(.1, .25, .5, .75, .9)), "\n")
  cat("  below-20 share of samples (median):", median(q$nNA.x / q$n.x), "; zero+below-20 share:", median((q$n0.x + q$nNA.x) / q$n.x), "\n")
  # agreement by tercile of below-20 share
  q[, mt := cut(nNA.x / n.x, unique(quantile(nNA.x / n.x, c(0, 1/3, 2/3, 1))), include.lowest = TRUE)]
  print(q[, .(pairs = .N, r_neg = mean(r < 0), agree = mean(sign(r * eq_slope) == sign(ed_slope)),
              opp = mean(sign(ed_slope) != sign(eq_slope)), med_r = median(r), med_r_drop = median(r_drop, na.rm = TRUE)), by = mt][order(mt)])
}
# pair-level: is predicted magnitude informative? Spearman of |pred| with |obs|, and of signed
for (cl in c("rare", "other")) {
  q <- P[cls == cl & !is.na(r) & r != 0]
  cat(cl, ": Spearman(pred, obs) signed", cor(q$r * q$eq_slope, q$ed_slope, method = "spearman"),
      " |pred| vs |obs|", cor(abs(q$r * q$eq_slope), abs(q$ed_slope), method = "spearman"), "\n")
}

# ---- block bootstrap (C4) for the four main unit shares ----
blk_ord <- function(b) { ch <- sub("chr", "", sub(":.*", "", b)); ch[ch == "X"] <- "23"
  suppressWarnings(as.numeric(ch)) * 1e9 + suppressWarnings(as.numeric(sub(".*[:_]", "", b))) }
unit_block <- function(e) e[, .N, by = .(unit, block)][, o := blk_ord(block)][order(unit, -N, o)][, .SD[1], by = unit][, .(unit, block)]
boot <- function(u) {  # u: unit, hit, block
  s <- u[, .(k = sum(hit), n = .N), by = block]; set.seed(20261128)
  v <- replicate(2000, { i <- sample.int(nrow(s), replace = TRUE); sum(s$k[i]) / sum(s$n[i]) })
  sprintf("%.4f [%.4f, %.4f]", sum(s$k) / sum(s$n), quantile(v, .025), quantile(v, .975))
}
cat("\n===== BLOCK BOOTSTRAP (2,000 resamples, seed 20261128) =====\n")
for (cl in c("rare", "other")) {
  e <- P[cls == cl & n0 >= 10 & !is.na(rho0)]
  u <- merge(e[, .(hit = median(rho0) < 0), by = unit], unit_block(e), by = "unit")
  cat("output 1", cl, boot(u), "\n")
  e <- P[cls == cl & !is.na(r) & r != 0 & ed_slope != 0 & eq_slope != 0]
  e[, agree := sign(r * eq_slope) == sign(ed_slope)]
  u <- e[, .(a = sum(agree), n = .N), by = unit][2 * a != n]
  u <- merge(u[, .(unit, hit = 2 * a > n)], unit_block(e), by = "unit")
  cat("output 2", cl, boot(u), "\n")
}
for (n in names(A)) fwrite(A[[n]], file.path(out, paste0("res_", n, ".tsv")), sep = "\t")
jsonlite::write_json(lapply(A, as.data.frame), file.path(out, "results_verify.json"), pretty = TRUE, digits = 8)
cat("\nDONE\n")
