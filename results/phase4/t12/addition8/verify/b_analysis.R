# Addition 8b, independent re-derivation (second analyst, R). Step 2: outputs from the per-tissue checkpoints.
# Author: Bertrand Chin-Ming Tan
# Usage: Rscript b_analysis.R <t12 dir>
suppressMessages({library(data.table); library(jsonlite)})
T12 <- commandArgs(TRUE)[1]; V <- file.path(T12, "addition8/verify"); SEED <- 20261128; NB <- 2000; MINN <- 20
TIS <- c("Adipose-Subcutaneous", "Pancreas", "Heart-Atrial-Appendage", "Whole-Blood")
ck <- lapply(TIS, function(t) readRDS(file.path(V, "ckpt_b", paste0(t, ".rds"))))
P <- rbindlist(lapply(ck, `[[`, "pairs")); CN <- rbindlist(lapply(ck, function(x) as.data.table(x$counts)))
fwrite(CN, file.path(V, "b_counts_inputs.tsv"), sep = "\t"); print(t(CN))
P[, class := ifelse(median == 0, "rarely edited", "other")]
P[, band := cut(zero_share, c(-Inf, 0.5, 0.8, 0.95, Inf), right = FALSE, labels = c("Z1", "Z2", "Z3", "Z4"))]
P[, opp := sign(ed_slope) != sign(eq_slope)]; stopifnot(all(P$ed_slope != 0), all(P$eq_slope != 0))
P[, n_edited := n_meas - n_zero]
fwrite(P, file.path(V, "b_per_pair.tsv"), sep = "\t")
bkey <- function(b) { ch <- sub("^chr", "", sub(":.*", "", b)); ch[ch == "X"] <- "23"; cn <- suppressWarnings(as.numeric(ch)); cn[is.na(cn)] <- 99; p <- suppressWarnings(as.numeric(sub(".*:", "", b))); p[is.na(p)] <- 0; list(cn, p) }
unit_block <- function(unit, block) { d <- data.table(unit, block)[, .(c = .N), by = .(unit, block)]; k <- bkey(d$block); d[, `:=`(k1 = k[[1]], k2 = k[[2]])]; setorder(d, unit, -c, k1, k2, block); d[, .SD[1], by = unit][, .(unit, block)] }
boot <- function(vote, block) { n <- length(vote); k <- sum(vote); if (n == 0) return(list(k = 0L, n = 0L, share = NA_real_, lo = NA_real_, hi = NA_real_))
  b <- sort(unique(block)); ix <- match(block, b); num <- tabulate(rep(ix, vote), length(b)); den <- tabulate(ix, length(b))
  set.seed(SEED); W <- rmultinom(NB, length(b), rep(1 / length(b), length(b))); bs <- as.numeric(crossprod(W, num) / crossprod(W, den)); q <- quantile(bs, c(.025, .975), na.rm = TRUE, names = FALSE)
  list(k = k, n = n, share = k / n, lo = q[1], hi = q[2]) }
fmt <- function(b) if (b$n < MINN) sprintf("%d of %d (too few)", b$k, b$n) else sprintf("%d of %d = %.4f [%.4f, %.4f]", b$k, b$n, b$share, b$lo, b$hi)
# outputs for one r column over a subset x
outs <- function(x, rc, name) {
  x <- copy(x); x[, r := get(rc)]
  n0 <- nrow(x); nd <- sum(is.na(x$r) | x$r == 0); x <- x[!is.na(r) & r != 0]
  x[, pred := r * eq_slope]; x[, agree := sign(pred) == sign(ed_slope)]
  res <- list()
  for (cl in unique(c("rarely edited", "other", if ("grp" %in% names(x)) NULL))) {
    y <- x[class == cl]; if (!nrow(y)) next
    u <- y[, .(a = sum(agree), d = sum(!agree)), by = .(unit = paste(host, tissue))]; ties <- sum(u$a == u$d); ub <- unit_block(paste(y$host, y$tissue), y$block)
    u <- u[a != d]; u[, block := ub$block[match(unit, ub$unit)]]
    bu <- boot(as.integer(u$a > u$d), u$block); bp <- boot(as.integer(y$agree), y$block)
    neg <- y[r < 0]; pos <- y[r > 0]; bn <- boot(as.integer(neg$opp), neg$block); bq <- boot(as.integer(pos$opp), pos$block)
    lab <- ""
    if (cl == "rarely edited") lab <- if (min(bn$n, bq$n) >= 20 && (bn$share - bq$share) >= 0.20) "DISCRIMINATES" else "DOES NOT DISCRIMINATE"
    lab1 <- if (cl == "rarely edited") (if (bu$n < MINN) "too few" else if (bu$share >= 0.80) "PREDICTS DIRECTION" else "no label") else ""
    res[[cl]] <- data.table(analysis = name, class = cl, pairs_in = sum(P$class == cl & P$site %in% x$site | FALSE), pairs_used = nrow(y),
      agree_units = fmt(bu), unit_ties = ties, label_direction = lab1, agree_pairs = fmt(bp), median_obs_over_pred = median(y$ed_slope / y$pred),
      median_abs_obs_over_abs_pred = median(abs(y$ed_slope / y$pred)), spearman_obs_pred = cor(y$ed_slope, y$pred, method = "spearman"),
      r_negative_pairs = nrow(neg), opp_when_r_negative = fmt(bn), r_positive_pairs = nrow(pos), opp_when_r_positive = fmt(bq),
      diff_points = if (bn$n && bq$n) 100 * (bn$k / bn$n - bq$k / bq$n) else NA_real_, label_discrimination = lab, median_r = median(y$r))
  }
  r <- rbindlist(res); r[, dropped_constant_or_r0_or_no_tpm := nd]; r[, pairs_in := NULL]; r
}
cat("\n=== counts lost (supplementary row 4) ===\n")
L <- P[, .(entering = .N, host_without_tpm = sum(!has_tpm), tpm_constant = sum(tpm_const), value_constant = sum(value_const), r_main_NA = sum(is.na(r_main)), r_main_exact_zero = sum(r_main == 0, na.rm = TRUE),
           used_main = sum(!is.na(r_main) & r_main != 0), r_supp1_NA = sum(is.na(r_supp1)), r_supp2_NA = sum(is.na(r_supp2))), by = .(tissue, class)]
print(L); fwrite(L, file.path(V, "b_counts_lost.tsv"), sep = "\t"); print(P[, .N, by = class])
VARS <- c(main = "r_main", supp1_across_site_transform = "r_supp1", supp2_expression_regressed = "r_supp2", supp2_scored_vs_log2tpm = "r_supp2_vs_log2tpm",
          sens_no_floor = "r_floor_none", sens_floor_as_unmeasured = "r_floor_unmeasure", sens_k_not_rounded = "r_no_round", sens_unmeasured_dropped = "r_drop_unmeasured",
          sens_zero_samples_constant_depth = "r_zero_const_depth", sens_zero_samples_only = "r_zero_samples_only", sens_level_only_no_depth = "r_level_only")
R <- rbindlist(lapply(names(VARS), function(n) outs(P, VARS[[n]], n)))
fwrite(R, file.path(V, "b_outputs.tsv"), sep = "\t")
options(width = 250); cat("\n=== main, supplementary rows 1-2, sensitivities ===\n"); print(R)
cat("\n=== supplementary row 3: by band of the share of unedited samples (classes pooled) ===\n")
B <- rbindlist(lapply(c("Z1", "Z2", "Z3", "Z4"), function(z) { x <- copy(P[band == z]); x[, class := "rarely edited"]; o <- outs(x, "r_main", z); o[, class := "pooled"]; o[, c("label_direction", "label_discrimination") := ""]; o }))
print(B); fwrite(B, file.path(V, "b_by_band.tsv"), sep = "\t")
cat("\n=== by tissue (main) ===\n")
BT <- rbindlist(lapply(TIS, function(t) { o <- outs(P[tissue == t], "r_main", t); o[, c("label_direction", "label_discrimination") := ""]; o })); print(BT); fwrite(BT, file.path(V, "b_by_tissue.tsv"), sep = "\t")
cat("\n=== by number of edited samples within rarely edited (main) ===\n")
P[, ecls := ifelse(n_edited == 0, "0 edited", ifelse(n_edited <= 3, "1-3 edited", "4+ edited"))]
BE <- rbindlist(lapply(unique(P[class == "rarely edited", ecls]), function(z) { o <- outs(P[class == "rarely edited" & ecls == z], "r_main", z); o[, c("label_direction", "label_discrimination") := ""]; o })); print(BE); fwrite(BE, file.path(V, "b_by_edited_count.tsv"), sep = "\t")
cat("\n=== examples ===\n")
EX <- P[(site == "chr1_2561775" & tissue == "Pancreas") | (site == "chr10_73637911" & tissue == "Heart-Atrial-Appendage") | (site == "chr16_3678761" & tissue == "Adipose-Subcutaneous"),
        .(tissue, site, host, class, n_all, n_meas, n_zero, zero_share, ed_slope, eq_slope, r_main, pred = r_main * eq_slope, obs_over_pred = ed_slope / (r_main * eq_slope), r_supp1, pred1 = r_supp1 * eq_slope,
          r_supp2, c_zero, c_nonzero, c_unmeasured, r_zero_samples_only, r_no_round, r_floor_none, r_drop_unmeasured, r_zero_const_depth, r_level_only)]
print(t(EX)); fwrite(EX, file.path(V, "b_examples.tsv"), sep = "\t")
cat("\n=== what drives r (rarely edited vs other): medians ===\n")
print(P[!is.na(r_main), .(pairs = .N, median_r = median(r_main), share_r_neg = mean(r_main < 0), median_c_zero = median(c_zero), median_c_nonzero = median(c_nonzero), median_c_unmeasured = median(c_unmeasured),
  share_sign_set_by_zero_samples = mean(sign(c_zero) == sign(r_main) & abs(c_zero) > abs(c_nonzero)), median_r_zero_only = median(r_zero_samples_only, na.rm = TRUE),
  median_r_depth_tpm = median(r_depth_tpm_measured, na.rm = TRUE), sign_flip_no_round = mean(sign(r_no_round) != sign(r_main)), sign_flip_no_floor = mean(sign(r_floor_none) != sign(r_main)),
  sign_flip_floor_unmeasure = mean(sign(r_floor_unmeasure) != sign(r_main)), sign_flip_drop_unmeasured = mean(sign(r_drop_unmeasured) != sign(r_main), na.rm = TRUE),
  sign_flip_zero_const = mean(sign(r_zero_const_depth) != sign(r_main), na.rm = TRUE), sign_flip_supp1 = mean(sign(r_supp1) != sign(r_main), na.rm = TRUE),
  median_abs_diff_no_round = median(abs(r_no_round - r_main)), pairs_with_d_lt20_cell = sum(n_meas_d_lt20 > 0)), by = class])
cat("\n=== 8a cross-checks in the four depth tissues ===\n")
A0 <- P[n_edited == 0]
cat("entering pairs with no edited read:", nrow(A0), "| opposite:", sum(A0$opp), "| r_main negative:", sum(A0$r_main < 0, na.rm = TRUE), "| with any measured sample d > 2000:", sum(A0$n_meas_d_gt2000 > 0),
    "| max d over them:", max(A0$max_d_measured), "| rebuilt SD under 0.005:", sum(A0$sd_value < 0.005), "\n")
cat("SD of rebuilt value under 0.005 (the code's filter), by class and edited count:\n"); print(P[, .(pairs = .N, sd_lt_0.005 = sum(sd_value < 0.005), median_sd = median(sd_value), gt40pct_unmeasured = sum(1 - n_meas / n_all > 0.4)), by = .(class, ecls)])
cat("zero cells with d > 2000 (a level under 0.0005 could print as 0.000):", sum(CN$zero_cells_d_gt2000), "of", sum(CN$zero_cells), "; d > 1000:", sum(CN$zero_cells_d_gt1000), "\n")
cat("measured cells with d < 20:", sum(CN$measured_cells_d_lt20), "of", sum(CN$measured_cells), sprintf("(%.4f)", sum(CN$measured_cells_d_lt20) / sum(CN$measured_cells)), "; unmeasured cells with d >= 20:", sum(CN$unmeasured_cells_d_ge20), "of", sum(CN$unmeasured_cells), "\n")
write_json(list(outputs = R, by_band = B, by_tissue = BT, by_edited_count = BE, examples = EX, counts_lost = L, inputs = CN), file.path(V, "b_results.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
cat("8b analysis DONE\n")
