# Addition 8c, independent re-derivation (second analyst, R). Written from addition8/PLAN.md only.
# Author: Bertrand Chin-Ming Tan
# Usage: Rscript c_sim.R <out dir>     Resumable: one checkpoint per (seed, variant) in <out dir>/ckpt_c/.
args <- commandArgs(TRUE); out <- args[1]
ck <- file.path(out, "ckpt_c"); dir.create(ck, showWarnings = FALSE, recursive = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
SEEDS <- 77120801:77120810          # second analyst's own ten seeds
LEVELS <- c(0, 0.0004, 0.002, 0.005, 0.02, 0.10, 0.30)
N <- 400
psd <- function(M) { m <- rowMeans(M); sqrt(rowMeans((M - m)^2)) }      # population SD, as numpy.std / preprocessing.scale
qqn <- function(x) { n <- length(x); a <- if (n <= 10) 3 / 8 else 0.5; qnorm((rank(x, ties.method = "average") - a) / (n + 1 - 2 * a)) }
rowreg <- function(Y, G) {   # per-row simple regression of Y on G: slope, P (t, n-2 df)
  n <- ncol(Y); Yc <- Y - rowMeans(Y); Gc <- G - rowMeans(G)
  sxy <- rowSums(Yc * Gc); sxx <- rowSums(Gc^2); syy <- rowSums(Yc^2)
  b <- sxy / sxx; r <- sxy / sqrt(sxx * syy); t <- r * sqrt((n - 2) / (1 - r^2))
  list(b = b, p = 2 * pt(-abs(t), n - 2), r = r)
}
# variant: list(name, counts per level (sum = number of sites), sdfilter, across (TRUE = per-sample step), miss40)
sim <- function(seed, v) {
  f <- file.path(ck, sprintf("%s_%d.rds", v$name, seed))
  if (file.exists(f)) return(readRDS(f))
  set.seed(seed)
  lev <- rep(LEVELS, v$counts); S <- length(lev)
  G <- matrix(rbinom(S * N, 2, 0.25), S, N)
  logT <- 0.25 * G + matrix(rnorm(S * N, 0, 0.5), S, N); TPM <- exp(logT)
  medT <- apply(TPM, 1, median)                                  # CHOICE: the gene's sample median TPM
  D <- matrix(rnbinom(S * N, size = 5, mu = as.vector((if (is.null(v$dmean)) 40 else v$dmean) * TPM / medT)), S, N)
  K <- matrix(rbinom(S * N, as.vector(D), rep(lev, N)), S, N)
  meas <- D >= 20
  nmeas <- rowSums(meas)
  drop60 <- nmeas < 60
  drop40 <- (N - nmeas) > 0.4 * N
  val <- (K + 0.5) / (D + 0.5); val[!meas] <- NA
  mn <- rowMeans(val, na.rm = TRUE)
  zshare <- rowSums(K == 0 & meas) / pmax(nmeas, 1)
  allzero <- rowSums(K > 0 & meas) == 0
  fill <- val; ix <- which(is.na(fill), arr.ind = TRUE); fill[ix] <- mn[ix[, 1]]
  sdv <- psd(fill)
  dropsd <- sdv < 0.005
  keep <- !drop60 & (if (v$miss40) !drop40 else TRUE) & (if (v$sdfilter) !dropsd else sdv > 0)
  Z <- (fill[keep, , drop = FALSE] - rowMeans(fill[keep, , drop = FALSE])) / sdv[keep]
  Q <- if (v$across) apply(Z, 2, qqn) else Z
  Gk <- G[keep, , drop = FALSE]; Tk <- TPM[keep, , drop = FALSE]
  # eQTL: rank-based inverse normal TPM (Blom offset 0.375; CHOICE) on genotype
  Ti <- t(apply(Tk, 1, function(x) qnorm((rank(x) - 0.375) / (length(x) + 0.25))))
  eq <- rowreg(Ti, Gk)
  A <- rowreg(Q, Gk)
  # run B: residuals of least squares of the value on TPM (raw TPM), per site, not normalized again
  Tc <- Tk - rowMeans(Tk); Qc <- Q - rowMeans(Q)
  R <- Qc - (rowSums(Qc * Tc) / rowSums(Tc^2)) * Tc
  B <- rowreg(R, Gk)
  # correlation of the value with expression (diagnostic)
  rQT <- rowSums(Qc * (Ti - rowMeans(Ti))) / sqrt(rowSums(Qc^2) * rowSums((Ti - rowMeans(Ti))^2))
  res <- list(site = data.frame(seed = seed, level = lev, nmeas = nmeas, drop60 = drop60, drop40 = drop40, dropsd = dropsd, keep = keep,
                                zshare = zshare, allzero = allzero, sd = sdv),
              kept = data.frame(seed = seed, level = lev[keep], eq_b = eq$b, eq_p = eq$p, A_b = A$b, A_p = A$p, B_b = B$b, B_p = B$p,
                                rQT = rQT, allzero = allzero[keep]))
  saveRDS(res, f); res
}
V_MAIN <- list(name = "main", counts = rep(1000, 7), sdfilter = TRUE, across = TRUE, miss40 = TRUE)
VARS <- list(
  V_MAIN,
  list(name = "mix_mostly_edited", counts = c(200, 300, 500, 1000, 1500, 2000, 1500), sdfilter = TRUE, across = TRUE, miss40 = TRUE),
  list(name = "mix_mostly_rare", counts = c(2500, 2000, 1000, 500, 400, 300, 300), sdfilter = TRUE, across = TRUE, miss40 = TRUE),
  list(name = "no_sd_filter", counts = rep(1000, 7), sdfilter = FALSE, across = TRUE, miss40 = TRUE),
  list(name = "no_across_site_step", counts = rep(1000, 7), sdfilter = TRUE, across = FALSE, miss40 = TRUE),
  list(name = "no_40pct_filter", counts = rep(1000, 7), sdfilter = TRUE, across = TRUE, miss40 = FALSE),
  list(name = "depth_mean_100", counts = rep(1000, 7), sdfilter = TRUE, across = TRUE, miss40 = TRUE, dmean = 100),
  list(name = "depth_mean_100_no_sd_filter", counts = rep(1000, 7), sdfilter = FALSE, across = TRUE, miss40 = TRUE, dmean = 100),
  list(name = "depth_mean_25", counts = rep(1000, 7), sdfilter = TRUE, across = TRUE, miss40 = TRUE, dmean = 25))
summ <- function(k, run) {   # per level: kept, significant, opposite among significant
  b <- k[[paste0(run, "_b")]]; p <- k[[paste0(run, "_p")]]
  do.call(rbind, lapply(LEVELS, function(L) { m <- k$level == L; sg <- m & p < 1e-5 & b != 0 & k$eq_b != 0
    data.frame(run = run, level = L, kept = sum(m), sig = sum(sg), opp = sum(sg & sign(b) != sign(k$eq_b)),
               sig_allzero = sum(sg & k$allzero), opp_allzero = sum(sg & k$allzero & sign(b) != sign(k$eq_b))) }))
}
ALL <- list(); SITE <- list()
for (v in VARS) {
  seeds <- if (v$name == "main") SEEDS else if (v$name %in% c("no_sd_filter", "no_across_site_step")) SEEDS[1:3] else SEEDS[1]
  for (s in seeds) {
    r <- sim(s, v); say("done", v$name, s, "kept", nrow(r$kept))
    x <- rbind(summ(r$kept, "A"), summ(r$kept, "B")); x$variant <- v$name; x$seed <- s
    ALL[[length(ALL) + 1]] <- x
    st <- r$site
    y <- do.call(rbind, lapply(LEVELS, function(L) { m <- st$level == L
      data.frame(variant = v$name, seed = s, level = L, sites = sum(m), drop_lt60 = sum(st$drop60[m]), drop_gt40pct_unmeasured = sum(st$drop40[m] & !st$drop60[m]),
                 drop_sd = sum(st$dropsd[m] & !st$drop60[m] & !st$drop40[m]), kept = sum(st$keep[m]), mean_zero_share = mean(st$zshare[m]),
                 median_zero_share = median(st$zshare[m]), allzero_sites = sum(st$allzero[m]), allzero_kept = sum(st$allzero[m] & st$keep[m]),
                 median_sd = median(st$sd[m]), mean_unmeasured = mean(1 - st$nmeas[m] / N),
                 median_rQT_kept = median(r$kept$rQT[r$kept$level == L]), share_eqtl_p1e5 = mean(r$kept$eq_p[r$kept$level == L] < 1e-5)) }))
    SITE[[length(SITE) + 1]] <- y
  }
}
ALL <- do.call(rbind, ALL); SITE <- do.call(rbind, SITE)
write.table(ALL, file.path(out, "c_per_seed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(SITE, file.path(out, "c_filters_per_seed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pool <- aggregate(cbind(kept, sig, opp, sig_allzero, opp_allzero) ~ variant + run + level, ALL, sum)
rng <- aggregate(cbind(sig_share = sig / kept, opp_share = ifelse(sig > 0, opp / sig, NA)) ~ variant + run + level, ALL, function(z) paste0(sprintf("%.4f", min(z, na.rm = TRUE)), "-", sprintf("%.4f", max(z, na.rm = TRUE))), na.action = na.pass)
pool <- merge(pool, rng, by = c("variant", "run", "level"), suffixes = c("", "_range"))
pool$sig_share_pooled <- pool$sig / pool$kept; pool$opp_share_pooled <- pool$opp / pool$sig
pool <- pool[order(pool$variant, pool$run, pool$level), ]
write.table(pool, file.path(out, "c_pooled.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
fp <- aggregate(cbind(sites, drop_lt60, drop_gt40pct_unmeasured, drop_sd, kept, allzero_sites, allzero_kept) ~ variant + level, SITE, sum)
fm <- aggregate(cbind(mean_zero_share, median_zero_share, median_sd, mean_unmeasured, median_rQT_kept, share_eqtl_p1e5) ~ variant + level, SITE, mean)
fp <- merge(fp, fm); fp <- fp[order(fp$variant, fp$level), ]
write.table(fp, file.path(out, "c_filters_pooled.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
lab <- function(run) { p <- pool[pool$variant == "main" & pool$run == run, ]; g <- function(L) p[abs(p$level - L) < 1e-12, ]
  fail <- character(0)
  for (L in c(0, 0.0004)) { z <- g(L); if (z$sig < 100) fail <- c(fail, sprintf("level %g: only %d significant", L, z$sig)) else if (z$opp / z$sig < 0.85) fail <- c(fail, sprintf("level %g: opposite %.3f < 0.85", L, z$opp / z$sig)) }
  z <- g(0.30); ok30 <- (z$sig > 0 && z$opp / z$sig < 0.60) || (z$sig < 100 && z$sig / z$kept < 0.001)
  if (!ok30) fail <- c(fail, sprintf("level 0.30: %d significant of %d kept, opposite %d", z$sig, z$kept, z$opp))
  if (length(fail)) paste("NOT REPRODUCED:", paste(fail, collapse = "; ")) else "REPRODUCED" }
L <- c(paste("run A:", lab("A")), paste("run B:", lab("B")))
writeLines(L, file.path(out, "c_label.txt")); say(L)
print(pool, row.names = FALSE, digits = 4); print(fp, row.names = FALSE, digits = 4)
say("8c DONE")
