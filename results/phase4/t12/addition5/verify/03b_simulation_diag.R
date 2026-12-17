# Addition 5 re-derivation: diagnostic variants of the simulation row (NOT in the plan; second analyst's caveat check).
# One seed (5150099), 20,000 replicates, per-replicate loop. Variants of the processing on the SAME simulated data:
#  A plan (below-20 filled with site median, all 400 samples)   B below-20 samples dropped
#  C below-20 filled with a random measured value               D as A but z-score in place of rank normal
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition5/verify")
f <- file.path(out, "ckpt_sim", "diag_seed_5150099.rds")
int <- function(v) qnorm((rank(v) - 0.375) / (length(v) + 0.25))
reg <- function(y, g) { s <- summary(lm(y ~ g))$coefficients; c(s[2, 1], s[2, 4]) }
pv <- function(lev, x, norm = "int") {
  v <- lev; v[v == 0] <- 0.001; v[v > 0.999] <- 0.999; y <- log(v / (1 - v))
  m <- lm(y ~ x); e <- resid(m); list(P = if (norm == "int") int(e) else as.numeric(scale(e)), b = coef(m)[2])
}
if (!file.exists(f)) {
  set.seed(5150099); R <- 20000; N <- 400; res <- matrix(NA_real_, R, 12)
  for (i in seq_len(R)) {
    g <- rbinom(N, 2, 0.25); tpm <- exp(0.25 * g + rnorm(N, 0, 0.5))
    depth <- rnbinom(N, size = 5, mu = 40 * tpm / median(tpm)); ed <- rbinom(N, depth, 0.0004)
    meas <- depth >= 20; lev <- round(ed / depth, 3); lev[!meas] <- NA
    if (sum(meas) < 60 || length(unique(lev[meas])) < 2 || sd(g) == 0) next
    x <- log2(tpm + 1); eq <- reg(int(tpm), g)
    la <- lev; la[!meas] <- median(lev[meas]); a <- pv(la, x)
    b <- pv(lev[meas], x[meas])
    lc <- lev; lc[!meas] <- sample(lev[meas], sum(!meas), replace = TRUE); cc <- pv(lc, x)
    d <- pv(la, x, "z")
    res[i, ] <- c(eq[1], reg(a$P, g), a$b, reg(b$P, g[meas]), b$b, reg(cc$P, g), reg(d$P, g), cor(a$P, int(tpm)))
    if (i %% 2000 == 0) { cat(format(Sys.time(), "%H:%M:%S"), "replicate", i, "\n"); flush.console() }
  }
  saveRDS(res, f)
}
res <- readRDS(f); res <- res[!is.na(res[, 1]), ]
colnames(res) <- c("eq_b", "A_b", "A_p", "A_ols", "B_b", "B_p", "B_ols", "C_b", "C_p", "D_b", "D_p", "A_r")
r <- as.data.frame(res)
row <- function(nm, b, p) data.frame(variant = nm, kept = nrow(r), sig = sum(p < 1e-5), yield = mean(p < 1e-5),
  opp_share_sig = sum(p < 1e-5 & sign(b) != sign(r$eq_b)) / sum(p < 1e-5), opp_share_all = mean(sign(b) != sign(r$eq_b)))
tab <- rbind(row("A plan (median fill, rank normal)", r$A_b, r$A_p), row("B below-20 samples dropped", r$B_b, r$B_p),
             row("C below-20 filled at random", r$C_b, r$C_p), row("D median fill, z-score", r$D_b, r$D_p))
print(tab, digits = 4)
cat("variant A: OLS slope of logit level on log2(TPM+1) positive:", mean(r$A_ols > 0), "\n")
cat("variant A: edQTL opposite when OLS slope > 0:", mean(sign(r$A_b[r$A_ols > 0]) != sign(r$eq_b[r$A_ols > 0])),
    "; when OLS slope < 0:", mean(sign(r$A_b[r$A_ols < 0]) != sign(r$eq_b[r$A_ols < 0])), "\n")
cat("variant A: r (processed vs rank-normal TPM) negative:", mean(r$A_r < 0), "; sign(r*eq_b)==sign(edQTL slope):",
    mean(sign(r$A_r * r$eq_b) == sign(r$A_b)), " median r", median(r$A_r), "\n")
cat("variant A: median edQTL slope / (r * eQTL slope):", median(r$A_b / (r$A_r * r$eq_b)), "\n")
write.table(tab, file.path(out, "sim_diag_variants.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
