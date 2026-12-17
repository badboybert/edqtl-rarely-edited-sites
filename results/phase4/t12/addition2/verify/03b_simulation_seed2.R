# Addition 2 (c): simulation, written independently from PLAN.md section 5 (second analyst). Own seed.
# Resumable: one checkpoint per (variant, true editing) in verify/ckpt_sim/.
suppressPackageStartupMessages(library(matrixStats))
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition2/verify")
ck <- file.path(out, "ckpt_sim_seed2"); dir.create(ck, showWarnings = FALSE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
SEED <- 90417733L; NREP <- 20000L; CH <- 2000L; N <- 400L

rint <- function(M) qnorm((rowRanks(M, ties.method = "average") - 0.375) / (ncol(M) + 0.25))
rz <- function(M) (M - rowMeans(M)) / rowSds(M)
rresid <- function(Y, X) { xc <- X - rowMeans(X); yc <- Y - rowMeans(Y); yc - xc * (rowSums(xc * yc) / rowSums(xc^2)) }
rassoc <- function(Y, G, df) { gc <- G - rowMeans(G); yc <- Y - rowMeans(Y)
  r <- rowSums(gc * yc) / sqrt(rowSums(gc^2) * rowSums(yc^2)); b <- rowSums(gc * yc) / rowSums(gc^2)
  list(b = b, p = 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df)) }
logit <- function(p) log(p / (1 - p))
fill <- function(A, how) { v <- if (how == "mean") rowMeans(A, na.rm = TRUE) else rowMedians(A, na.rm = TRUE)
  i <- which(is.na(A), arr.ind = TRUE); A[i] <- v[i[, 1]]; A }

zopts <- c("clip0.001", "offset", "depthdep"); iopts <- c("mean", "median"); nopts <- c("zscore", "rankINT")
cells <- expand.grid(zero = zopts, impute = iopts, norm = nopts, stringsAsFactors = FALSE)

# variant = list(base, med, order, zonly, adj)
#  base : base of "log TPM" (e, 2, 10)
#  med  : "sample" (median TPM of the 400 simulated samples) or "theory" (median of the null-genotype distribution = 1)
#  order: "primary" = impute raw ratio, then zero rule (depth-dependent: rule on measured samples, then impute the adjusted value)
#         "alt"     = clip: rule first then impute; depth-dependent: impute raw ratio, rule with the sample's own (<20) depth
#  zonly: TRUE = offset / depth-dependent rule applied only to ratios of exactly 0 (other ratios untouched)
#  adj  : how host TPM is regressed out: "tpm" (raw), "log", "int", "none", "covar" (TPM as covariate in the genotype model)
variants <- list(
  P0_primary        = list(base = exp(1), med = "sample", order = "primary", zonly = FALSE, adj = "tpm"),
  S1_adj_logTPM     = list(base = exp(1), med = "sample", order = "primary", zonly = FALSE, adj = "log"),
  S2_adj_intTPM     = list(base = exp(1), med = "sample", order = "primary", zonly = FALSE, adj = "int"),
  S3_no_adjust      = list(base = exp(1), med = "sample", order = "primary", zonly = FALSE, adj = "none"),
  S4_order_alt      = list(base = exp(1), med = "sample", order = "alt",     zonly = FALSE, adj = "tpm"),
  S5_zero_only      = list(base = exp(1), med = "sample", order = "primary", zonly = TRUE,  adj = "tpm"),
  S6_log2           = list(base = 2,      med = "sample", order = "primary", zonly = FALSE, adj = "tpm"),
  S7_log10          = list(base = 10,     med = "sample", order = "primary", zonly = FALSE, adj = "tpm"),
  S8_theory_median  = list(base = exp(1), med = "theory", order = "primary", zonly = FALSE, adj = "tpm"),
  S9_tpm_covariate  = list(base = exp(1), med = "sample", order = "primary", zonly = FALSE, adj = "covar"),
  S10_alt_logadj    = list(base = exp(1), med = "sample", order = "alt",     zonly = FALSE, adj = "log"),
  S11_zonly_logadj  = list(base = exp(1), med = "sample", order = "primary", zonly = TRUE,  adj = "log"))

run <- function(vn, v, pe) {
  f <- file.path(ck, sprintf("%s_p%s.rds", vn, pe)); if (file.exists(f)) return(readRDS(f))
  set.seed(SEED)
  acc <- matrix(0, nrow(cells), 6, dimnames = list(NULL, c("kept", "sig", "sig_opp", "opp", "sig_same", "zero_slope")))
  desc <- c(sim = 0, kept = 0, meas = 0, zero = 0, medzero = 0, eq_sig = 0, eq_pos = 0)
  for (c0 in seq(1, NREP, by = CH)) {
    R <- CH
    G <- matrix(rbinom(R * N, 2, 0.25), R, N)
    lt <- 0.25 * G + matrix(rnorm(R * N, 0, 0.5), R, N)
    TPM <- v$base^lt
    med <- if (v$med == "sample") rowMedians(TPM) else rep(1, R)
    D <- matrix(rnbinom(R * N, size = 5, mu = 40 * TPM / med), R, N)
    K <- matrix(rbinom(R * N, D, pe), R, N)
    meas <- D >= 20
    ratio <- round(K / D, 3); ratio[!meas] <- NA
    nm <- rowSums(meas)
    keep <- nm >= 60 & (rowMaxs(ratio, na.rm = TRUE) > rowMins(ratio, na.rm = TRUE))
    keep[is.na(keep)] <- FALSE
    desc <- desc + c(R, sum(keep), sum(nm[keep]) / N, sum(rowMeans(ratio == 0, na.rm = TRUE)[keep]),
                     sum(rowMedians(ratio, na.rm = TRUE)[keep] == 0), 0, 0)
    G <- G[keep, , drop = FALSE]; TPM <- TPM[keep, , drop = FALSE]; D <- D[keep, , drop = FALSE]
    K <- K[keep, , drop = FALSE]; ratio <- ratio[keep, , drop = FALSE]; meas <- meas[keep, , drop = FALSE]
    eq <- rassoc(rint(TPM), G, N - 2)
    desc["eq_sig"] <- desc["eq_sig"] + sum(eq$p < 1e-5); desc["eq_pos"] <- desc["eq_pos"] + sum(eq$b > 0)
    cov <- switch(v$adj, tpm = TPM, log = log(TPM), int = rint(TPM), none = NULL, covar = TPM)
    for (ci in seq_len(nrow(cells))) {
      z <- cells$zero[ci]; im <- cells$impute[ci]
      if (z == "clip0.001") {
        A <- if (v$order == "primary") pmax(fill(ratio, im), 0.001) else fill(pmax(ratio, 0.001), im)
        A <- pmin(A, 0.999)
      } else if (z == "offset") {
        A <- fill(ratio, im)
        A <- if (v$zonly) ifelse(A == 0, 0.01 / 1.02, pmin(A, 0.999)) else (A + 0.01) / 1.02
      } else {
        if (v$order == "primary") {
          B <- (K + 0.5) / (D + 1)
          if (v$zonly) B <- ifelse(K == 0, B, pmin(K / D, 0.999))
          B[!meas] <- NA; A <- fill(B, im)
        } else {
          Rf <- fill(ratio, im); Kf <- K; Kf[!meas] <- (Rf * D)[!meas]
          A <- (Kf + 0.5) / (D + 1)
        }
      }
      Y <- logit(A)
      if (v$adj == "covar") {
        as <- rassoc(rresid(if (cells$norm[ci] == "zscore") rz(Y) else rint(Y), cov), rresid(G, cov), N - 3)
      } else {
        if (!is.null(cov)) Y <- rresid(Y, cov)
        Y <- if (cells$norm[ci] == "zscore") rz(Y) else rint(Y)
        as <- rassoc(Y, G, N - 2)
      }
      ok <- is.finite(as$p) & is.finite(as$b)
      opp <- sign(as$b) * sign(eq$b) < 0; same <- sign(as$b) * sign(eq$b) > 0; sg <- ok & as$p < 1e-5
      acc[ci, ] <- acc[ci, ] + c(sum(ok), sum(sg), sum(sg & opp), sum(ok & opp), sum(sg & same), sum(ok & !opp & !same))
    }
  }
  res <- list(cells = cbind(cells, as.data.frame(acc)), desc = desc, variant = vn, pe = pe)
  saveRDS(res, f); res
}

allres <- list()
for (pe in c(0.005)) for (vn in c("P0_primary","S7_log10")) {
  r <- run(vn, variants[[vn]], pe)
  d <- r$cells
  d$variant <- vn; d$true_editing <- pe
  d$share_sig <- d$sig / d$kept; d$opp_share_sig <- ifelse(d$sig > 0, d$sig_opp / d$sig, NA); d$opp_share_all <- d$opp / d$kept
  d$status <- ifelse(d$sig < 100, "too few", ifelse(d$opp_share_sig >= 0.85, "REPRODUCED", "not reproduced"))
  d$sim <- r$desc["sim"]; d$mean_measured_frac <- r$desc["meas"] / r$desc["kept"]; d$mean_zero_share <- r$desc["zero"] / r$desc["kept"]
  d$share_median_zero <- r$desc["medzero"] / r$desc["kept"]; d$eqtl_sig_share <- r$desc["eq_sig"] / r$desc["kept"]; d$eqtl_pos_share <- r$desc["eq_pos"] / r$desc["kept"]
  allres[[paste(vn, pe)]] <- d
  say(vn, "p =", pe, "kept", d$kept[1], "| cells reproduced:", sum(d$status == "REPRODUCED"), "too few:", sum(d$status == "too few"),
      "| sig range", min(d$sig), max(d$sig))
}
A <- do.call(rbind, allres)
write.table(A, file.path(out, "sim_cells_seed2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("SIM DONE")
