# Addition 5 re-derivation: simulation row (plan section 5.4), written from the plan text.
# Seeds chosen by the second analyst: 5150001 .. 5150010. 20,000 replicates each. Checkpoint per seed.
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition5/verify")
ck <- file.path(out, "ckpt_sim"); dir.create(ck, showWarnings = FALSE)
suppressMessages(library(matrixStats))
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
seeds <- 5150000 + 1:10
N <- 400; R <- 20000; CH <- 2000; LEVEL <- 0.0004
rint <- function(M) qnorm((rowRanks(M, ties.method = "average") - 0.375) / (ncol(M) + 0.25))
rreg <- function(Y, G) {   # row-wise simple regression of Y on G: slope and two-sided P
  n <- ncol(Y); Gc <- G - rowMeans(G); Yc <- Y - rowMeans(Y)
  sxx <- rowSums(Gc^2); b <- rowSums(Gc * Yc) / sxx
  rss <- rowSums((Yc - b * Gc)^2); se <- sqrt(rss / (n - 2) / sxx)
  list(b = b, p = 2 * pt(-abs(b / se), n - 2))
}
for (s in seeds) {
  f <- file.path(ck, paste0("seed_", s, ".rds"))
  if (file.exists(f)) { say("skip seed", s); next }
  set.seed(s); acc <- list()
  for (c0 in seq_len(R / CH)) {
    G <- matrix(rbinom(CH * N, 2, 0.25), CH, N)
    tpm <- exp(0.25 * G + matrix(rnorm(CH * N, 0, 0.5), CH, N))          # log TPM = 0.25 g + noise (natural log)
    mu <- 40 * tpm / rowMedians(tpm)
    depth <- matrix(rnbinom(CH * N, size = 5, mu = mu), CH, N)
    edited <- matrix(rbinom(CH * N, depth, LEVEL), CH, N)
    meas <- depth >= 20
    lev <- round(edited / depth, 3); lev[!meas] <- NA
    nmeas <- rowSums(meas)
    vary <- rowMaxs(lev, na.rm = TRUE) > rowMins(lev, na.rm = TRUE)
    keep <- nmeas >= 60 & vary & rowSds(G) > 0
    zshare <- rowSums(lev == 0, na.rm = TRUE) / nmeas
    v <- lev; v[!is.na(v) & v == 0] <- 0.001; v[!is.na(v) & v > 0.999] <- 0.999
    med <- rowMedians(v, na.rm = TRUE)
    na <- is.na(v); v[na] <- med[row(v)[na]]
    y <- log(v / (1 - v))
    x <- log2(tpm + 1)
    xc <- x - rowMeans(x); yc <- y - rowMeans(y)
    e <- yc - (rowSums(xc * yc) / rowSums(xc^2)) * xc
    P <- rint(e)
    ed <- rreg(P, G); eq <- rreg(rint(tpm), G)
    acc[[c0]] <- data.frame(keep = keep, zshare = zshare, ed_b = ed$b, ed_p = ed$p, eq_b = eq$b, eq_p = eq$p,
                            n_nz = rowSums(lev > 0, na.rm = TRUE), nmeas = nmeas)
    say("seed", s, "chunk", c0, "of", R / CH)
  }
  saveRDS(do.call(rbind, acc), f)
}
rows <- lapply(seeds, function(s) {
  a <- readRDS(file.path(ck, paste0("seed_", s, ".rds"))); k <- a[a$keep, ]
  sig <- k$ed_p < 1e-5; opp <- sign(k$ed_b) != sign(k$eq_b)
  data.frame(seed = s, replicates = nrow(a), kept = nrow(k), sig = sum(sig), yield = mean(sig),
             opposite = sum(sig & opp), opp_share = sum(sig & opp) / sum(sig),
             too_few = sum(sig) < 100, opp_share_all_kept = mean(opp),
             mean_zero_share = mean(k$zshare), mean_n_nonzero = mean(k$n_nz), mean_measured = mean(k$nmeas),
             eq_sig_share = mean(k$eq_p < 1e-5), eq_pos_share = mean(k$eq_b > 0))
})
tab <- do.call(rbind, rows)
write.table(tab, file.path(out, "sim_row_by_seed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab, digits = 4)
cat("POOLED kept", sum(tab$kept), "sig", sum(tab$sig), "opposite", sum(tab$opposite),
    "yield", sum(tab$sig) / sum(tab$kept), "opp share", sum(tab$opposite) / sum(tab$sig), "\n")
cat("yield mean/min/max", mean(tab$yield), min(tab$yield), max(tab$yield), "\n")
cat("opp share mean/min/max", mean(tab$opp_share), min(tab$opp_share), max(tab$opp_share), "\n")
cat("mean zero share", mean(tab$mean_zero_share), "\n")
