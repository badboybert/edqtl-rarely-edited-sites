# Addition 8b, independent re-derivation (second analyst, R). Step 1: per-pair correlations, one checkpoint per tissue.
# Author: Bertrand Chin-Ming Tan
# Usage: Rscript b_values.R <project root> <dir with extracted matrices>
suppressMessages(library(data.table))
args <- commandArgs(TRUE); ROOT <- args[1]; MAT <- args[2]
T12 <- file.path(ROOT, "results/phase4/t12"); V <- file.path(T12, "addition8/verify"); CK <- file.path(V, "ckpt_b"); dir.create(CK, showWarnings = FALSE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
TIS <- c("Adipose-Subcutaneous", "Pancreas", "Heart-Atrial-Appendage", "Whole-Blood")
read_npy <- function(fp) {   # reader reused from addition4/verify/rederive.R (second analyst); dtype and byte order asserted from the header
  con <- file(fp, "rb"); on.exit(close(con))
  magic <- readBin(con, "raw", 6); stopifnot(identical(magic[2:6], charToRaw("NUMPY")))
  ver <- readBin(con, "integer", 2, size = 1)
  hl <- if (ver[1] == 1) readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little") else readBin(con, "integer", 1, size = 4, endian = "little")
  hdr <- rawToChar(readBin(con, "raw", hl))
  stopifnot(grepl("'descr': '<f4'", hdr, fixed = TRUE), grepl("'fortran_order': False", hdr, fixed = TRUE))
  n <- as.integer(sub(".*'shape': \\((\\d+),\\).*", "\\1", hdr))
  x <- readBin(con, "numeric", n, size = 4, endian = "little"); stopifnot(length(x) == n, length(readBin(con, "raw", 1)) == 0); x
}
PE <- fread(file.path(T12, "addition2/verify/pairs_entering.tsv"), sep = "\t", quote = "")
blint <- function(v) qnorm((rank(v, ties.method = "average") - 0.375) / (length(v) + 0.25))
qqn <- function(x) { n <- length(x); a <- if (n <= 10) 3 / 8 else 0.5; qnorm((rank(x, ties.method = "average") - a) / (n + 1 - 2 * a)) }
psd <- function(M) { m <- rowMeans(M); sqrt(rowMeans((M - m)^2)) }
# value matrix. floor: "set20" (plan), "none", "unmeasure"; roundk; zconst: zero samples get the site's median zero-sample depth
mkval <- function(X, D, floor = "set20", roundk = TRUE, zconst = FALSE, fill = TRUE) {
  meas <- !is.na(X); d <- D
  if (floor == "set20") d[meas & d < 20] <- 20
  if (floor == "unmeasure") meas <- meas & d >= 20
  if (zconst) for (i in seq_len(nrow(X))) { z <- which(meas[i, ] & X[i, ] == 0); if (length(z)) d[i, z] <- median(d[i, z]) }
  k <- X * d; if (roundk) k <- round(k)
  val <- (k + 0.5) / (d + 0.5); val[!meas] <- NA
  if (fill) { mn <- rowMeans(val, na.rm = TRUE); ix <- which(is.na(val), arr.ind = TRUE); val[ix] <- mn[ix[, 1]] }
  val
}
rowcor <- function(A, B) {   # row-wise Pearson; NA entries in A are left out pairwise
  ok <- !is.na(A) & !is.na(B); A[!ok] <- 0; B[!ok] <- 0; n <- rowSums(ok)
  ma <- rowSums(A) / n; mb <- rowSums(B) / n; Ac <- (A - ma) * ok; Bc <- (B - mb) * ok
  rowSums(Ac * Bc) / sqrt(rowSums(Ac^2) * rowSums(Bc^2))
}
for (t in TIS) {
  f <- file.path(CK, paste0(t, ".rds")); if (file.exists(f)) { say("skip", t); next }
  say("START", t)
  e <- PE[tissue == t]; od <- file.path(T12, "addition4/depth", t)
  sites <- readLines(file.path(od, "_sites.txt")); sites <- sites[sites != ""]; stopifnot(!anyDuplicated(sites))
  cnt <- list(tissue = t, entering_pairs_addition2_verify = nrow(e), depth_site_list = length(sites), entering_not_in_depth_list = length(setdiff(e$site, sites)),
              depth_list_not_entering = length(setdiff(sites, e$site)))
  e <- e[site %in% sites]; sidx <- match(e$site, sites)
  con <- gzfile(file.path(MAT, paste0(t, ".20cov.60samps.txt.gz")), "rt")
  cols <- strsplit(readLines(con, 1), "\t", fixed = TRUE)[[1]][-1]; stopifnot(!anyDuplicated(cols))
  sp <- tstrsplit(e$site, "_", fixed = TRUE); want <- paste0(sp[[1]], "_", as.integer(sp[[2]]) - 1L)
  X <- matrix(NA_real_, nrow(e), length(cols), dimnames = list(e$site, cols)); found <- 0L
  repeat { L <- readLines(con, 20000); if (!length(L)) break
    key <- sub("\t.*", "", L); hit <- which(key %in% want)
    for (i in hit) { v <- strsplit(L[i], "\t", fixed = TRUE)[[1]][-1]; stopifnot(length(v) == length(cols)); x <- suppressWarnings(as.numeric(v)); stopifnot(all(is.na(x) == (v == "NA"))); X[match(key[i], want), ] <- x; found <- found + 1L } }
  close(con); stopifnot(found == nrow(e))
  stopifnot(all(rowSums(!is.na(X)) == e$n_meas), all(rowSums(X == 0, na.rm = TRUE) == e$n_zero), ncol(X) == e$n_all[1])
  have <- cols[file.exists(file.path(od, paste0(cols, ".npy")))]
  D <- sapply(have, function(c) { d <- read_npy(file.path(od, paste0(c, ".npy"))); stopifnot(length(d) == length(sites), all(d >= 0)); d[sidx] })
  X <- X[, have, drop = FALSE]
  fp <- file.path(ROOT, "results/phase4", c("t9_measurement/downloads", "t11/A2_expression_adjustment/downloads"), sprintf("gene_tpm_2017-06-05_v8_%s.gct.gz", gsub("-", "_", tolower(t)))); fp <- fp[file.exists(fp)][1]
  g <- fread(fp, skip = 2, sep = "\t", header = TRUE); g <- g[!grepl("_PAR_Y", Name)]; g[, gid := sub("\\..*", "", Name)]; g <- g[gid %in% e$host]; stopifnot(!anyDuplicated(g$gid))
  ts <- have[have %in% names(g)]
  cnt <- c(cnt, list(matrix_samples = length(cols), samples_with_depth = length(have), samples_with_depth_and_tpm = length(ts), hosts_without_tpm_row = sum(!unique(e$host) %in% g$gid),
    pairs_host_without_tpm = sum(!e$host %in% g$gid), noninteger_depth_share = mean(D != round(D)), measured_cells = sum(!is.na(X)), measured_cells_d_lt20 = sum(!is.na(X) & D < 20),
    unmeasured_cells = sum(is.na(X)), unmeasured_cells_d_ge20 = sum(is.na(X) & D >= 20), zero_cells = sum(X == 0, na.rm = TRUE), zero_cells_d_gt2000 = sum(X == 0 & D > 2000, na.rm = TRUE),
    zero_cells_d_gt1000 = sum(X == 0 & D > 1000, na.rm = TRUE)))
  TPm <- as.matrix(g[, ..ts]); rownames(TPm) <- g$gid
  hasT <- e$host %in% g$gid
  TP <- matrix(NA_real_, nrow(e), length(ts)); TP[hasT, ] <- TPm[e$host[hasT], ]
  TN <- TP; for (i in which(hasT)) TN[i, ] <- blint(TP[i, ])
  tpm_const <- hasT & apply(TP, 1, function(x) length(unique(x)) < 2)
  ti <- match(ts, have)
  val <- mkval(X, D); sdv <- psd(val); const <- sdv == 0
  o <- data.table(tissue = t, site = e$site, host = e$host, lead = e$lead, block = e$block, ed_slope = e$ed_slope, eq_slope = e$eq_slope, median = e$median, zero_share = e$zero_share,
                  n_all = e$n_all, n_meas = e$n_meas, n_zero = e$n_zero, has_tpm = hasT, tpm_const = tpm_const, value_const = const, sd_value = sdv,
                  max_d_measured = apply(ifelse(is.na(X), NA, D), 1, max, na.rm = TRUE), n_meas_d_gt2000 = rowSums(!is.na(X) & D > 2000), n_meas_d_lt20 = rowSums(!is.na(X) & D < 20))
  o[, r_main := rowcor(val[, ti], TN)]
  # contributions of zero / non-zero / unmeasured samples to r_main, and correlations within groups
  Vt <- val[, ti]; Xt <- X[, ti]; Vc <- Vt - rowMeans(Vt); Tc <- TN - rowMeans(TN); den <- sqrt(rowSums(Vc^2) * rowSums(Tc^2)); P <- Vc * Tc
  o[, c_zero := rowSums(P * (!is.na(Xt) & Xt == 0)) / den]; o[, c_nonzero := rowSums(P * (!is.na(Xt) & Xt > 0)) / den]; o[, c_unmeasured := rowSums(P * is.na(Xt)) / den]
  Vz <- Vt; Vz[is.na(Xt) | Xt > 0] <- NA; o[, r_zero_samples_only := suppressWarnings(rowcor(Vz, TN))]
  Dt <- D[, ti]; Dm <- Dt; Dm[is.na(Xt)] <- NA; o[, r_depth_tpm_measured := suppressWarnings(rowcor(log(Dm + 0.5), TN))]
  # sensitivity variants
  o[, r_floor_none := rowcor(mkval(X, D, floor = "none")[, ti], TN)]
  o[, r_floor_unmeasure := rowcor(mkval(X, D, floor = "unmeasure")[, ti], TN)]
  o[, r_no_round := rowcor(mkval(X, D, roundk = FALSE)[, ti], TN)]
  o[, r_drop_unmeasured := suppressWarnings(rowcor(mkval(X, D, fill = FALSE)[, ti], TN))]
  o[, r_zero_const_depth := suppressWarnings(rowcor(mkval(X, D, zconst = TRUE)[, ti], TN))]
  # level-only value (no depth at all): (level + 0) with mean fill
  Lv <- X; mn <- rowMeans(Lv, na.rm = TRUE); ix <- which(is.na(Lv), arr.ind = TRUE); Lv[ix] <- mn[ix[, 1]]; o[, r_level_only := suppressWarnings(rowcor(Lv[, ti], TN))]
  # supplementary row 1: z-score per site across all matrix samples, then per-sample rank-based normal transform across the tissue's entering sites
  use <- !const
  Z <- (val[use, , drop = FALSE] - rowMeans(val[use, , drop = FALSE])) / sdv[use]
  Q <- apply(Z, 2, qqn); if (is.null(dim(Q))) Q <- matrix(Q, nrow = sum(use))
  r1 <- rep(NA_real_, nrow(e)); r1[use] <- rowcor(Q[, ti, drop = FALSE], TN[use, , drop = FALSE]); o[, r_supp1 := r1]
  # supplementary row 2: after row 1, residuals of least squares of the value on host TPM (raw), not normalized again
  Qt <- Q[, ti, drop = FALSE]; Tu <- TP[use, , drop = FALSE]; Tuc <- Tu - rowMeans(Tu); Qc <- Qt - rowMeans(Qt)
  R <- Qc - (rowSums(Qc * Tuc) / rowSums(Tuc^2)) * Tuc
  r2 <- rep(NA_real_, nrow(e)); r2[use] <- suppressWarnings(rowcor(R, TN[use, , drop = FALSE])); o[, r_supp2 := r2]
  r2b <- rep(NA_real_, nrow(e)); r2b[use] <- suppressWarnings(rowcor(R, log2(Tu + 1))); o[, r_supp2_vs_log2tpm := r2b]
  saveRDS(list(pairs = o, counts = cnt), f); say("DONE", t, "pairs", nrow(o), "samples", length(ts)); rm(X, D, TP, TN, val); gc()
}
say("ALL DONE")
