# Addition 5 re-derivation (second analyst, R). Step 1: processed value per pair, per tissue.
# Resumable: one checkpoint per tissue in verify/ckpt/. Usage: Rscript 01_processed.R <matrix_dir>
args <- commandArgs(trailingOnly = TRUE)
matdir <- args[1]
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition5/verify")
ck <- file.path(out, "ckpt"); dir.create(ck, showWarnings = FALSE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
tpmfile <- function(t) {
  nm <- paste0("gene_tpm_2017-06-05_v8_", tolower(gsub("-", "_", t)), ".gct.gz")
  p1 <- file.path(root, "results/phase4/t9_measurement/downloads", nm)
  p2 <- file.path(root, "results/phase4/t11/A2_expression_adjustment/downloads", nm)
  if (file.exists(p1)) p1 else if (file.exists(p2)) p2 else stop("no TPM file for ", t)
}
PE <- read.delim(file.path(root, "results/phase4/t12/addition2/verify/pairs_entering.tsv"),
                 stringsAsFactors = FALSE, quote = "")
stopifnot(!anyDuplicated(paste(PE$tissue, PE$site)))
tissues <- unique(PE$tissue); stopifnot(length(tissues) == 9)

int <- function(v) qnorm((rank(v, ties.method = "average") - 0.375) / (length(v) + 0.25))
zsc <- function(v) (v - mean(v)) / sd(v)
spear <- function(a, b) {
  if (length(a) < 10 || length(unique(a)) < 2 || length(unique(b)) < 2) return(NA_real_)
  cor(a, b, method = "spearman")
}
# processed value. lev: levels over the matched samples (NA = below 20 reads); fill computed by caller from all
# measured samples of the matrix row (after the zero step). Returns list(P, b, e)
process <- function(lev, x, zero, fillv, norm) {
  v <- lev
  if (zero == "clip") { v[!is.na(v) & v == 0] <- 0.001; v[!is.na(v) & v > 0.999] <- 0.999 }
  else v <- (v + 0.01) / 1.02
  v[is.na(v)] <- fillv
  y <- log(v / (1 - v))
  xc <- x - mean(x)
  b <- sum(xc * (y - mean(y))) / sum(xc^2)
  e <- (y - mean(y)) - b * xc
  if (sd(e) < 1e-12) return(list(P = rep(NA_real_, length(e)), b = b))
  list(P = if (norm == "int") int(e) else zsc(e), b = b)
}
zstep <- function(v, zero) {
  if (zero == "clip") { v[!is.na(v) & v == 0] <- 0.001; v[!is.na(v) & v > 0.999] <- 0.999; v } else (v + 0.01) / 1.02
}
combos <- expand.grid(zero = c("clip", "offset"), fill = c("median", "mean"), norm = c("int", "z"),
                      stringsAsFactors = FALSE)
combos$name <- paste(combos$zero, combos$fill, combos$norm, sep = "_")

for (t in tissues) {
  f <- file.path(ck, paste0(t, ".rds"))
  if (file.exists(f)) { say("skip (done)", t); next }
  say("START", t)
  d <- PE[PE$tissue == t, c("tissue", "site", "host", "lead", "ed_slope", "eq_slope", "block", "median",
                            "zero_share", "n_all", "n_meas", "n_zero")]
  mf <- file.path(matdir, paste0(t, ".20cov.60samps.txt.gz"))
  hdr <- strsplit(readLines(gzfile(mf), n = 1), "\t")[[1]]
  M <- read.delim(gzfile(mf), header = FALSE, skip = 1, stringsAsFactors = FALSE, quote = "",
                  na.strings = "NA", colClasses = c("character", rep("numeric", length(hdr) - 1)))
  stopifnot(ncol(M) == length(hdr), !anyDuplicated(M[[1]]))
  samp <- hdr[-1]
  mchr <- sub("_.*", "", M[[1]]); mpos <- as.numeric(sub(".*_", "", M[[1]]))
  mkey <- paste0(mchr, "_", format(mpos + 1, scientific = FALSE, trim = TRUE))
  mi <- match(d$site, mkey); stopifnot(!anyNA(mi))
  X <- as.matrix(M[mi, -1, drop = FALSE]); rm(M); colnames(X) <- samp
  # check the borrowed table against the raw matrix
  stopifnot(all(rowSums(!is.na(X)) == d$n_meas), all(rowSums(X == 0, na.rm = TRUE) == d$n_zero),
            all(abs(apply(X, 1, median, na.rm = TRUE) - d$median) < 1e-12), ncol(X) == d$n_all[1])
  say(t, "matrix ok; samples", length(samp), "pairs", nrow(d))
  tf <- tpmfile(t)
  th <- strsplit(readLines(gzfile(tf), n = 3)[3], "\t")[[1]]
  tp <- read.delim(gzfile(tf), header = FALSE, skip = 3, stringsAsFactors = FALSE, quote = "",
                   colClasses = c("NULL", "character", "NULL", rep("numeric", length(th) - 3)))
  tsamp <- th[-(1:3)]
  tp <- tp[!grepl("_PAR_Y", tp[[1]]), ]
  tg <- sub("\\..*", "", tp[[1]]); stopifnot(!anyDuplicated(tg), !anyDuplicated(tsamp))
  sidx <- match(samp, tsamp)
  hasT <- !is.na(sidx)
  say(t, "TPM samples", length(tsamp), "matrix samples without TPM", sum(!hasT))
  TP <- as.matrix(tp[match(unique(d$host), tg), -1, drop = FALSE]); rownames(TP) <- unique(d$host); rm(tp); gc()

  res <- vector("list", nrow(d)); diag <- vector("list", nrow(d))
  for (i in seq_len(nrow(d))) {
    if (i %% 500 == 0) say(t, "pair", i, "of", nrow(d))
    levfull <- X[i, ]
    tv <- TP[d$host[i], ][sidx]
    if (all(is.na(tv))) { next }
    lev <- levfull[hasT]; tv <- tv[hasT]
    x <- log2(tv + 1)
    if (sd(x) == 0) next
    Tn <- int(tv)
    isz <- !is.na(lev) & lev == 0; isna <- is.na(lev); isnz <- !is.na(lev) & lev > 0
    rr <- list()
    for (k in seq_len(nrow(combos))) {
      zs <- zstep(levfull, combos$zero[k])
      fillv <- if (combos$fill[k] == "median") median(zs, na.rm = TRUE) else mean(zs, na.rm = TRUE)
      pr <- process(lev, x, combos$zero[k], fillv, combos$norm[k])
      P <- pr$P
      ok <- !anyNA(P)
      rr[[k]] <- data.frame(combo = combos$name[k], b = pr$b,
        rho0 = if (ok) spear(P[isz], tv[isz]) else NA_real_,
        rhoNA = if (ok) spear(P[isna], tv[isna]) else NA_real_,
        r = if (ok) cor(P, Tn) else NA_real_, stringsAsFactors = FALSE)
      if (k == 1 && ok) {   # diagnostics, primary combination
        Pc <- P - mean(P); Tc <- Tn - mean(Tn); den <- sqrt(sum(Pc^2) * sum(Tc^2))
        sub_r <- function(m) if (sum(m) >= 10 && sd(P[m]) > 0 && sd(Tn[m]) > 0) cor(P[m], Tn[m]) else NA_real_
        # alternative: samples below 20 reads dropped altogether (processing on measured samples only)
        m <- !isna
        r_drop <- NA_real_; rho0_drop <- NA_real_; b_drop <- NA_real_
        if (sum(m) >= 10 && sd(x[m]) > 0) {
          pd <- process(lev[m], x[m], "clip", NA, "int")
          b_drop <- pd$b
          if (!anyNA(pd$P)) { r_drop <- cor(pd$P, int(tv[m])); rho0_drop <- spear(pd$P[isz[m]], tv[m][isz[m]]) }
        }
        # alternative: samples below 20 reads filled with random draws from the measured values (seeded)
        set.seed(1000 + i)
        lv2 <- lev; lv2[isna] <- sample(lev[!isna], sum(isna), replace = TRUE)
        pr2 <- process(lv2, x, "clip", NA, "int")
        r_rand <- if (!anyNA(pr2$P)) cor(pr2$P, Tn) else NA_real_
        # r against log2(TPM+1) after ranking (zero before ranking by construction), and Spearman
        diag[[i]] <- data.frame(tissue = t, site = d$site[i],
          n = length(lev), n0 = sum(isz), nNA = sum(isna), nnz = sum(isnz),
          n_tiny = sum(!is.na(lev) & lev > 0 & lev < 0.001),
          c_zero = sum(Pc[isz] * Tc[isz]) / den, c_na = sum(Pc[isna] * Tc[isna]) / den,
          c_nz = sum(Pc[isnz] * Tc[isnz]) / den,
          r_zero_only = sub_r(isz), r_na_only = sub_r(isna), r_nz_only = sub_r(isnz), r_meas_only = sub_r(!isna),
          r_drop = r_drop, rho0_drop = rho0_drop, b_drop = b_drop, r_rand = r_rand,
          r_log = cor(P, x), rs = cor(P, tv, method = "spearman"),
          tpm_ties0 = sum(duplicated(tv[isz])),
          rho_lev_tpm_meas = if (sum(!isna) >= 10 && sd(lev[!isna]) > 0) cor(lev[!isna], tv[!isna], method = "spearman") else NA_real_,
          mean_tpm_nz = if (any(isnz)) mean(x[isnz]) else NA_real_, mean_tpm_z = if (any(isz)) mean(x[isz]) else NA_real_,
          stringsAsFactors = FALSE)
      }
    }
    rr <- do.call(rbind, rr)
    rr$tissue <- t; rr$site <- d$site[i]; rr$n <- length(lev); rr$n0 <- sum(isz); rr$nNA <- sum(isna)
    res[[i]] <- rr
  }
  saveRDS(list(res = do.call(rbind, res), diag = do.call(rbind, diag),
               counts = list(tissue = t, pairs = nrow(d), no_tpm_samples = sum(!hasT),
                             pairs_processed = sum(!vapply(res, is.null, TRUE)))), f)
  say("DONE", t, "pairs processed", sum(!vapply(res, is.null, TRUE)), "of", nrow(d))
  rm(X, TP); gc()
}
say("ALL TISSUES DONE")
