# Addition 2 re-derivation (second analyst, R). Step 1: per-tissue extraction from raw files.
# Resumable: one checkpoint per tissue in verify/ckpt/. Usage: Rscript 01_extract.R <matrix_dir>
args <- commandArgs(trailingOnly = TRUE)
matdir <- args[1]
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition2/verify")
ck <- file.path(out, "ckpt"); dir.create(ck, showWarnings = FALSE)
tissues <- c("Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial",
             "Heart-Atrial-Appendage", "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood")
tpmfile <- function(t) {
  nm <- paste0("gene_tpm_2017-06-05_v8_", tolower(gsub("-", "_", t)), ".gct.gz")
  p1 <- file.path(root, "results/phase4/t9_measurement/downloads", nm)
  p2 <- file.path(root, "results/phase4/t11/A2_expression_adjustment/downloads", nm)
  if (file.exists(p1)) p1 else if (file.exists(p2)) p2 else stop("no TPM file for ", t)
}
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }

host <- read.delim(file.path(root, "results/phase4/t12/strand_step/site_host_v3_t12.tsv"),
                   stringsAsFactors = FALSE, quote = "", na.strings = character(0))
stopifnot(!anyDuplicated(host$editing_site))
say("host table rows", nrow(host))

for (t in tissues) {
  f <- file.path(ck, paste0(t, ".rds"))
  if (file.exists(f)) { say("skip (done)", t); next }
  say("START", t)
  cnt <- list(tissue = t)
  # significant sites
  sg <- read.delim(gzfile(file.path(root, "data/edqtl/extracted", paste0(t, ".signif_variant_site_pairs.txt.gz"))),
                   colClasses = c("NULL", "character", rep("NULL", 10)), quote = "")
  sig <- unique(sg[[1]]); rm(sg)
  cnt$sig_sites <- length(sig)
  ed <- read.delim(gzfile(file.path(root, "data/edqtl/extracted", paste0(t, ".edsite.txt.gz"))),
                   stringsAsFactors = FALSE, quote = "")
  stopifnot(!anyDuplicated(ed$gene_id))
  cnt$sig_not_in_edsite <- sum(!sig %in% ed$gene_id)
  d <- ed[ed$gene_id %in% sig, c("gene_id", "variant_id", "tss_distance", "slope", "pval_nominal")]
  names(d) <- c("site", "lead", "dist", "ed_slope", "ed_p")
  cnt$sig_in_edsite <- nrow(d)
  h <- host[match(d$site, host$editing_site), ]
  cnt$not_in_host_table <- sum(is.na(h$editing_site))
  cnt$status_tab <- table(h$host_status_v3, useNA = "ifany")
  d$host <- h$host_v3_gene_id_versionless; d$region <- h$site_location; d$detail <- h$site_location_detail
  d <- d[!is.na(h$host_status_v3) & h$host_status_v3 == "host", ]
  cnt$with_host <- nrow(d)
  say(t, "sig sites", cnt$sig_sites, "with strand-aware host", cnt$with_host)
  # matrix
  mf <- file.path(matdir, paste0(t, ".20cov.60samps.txt.gz"))
  hdr <- strsplit(readLines(gzfile(mf), n = 1), "\t")[[1]]
  M <- read.delim(gzfile(mf), header = FALSE, skip = 1, stringsAsFactors = FALSE, quote = "",
                  na.strings = "NA", colClasses = c("character", rep("numeric", length(hdr) - 1)))
  stopifnot(ncol(M) == length(hdr), hdr[1] == "site", !anyDuplicated(M[[1]]))
  samp <- hdr[-1]
  mchr <- sub("_.*", "", M[[1]]); mpos <- as.numeric(sub(".*_", "", M[[1]]))
  mkey <- paste0(mchr, "_", format(mpos + 1, scientific = FALSE, trim = TRUE))
  mi <- match(d$site, mkey)
  cnt$no_matrix_row <- sum(is.na(mi))
  d <- d[!is.na(mi), ]; mi <- mi[!is.na(mi)]
  cnt$with_matrix <- nrow(d); cnt$n_samples <- length(samp)
  X <- as.matrix(M[mi, -1, drop = FALSE]); rm(M); colnames(X) <- samp
  d$n_all <- ncol(X); d$n_meas <- rowSums(!is.na(X)); d$n_zero <- rowSums(X == 0, na.rm = TRUE)
  d$median <- apply(X, 1, median, na.rm = TRUE)
  d$zero_share <- d$n_zero / d$n_meas; d$miss <- (d$n_all - d$n_meas) / d$n_all
  say(t, "matrix samples", length(samp), "pairs with matrix row", nrow(d))
  # eQTL
  eq <- read.delim(gzfile(file.path(root, "data/eqtl_sqtl/GTEx_Analysis_v8_eQTL",
                                    paste0(gsub("-", "_", t), ".v8.signif_variant_gene_pairs.txt.gz"))),
                   colClasses = c("character", "character", rep("NULL", 5), "numeric", rep("NULL", 4)), quote = "")
  cnt$eqtl_rows <- nrow(eq)
  eq <- eq[eq$variant_id %in% d$lead & !grepl("_PAR_Y", eq$gene_id), ]
  ekey <- paste(eq$variant_id, sub("\\..*", "", eq$gene_id))
  stopifnot(!anyDuplicated(ekey))
  ei <- match(paste(d$lead, d$host), ekey)
  cnt$lead_any_eqtl <- sum(d$lead %in% eq$variant_id)
  cnt$lead_not_host_eqtl <- sum(is.na(ei))
  d$eq_slope <- eq$slope[ei]
  keep <- !is.na(ei); d <- d[keep, ]; X <- X[keep, , drop = FALSE]
  cnt$entering <- nrow(d)
  say(t, "eQTL rows", cnt$eqtl_rows, "ENTERING pairs", nrow(d))
  # TPM and (b) correlation
  tf <- tpmfile(t)
  th <- strsplit(readLines(gzfile(tf), n = 3)[3], "\t")[[1]]
  tp <- read.delim(gzfile(tf), header = FALSE, skip = 3, stringsAsFactors = FALSE, quote = "",
                   colClasses = c("NULL", "character", "NULL", rep("numeric", length(th) - 3)))
  tsamp <- th[-(1:3)]
  tp <- tp[!grepl("_PAR_Y", tp[[1]]), ]
  tg <- sub("\\..*", "", tp[[1]]); stopifnot(!anyDuplicated(tg))
  cnt$tpm_samples <- length(tsamp); cnt$matrix_samples_without_tpm <- sum(!samp %in% tsamp)
  cnt$host_without_tpm_row <- sum(!unique(d$host) %in% tg)
  sidx <- match(samp, tsamp)
  d$n_nz <- NA_integer_; d$n_nz_tpm <- NA_integer_; d$rho <- NA_real_; d$rho_all <- NA_real_; d$tpm_median <- NA_real_
  for (i in seq_len(nrow(d))) {
    gi <- match(d$host[i], tg); if (is.na(gi)) next
    tv <- as.numeric(tp[gi, -1])[sidx]
    r <- X[i, ]
    d$tpm_median[i] <- median(tv[!is.na(r)], na.rm = TRUE)
    nz <- !is.na(r) & r > 0
    d$n_nz[i] <- sum(nz)
    ok <- nz & !is.na(tv)
    d$n_nz_tpm[i] <- sum(ok)
    if (sum(ok) >= 3) d$rho[i] <- suppressWarnings(cor(r[ok], tv[ok], method = "spearman"))
    ok2 <- !is.na(r) & !is.na(tv)   # all measured samples (zeros included), descriptive only
    if (sum(ok2) >= 3) d$rho_all[i] <- suppressWarnings(cor(r[ok2], tv[ok2], method = "spearman"))
  }
  d$tissue <- t
  saveRDS(list(pairs = d, counts = cnt), f)
  say("DONE", t, "entering", nrow(d), "median-zero", sum(d$median == 0), "above", sum(d$median > 0))
  rm(X, tp, eq, ed); gc()
}
say("ALL TISSUES DONE")
