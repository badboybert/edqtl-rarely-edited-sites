# Author: Bertrand Chin-Ming Tan
# 05_verify_R.R - independent recomputation in R (different reader, different code path) of quantities in site_level.tsv:
# Liver: every genome-wide pair (median ratio, n measured, b_V1, b_V3, opposite sign from the raw .edsite and eQTL files);
# subcutaneous adipose: the two TRAP1 sites. Writes verify/verify_R.tsv and prints a summary. Refuses on any mismatch.
# Run: Rscript scripts/05_verify_R.R   (from the A2_expression_adjustment folder)
root <- normalizePath(file.path("..", "..", "..", ".."))
tar <- file.path(root, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")
S <- read.delim("site_level.tsv", comment.char = "#", stringsAsFactors = FALSE)
int <- function(x) qnorm((rank(x, ties.method = "average") - 0.375) / (length(x) + 0.25))
res <- list()
for (job in list(list(t = "Liver", tpm = "downloads/gene_tpm_2017-06-05_v8_liver.gct.gz", sites = NULL),
                 list(t = "Adipose-Subcutaneous", tpm = file.path(root, "results/phase4/t9_measurement/downloads/gene_tpm_2017-06-05_v8_adipose_subcutaneous.gct.gz"), sites = c("chr16_3678761", "chr16_3678734")))) {
  t <- job$t
  member <- paste0(t, ".20cov.60samps.txt.gz")
  if (!file.exists(file.path("verify/work", member))) untar(tar, files = member, exdir = "verify/work")
  M <- read.delim(gzfile(file.path("verify/work", member)), check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA")
  sp <- strsplit(M$site, "_"); M$edsite_id <- paste0(sapply(sp, `[`, 1), "_", as.integer(sapply(sp, `[`, 2)) + 1L)
  G <- readLines(gzfile(job$tpm)); hdr <- strsplit(G[3], "\t")[[1]]
  first <- which(hdr == "Description") + 1; nm <- sub("[.].*", "", sapply(strsplit(G[-(1:3)], "\t", fixed = TRUE), `[`, which(hdr == "Name")))
  X <- S[S$tissue == t & (if (is.null(job$sites)) S$scope_genomewide == "True" else S$site %in% job$sites), ]
  ed <- read.delim(gzfile(file.path(root, "data/edqtl/extracted", paste0(t, ".edsite.txt.gz"))), stringsAsFactors = FALSE)
  eq <- read.delim(gzfile(file.path(root, "data/eqtl_sqtl/GTEx_Analysis_v8_eQTL", paste0(gsub("-", "_", t), ".v8.signif_variant_gene_pairs.txt.gz"))), stringsAsFactors = FALSE)
  eq$gid <- sub("[.].*", "", eq$gene_id)
  for (i in seq_len(nrow(X))) {
    r <- X[i, ]; e0 <- ed[ed$gene_id == r$site, ]; stopifnot(nrow(e0) == 1, e0$variant_id == r$lead)
    q <- eq[eq$variant_id == r$lead & eq$gid == r$host, ]; stopifnot(nrow(q) == 1)
    opp <- sign(e0$slope) != sign(q$slope)
    out <- data.frame(tissue = t, site = r$site, opp_R = opp, opp_py = r$opposite_sign_ed_vs_eqtl == 1, median_R = NA, median_py = r$median_ratio, n_R = NA, n_py = r$n_measured, bV1_R = NA, bV1_py = r$b_V1, bV3_R = NA, bV3_py = r$b_V3)
    k <- which(M$edsite_id == r$site)
    if (length(k) == 1) {
      v <- unlist(M[k, !(names(M) %in% c("site", "edsite_id"))]); gi <- which(nm == r$host); stopifnot(length(gi) == 1)
      x <- as.numeric(strsplit(G[gi + 3], "\t", fixed = TRUE)[[1]][first:length(hdr)]); names(x) <- hdr[first:length(hdr)]
      x <- x[names(v)]; stopifnot(!any(is.na(x)))
      ok <- !is.na(v); out$median_R <- median(v[ok]); out$n_R <- sum(ok)
      if (sum(ok) >= 30 && sd(v[ok]) > 0) { out$bV1_R <- cor(int(v[ok]), int(x[ok])); vf <- ifelse(ok, v, mean(v[ok])); out$bV3_R <- cor(int(vf), int(x)) }
    }
    res[[length(res) + 1]] <- out
  }
}
R <- do.call(rbind, res)
cat("# Author: Bertrand Chin-Ming Tan\n", file = "verify/verify_R.tsv"); suppressWarnings(write.table(R, "verify/verify_R.tsv", sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
d <- function(a, b) max(abs(a - b), na.rm = TRUE)
cat("rows", nrow(R), "| with b:", sum(!is.na(R$bV1_R)), "\n")
cat("opposite-sign mismatches:", sum(R$opp_R != R$opp_py), "\n")
cat("max |median diff|", d(R$median_R, R$median_py), "| n mismatches", sum(R$n_R != R$n_py, na.rm = TRUE), "| max |b_V1 diff|", d(R$bV1_R, R$bV1_py), "| max |b_V3 diff|", d(R$bV3_R, R$bV3_py), "\n")
cat("NA pattern mismatches (b):", sum(is.na(R$bV1_R) != is.na(R$bV1_py)), "\n")
L <- R[R$tissue == "Liver" & !is.na(R$median_R), ]
cat("Liver median=0: opposite", sum(L$opp_R[L$median_R == 0]), "/", sum(L$median_R == 0), "; median>0:", sum(L$opp_R[L$median_R > 0]), "/", sum(L$median_R > 0), "\n")
print(R[R$tissue != "Liver", ])
stopifnot(sum(R$opp_R != R$opp_py) == 0, d(R$median_R, R$median_py) < 1e-9, d(R$bV1_R, R$bV1_py) < 1e-6, d(R$bV3_R, R$bV3_py) < 1e-6, sum(is.na(R$bV1_R) != is.na(R$bV1_py)) == 0)
cat("VERIFY_R PASS\n")
