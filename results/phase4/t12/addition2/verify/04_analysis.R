# Addition 2 re-derivation: outputs (a), (b), model, counts. Reads only verify/ckpt and verify/lead_blocks.tsv.
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition2/verify"); ck <- file.path(out, "ckpt")
tissues <- c("Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial",
             "Heart-Atrial-Appendage", "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood")
L <- lapply(tissues, function(t) readRDS(file.path(ck, paste0(t, ".rds"))))
P <- do.call(rbind, lapply(L, `[[`, "pairs"))
f4 <- function(x) formatC(x, digits = 4, format = "f")
sh <- function(a, b) if (b < 20) sprintf("%d/%d (too few)", a, b) else sprintf("%d/%d = %s", a, b, f4(a / b))
hd <- function(s) cat("\n=====", s, "=====\n")
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

hd("Output 9: counts lost at each step, per tissue")
C <- do.call(rbind, lapply(L, function(x) { c <- x$counts
  data.frame(tissue = c$tissue, matrix_samples = c$n_samples, sig_sites = c$sig_sites, sig_not_in_edsite = c$sig_not_in_edsite,
             not_in_host_table = c$not_in_host_table, with_strand_aware_host = c$with_host, no_matrix_row = c$no_matrix_row,
             with_matrix_row = c$with_matrix, lead_not_sig_eqtl_of_host = c$lead_not_host_eqtl, entering = c$entering,
             matrix_samples_without_tpm = c$matrix_samples_without_tpm, hosts_without_tpm_row = c$host_without_tpm_row) }))
C <- rbind(C, data.frame(tissue = "TOTAL", matrix_samples = NA, t(colSums(C[, 3:10])), matrix_samples_without_tpm = sum(C[, 11]), hosts_without_tpm_row = sum(C[, 12])))
print(C); wt(C, "counts_by_step.tsv")
for (x in L) { cat(x$counts$tissue, ": host_status of significant sites: "); print(x$counts$status_tab) }

n0 <- nrow(P)
zs <- P$ed_slope == 0 | P$eq_slope == 0
cat("entering pairs:", n0, "; slope exactly 0 (dropped from sign counts):", sum(zs), "\n")
P <- P[!zs, ]
P$opp <- sign(P$ed_slope) != sign(P$eq_slope)
P$med0 <- P$median == 0
P$Z <- cut(P$zero_share, c(-Inf, 0.5, 0.8, 0.95, Inf), right = FALSE, labels = c("Z1", "Z2", "Z3", "Z4"))
P$M <- ifelse(P$miss < 0.05, "M1", ifelse(P$miss <= 0.30, "M2", "M3"))
bl <- read.delim(file.path(out, "lead_blocks.tsv"), stringsAsFactors = FALSE)
P$block <- bl$block[match(P$lead, bl$lead)]; stopifnot(!is.na(P$block))
cat("leads without ldetect block (own block): pairs", sum(grepl("^own:", P$block)), "; distinct blocks", length(unique(P$block)), "\n")
saveRDS(P, file.path(out, "pairs_entering.rds"))
wt(P[, c("tissue", "site", "host", "region", "detail", "lead", "dist", "ed_slope", "eq_slope", "opp", "n_all", "n_meas", "n_zero",
         "median", "zero_share", "miss", "Z", "M", "n_nz", "n_nz_tpm", "rho", "block")], "pairs_entering.tsv")

hd("C3 positive control (plan: 6,998 of 7,567 median-zero; 2,029 of 4,066 above zero; existing host table)")
cat("median zero:", sh(sum(P$opp & P$med0), sum(P$med0)), "\nmedian above zero:", sh(sum(P$opp & !P$med0), sum(!P$med0)), "\n")

hd("(1) Entering pairs by region and median")
t1 <- as.data.frame.matrix(addmargins(table(region = P$region, median = ifelse(P$med0, "median_zero", "median_above_zero"))))
print(t1); print(table(P$region, P$detail))
cat("\nPair-level opposite share by region x median:\n")
for (r in unique(P$region)) for (m in c(TRUE, FALSE)) { s <- P$region == r & P$med0 == m
  cat(r, if (m) "median zero" else "median above zero", ":", sh(sum(P$opp[s]), sum(s)), "\n") }
cat("\nZ band x median stratum (pairs):\n"); print(table(P$Z, ifelse(P$med0, "median_zero", "median_above_zero")))
cat("M band (pairs):\n"); print(table(P$M, P$Z))

units <- function(D, by) {  # majority sign per unit, ties dropped
  key <- do.call(paste, c(D[by], sep = "\r"))
  no <- tapply(D$opp, key, sum); nn <- tapply(D$opp, key, length)
  data.frame(key = names(no), n_opp = as.numeric(no), n = as.numeric(nn), stringsAsFactors = FALSE)
}
cellrow <- function(D, by = c("tissue", "host")) { if (!nrow(D)) return(data.frame(pairs = 0, pairs_opp = 0, units_all = 0, tied = 0, units = 0, opp_units = 0, share = NA))
  u <- units(D, by); tie <- u$n_opp * 2 == u$n; maj <- u$n_opp * 2 > u$n
  data.frame(pairs = nrow(D), pairs_opp = sum(D$opp), units_all = nrow(u), tied = sum(tie), units = sum(!tie), opp_units = sum(maj & !tie),
             share = if (sum(!tie) >= 20) sum(maj & !tie) / sum(!tie) else NA) }

hd("(a) Region x zero-share grid (unit = host gene within tissue within cell; ties dropped)")
G <- do.call(rbind, lapply(c("exonic", "intronic"), function(r) do.call(rbind, lapply(levels(P$Z), function(z)
  cbind(region = r, Z = z, cellrow(P[P$region == r & P$Z == z, ]))))))
G$pair_share <- G$pairs_opp / G$pairs
G$share4 <- f4(G$share); G$pair_share4 <- f4(G$pair_share); print(G); wt(G, "a_grid_region_by_zero.tsv")
s <- function(r, z) G$share[G$region == r & G$Z == z]
okn <- all(G$units >= 20)
fz <- okn && all(sapply(c("exonic", "intronic"), function(r) s(r, "Z1") <= 0.60 && s(r, "Z4") >= 0.80)) &&
  all(sapply(levels(P$Z), function(z) abs(s("exonic", z) - s("intronic", z)) < 0.10))
fr <- okn && all(sapply(levels(P$Z), function(z) { a <- s("exonic", z); b <- s("intronic", z); (a <= 0.6 && b >= 0.8) || (b <= 0.6 && a >= 0.8) })) &&
  all(sapply(c("exonic", "intronic"), function(r) abs(s(r, "Z1") - s(r, "Z4")) < 0.10))
cat("\nregion difference (exonic - intronic) per band:", paste(levels(P$Z), f4(sapply(levels(P$Z), function(z) s("exonic", z) - s("intronic", z))), collapse = "; "), "\n")
cat("CATEGORY (a):", if (fz) "FOLLOWS ZERO SHARE" else if (fr) "FOLLOWS REGION" else "UNRESOLVED", "\n")

hd("Filling-in: median-zero pairs with missing fraction < 0.05 (unit = host gene within tissue)")
Fi <- cellrow(P[P$med0 & P$miss < 0.05, ]); print(Fi)
cat("share:", sh(Fi$opp_units, Fi$units), "->", if (Fi$units >= 20 && Fi$opp_units / Fi$units >= 0.80) "FILLING-IN EXCLUDED" else "NOT EXCLUDED", "\n")
cat("alternative readings: (i) unit also split by region x zero cell: ")
u2 <- cellrow(P[P$med0 & P$miss < 0.05, ], c("tissue", "host", "region", "Z")); cat(sh(u2$opp_units, u2$units))
cat("; (ii) pair level: ", sh(sum(P$opp[P$med0 & P$miss < 0.05]), sum(P$med0 & P$miss < 0.05)), "\n")
cat("for reference, median-zero by M band (units host x tissue):\n")
for (m in c("M1", "M2", "M3")) { x <- cellrow(P[P$med0 & P$M == m, ]); cat(m, sh(x$opp_units, x$units), " pairs", sh(x$pairs_opp, x$pairs), "\n") }

hd("Output 4: three-way grid region x Z x M (unit = host x tissue within cell)")
G3 <- do.call(rbind, lapply(c("exonic", "intronic"), function(r) do.call(rbind, lapply(levels(P$Z), function(z) do.call(rbind, lapply(c("M1", "M2", "M3"), function(m)
  cbind(region = r, Z = z, M = m, cellrow(P[P$region == r & P$Z == z & P$M == m, ]))))))))
G3$report <- mapply(sh, G3$opp_units, G3$units); print(G3[, c("region", "Z", "M", "pairs", "tied", "report")]); wt(G3, "a_grid_threeway.tsv")

hd("Output 7: inside exonic by site_location_detail; other regions")
D7 <- do.call(rbind, lapply(sort(unique(P$detail[P$region == "exonic"])), function(dt) do.call(rbind, lapply(c("all", levels(P$Z)), function(z) {
  D <- P[P$region == "exonic" & P$detail == dt & (z == "all" | P$Z == z), ]; x <- cellrow(D, c("tissue", "host", "Z")); cbind(detail = dt, Z = z, x, report = sh(x$opp_units, x$units)) }))))
print(D7[, c("detail", "Z", "pairs", "tied", "report")]); wt(D7, "a_exonic_detail.tsv")
cat("regions other than exonic/intronic among entering pairs:", sum(!P$region %in% c("exonic", "intronic")), "\n")

hd("(b) Non-zero ratio vs host TPM, median-zero pairs")
B <- P[P$med0, ]
B$meets <- !is.na(B$n_nz_tpm) & B$n_nz_tpm >= 10
cat("median-zero pairs:", nrow(B), "; host without TPM row:", sum(is.na(B$n_nz_tpm)), "; meeting >=10:", sum(B$meets),
    "; of those with undefined correlation (constant non-zero ratio):", sum(B$meets & is.na(B$rho)), "\n")
cat("non-zero samples with ratio but no TPM (n_nz - n_nz_tpm > 0): pairs", sum(B$n_nz != B$n_nz_tpm, na.rm = TRUE), "\n")
bb <- do.call(rbind, lapply(c("Z1", "Z2", "Z3", "Z4", "all"), function(z) { D <- B[z == "all" | B$Z == z, ]
  gm <- unique(D$host[D$meets]); ga <- unique(D$host)
  data.frame(Z = z, pairs_meet = sum(D$meets), pairs_not = sum(!D$meets), hosts_with_meeting_pair = length(gm), hosts_without = length(ga) - length(gm),
             hosttissue_with_meeting_pair = nrow(unique(D[D$meets, c("tissue", "host")])), hosttissue_total = nrow(unique(D[, c("tissue", "host")]))) }))
print(bb); wt(bb, "b_minimum_by_band.tsv")
V <- B[B$meets & !is.na(B$rho), ]
blk_ord <- function(b, lead) { o <- grepl("^own:", b); chr <- ifelse(o, sub("_.*", "", sub("^own:", "", b)), sub(":.*", "", b))
  pos <- as.numeric(ifelse(o, sapply(strsplit(sub("^own:", "", b), "_"), `[`, 2), sub(".*:", "", b)))
  cn <- suppressWarnings(as.numeric(sub("chr", "", chr))); cn[is.na(cn)] <- 23; cn * 1e10 + pos }
gene_tab <- function(V) { do.call(rbind, lapply(split(V, V$host), function(d) { tb <- table(d$block); top <- names(tb)[tb == max(tb)]
  if (length(top) > 1) top <- top[order(blk_ord(top))][1]
  data.frame(host = d$host[1], n_pairs = nrow(d), med_rho = median(d$rho), block = top, stringsAsFactors = FALSE) })) }
boot <- function(neg, block, B = 2000, seed = 20261128) { set.seed(seed); a <- tapply(neg, block, sum); n <- tapply(neg, block, length); k <- length(a)
  r <- replicate(B, { i <- sample.int(k, k, TRUE); sum(a[i]) / sum(n[i]) }); quantile(r, c(0.025, 0.975)) }
rep_b <- function(V, lab) { if (nrow(V) < 1) return(invisible())
  gt <- gene_tab(V); ci1 <- boot(V$rho < 0, V$block); ci2 <- boot(gt$med_rho < 0, gt$block)
  cat(sprintf("%-4s pairs negative: %s [%s, %s] (rho = 0: %d) | host genes with negative median: %s [%s, %s] (median = 0: %d) | median rho pairs %s\n", lab,
              sh(sum(V$rho < 0), nrow(V)), f4(ci1[1]), f4(ci1[2]), sum(V$rho == 0), sh(sum(gt$med_rho < 0), nrow(gt)), f4(ci2[1]), f4(ci2[2]), sum(gt$med_rho == 0), f4(median(V$rho))))
  invisible(gt) }
gt <- rep_b(V, "ALL"); for (z in c("Z2", "Z3", "Z4")) rep_b(V[V$Z == z, ], z)
for (r in c("exonic", "intronic")) rep_b(V[V$region == r, ], substr(r, 1, 4))
gs <- sum(gt$med_rho < 0) / nrow(gt)
cat("CATEGORY (b):", if (gs >= 0.80) "RATIO FALLS WITH EXPRESSION" else if (gs <= 0.60) "NO SUCH RELATION" else "INTERMEDIATE", "\n")
wt(gt, "b_host_gene_median_rho.tsv")
cat("sensitivity: host gene within tissue as unit: "); k <- paste(V$tissue, V$host); m <- tapply(V$rho, k, median); cat(sh(sum(m < 0), length(m)), "\n")
cat("sensitivity: minimum 20 non-zero samples: "); V2 <- V[V$n_nz_tpm >= 20, ]; g2 <- gene_tab(V2); cat("pairs", sh(sum(V2$rho < 0), nrow(V2)), "genes", sh(sum(g2$med_rho < 0), nrow(g2)), "\n")
cat("descriptive (not in plan): Spearman over ALL measured samples incl. zeros, median-zero pairs: negative", sh(sum(B$rho_all < 0, na.rm = TRUE), sum(!is.na(B$rho_all))), "\n")

hd("(5) Logistic model, pair level, exonic + intronic; SE clustered on LD block")
D <- P[P$region %in% c("exonic", "intronic"), ]
D$intronic <- as.numeric(D$region == "intronic"); D$ldist <- log10(abs(D$dist) + 1); D$y <- as.numeric(D$opp)
fit <- glm(y ~ zero_share + miss + intronic + ldist, family = binomial, data = D)
X <- model.matrix(fit); mu <- fitted(fit); S <- X * (D$y - mu)
Sg <- rowsum(S, D$block); bread <- solve(t(X) %*% (X * (mu * (1 - mu)))); G_ <- nrow(Sg); N_ <- nrow(X); K_ <- ncol(X)
V0 <- bread %*% crossprod(Sg) %*% bread; V1 <- V0 * (G_ / (G_ - 1)) * ((N_ - 1) / (N_ - K_))
mk <- function(Vm) { se <- sqrt(diag(Vm)); b <- coef(fit); data.frame(term = names(b), coef = b, OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), se = se, z = b / se, P = 2 * pnorm(-abs(b / se))) }
cat("N pairs", N_, "; clusters", G_, "; opposite", sum(D$y), "\n")
cat("-- CR1 (Stata-type small-sample factor):\n"); m1 <- mk(V1); print(m1, digits = 5, row.names = FALSE)
cat("-- CR0 (no factor):\n"); print(mk(V0), digits = 5, row.names = FALSE)
cat("-- model-based (unclustered) SE for comparison:\n"); print(coef(summary(fit)), digits = 5)
wt(m1, "model_logistic_CR1.tsv"); wt(mk(V0), "model_logistic_CR0.tsv")
cat("dist = 0 pairs:", sum(D$dist == 0), "; zero_share range", range(D$zero_share), "; miss range", range(D$miss), "\n")
