# 46_calib883_05_verify_c_R.R  (Phase 2b, S1B step 5: verification on a DIFFERENT tool stack)
# Independent data.table re-derivation of the per-site calibration factor for ALL 799 site x tissue units, from the same
# two inputs (step-0 allpairs rows; official signif pairs) but a separate implementation (R, data.table keyed joins,
# .N-based uniqueness) of: join on gene_id + tss_distance + maf + ma_count, one-to-one only, c = median |z_ap|/|z_off|,
# c_min, c_max, n_shared. Compared with results/phase2/p46_calib883/c_factors_site_tissue.tsv (Python/pandas).
# Output: c_rederived_R.tsv (+ asserted equality). Log: logs/phase2b_S1B_cR.log
suppressMessages(library(data.table))
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
OD <- file.path(ROOT, "results/phase2/p46_calib883"); LOGF <- file.path(ROOT, "logs", "phase2b_S1B_cR.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
reg <- fread(file.path(ROOT, "registry/coloc_records.tsv"))
units <- unique(reg[, .(editing_site, tissue)]); stopifnot(nrow(units) == 799)
out <- list()
for (T in sort(unique(units$tissue))) {
  sites <- units[tissue == T, editing_site]
  ap <- fread(file.path(OD, "allpairs_rows", paste0(T, ".tsv")))
  stopifnot(setequal(ap$gene_id, sites))
  con <- gzfile(file.path(ROOT, "data/edqtl/extracted", paste0(T, ".signif_variant_site_pairs.txt.gz")), "rt")
  of <- as.data.table(read.delim(con, header = TRUE, sep = "\t", stringsAsFactors = FALSE)); close(con)
  of <- of[gene_id %in% sites]
  K <- c("gene_id", "tss_distance", "maf", "ma_count")
  ap[, n_ap := .N, by = K]; of[, n_off := .N, by = K]
  j <- merge(of, ap, by = K, suffixes = c("_off", "_ap"))            # all pairs sharing the key
  j <- j[n_ap == 1 & n_off == 1]                                      # one-to-one only
  stopifnot(!anyDuplicated(j[, .(gene_id, variant_id_off)]), !anyDuplicated(j[, .(gene_id, variant_id_ap)]))
  j[, zr := abs((slope_ap / slope_se_ap) / (slope_off / slope_se_off))]
  j <- j[is.finite(zr) & slope_se_ap > 0 & slope_se_off > 0]
  s <- j[, .(n_shared = .N, c = median(zr), c_min = min(zr), c_max = max(zr)), by = gene_id]
  s <- merge(data.table(gene_id = sites), s, by = "gene_id", all.x = TRUE)
  s[is.na(n_shared), n_shared := 0L]
  s[, tissue := T]
  out[[T]] <- s
  say(T, ": ", nrow(s), " units; calibrated ", sum(s$n_shared > 0))
}
R <- rbindlist(out); setnames(R, "gene_id", "editing_site")
fwrite(R, file.path(OD, "c_rederived_R.tsv"), sep = "\t")
P <- fread(file.path(OD, "c_factors_site_tissue.tsv"))
m <- merge(P, R, by = c("editing_site", "tissue"), suffixes = c("_py", "_R")); stopifnot(nrow(m) == 799)
d_n <- sum(m$n_shared_py != m$n_shared_R)
cal <- m[n_shared_py > 0]
d_c <- max(abs(cal$c_py - cal$c_R), abs(cal$c_min_py - cal$c_min_R), abs(cal$c_max_py - cal$c_max_R))
say(sprintf("R vs Python over 799 units: n_shared mismatches = %d; calibrated units compared = %d; max |dc| (c, c_min, c_max) = %.3g; calibratable-set mismatches = %d",
            d_n, nrow(cal), d_c, sum((m$n_shared_py > 0) != (m$n_shared_R > 0))))
# c_factors_site_tissue.tsv is written with %.12g (<= 5e-12 absolute rounding for c in [1,10)), so agreement is asserted at 1e-10
stopifnot(d_n == 0, d_c < 1e-10, all((m$n_shared_py > 0) == (m$n_shared_R > 0)))
fwrite(data.table(units = 799, calibrated = nrow(cal), n_shared_mismatches = d_n, max_abs_dc = d_c), file.path(OD, "c_rederived_R_summary.tsv"), sep = "\t")
