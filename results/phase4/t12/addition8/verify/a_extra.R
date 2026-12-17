# Addition 8a extras (second analyst): concentration by host gene; screen check. Usage: Rscript a_extra.R <t12 dir>
suppressMessages(library(data.table)); T12 <- commandArgs(TRUE)[1]; V <- file.path(T12, "addition8/verify")
R <- fread(file.path(V, "a_records_le3.tsv"), sep = "\t")
for (nm in c("no edited read", "at most three")) {
  E <- R[entering == TRUE & (if (nm == "no edited read") n_edited == 0 else TRUE)]
  g <- E[, .(n = .N, o = sum(opp)), by = host_name]
  cat(sprintf("[%s] entering pairs %d, opposite %d (%.4f); host genes %d; genes with all pairs opposite %d, all same %d, mixed %d\n", nm, nrow(E), sum(E$opp), mean(E$opp), nrow(g), sum(g$o == g$n), sum(g$o == 0), sum(g$o > 0 & g$o < g$n)))
  cat(sprintf("   by host gene pooled over tissues (majority, ties dropped): %d of %d = %.4f\n", sum(g$o > g$n - g$o), sum(g$o != g$n - g$o), sum(g$o > g$n - g$o) / sum(g$o != g$n - g$o)))
  x <- E[host_name != "ERAP1"]; u <- x[, .(o = sum(opp), s = sum(!opp)), by = .(host_id, tissue)][o != s]
  cat(sprintf("   without ERAP1: pairs %d of %d = %.4f; host gene within tissue %d of %d = %.4f\n", sum(x$opp), nrow(x), mean(x$opp), sum(u$o > u$s), nrow(u), mean(u$o > u$s)))
  cat(sprintf("   same-direction pairs: %d, of which ERAP1 %d; top genes: %s\n", sum(!E$opp), sum(!E$opp & E$host_name == "ERAP1"), paste(head(E[opp == FALSE, .N, by = host_name][order(-N)][, paste0(host_name, " ", N)], 8), collapse = "; ")))
  cat(sprintf("   distinct coordinates among entering: %d; coordinates opposite in every tissue where entering: %d; mixed across tissues: %d\n", uniqueN(E$site), E[, .(a = all(opp)), by = site][, sum(a)], E[, .(a = any(opp) & !all(opp)), by = site][, sum(a)]))
  cat(sprintf("   abs edQTL slope median %.3f; n_meas median %.0f\n", median(abs(E$ed_slope)), median(E$n_meas)))
}
st <- fread(file.path(T12, "addition6/verify/a_entering_tests.tsv"), sep = "\t", quote = ""); st[, n_edited := round(n_meas * (1 - zero_share))]
cat("screen, 56 pattern tests: number of samples with an edited read, quantiles:\n"); print(quantile(st[pattern == TRUE, n_edited], c(0, .1, .25, .5, .75, 1)))
cat("screen, all 97: min edited", min(st$n_edited), "\n")
