out <- paste0(Sys.getenv("EDQTL_ROOT", "."), "/results/phase4/t12/addition2/verify")
A <- read.delim(file.path(out, "sim_cells_all_variants.tsv"), stringsAsFactors = FALSE)
f <- function(x) ifelse(is.na(x), "NA", formatC(x, digits = 4, format = "f"))
A$cell <- paste(A$zero, A$impute, A$norm, sep = " | ")
show <- function(d) print(data.frame(cell = d$cell, kept = d$kept, sig = d$sig, share_sig = f(d$share_sig), opp_sig = sprintf("%d/%d = %s", d$sig_opp, d$sig, f(d$opp_share_sig)),
  opp_all = sprintf("%d/%d = %s", d$opp, d$kept, f(d$opp_share_all)), status = d$status), row.names = FALSE)
for (pe in c(0.005, 0.3)) for (v in unique(A$variant)) { d <- A[A$variant == v & A$true_editing == pe, ]
  cat(sprintf("\n### %s, true editing %s | measured frac %.3f, mean zero share %.3f, median-zero sites %.3f, eQTL P<1e-5 %.4f, eQTL slope>0 %.4f | CATEGORY: %s\n", v, pe,
      d$mean_measured_frac[1], d$mean_zero_share[1], d$share_median_zero[1], d$eqtl_sig_share[1], d$eqtl_pos_share[1],
      if (any(d$status == "REPRODUCED")) "REPRODUCED" else "NOT REPRODUCED"))
  if (v == "P0_primary" || pe == 0.005) show(d) else cat("  max sig in any cell:", max(d$sig), "; opp_all range", f(min(d$opp_share_all)), f(max(d$opp_share_all)), "\n") }
