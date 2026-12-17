# Sensitivity of the control (ii) ">= 0.05" row to floating-point medians at the boundary, and per-tissue table print.
a <- commandArgs(TRUE); out <- a[1]
E <- read.delim(file.path(out, "entering_pairs_all49.tsv"), quote = "", stringsAsFactors = FALSE)
H <- E[E$held, ]; H$g <- paste(H$tissue, H$host_gene, H$lead)
mixed <- intersect(H$g[H$stratum == "Z"], H$g[H$stratum == "P"])
G <- H[H$g %in% mixed & H$stratum == "P", ]
for (thr in c(0.05, 0.05 - 1e-9, 0.05 + 1e-9)) cat(sprintf("median >= %.10f: %d of %d opposite = %.4f\n", thr, sum(G$opp & G$med >= thr), sum(G$med >= thr), mean(G$opp[G$med >= thr])))
cat("above-zero sites in mixed groups with |median - 0.05| < 1e-9:", sum(abs(G$med - 0.05) < 1e-9), "\n")
pt <- read.delim(file.path(out, "per_tissue_verify.tsv")); print(pt[, 1:10], digits = 4)
