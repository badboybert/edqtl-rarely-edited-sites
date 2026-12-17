a <- commandArgs(TRUE); P <- read.delim(file.path(a[1], "per_pair_verify.tsv")); H <- read.delim(file.path(a[1], "per_host_verify.tsv"))
cat("pairs with tied ze:", sum(P$n_tied_ze>0), "max", max(P$n_tied_ze), "; tied zq:", sum(P$n_tied_zq>0), "max", max(P$n_tied_zq), "\n")
cat("n_variants range:", range(P$n_variants), "\n")
m <- H[H$analysis=="MAIN Spearman",]
for (s in unique(m$stratum)) { x <- m$x[m$stratum==s]; cat(s, "n", length(x), "quantiles", round(quantile(x, c(0,.25,.5,.75,1)),4), "share<0", round(mean(x<0),4), "\n") }
for (t in unique(P$tissue)) { Q <- P[P$tissue==t,]; h <- aggregate(Q$rho_spearman, list(host=Q$host, stratum=Q$stratum), median)
  x <- h$x[h$stratum=="median_zero"]; y <- h$x[h$stratum=="median_above_zero"]; w <- suppressWarnings(wilcox.test(x,y,alternative="less"))
  cat(sprintf("%s hosts %d/%d median %.4f / %.4f W=%.1f P=%.4g\n", t, length(x), length(y), median(x), median(y), w$statistic, w$p.value)) }
cat("pair-level medians:", round(tapply(P$rho_spearman, P$stratum, median),4), "\n")
cat("distinct sites:", length(unique(P$editing_site)), " distinct hosts:", length(unique(P$host)), "\n")
