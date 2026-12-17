# Addition 8b extras (second analyst). Usage: Rscript b_extra.R <verify dir>
suppressMessages(library(data.table)); V <- commandArgs(TRUE)[1]
P <- fread(file.path(V, "b_per_pair.tsv")); x <- P[class == "rarely edited"]
cat("rarely edited: always-opposite baseline", sum(x$opp), "of", nrow(x), "=", mean(x$opp), "\n")
p <- x[r_main > 0]; n <- x[r_main < 0]
cat("r>0 pairs", nrow(p), "host genes", uniqueN(p$host), "host-tissue units", uniqueN(paste(p$host, p$tissue)), "blocks", uniqueN(p$block), "\n")
u <- p[, .(o = sum(opp), s = sum(!opp)), by = .(host, tissue)][o != s]; cat("r>0 units (host within tissue, majority) opposite", sum(u$o > u$s), "of", nrow(u), "\n")
u2 <- n[, .(o = sum(opp), s = sum(!opp)), by = .(host, tissue)][o != s]; cat("r<0 units opposite", sum(u2$o > u2$s), "of", nrow(u2), "\n")
print(head(p[, .(.N, opp = sum(opp)), by = host][order(-N)], 6))
cat("median zero share: r>0", median(p$zero_share), " r<0", median(n$zero_share), "; median |r|: r>0", median(abs(p$r_main)), " r<0", median(abs(n$r_main)), "\n")
for (th in c(0.05, 0.1)) cat("|r| >", th, ": r<0", sum(n$opp[n$r_main < -th]), "/", sum(n$r_main < -th), "; r>0", sum(p$opp[p$r_main > th]), "/", sum(p$r_main > th), "\n")
o <- P[class == "other"]; cat("other: always-opposite baseline", sum(o$opp), "of", nrow(o), "\n")
e <- x[host == "ENSG00000164307"]; cat("ERAP1 among rarely edited pairs:", nrow(e), "opposite", sum(e$opp), "r<0", sum(e$r_main < 0), "\n")
cat("rebuilt SD at no-edited-read pairs: quantiles\n"); print(quantile(P[n_meas == n_zero, sd_value], c(0, .25, .5, .75, 1)))
