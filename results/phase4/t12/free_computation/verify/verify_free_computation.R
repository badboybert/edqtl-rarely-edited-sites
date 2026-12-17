# Independent re-derivation (second analyst), free computation of T12.
# Author: Bertrand Chin-Ming Tan. Usage: Rscript verify_free_computation.R <project_root> <matrix_dir> <out_dir>
a <- commandArgs(TRUE); root <- a[1]; matdir <- a[2]; out <- a[3]
tissues <- c("Artery-Aorta","Pancreas","Whole-Blood")
log <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); log <<- c(log, s) }
pairs <- list()
for (t in tissues) {
  f <- file.path(root, "results/phase4/t11/A6_coloc_call_pilot/work", paste0("harm_", t, ".tsv"))
  d <- read.delim(f, stringsAsFactors = FALSE, quote = "", comment.char = "", check.names = FALSE)
  say(t, ": rows=", nrow(d), " tissue values=", paste(unique(d$tissue), collapse = ","))
  stopifnot(all(d$tissue == t), nrow(d) > 0)
  num <- c("e_beta","e_se","q_beta","q_se")
  for (k in num) stopifnot(is.numeric(d[[k]]))
  say("  NA counts: ", paste(num, sapply(num, function(k) sum(is.na(d[[k]]))), collapse = " "))
  say("  zero/negative SE: e_se<=0: ", sum(d$e_se <= 0, na.rm = TRUE), "  q_se<=0: ", sum(d$q_se <= 0, na.rm = TRUE),
      " ; non-finite SE: ", sum(!is.finite(d$e_se)), "/", sum(!is.finite(d$q_se)))
  d$key <- paste(d$editing_site, d$tissue, d$host, sep = "|")
  say("  duplicated (pair, vid) rows: ", sum(duplicated(paste(d$key, d$vid))))
  say("  sites with >1 host in this tissue: ", sum(tapply(d$host, d$editing_site, function(x) length(unique(x))) > 1))
  d$ze <- d$e_beta / d$e_se; d$zq <- d$q_beta / d$q_se
  # matrix medians
  con <- gzfile(file.path(matdir, paste0(t, ".20cov.60samps.txt.gz")), "rt"); L <- readLines(con); close(con)
  hdr <- strsplit(L[1], "\t")[[1]]; stopifnot(hdr[1] == "site"); L <- L[-1]
  mkey <- sub("\t.*$", "", L)
  say("  matrix rows=", length(L), " samples=", length(hdr) - 1, " duplicated matrix sites=", sum(duplicated(mkey)))
  sites <- unique(d$editing_site)
  chr <- sub("_[0-9]+$", "", sites); pos <- as.numeric(sub("^.*_", "", sites))
  want <- paste0(chr, "_", format(pos - 1, scientific = FALSE, trim = TRUE))
  idx <- match(want, mkey)
  say("  sites in harm file=", length(sites), " without matrix row (pos-1)=", sum(is.na(idx)),
      " ; (diagnostic) sites whose unshifted position is also a matrix row=", sum(sites %in% mkey))
  med <- rep(NA_real_, length(sites)); nmeas <- zs <- med
  for (i in which(!is.na(idx))) {
    v <- strsplit(L[idx[i]], "\t", fixed = TRUE)[[1]][-1]
    stopifnot(length(v) == length(hdr) - 1)
    x <- suppressWarnings(as.numeric(v)); stopifnot(all(is.na(x) == (v == "NA")))
    m <- x[!is.na(x)]; med[i] <- median(m); nmeas[i] <- length(m); zs[i] <- mean(m == 0)
  }
  rm(L); gc()
  sm <- data.frame(editing_site = sites, median = med, n_measured = nmeas, zero_share = zs)
  sp <- split(d, d$key)
  pp <- do.call(rbind, lapply(sp, function(g) {
    ok <- is.finite(g$ze) & is.finite(g$zq)
    data.frame(editing_site = g$editing_site[1], tissue = t, host = g$host[1], n_variants = nrow(g), n_used = sum(ok),
               n_tied_ze = sum(duplicated(g$ze[ok])), n_tied_zq = sum(duplicated(g$zq[ok])),
               rho_spearman = cor(g$ze[ok], g$zq[ok], method = "spearman"),
               r_pearson = cor(g$ze[ok], g$zq[ok], method = "pearson"), stringsAsFactors = FALSE)
  }))
  pairs[[t]] <- merge(pp, sm, by = "editing_site", all.x = TRUE)
}
P <- do.call(rbind, pairs); rownames(P) <- NULL
say("pairs total=", nrow(P), " ; lacking matrix row=", sum(is.na(P$median)), " ; min shared variants=", min(P$n_variants),
    " ; pairs with dropped variants=", sum(P$n_used < P$n_variants), " ; NA correlations=", sum(is.na(P$rho_spearman)))
P <- P[!is.na(P$median), ]
P$stratum <- ifelse(P$median == 0, "median_zero", "median_above_zero")
P <- P[order(P$tissue, P$editing_site, P$host), ]
write.table(P, file.path(out, "per_pair_verify.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("pairs per stratum: ", paste(names(table(P$stratum)), table(P$stratum), collapse = " ; "))
say("pairs per tissue x stratum: "); print(table(P$tissue, P$stratum))
say("smallest positive median: ", min(P$median[P$median > 0]))
run <- function(P, col, label, drop_both = FALSE) {
  g0 <- unique(P$host[P$stratum == "median_zero"]); g1 <- unique(P$host[P$stratum == "median_above_zero"])
  both <- intersect(g0, g1)
  if (drop_both) P <- P[!P$host %in% both, ]
  h <- aggregate(P[[col]], list(host = P$host, stratum = P$stratum), median)
  x <- h$x[h$stratum == "median_zero"]; y <- h$x[h$stratum == "median_above_zero"]
  w <- suppressWarnings(wilcox.test(x, y, alternative = "less"))            # R default (exact if no ties and n<50)
  wn <- wilcox.test(x, y, alternative = "less", exact = FALSE, correct = TRUE)
  wn0 <- wilcox.test(x, y, alternative = "less", exact = FALSE, correct = FALSE)
  cat_ <- if (median(x) < 0 && median(x) < median(y) && w$p.value < 0.05) "MIRRORS" else "DOES NOT MIRROR"
  say(sprintf("%s | pairs %d/%d | host genes zero=%d above=%d both(before any removal)=%d | median zero=%.4f above=%.4f | W=%.1f (U of zero stratum) | P default=%.6g | P normal+cc=%.6g | P normal no cc=%.6g | ties across host values=%d | %s",
      label, sum(P$stratum == "median_zero"), sum(P$stratum == "median_above_zero"), length(x), length(y), length(both),
      median(x), median(y), w$statistic, w$p.value, wn$p.value, wn0$p.value, sum(duplicated(c(x, y))), cat_))
  h$analysis <- label; h
}
H <- rbind(run(P, "rho_spearman", "MAIN Spearman"),
           run(P, "rho_spearman", "SUPP Spearman, hosts in both strata removed", TRUE),
           run(P, "r_pearson", "SUPP Pearson"),
           run(P, "r_pearson", "EXTRA Pearson, hosts in both strata removed", TRUE))
write.table(H, file.path(out, "per_host_verify.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(log, file.path(out, "verify_log.txt"))
