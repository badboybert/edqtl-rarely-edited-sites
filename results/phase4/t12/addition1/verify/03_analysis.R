# Step 3: Addition 1 counts, block-bootstrap intervals and categories (second analyst, R).
# Usage: Rscript 03_analysis.R <project_root> <out_dir>
a <- commandArgs(TRUE); root <- a[1]; out <- a[2]
SEED <- 20261128; NB <- 2000
nine <- c("Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial", "Heart-Atrial-Appendage",
          "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood")
res <- list()
P <- function(...) cat(..., "\n")
f4 <- function(x) formatC(x, format = "f", digits = 4)

fs <- list.files(file.path(out, "per_tissue"), pattern = "\\.pairs\\.tsv$", full.names = TRUE)
stopifnot(length(fs) == 49, length(list.files(file.path(out, "per_tissue"), pattern = "\\.done$")) == 49)
pr <- do.call(rbind, lapply(fs, read.delim, quote = "", stringsAsFactors = FALSE))
stopifnot(all(nine %in% pr$tissue), length(unique(pr$tissue)) == 49)
pr$held <- !(pr$tissue %in% nine)
stopifnot(length(unique(pr$tissue[pr$held])) == 40)
ht <- read.delim(file.path(root, "results/phase4/t12/strand_step/site_host_v3_t12.tsv"), quote = "", comment.char = "",
                 stringsAsFactors = FALSE, na.strings = "NA")
pr$edited_strand <- ht$edited_strand[match(pr$site, ht$editing_site)]
bl <- read.delim(file.path(out, "lead_blocks.tsv"), stringsAsFactors = FALSE)
# ordering key from the block itself (b37 chromosome and start); own blocks: the lead's b38 chromosome and position
bl$ord_chr <- ifelse(bl$mapped, {x <- sub("^chr", "", sub(":.*$", "", bl$block)); x[x == "X"] <- "23"; suppressWarnings(as.numeric(x))}, bl$ord_chr)
blord <- unique(bl[, c("block", "ord_chr", "ord_pos")]); stopifnot(!anyDuplicated(blord$block), !any(is.na(blord$ord_chr)), !any(is.na(blord$ord_pos)))

# ---------------- entering pairs
pr$has_host <- !is.na(pr$host_gene)
pr$has_med <- pr$has_matrix & !is.na(pr$med)
pr$entering <- pr$has_host & pr$has_matrix & !is.na(pr$host_eqtl_slope)
stopifnot(all(pr$has_med[pr$entering]))          # every entering pair has >=1 measured sample
pr$stratum <- ifelse(pr$med == 0, "Z", ifelse(pr$med > 0, "P", NA))
pr$zero_slope <- pr$ed_slope == 0 | pr$host_eqtl_slope == 0
pr$opp <- sign(pr$ed_slope) != sign(pr$host_eqtl_slope)
pr$block <- bl$block[match(pr$lead, bl$lead)]
stopifnot(!any(is.na(pr$block[pr$entering])))
E <- pr[pr$entering, ]

P("=== Counts lost at each step (significant site-tissue pairs) ===")
for (h in c(TRUE, FALSE)) {
  x <- pr[pr$held == h, ]
  P(if (h) "HELD-OUT (40 tissues)" else "NINE tissues")
  P("  significant site-tissue pairs:", nrow(x), "| distinct sites:", length(unique(x$site)))
  P("  not in host table:", sum(!x$in_host_table))
  P("  host status:", paste(names(table(x$host_status, useNA = "a")), table(x$host_status, useNA = "a"), collapse = "; "))
  P("  edited strand:", paste(names(table(x$edited_strand, useNA = "a")), table(x$edited_strand, useNA = "a"), collapse = "; "))
  P("  with strand-aware host:", sum(x$has_host))
  P("  ... and matrix row:", sum(x$has_host & x$has_matrix), "(no matrix row:", sum(x$has_host & !x$has_matrix), ")")
  P("  ... and lead is significant eQTL of host = ENTERING:", sum(x$entering))
  P("  entering: median zero", sum(x$entering & x$med == 0), "| median above zero", sum(x$entering & x$med > 0))
  P("  entering with a slope of exactly 0 (dropped from sign counts):", sum(x$entering & x$zero_slope))
  P("  .edsite lead not itself among the site's significant pairs:", sum(!x$lead_in_signif), "; of entering:", sum(x$entering & !x$lead_in_signif))
  P("  entering, in existing table Y:", sum(x$entering & x$in_existing == "Y"), " N:", sum(x$entering & x$in_existing == "N"))
}

P("\n=== Positive control (C3): nine tissues, existing host table, site-tissue pairs ===")
x <- E[!E$held & E$in_existing == "Y" & !E$zero_slope, ]
P("  median zero: opposite", sum(x$opp & x$stratum == "Z"), "of", sum(x$stratum == "Z"), " (plan: 6,998 of 7,567)")
P("  median above zero: opposite", sum(x$opp & x$stratum == "P"), "of", sum(x$stratum == "P"), " (plan: 2,029 of 4,066)")
x <- E[!E$held & !E$zero_slope, ]
P("  [all strand-step hosts, nine tissues] Z:", sum(x$opp & x$stratum == "Z"), "/", sum(x$stratum == "Z"),
  " P:", sum(x$opp & x$stratum == "P"), "/", sum(x$stratum == "P"))
x <- E[E$held & !E$zero_slope, ]
P("  [pair-level, held-out, not a planned headline] Z:", sum(x$opp & x$stratum == "Z"), "/", sum(x$stratum == "Z"),
  " P:", sum(x$opp & x$stratum == "P"), "/", sum(x$stratum == "P"))

# ---------------- helpers
# units: majority sign within (unit key); block = block holding most of the unit's pairs (ties: lower coordinate)
make_units <- function(d, key) {
  # d: rows = pairs/comparisons with columns opp (logical), block, and the key columns
  k <- do.call(paste, c(d[key], sep = "\r"))
  no <- tapply(d$opp, k, sum); ns <- tapply(!d$opp, k, sum)
  u <- data.frame(k = names(no), n_opp = as.integer(no), n_same = as.integer(ns), stringsAsFactors = FALSE)
  u$call <- ifelse(u$n_opp > u$n_same, "OPP", ifelse(u$n_same > u$n_opp, "SAME", "TIE"))
  tb <- as.data.frame(table(k = k, block = d$block), stringsAsFactors = FALSE); tb <- tb[tb$Freq > 0, ]
  tb <- merge(tb, blord, by = "block")
  tb <- tb[order(tb$k, -tb$Freq, tb$ord_chr, tb$ord_pos, tb$block), ]
  u$n_blocks <- as.integer(table(tb$k)[u$k])
  tb <- tb[!duplicated(tb$k), ]
  u$block <- tb$block[match(u$k, tb$k)]
  first <- d[!duplicated(k), key, drop = FALSE]; first$k <- k[!duplicated(k)]
  merge(u, first, by = "k")
}
# block bootstrap of share = sum(num)/sum(den) for one or two (num, den) columns; blocks resampled with replacement
boot <- function(block, M) {
  # M: numeric matrix, rows aligned with block; returns NB x ncol(M) matrix of resampled column sums
  storage.mode(M) <- "double"; B <- rowsum(M, block); nb <- nrow(B)
  set.seed(SEED)
  outm <- matrix(NA_real_, NB, ncol(B))
  for (r in 1:NB) { w <- tabulate(sample.int(nb, nb, TRUE), nb); outm[r, ] <- as.numeric(crossprod(w, B)) }
  attr(outm, "nblocks") <- nb; outm
}
ci <- function(v) quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE)
share_line <- function(lbl, u) {
  u <- u[u$call != "TIE" | TRUE, ]
  no <- sum(u$call == "OPP"); ns <- sum(u$call == "SAME"); nt <- sum(u$call == "TIE"); den <- no + ns
  uu <- u[u$call != "TIE", ]
  if (den < 20) { P(sprintf("  %s: OPP %d, SAME %d, ties %d -> too few (denominator < 20)", lbl, no, ns, nt)); return(invisible(list(share = NA, den = den, no = no, lo = NA, hi = NA))) }
  b <- boot(uu$block, cbind(uu$call == "OPP", 1))
  q <- ci(b[, 1] / b[, 2])
  P(sprintf("  %s: %d / %d = %s  [95%% CI %s, %s]  (ties dropped %d; blocks resampled %d; units spanning >1 block %d)",
            lbl, no, den, f4(no / den), f4(q[1]), f4(q[2]), nt, attr(b, "nblocks"), sum(uu$n_blocks > 1)))
  invisible(list(share = no / den, den = den, no = no, lo = q[1], hi = q[2], ties = nt))
}

# ---------------- PRIMARY and second row
primary <- function(D, label) {
  P("\n=== ", label, " ===")
  D <- D[!D$zero_slope, ]
  P("  pairs: median zero", sum(D$stratum == "Z"), "| above zero", sum(D$stratum == "P"),
    "| distinct host genes", length(unique(D$host_gene)))
  uz <- make_units(D[D$stratum == "Z", ], c("tissue", "host_gene")); uz$stratum <- "Z"
  up <- make_units(D[D$stratum == "P", ], c("tissue", "host_gene")); up$stratum <- "P"
  rz <- share_line("median-zero share (host gene within tissue)", uz)
  rp <- share_line("above-zero share (host gene within tissue)", up)
  # difference: one joint resample of blocks over both strata
  u <- rbind(uz, up); u <- u[u$call != "TIE", ]
  b <- boot(u$block, cbind(u$stratum == "Z" & u$call == "OPP", u$stratum == "Z", u$stratum == "P" & u$call == "OPP", u$stratum == "P"))
  dd <- b[, 1] / b[, 2] - b[, 3] / b[, 4]; q <- ci(dd)
  d0 <- rz$share - rp$share
  P(sprintf("  difference (zero - above): %s  [95%% CI %s, %s]  (joint resample of %d blocks; share CIs from the joint resample: Z [%s, %s], P [%s, %s])",
            f4(d0), f4(q[1]), f4(q[2]), attr(b, "nblocks"), f4(ci(b[, 1] / b[, 2])[1]), f4(ci(b[, 1] / b[, 2])[2]),
            f4(ci(b[, 3] / b[, 4])[1]), f4(ci(b[, 3] / b[, 4])[2])))
  # per tissue
  pt <- do.call(rbind, lapply(sort(unique(D$tissue)), function(t) {
    a <- uz[uz$tissue == t, ]; c2 <- up[up$tissue == t, ]
    data.frame(tissue = t, z_opp = sum(a$call == "OPP"), z_same = sum(a$call == "SAME"), z_tie = sum(a$call == "TIE"),
               p_opp = sum(c2$call == "OPP"), p_same = sum(c2$call == "SAME"), p_tie = sum(c2$call == "TIE"))
  }))
  pt$z_share <- pt$z_opp / (pt$z_opp + pt$z_same); pt$p_share <- pt$p_opp / (pt$p_opp + pt$p_same)
  pt$eligible <- (pt$z_opp + pt$z_same) >= 20 & (pt$p_opp + pt$p_same) >= 20
  pt$eligible_incl_ties <- (pt$z_opp + pt$z_same + pt$z_tie) >= 20 & (pt$p_opp + pt$p_same + pt$p_tie) >= 20
  ne <- sum(pt$eligible); n65 <- sum(pt$eligible & pt$z_share >= 0.65)
  P(sprintf("  eligible tissues (>=20 non-tied host genes in both strata): %d; with median-zero share >= 0.65: %d (%s)",
            ne, n65, if (ne) f4(n65 / ne) else "NA"))
  P(sprintf("  [alt: eligibility counting tied host genes too: %d eligible, %d >= 0.65]",
            sum(pt$eligible_incl_ties), sum(pt$eligible_incl_ties & pt$z_share >= 0.65)))
  if (ne) P("  per-tissue median-zero share among eligible: min", f4(min(pt$z_share[pt$eligible])), "max", f4(max(pt$z_share[pt$eligible])),
            "| tissues in data:", nrow(pt))
  c1 <- rz$share >= 0.80; c2 <- d0 >= 0.20 && q[1] > 0; c3 <- ne > 0 && n65 / ne >= 0.75
  cat1 <- if (is.na(rz$share)) "too few" else if (rz$share < 0.65) "NOT CONFIRMED" else if (rz$share < 0.80) "ATTENUATED" else
    if (c1 && c2 && c3) "CONFIRMED" else paste0("ATTENUATED (share >= 80% but unmet: ", paste(c("difference")[!c2], c("tissue condition")[!c3], collapse = " "), ")")
  P("  conditions: share>=0.80", c1, "| diff>=0.20 & CI excludes 0", c2, "| >=3/4 eligible tissues at >=0.65", c3)
  P("  OUTCOME:", cat1)
  list(pt = pt, uz = uz, up = up)
}
H <- E[E$held, ]
r1 <- primary(H, "PRIMARY: 40 held-out tissues, host gene within tissue")
write.table(r1$pt, file.path(out, "per_tissue_verify.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rbind(r1$uz, r1$up), file.path(out, "units_primary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
nine_hosts <- unique(E$host_gene[!E$held])
r2 <- primary(H[!(H$host_gene %in% nine_hosts), ], "SECOND ROW: host genes never among entering pairs of the nine tissues")
write.table(r2$pt, file.path(out, "per_tissue_secondrow_verify.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------- Control (i)
P("\n=== CONTROL (i): lead vs eQTLs of non-host genes, at median-zero entering pairs (held-out) ===")
ot <- do.call(rbind, lapply(list.files(file.path(out, "per_tissue"), pattern = "\\.eqtl_at_leads\\.tsv$", full.names = TRUE),
                            read.delim, quote = "", stringsAsFactors = FALSE))
Z <- H[H$stratum == "Z", c("tissue", "site", "lead", "host_gene", "ed_slope", "host_eqtl_slope", "tss_distance", "span_gene_ids", "block")]
C <- merge(Z, ot, by = c("tissue", "site", "lead"))
stopifnot(all(paste(Z$tissue, Z$site) %in% paste(C$tissue, C$site)))   # every pair has at least its host row
C <- C[C$gene != C$host_gene, ]
P("  median-zero entering pairs:", nrow(Z), "| with >=1 non-host eQTL gene at the lead:", nrow(unique(C[, c("tissue", "site")])),
  "| pair x non-host-gene comparisons:", nrow(C))
C$spanning <- mapply(function(g, s) !is.na(s) && g %in% strsplit(s, "+", fixed = TRUE)[[1]], C$gene, C$span_gene_ids)
C$zero <- C$ed_slope == 0 | C$eqtl_slope == 0
P("  comparisons with a slope of exactly 0 (dropped):", sum(C$zero), "| spanning-gene comparisons:", sum(C$spanning),
  "| non-spanning:", sum(!C$spanning))
C <- C[!C$zero, ]
C$opp <- sign(C$ed_slope) != sign(C$eqtl_slope)
C$near <- abs(C$tss_distance) <= 150
catc <- function(r) if (is.na(r$share)) "too few" else if (r$share < 0.65) "HOST-SPECIFIC" else if (r$share >= 0.80) "GENERIC" else "PARTIAL"
ctl <- function(d, lbl) { u <- make_units(d, c("tissue", "gene")); r <- share_line(lbl, u); P("     category:", catc(r),
  "| comparisons:", nrow(d), "opposite", sum(d$opp), "=", f4(mean(d$opp))); invisible(r) }
NS <- C[!C$spanning, ]
ctl(NS, "non-host genes NOT spanning the site (category row)")
ctl(NS[NS$near, ], "  ... lead <= 150 bp from site")
ctl(NS[!NS$near, ], "  ... lead > 150 bp from site")
P("     [distance bands: distinct pairs <=150:", nrow(unique(NS[NS$near, c("tissue", "site")])), "; >150:", nrow(unique(NS[!NS$near, c("tissue", "site")])), "]")
ctl(C[C$spanning, ], "spanning non-host genes (separate row)")
ctl(C, "[alt] all non-host genes, spanning and not pooled into one unit")
# alt reading: a gene is 'spanning' at the gene-within-tissue level if it spans ANY of its median-zero sites
gk <- paste(C$tissue, C$gene); anysp <- tapply(C$spanning, gk, any)
ctl(C[!anysp[gk], ], "[alt] units whose gene spans none of its sites in the tissue")
ss <- function(d) sprintf("%d / %d = %s", sum(sign(d$eqtl_slope) == sign(d$host_eqtl_slope)), nrow(d), f4(mean(sign(d$eqtl_slope) == sign(d$host_eqtl_slope))))
C2 <- C[C$host_eqtl_slope != 0, ]
P("  share of non-host eQTL slopes with the same sign as the host eQTL slope (comparison level):")
P("     non-spanning:", ss(C2[!C2$spanning, ]), "| spanning:", ss(C2[C2$spanning, ]), "| all non-host:", ss(C2))
dl <- unique(C2[, c("tissue", "lead", "host_gene", "gene", "eqtl_slope", "host_eqtl_slope", "spanning")])
P("     [alt, distinct tissue x lead x host x non-host gene] non-spanning:", ss(dl[!dl$spanning, ]), "| all:", ss(dl))

# ---------------- Control (ii)
P("\n=== CONTROL (ii): groups (tissue, host gene, lead) holding both kinds of site (held-out) ===")
ctl2 <- function(D, lbl) {
  P(" --", lbl)
  D$g <- paste(D$tissue, D$host_gene, D$lead, sep = "\r")
  nz <- tapply(D$stratum == "Z", D$g, sum); np <- tapply(D$stratum == "P", D$g, sum)
  mixed <- names(nz)[nz >= 1 & np >= 1]
  G <- D[D$g %in% mixed, ]
  zopp <- tapply(G$opp[G$stratum == "Z"], G$g[G$stratum == "Z"], sum); zn <- tapply(G$stratum == "Z", G$g, sum)[names(zopp)]
  mostly <- names(zopp)[zopp > zn - zopp]; tiedg <- sum(zopp == zn - zopp); notopp <- sum(zopp < zn - zopp)
  one <- function(S, l2) {
    S <- S[!duplicated(paste(S$tissue, S$site)), ]
    den <- nrow(S); no <- sum(S$opp)
    if (den < 20) { P(sprintf("     %s: %d of %d sites opposite -> too few; groups %d", l2, no, den, length(unique(S$g)))); return(invisible()) }
    b <- boot(S$block, cbind(S$opp, 1)); q <- ci(b[, 1] / b[, 2]); sh <- no / den
    P(sprintf("     %s: groups %d | sites (within tissue) %d | opposite %d = %s [95%% CI %s, %s] | blocks %d | category %s",
              l2, length(unique(S$g)), den, no, f4(sh), f4(q[1]), f4(q[2]), attr(b, "nblocks"),
              if (sh >= 0.80) "HOST-LEVEL" else if (sh <= 0.60) "SITE-LEVEL" else "MIXED"))
  }
  P("     mixed groups:", length(mixed), "| median-zero sites in them:", sum(G$stratum == "Z"), "of which opposite", sum(G$opp & G$stratum == "Z"),
    "| groups whose median-zero sites are mostly opposite:", length(mostly), ", mostly same:", notopp, ", tied:", tiedg)
  GP <- G[G$stratum == "P", ]
  one(GP, "all mixed groups, sites with median > 0")
  one(GP[GP$med >= 0.05, ], "all mixed groups, sites with median >= 0.05")
  one(GP[GP$g %in% mostly, ], "groups with median-zero sites mostly opposite, median > 0")
  one(GP[GP$g %in% mostly & GP$med >= 0.05, ], "groups with median-zero sites mostly opposite, median >= 0.05")
  # within-group concordance: does the above-zero site share the sign of the group's median-zero majority?
  P("     within mixed groups: above-zero sites with the same edQTL slope sign as the lead's median-zero majority:",
    sum(GP$g %in% mostly & GP$opp) + sum(!(GP$g %in% mostly) & !GP$opp & GP$g %in% names(zopp)[zopp < zn - zopp]), "of",
    sum(GP$g %in% names(zopp)[zopp != zn - zopp]))
}
ctl2(H[!H$zero_slope, ], "as planned (entering pairs, zero slopes dropped)")
P("     [0.05 boundary: above-zero entering pairs with median exactly 0.05:", sum(H$stratum == "P" & abs(H$med - 0.05) < 1e-12), "]")

# ---------------- Overlap with the nine tissues
P("\n=== OVERLAP of held-out with the nine tissues (entering pairs) ===")
N9 <- E[!E$held, ]
ov <- function(a, b, l) P(sprintf("  %s: held-out %d | nine %d | shared %d (%s of held-out)", l, length(unique(a)), length(unique(b)),
                                  length(intersect(a, b)), f4(length(intersect(a, b)) / length(unique(a)))))
ov(H$host_gene, N9$host_gene, "host genes"); ov(H$block, N9$block, "LD blocks"); ov(H$site, N9$site, "sites"); ov(H$lead, N9$lead, "lead variants")
P("  held-out entering PAIRS whose host gene is also in the nine:", sum(H$host_gene %in% N9$host_gene), "of", nrow(H),
  "| whose block is:", sum(H$block %in% N9$block), "| whose site is:", sum(H$site %in% N9$site))
P("  leads mapping to no ldetect block (own block): held-out", length(unique(H$lead[grepl('^own:', H$block)])), "of", length(unique(H$lead)))
don <- lapply(unique(pr$tissue), function(t) unique(sub("^(GTEX-[^-]+)-.*$", "\\1", readLines(file.path(out, "per_tissue", paste0(t, ".samples.txt"))))))
names(don) <- unique(pr$tissue)
dh <- unique(unlist(don[setdiff(names(don), nine)])); d9 <- unique(unlist(don[nine]))
P(sprintf("  donors (from matrix sample IDs): held-out %d | nine %d | shared %d (%s of held-out)", length(dh), length(d9), length(intersect(dh, d9)), f4(length(intersect(dh, d9)) / length(dh))))
write.table(E, file.path(out, "entering_pairs_all49.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
P("\nseed", SEED, "| resamples", NB, "| R", R.version.string, "| RNG", paste(RNGkind(), collapse = "/"))
