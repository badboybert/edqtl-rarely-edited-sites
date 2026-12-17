# Addition 8a, independent re-derivation (second analyst, R).
# Author: Bertrand Chin-Ming Tan
# Usage: Rscript a_counts.R <t12 dir>
suppressMessages(library(data.table))
T12 <- commandArgs(TRUE)[1]; V <- file.path(T12, "addition8", "verify")
SEED <- 20261128; NB <- 2000; MINN <- 20
fs <- list.files(file.path(T12, "addition6/verify/per_tissue_raw"), pattern = "[.]sites[.]tsv$", full.names = TRUE); stopifnot(length(fs) == 49)
S <- rbindlist(lapply(fs, fread, sep = "\t", quote = "", na.strings = "NA"))
stopifnot(uniqueN(S$tissue) == 49, !anyDuplicated(S[, paste(tissue, site)]))
S <- S[significant == TRUE]
cat("significant site-tissue records:", nrow(S), "| with matrix row:", sum(S$has_matrix), "\n")
M <- S[has_matrix == TRUE]
stopifnot(all(M$n_meas >= 1), all(M$n_zero <= M$n_meas))
M[, n_edited := n_meas - n_zero]
stopifnot(all((M$n_edited == 0) == (M$max_level == 0)))     # two routes to "every measured sample exactly zero" agree
M[, has_host := !is.na(host_id)]
M[, entering := has_host & eqtl_sig == TRUE]
M[, zero_slope := entering & (ed_slope == 0 | eqtl_slope == 0)]
M[, opp := sign(ed_slope) != sign(eqtl_slope)]
bl <- fread(file.path(T12, "addition1/verify/lead_blocks.tsv"), sep = "\t")
M[, block := bl$block[match(lead, bl$lead)]]
cat("entering pairs (49 tissues):", sum(M$entering), "| without block:", sum(M$entering & is.na(M$block)), "| zero slope:", sum(M$zero_slope), "\n")
M[entering & is.na(block), block := paste0("own:", lead)]
bkey <- function(b) { ch <- sub("^chr", "", sub(":.*", "", b)); ch[ch == "X"] <- "23"; cn <- suppressWarnings(as.numeric(ch)); cn[is.na(cn)] <- 99
  p <- suppressWarnings(as.numeric(sub(".*:", "", b))); p[is.na(p)] <- suppressWarnings(as.numeric(sapply(strsplit(b[is.na(p)], "_"), `[`, 2))); list(cn, p) }
unit_block <- function(unit, block) { d <- data.table(unit, block)[, .(c = .N), by = .(unit, block)]; k <- bkey(d$block); d[, `:=`(k1 = k[[1]], k2 = k[[2]])]
  setorder(d, unit, -c, k1, k2, block); d[, .SD[1], by = unit][, .(unit, block)] }
boot <- function(vote, block) { n <- length(vote); k <- sum(vote); if (n == 0) return(list(k = 0L, n = 0L, share = NA_real_, lo = NA_real_, hi = NA_real_))
  b <- sort(unique(block)); ix <- match(block, b); num <- tabulate(rep(ix, vote), length(b)); den <- tabulate(ix, length(b))
  set.seed(SEED); W <- rmultinom(NB, length(b), rep(1 / length(b), length(b))); bs <- as.numeric(crossprod(W, num) / crossprod(W, den))
  q <- quantile(bs, c(.025, .975), na.rm = TRUE, names = FALSE); list(k = k, n = n, share = k / n, lo = q[1], hi = q[2]) }
shares <- function(x) {   # x: entering pairs, non-zero slopes
  if (!nrow(x)) return(data.table(level = c("pair", "host gene within tissue"), k = 0L, n = 0L, share = NA_real_, lo = NA_real_, hi = NA_real_, ties = 0L, blocks = 0L))
  p <- boot(as.integer(x$opp), x$block)
  u <- x[, .(o = sum(opp), s = sum(!opp)), by = .(unit = paste(host_id, tissue))]; ties <- sum(u$o == u$s); ub <- unit_block(paste(x$host_id, x$tissue), x$block)
  u <- u[o != s]; u[, block := ub$block[match(unit, ub$unit)]]; h <- boot(as.integer(u$o > u$s), u$block)
  r <- rbind(data.table(level = "pair", k = p$k, n = p$n, share = p$share, lo = p$lo, hi = p$hi, ties = 0L, blocks = uniqueN(x$block)),
             data.table(level = "host gene within tissue", k = h$k, n = h$n, share = h$share, lo = h$lo, hi = h$hi, ties = ties, blocks = uniqueN(u$block)))
  r[n < MINN, `:=`(share = NA, lo = NA, hi = NA)]; r }
DEFS <- list(no_edited_read = quote(n_edited == 0), at_most_three_edited = quote(n_edited <= 3), exactly_1_to_3_edited = quote(n_edited >= 1 & n_edited <= 3),
             rarely_edited_all = quote(median == 0), rarely_edited_4plus_edited = quote(median == 0 & n_edited >= 4), other_median_above_zero = quote(median > 0), all_records = quote(n_edited >= 0))
CNT <- list(); SH <- list(); BT <- list()
for (nm in names(DEFS)) {
  R <- M[eval(DEFS[[nm]])]; E <- R[entering == TRUE & !zero_slope]
  CNT[[nm]] <- data.table(set = nm, records = nrow(R), distinct_coordinates = uniqueN(R$site), tissues = uniqueN(R$tissue), records_with_host = sum(R$has_host),
    distinct_host_genes = uniqueN(R[has_host == TRUE, host_id]), host_gene_tissue_units = uniqueN(R[has_host == TRUE, paste(host_id, tissue)]),
    entering_pairs = sum(R$entering), entering_zero_slope = sum(R$zero_slope), entering_distinct_coordinates = uniqueN(E$site), entering_host_genes = uniqueN(E$host_id),
    entering_blocks = uniqueN(E$block), records_gt40pct_unmeasured = sum(1 - R$n_meas / R$n_samp > 0.4), median_n_meas = as.numeric(median(R$n_meas)), median_missing_fraction = median(1 - R$n_meas / R$n_samp))
  s <- shares(E); s[, set := nm]; SH[[nm]] <- s
  if (nm %in% c("no_edited_read", "at_most_three_edited")) {
    bt <- R[, .(records = .N, coordinates = uniqueN(site), host_genes = uniqueN(host_id[has_host]), entering = sum(entering & !zero_slope), opp_pairs = sum(opp[entering & !zero_slope])), by = tissue]
    u <- E[, .(o = sum(opp), s = sum(!opp)), by = .(tissue, host_id)][o != s, .(units = .N, units_opp = sum(o > s)), by = tissue]
    bt <- merge(bt, u, by = "tissue", all.x = TRUE); bt[is.na(units), `:=`(units = 0L, units_opp = 0L)]
    bt[, pair_share := ifelse(entering >= MINN, opp_pairs / entering, NA)]; bt[, unit_share := ifelse(units >= MINN, units_opp / units, NA)]
    allt <- M[, .(sig_with_matrix = .N), by = tissue]; bt <- merge(allt, bt, by = "tissue", all.x = TRUE); for (j in names(bt)[-1]) if (!grepl("share", j)) set(bt, which(is.na(bt[[j]])), j, 0L)
    bt[, set := nm]; BT[[nm]] <- bt }
}
CNT <- rbindlist(CNT); SH <- rbindlist(SH); BT <- rbindlist(BT)
fwrite(CNT, file.path(V, "a_counts.tsv"), sep = "\t"); fwrite(SH, file.path(V, "a_shares.tsv"), sep = "\t"); fwrite(BT, file.path(V, "a_by_tissue.tsv"), sep = "\t")
print(CNT); print(SH); print(BT[set == "no_edited_read"], nrows = 60); print(BT[set == "at_most_three_edited"], nrows = 60)
h <- SH[set == "no_edited_read" & level == "host gene within tissue"]
cat("LABEL 8a:", if (h$n < MINN) "too few (counts only)" else if (h$k / h$n >= 0.90) "INVERSE WITHOUT EDITED READS" else "no label", sprintf("(%d of %d = %.4f)\n", h$k, h$n, h$k / h$n))
# concentration
E0 <- M[n_edited == 0 & entering & !zero_slope]
cat("no-edited-read entering pairs: top host genes by pairs\n"); print(head(E0[, .(pairs = .N, tissues = uniqueN(tissue), opp = sum(opp)), by = host_name][order(-pairs)], 12))
cat("same-direction no-edited-read entering pairs:\n"); print(E0[opp == FALSE, .(tissue, site, host_name, ed_slope, eqtl_slope, n_meas, n_samp)])
cat("missing fraction, no-edited-read records: quantiles\n"); print(quantile(M[n_edited == 0, 1 - n_meas / n_samp], c(0, .1, .25, .5, .75, .9, 1)))
cat("n_meas quantiles:\n"); print(quantile(M[n_edited == 0, n_meas], c(0, .1, .25, .5, .75, .9, 1)))
# distribution of the number of edited samples among significant records
cat("records by number of measured samples with an edited read (0..5, then >5):\n"); print(table(pmin(M$n_edited, 6)))
# max_level among records with 1-3 edited samples
cat("max level among records with 1 to 3 edited samples (quantiles):\n"); print(quantile(M[n_edited >= 1 & n_edited <= 3, max_level], c(0, .25, .5, .75, .9, 1)))
# ---------------- published pairs (Addition 3 units) and screen tests
rs <- fread(file.path(T12, "addition3/verify/verify_row_sites.tsv"), sep = "\t", quote = ""); vu <- fread(file.path(T12, "addition3/verify/verify_units.tsv"), sep = "\t", quote = "")
cu <- fread(file.path(T12, "addition6/verify/c_units.tsv"), sep = "\t", quote = "")
cat("Addition 3 units:", nrow(vu), "assessable", sum(vu$assessable), "pattern at every assessable site", sum(vu$profile_cons), "any", sum(vu$profile_any),
    "| Addition 6 table:", sum(cu$assessable), sum(cu$pattern_every), sum(cu$pattern_any), "\n")
us <- unique(rs[assessable == TRUE, .(unit, site, tissue, profile, median, opp)])
chk <- us[, .(na = .N, np = sum(profile)), by = unit]; m <- merge(chk, vu[, .(unit, n_assessable, n_profile, profile_cons)], by = "unit", all.y = TRUE)
cat("site-level list vs unit table: units whose distinct assessable site-tissue count differs:", sum(m$assessable_dummy <- (ifelse(is.na(m$na), 0, m$na) != m$n_assessable)), "\n")
key <- M[, paste(site, tissue)]
for (nm in c("no_edited_read", "at_most_three_edited")) {
  rk <- M[eval(DEFS[[nm]]), paste(site, tissue)]
  us[, rec := paste(site, tissue) %in% rk]; stopifnot(all(us[, paste(site, tissue)] %in% key))
  a <- us[, .(n = .N, nrec = sum(rec), npat = sum(profile), nrec_pat = sum(rec & profile)), by = unit]; a <- merge(a, vu[, .(unit, profile_cons, profile_any)], by = "unit")
  cat(sprintf("[%s] published pairs with the pattern at every assessable site: %d; of them every assessable site is such a record: %d; at least one: %d\n", nm, sum(a$profile_cons), sum(a$profile_cons & a$nrec == a$n), sum(a$profile_cons & a$nrec > 0)))
  cat(sprintf("[%s] all assessable published pairs: %d; every assessable site such a record: %d; at least one: %d; pattern-any units with at least one pattern site at such a record: %d of %d\n", nm, nrow(a), sum(a$nrec == a$n), sum(a$nrec > 0), sum(a$profile_any & a$nrec_pat > 0), sum(a$profile_any)))
  a[, set := nm]; fwrite(a, file.path(V, paste0("a_published_units_", nm, ".tsv")), sep = "\t")
  if (nm == "no_edited_read") print(a[profile_cons == TRUE & nrec > 0])
  st <- fread(file.path(T12, "addition6/verify/a_entering_tests.tsv"), sep = "\t", quote = ""); st[, rec := paste(editing_site, tissue) %in% rk]
  cat(sprintf("[%s] screen: 97 entering tests -> %d at such a record; 56 pattern tests -> %d at such a record (distinct site-tissue %d, host genes %d)\n", nm, sum(st$rec), sum(st$rec & st$pattern), uniqueN(st[rec & pattern == TRUE, paste(editing_site, tissue)]), uniqueN(st[rec & pattern == TRUE, host_symbol])))
  stopifnot(nrow(st) == 97, sum(st$pattern) == 56)
  if (sum(st$rec)) print(st[rec == TRUE, .(editing_site, tissue, outcome, host_symbol, tier_1e5, ed_slope, eqtl_slope, n_meas, zero_share, pattern)])
}
fwrite(M[n_edited <= 3, .(tissue, site, lead, ed_slope, host_id, host_name, n_samp, n_meas, n_zero, n_edited, max_level, entering, zero_slope, eqtl_slope, opp = ifelse(entering, opp, NA), block)], file.path(V, "a_records_le3.tsv"), sep = "\t")
cat("8a DONE\n")
