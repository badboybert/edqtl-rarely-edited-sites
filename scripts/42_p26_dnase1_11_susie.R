# P2.6 step 11 (fix round 1): MULTIPLE-SIGNAL CHECK for the adipose E / TRAP1 / eGFR traits (+/-250 kb).
# coloc.abf assumes at most one causal variant per trait. This step fine-maps each trait with SuSiE (summary-statistic
# RSS, L = 10) using 1000G Phase3 EUR LD (plink 1.9, n = 489; panel .bim is GRCh37 - build_check_summary.tsv) and
# runs coloc.susie on every pair of credible sets.
# Variant universe: harmonised_tracks_1Mb.tsv.gz rows of E (edQTL chr16_3678761, adipose), T (TRAP1 eQTL, adipose),
# G (eGFR) within +/-250 kb, intersected; mapped to the panel by rsID AND GRCh37 position (GTEx lookup
# variant_id_b37) AND alleles {A1,A2} == {ref,alt}; palindromic (A/T, C/G) variants dropped (strand unresolvable);
# one-to-one asserted. Signed r is computed with --keep-allele-order (A1 = .bim column 5) and re-signed to the GTEx
# alt allele.
# E is run at the published (allpairs) scale and at the official z scale (se x median z_allpairs/z_official, as in
# script 07).
# Model-fit status (column fit_status): "converged" = susie_rss reported converged = TRUE within max_iter; "not
# converged" otherwise. LD-reference consistency per trait: susieR::estimate_s_rss (s ~ 0 consistent; larger values
# indicate z/LD mismatch).
# Outputs: results/phase2/p26_dnase1/susie_credible_sets.tsv, coloc_susie.tsv, susie_ld_universe.tsv;
#          plink files in results/phase2/p26_dnase1/susie_work/; log logs/phase2_p26_dnase1_susie.log
# Run: Rscript scripts/42_p26_dnase1_11_susie.R
suppressMessages({library(coloc); library(susieR); library(data.table)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
O <- file.path(ROOT, "results/phase2/p26_dnase1"); W <- file.path(O, "susie_work"); dir.create(W, showWarnings = FALSE)
LOGF <- file.path(ROOT, "logs", "phase2_p26_dnase1_susie.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%F %T"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
PLINK <- paste0(Sys.getenv("EDQTL_EXTERNAL", "."), "/paper 6/analysis/tools/plink19/plink.exe")
BF <- paste0(Sys.getenv("EDQTL_EXTERNAL", "."), "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.16")
SITE <- 3678761; WIN <- 250000
KEYV <- c(rs4786429 = "chr16_3678516_C_T_b38", rs1635404 = "chr16_3697041_G_T_b38", rs7203664 = "chr16_3678707_T_C_b38")
bs <- fread(file.path(O, "build_check_summary.tsv")); stopifnot(bs[file_column == "1000G_EUR_bim_pos", build] == "GRCh37")

T <- fread(file.path(O, "harmonised_tracks_1Mb.tsv.gz"))[abs(dist_to_site) <= WIN]
T[, tid := paste(trait, feature, tissue, sep = ":")]
TR <- c(E = "edQTL:chr16_3678761:Adipose-Subcutaneous", T = "eQTL:TRAP1:Adipose-Subcutaneous", G = "GWAS:eGFR:(GWAS)")
Nn <- c(E = 581, T = 581, G = 567460)                     # E: script 35 constant; T: an/2; G: script 35 constant
lk <- fread(file.path(O, "gtex_lookup_region.tsv.gz"))
lk[, pos37 := as.integer(sapply(strsplit(variant_id_b37, "_"), `[`, 2))]
bim <- fread(paste0(BF, ".bim"), header = FALSE, col.names = c("chr", "rsid", "cm", "pos37", "a1", "a2"))
bim <- bim[pos37 > SITE + 50001 - 400000 & pos37 < SITE + 50001 + 400000]
mp <- merge(bim, lk[, .(variant_id, rsid = rs_id_dbSNP151_GRCh38p7, pos37, ref, alt)], by = c("rsid", "pos37"))
mp <- mp[(a1 == ref & a2 == alt) | (a1 == alt & a2 == ref)]
mp <- mp[!(variant_id %in% variant_id[duplicated(variant_id)]) & !(rsid %in% rsid[duplicated(rsid)])]
pal <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")
mp <- mp[!pal(ref, alt)]
stopifnot(!anyDuplicated(mp$variant_id), !anyDuplicated(mp$rsid))
u <- Reduce(intersect, list(T[tid == TR["E"], variant_id], T[tid == TR["T"], variant_id], T[tid == TR["G"], variant_id], mp$variant_id))
mp <- mp[variant_id %in% u][order(pos37)]
say("variant universe: E/T/eGFR shared within +/-250 kb and in 1000G EUR (rsID+pos37+alleles, non-palindromic): ", nrow(mp),
    "; key variants present: ", paste(names(KEYV), KEYV %in% mp$variant_id, collapse = " "))
fwrite(mp[, .(rsid, pos37, a1, a2, variant_id, ref, alt)], file.path(O, "susie_ld_universe.tsv"), sep = "\t")
writeLines(mp$rsid, file.path(W, "extract.txt"))
st <- system2(PLINK, c("--bfile", shQuote(BF), "--extract", shQuote(file.path(W, "extract.txt")), "--keep-allele-order",
                       "--r", "square", "--out", shQuote(file.path(W, "ld"))), stdout = TRUE, stderr = TRUE)
stopifnot(file.exists(file.path(W, "ld.ld")))
R <- as.matrix(fread(file.path(W, "ld.ld"), header = FALSE))
pb <- fread(paste0(BF, ".bim"), header = FALSE)[V2 %in% mp$rsid]        # plink output order = .bim order
stopifnot(nrow(R) == nrow(mp), ncol(R) == nrow(mp), nrow(pb) == nrow(mp), !anyNA(R))
ord <- match(pb$V2, mp$rsid); mp2 <- mp[ord]
s <- ifelse(mp2$a1 == mp2$alt, 1, -1)                      # +1 if plink A1 is the GTEx alt allele
R <- R * outer(s, s); dimnames(R) <- list(mp2$variant_id, mp2$variant_id)
stopifnot(isSymmetric(unname(R), tol = 1e-6), all(abs(diag(R) - 1) < 1e-6))
r_key <- R[KEYV["rs4786429"], KEYV["rs1635404"]]
say("signed r(rs4786429, rs1635404) per GTEx alt alleles = ", round(r_key, 4), " (r2 = ", round(r_key^2, 4), ")")

cmpE <- fread(file.path(O, "edqtl_allpairs_vs_official.tsv"))[tissue == "Adipose-Subcutaneous"]
zrE <- median(cmpE$z_ratio_allpairs_over_official)
zof <- function(k) { d <- T[tid == TR[k]][match(mp2$variant_id, variant_id)]; stopifnot(!anyNA(d$beta)); setNames(d$beta / d$se, d$variant_id) }
Z <- list(E_published = zof("E"), E_official_z = zof("E") / zrE, T = zof("T"), G = zof("G"))
NN <- c(E_published = Nn[["E"]], E_official_z = Nn[["E"]], T = Nn[["T"]], G = Nn[["G"]])
fits <- list(); cs_rows <- list()
for (k in names(Z)) {
  sfit <- susie_rss(z = Z[[k]], R = R, n = NN[[k]], L = 10, max_iter = 500)
  s_est <- tryCatch(estimate_s_rss(Z[[k]], R, n = NN[[k]]), error = function(e) NA_real_)
  fits[[k]] <- sfit
  cs <- sfit$sets$cs
  st_ <- if (isTRUE(sfit$converged)) "converged" else "not converged"
  say(k, ": fit_status=", st_, "; credible sets=", length(cs), "; estimate_s_rss=", signif(s_est, 3))
  if (!length(cs)) cs_rows[[length(cs_rows) + 1]] <- data.table(trait = k, fit_status = st_, n_cs = 0, estimate_s_rss = s_est)
  for (j in seq_along(cs)) {
    v <- mp2$variant_id[cs[[j]]]; pip <- sfit$pip[cs[[j]]]
    cs_rows[[length(cs_rows) + 1]] <- data.table(trait = k, fit_status = st_, n_cs = length(cs), estimate_s_rss = s_est,
      cs = names(cs)[j], cs_size = length(v), cs_purity_min_abs_corr = sfit$sets$purity[j, "min.abs.corr"],
      lead_variant = v[which.max(pip)], lead_rsid = mp2$rsid[cs[[j]]][which.max(pip)], lead_pip = max(pip),
      members = paste(sprintf("%s(%s,pip=%.3f)", mp2$rsid[cs[[j]]], v, pip), collapse = ";"),
      contains_rs4786429 = KEYV["rs4786429"] %in% v, contains_rs1635404 = KEYV["rs1635404"] %in% v,
      contains_rs7203664 = KEYV["rs7203664"] %in% v)
  }
}
CS <- rbindlist(cs_rows, fill = TRUE)
fwrite(CS, file.path(O, "susie_credible_sets.tsv"), sep = "\t")
pairs <- list(c("E_published", "T"), c("E_official_z", "T"), c("E_published", "G"), c("E_official_z", "G"), c("T", "G"))
cr <- list()
for (pr in pairs) {
  f1 <- fits[[pr[1]]]; f2 <- fits[[pr[2]]]
  if (!length(f1$sets$cs) || !length(f2$sets$cs)) {
    cr[[length(cr) + 1]] <- data.table(trait1 = pr[1], trait2 = pr[2], status = "not run (a trait has no credible set)"); next }
  for (p12 in c(1e-5, 1e-6)) {
    r <- suppressMessages(coloc.susie(f1, f2, p12 = p12))
    sm <- as.data.table(r$summary)
    cr[[length(cr) + 1]] <- sm[, .(trait1 = pr[1], trait2 = pr[2], p12 = p12, status = "coloc.susie returned posteriors", nsnps,
                                    hit1, hit2, idx1, idx2, PP.H0.abf, PP.H1.abf, PP.H2.abf, PP.H3.abf, PP.H4.abf)]
  }
}
CR <- rbindlist(cr, fill = TRUE)
fwrite(CR, file.path(O, "coloc_susie.tsv"), sep = "\t")
say("WROTE susie_credible_sets.tsv (", nrow(CS), " rows), coloc_susie.tsv (", nrow(CR), " rows)")
print(CS[, .(trait, fit_status, n_cs, estimate_s_rss = signif(estimate_s_rss, 3), cs, cs_size, lead_rsid, lead_pip = round(lead_pip, 3),
             contains_rs4786429, contains_rs1635404)])
print(CR[, .(trait1, trait2, p12, nsnps, hit1, hit2, H3 = round(PP.H3.abf, 4), H4 = round(PP.H4.abf, 4))])
