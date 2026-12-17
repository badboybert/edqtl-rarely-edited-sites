# 40_p24_bridges_d_coloc.R  (P2.4 parts a-calibration and b)
# (0) POSITIVE CONTROL: re-implement scripts/35_coloc_full_posteriors.R for the 5 registry records of the 4
#     kidney-core editing sites and assert H0-H4 (p12=1e-5, 1e-6) and nSNP reproduce registry/coloc_records.tsv.
# (b1) edQTL (record tissue; results/stageB/edqtl_cis_<T>.tsv with 35's filters) vs BUN (Wuttke 2019 EA,
#     regional rows from extract_v2/, re-verified against the server Content-Length) for every record.
#     BUN: quantitative; N = max n_total_sum in the file (genome-wide, from extract_v2/verify_other.json).
#     PRIMARY uses beta/se (as 35 does for outcomes). SENSITIVITY 'pvalue-input': BUN beta/se are rounded to ~2
#     significant digits in the source file, so coloc is re-run giving BUN as P-value + MAF + N (sdY=1 scale).
# (b2) eGFR vs BUN at each locus, on the SNPs of the edQTL record's cis window (same SNP universe).
# (a-cal) CALIBRATION SENSITIVITY (never replaces the primary): allpairs SE rescaled per site,
#     SE' = SE * c, c = median(z_allpairs/z_official) over shared significant variants (results/phase2/p24_bridges/
#     calib_factors.tsv). Assumes the two runs differ by one per-site z scale factor common to all cis variants.
#     FIX ROUND 1 (verifier bridge_bun): c is swept over the observed per-variant z-ratio range (c_min, c_median,
#     c_max from calib_factors.tsv), not only the median, and both priors are reported. MATERIALITY rule (replaces the
#     |c-1|>0.02 trigger as the reported label): the disagreement is 'material' for a record x trait if, anywhere in
#     [c_min, c_max] and at either p12, calibrated PP.H4 or PP.H3 lands on the other side of 0.8 from the primary, or
#     |dH4| > 0.1.
# Outputs: results/phase2/p24_bridges/{positive_control_coloc.tsv, bun_coloc.tsv, calib_sensitivity.tsv}
# Run: Rscript scripts/40_p24_bridges_d_coloc.R      Log: logs/phase2_p24_bridges_d.log
suppressMessages({library(coloc); library(data.table); library(jsonlite)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
SB <- file.path(ROOT, "results/stageB"); P24 <- file.path(ROOT, "results/phase2/p24_bridges"); EX <- file.path(P24, "extract_v2")
LOGF <- file.path(ROOT, "logs", "phase2_p24_bridges_d.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }

# ---- constants copied verbatim from scripts/35_coloc_full_posteriors.R ----
Ned <- c("Adipose-Subcutaneous"=581,"Artery-Tibial"=584,"Whole-Blood"=670,"Liver"=208,
  "Pancreas"=305,"Adipose-Visceral-Omentum"=469,"Artery-Aorta"=387,"Heart-Atrial-Appendage"=372,
  "Heart-Left-Ventricle"=386,"Artery-Coronary"=213,"Kidney-Cortex"=73)
OUT <- list(
  HF   =list(type="cc",  N=241501, s=0.108),
  AF   =list(type="cc",  N=1030836,s=0.059),
  Stroke=list(type="cc", N=1308460,s=0.084),
  NAFLD=list(type="cc",  N=778614, s=0.011),
  eGFR =list(type="quant",N=567460),
  CKD  =list(type="cc",  N=480698, s=0.086))
f35o <- function(d) { d <- d[grepl("^rs", rsid) & !is.na(beta) & !is.na(se) & se > 0 & eaf > 0 & eaf < 1]; d[!duplicated(rsid)] }
f35e <- function(d) d[grepl("^rs", rsid) & !is.na(slope_se) & slope_se > 0 & maf > 0 & maf < 1]
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")])

SITES <- c("chr1_15490612","chr16_30068553","chr16_3678761","chr7_66740097")
reg <- fread(file.path(ROOT, "registry/coloc_records.tsv"))
rec <- reg[editing_site %in% SITES]
stopifnot(nrow(rec) == 5, !anyDuplicated(rec$record_key), all(rec$record_key == paste(rec$editing_site, rec$tissue, rec$outcome, sep = "|")))
say("records: ", paste(rec$record_key, collapse = ", "))

vo <- fromJSON(file.path(EX, "verify_other.json"))
N_BUN <- as.numeric(vo$gwas_BUN$max_n_total_sum_genomewide)
stopifnot(as.numeric(vo$gwas_eGFR$max_n_total_sum_genomewide) == OUT$eGFR$N)   # eGFR N in 35 == file max
say("N_BUN (max n_total_sum, genome-wide) = ", N_BUN, "; eGFR file max n_total_sum == 35's N (", OUT$eGFR$N, ")")

otab <- lapply(c(eGFR = "eGFR", AF = "AF"), function(o) f35o(fread(file.path(SB, paste0("outcome_", o, ".tsv")))))
bunr <- fread(file.path(EX, "gwas_BUN_region.tsv"))
setnames(bunr, c("RSID","Effect","StdErr","Freq1","P-value","n_total_sum"), c("rsid","beta","se","eaf","p","n"))
bun <- f35o(bunr[, .(rsid, beta, se, eaf, p, n)])
calib <- fread(file.path(P24, "calib_factors.tsv"))

D_ed <- function(m, ti, se_scale = 1) list(snp = m$rsid, beta = m$slope, varbeta = (m$slope_se * se_scale)^2, type = "quant", N = unname(Ned[ti]), MAF = m$maf)
D_out <- function(m, oc, b = "beta", s = "se", f = "eaf") { oo <- OUT[[oc]]
  if (oo$type == "cc") list(snp = m$rsid, beta = m[[b]], varbeta = m[[s]]^2, type = "cc", N = oo$N, s = oo$s, MAF = m[[f]]) else
                       list(snp = m$rsid, beta = m[[b]], varbeta = m[[s]]^2, type = "quant", N = oo$N, MAF = m[[f]]) }
D_bun <- function(m, b = "beta", s = "se", f = "eaf") list(snp = m$rsid, beta = m[[b]], varbeta = m[[s]]^2, type = "quant", N = N_BUN, MAF = m[[f]])
D_bun_p <- function(m, f = "eaf") list(snp = m$rsid, pvalues = m$p, type = "quant", N = N_BUN, MAF = pmin(m[[f]], 1 - m[[f]]))

run2 <- function(D1, D2) {
  r1 <- suppressWarnings(suppressMessages(coloc.abf(D1, D2)))
  r2 <- suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6)))
  a <- pp(r1); b <- pp(r2); top <- r1$results
  data.table(H0_1e5=a[1], H1_1e5=a[2], H2_1e5=a[3], H3_1e5=a[4], H4_1e5=a[5], RCP_1e5=a[5]/(a[4]+a[5]),
             H0_1e6=b[1], H1_1e6=b[2], H2_1e6=b[3], H3_1e6=b[4], H4_1e6=b[5], RCP_1e6=b[5]/(b[4]+b[5]),
             top_snp_H4=top$snp[which.max(top$SNP.PP.H4)], top_snp_PP=max(top$SNP.PP.H4))
}
lead_info <- function(m, pcol1, z2) data.table(lead1 = m$rsid[which.min(m[[pcol1]])], lead1_p = min(m[[pcol1]]),
  lead1_ties = sum(m[[pcol1]] == min(m[[pcol1]])), lead2 = m$rsid[which.max(abs(z2))], lead2_absz = max(abs(z2)),
  lead2_ties = sum(abs(z2) == max(abs(z2))))

pc <- list(); bunres <- list(); cal <- list()
for (k in seq_len(nrow(rec))) {
  R <- rec[k]; es <- R$editing_site; ti <- R$tissue; oc <- R$outcome
  e <- f35e(fread(file.path(SB, paste0("edqtl_cis_", ti, ".tsv"))))[editing_site == es]
  stopifnot(nrow(e) >= 20)
  # ---- (0) positive control: identical to 35 ----
  m <- merge(e, otab[[oc]], by = "rsid")
  stopifnot(!anyDuplicated(m$rsid))   # one row per SNP after the rsID join
  x <- run2(D_ed(m, ti), D_out(m, oc))
  reg_h <- as.numeric(R[, .(H0_1e5,H1_1e5,H2_1e5,H3_1e5,H4_1e5,H0_1e6,H1_1e6,H2_1e6,H3_1e6,H4_1e6)])
  mine <- as.numeric(x[, .(H0_1e5,H1_1e5,H2_1e5,H3_1e5,H4_1e5,H0_1e6,H1_1e6,H2_1e6,H3_1e6,H4_1e6)])
  # registry stores 6 significant digits: compare with a relative tolerance on each posterior
  rel <- max(abs(mine - reg_h) / pmax(abs(reg_h), 1e-300)); absd <- max(abs(mine - reg_h))
  pc[[k]] <- cbind(data.table(record_key = R$record_key, nSNP = nrow(m), registry_nSNP = R$nSNP,
                              max_abs_diff_H = absd, max_rel_diff_H = rel,
                              reproduces = (nrow(m) == R$nSNP && rel < 5e-5)), x)
  say("positive control ", R$record_key, ": nSNP ", nrow(m), " vs ", R$nSNP, "; max|dH| ", signif(absd, 3), "; max rel ", signif(rel, 3))
  # ---- (b1) edQTL vs BUN ----
  mb <- merge(e, bun, by = "rsid"); stopifnot(!anyDuplicated(mb$rsid))
  xb <- run2(D_ed(mb, ti), D_bun(mb))
  li <- lead_info(mb, "pval", mb$beta / mb$se)
  bunres[[length(bunres) + 1]] <- cbind(data.table(record_key = R$record_key, analysis = "edQTL_vs_BUN", input = "primary (beta/se)",
    unit_key = paste(es, ti, "BUN", sep = "|"), nSNP = nrow(mb), trait1 = paste0("edQTL ", es, " ", ti, " (N=", Ned[ti], ")"),
    trait2 = paste0("BUN Wuttke2019 EA quant (N=", N_BUN, ")")), li, xb)
  xbp <- run2(D_ed(mb, ti), D_bun_p(mb))
  bunres[[length(bunres) + 1]] <- cbind(data.table(record_key = R$record_key, analysis = "edQTL_vs_BUN", input = "sensitivity (BUN as P-value+MAF+N)",
    unit_key = paste(es, ti, "BUN", sep = "|"), nSNP = nrow(mb), trait1 = paste0("edQTL ", es, " ", ti), trait2 = "BUN (P-value input)"),
    lead_info(mb, "pval", qnorm(mb$p / 2)), xbp)
  # ---- (b2) eGFR vs BUN on this record's cis-window SNPs ----
  eg <- merge(otab$eGFR[rsid %in% e$rsid], bun, by = "rsid", suffixes = c(".egfr", ".bun")); stopifnot(!anyDuplicated(eg$rsid))
  xe <- run2(list(snp = eg$rsid, beta = eg$beta.egfr, varbeta = eg$se.egfr^2, type = "quant", N = OUT$eGFR$N, MAF = eg$eaf.egfr),
             list(snp = eg$rsid, beta = eg$beta.bun, varbeta = eg$se.bun^2, type = "quant", N = N_BUN, MAF = eg$eaf.bun))
  bunres[[length(bunres) + 1]] <- cbind(data.table(record_key = R$record_key, analysis = "eGFR_vs_BUN", input = "primary (beta/se)",
    unit_key = paste(es, ti, "eGFRxBUN-window", sep = "|"), nSNP = nrow(eg), trait1 = "eGFR CKDGen EA (N=567460)",
    trait2 = paste0("BUN Wuttke2019 EA (N=", N_BUN, ")")),
    data.table(lead1 = eg$rsid[which.max(abs(eg$beta.egfr/eg$se.egfr))], lead1_p = 2*pnorm(-max(abs(eg$beta.egfr/eg$se.egfr))),
               lead1_ties = sum(abs(eg$beta.egfr/eg$se.egfr) == max(abs(eg$beta.egfr/eg$se.egfr))),
               lead2 = eg$rsid[which.max(abs(eg$beta.bun/eg$se.bun))], lead2_absz = max(abs(eg$beta.bun/eg$se.bun)),
               lead2_ties = sum(abs(eg$beta.bun/eg$se.bun) == max(abs(eg$beta.bun/eg$se.bun)))), xe)
  # ---- (a-cal) calibration sensitivity ----
  cf <- calib[editing_site == es & tissue == ti]; stopifnot(nrow(cf) == 1)
  for (cch in c("median", "min", "max")) {
  cc <- switch(cch, median = cf$c_median_zratio, min = cf$zratio_min, max = cf$zratio_max)
  xc <- run2(D_ed(m, ti, se_scale = cc), D_out(m, oc))
  xcb <- run2(D_ed(mb, ti, se_scale = cc), D_bun(mb))
  if (cch == "median") xc_med <- xc
  for (lab in c("record_outcome", "BUN")) {
    base <- if (lab == "record_outcome") x else xb; new <- if (lab == "record_outcome") xc else xcb
    cal[[length(cal) + 1]] <- data.table(record_key = R$record_key, versus = ifelse(lab == "BUN", "BUN", oc),
      method = "coloc.abf", c_choice = cch, c_value = cc,
      c_median = cf$c_median_zratio, n_shared_signif = cf$n_shared_signif, systematic_disagreement = cf$systematic_disagreement,
      disagreement_label = cf$disagreement_label,
      label = "CALIBRATION SENSITIVITY (allpairs SE x c; does not replace primary)",
      H4_1e5_primary = base$H4_1e5, H4_1e5_calibrated = new$H4_1e5, dH4_1e5 = new$H4_1e5 - base$H4_1e5,
      H3_1e5_primary = base$H3_1e5, H3_1e5_calibrated = new$H3_1e5, dH3_1e5 = new$H3_1e5 - base$H3_1e5,
      H012_1e5_primary = base$H0_1e5 + base$H1_1e5 + base$H2_1e5, H012_1e5_calibrated = new$H0_1e5 + new$H1_1e5 + new$H2_1e5,
      H4_1e6_primary = base$H4_1e6, H4_1e6_calibrated = new$H4_1e6, dH4_1e6 = new$H4_1e6 - base$H4_1e6,
      H3_1e6_primary = base$H3_1e6, H3_1e6_calibrated = new$H3_1e6, dH3_1e6 = new$H3_1e6 - base$H3_1e6,
      H0_1e5_cal = new$H0_1e5, H1_1e5_cal = new$H1_1e5, H2_1e5_cal = new$H2_1e5,
      H0_1e6_cal = new$H0_1e6, H1_1e6_cal = new$H1_1e6, H2_1e6_cal = new$H2_1e6)
  }
  }
  xc <- xc_med
  say("BUN coloc ", R$record_key, ": nSNP ", nrow(mb), " H4(1e-5)=", signif(xb$H4_1e5, 3), " H3=", signif(xb$H3_1e5, 3),
      "; eGFRxBUN nSNP ", nrow(eg), " H4=", signif(xe$H4_1e5, 3), "; calibrated H4 vs ", oc, " ", signif(x$H4_1e5, 3), "->", signif(xc$H4_1e5, 3))
}
PC <- rbindlist(pc); B <- rbindlist(bunres, fill = TRUE); C <- rbindlist(cal)
# materiality per record x trait across the swept c range (see header)
side <- function(v) v >= 0.8
C[, material_for_coloc := any(side(H4_1e5_calibrated) != side(H4_1e5_primary) | side(H4_1e6_calibrated) != side(H4_1e6_primary) |
                              side(H3_1e5_calibrated) != side(H3_1e5_primary) | side(H3_1e6_calibrated) != side(H3_1e6_primary) |
                              abs(dH4_1e5) > 0.1 | abs(dH4_1e6) > 0.1), by = .(record_key, versus)]
C[, H4_1e5_range_over_c := sprintf("%.3g-%.3g", min(H4_1e5_calibrated), max(H4_1e5_calibrated)), by = .(record_key, versus)]
C[, H4_1e6_range_over_c := sprintf("%.3g-%.3g", min(H4_1e6_calibrated), max(H4_1e6_calibrated)), by = .(record_key, versus)]
C[, materiality_rule := "material if, for any c in [c_min, c_max] and either p12, calibrated H4 or H3 crosses 0.8 relative to primary, or |dH4|>0.1"]
fwrite(PC, file.path(P24, "positive_control_coloc.tsv"), sep = "\t")
fwrite(B, file.path(P24, "bun_coloc.tsv"), sep = "\t")
fwrite(C, file.path(P24, "calib_sensitivity.tsv"), sep = "\t")
say("positive control reproduces for all records: ", all(PC$reproduces))
stopifnot(all(PC$reproduces))
say("WROTE positive_control_coloc.tsv (", nrow(PC), "), bun_coloc.tsv (", nrow(B), "), calib_sensitivity.tsv (", nrow(C), ")")
