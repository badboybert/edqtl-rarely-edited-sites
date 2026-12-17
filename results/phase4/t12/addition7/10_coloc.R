# Author: Bertrand Chin-Ming Tan
# T12 Addition 7 (addition7/PLAN.md): MYOZ1 eQTL (eQTL Catalogue QTD000251, GTEx atrial appendage) against heart failure and
# atrial fibrillation, settings of scripts/35_coloc_full_posteriors.R; TRAP1 eQTL by eGFR read from the existing phase 2 table.
# Run: "C:/Program Files/R/R-4.4.1/bin/Rscript.exe" results/phase4/t12/addition7/10_coloc.R
suppressMessages({library(coloc); library(data.table)})
args <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
T12 <- normalizePath(file.path(HERE, "..")); ROOT <- normalizePath(file.path(HERE, "..", "..", "..", ".."))
OUT <- list(HF = list(N = 241501, s = 0.108), AF = list(N = 1030836, s = 0.059))          # scripts/35 constants
grade <- function(h) {                                                                     # scripts/36_build_registry.py, grade()
  h3 <- h[4]; h4 <- h[5]; rcp <- if (h3 + h4 > 0) h4 / (h3 + h4) else NA
  if (h4 >= 0.80 && h4 / max(h3, 1e-9) >= 5) return("Strong")
  if (h4 >= 0.50 && rcp >= 0.66) return("Moderate")
  if (rcp >= 0.50 && h4 >= 0.20) return("Suggestive")
  if (h3 >= 0.80) return("Distinct")
  if (sum(h[1:3]) >= 0.80) "LowPower" else "Ambiguous"
}
lab <- function(tier) if (tier %in% c("Strong", "Moderate")) paste0("SHARED (", tier, ")") else if (tier == "Distinct") "DISTINCT" else paste0("UNDECIDED (", tier, ")")
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")])

e <- fread(file.path(T12, "locus_plots", "eqtl_MYOZ1_QTD000251.tsv"))
stopifnot(all(e$molecular_trait_id == "ENSG00000177791"), all(e$chromosome == 10))
setnames(e, names(e), gsub('["]', "", names(e))); stopifnot("rsid" %in% names(e)); n_rows <- nrow(e); e <- e[se > 0 & maf > 0 & maf < 1]; e[, rsid := gsub('["]', "", rsid)]; stopifnot(all(grepl("^rs[0-9]+$", e$rsid) | e$rsid %in% c("NA", "")))
SITE <- 73637911; stopifnot(min(e$position) >= SITE - 1e6, max(e$position) <= SITE + 1e6)
res <- list(); top <- list()
for (o in names(OUT)) {
  od <- fread(file.path(ROOT, "results", "stageB", paste0("outcome_", o, ".tsv")))
  od <- od[grepl("^rs", rsid) & !is.na(beta) & !is.na(se) & se > 0 & eaf > 0 & eaf < 1]; od <- od[!duplicated(rsid)]
  m <- merge(e, od, by = "rsid", suffixes = c("_e", "_o")); n_join <- nrow(m)
  setorder(m, variant, rsid); m <- m[!duplicated(variant)]; stopifnot(nrow(m) >= 20, !anyDuplicated(m$variant))
  D1 <- list(snp = m$variant, beta = m$beta_e, varbeta = m$se_e^2, type = "quant", N = max(m$an) / 2, MAF = m$maf)
  D2 <- list(snp = m$variant, beta = m$beta_o, varbeta = m$se_o^2, type = "cc", N = OUT[[o]]$N, s = OUT[[o]]$s, MAF = m$eaf)
  r1 <- suppressWarnings(suppressMessages(coloc.abf(D1, D2))); r2 <- suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6)))
  a <- pp(r1); b <- pp(r2); zo <- m$beta_o / m$se_o; ie <- which.min(m$pvalue); io <- which.max(abs(zo)); it <- which.max(r1$results$SNP.PP.H4)
  ia <- which.min(e$pvalue)
  res[[o]] <- data.table(locus = "MYOZ1", expression = "MYOZ1 eQTL, GTEx atrial appendage (eQTL Catalogue QTD000251)", outcome = o,
    eqtl_rows_in_region = n_rows, eqtl_variants_after_filters = uniqueN(e$variant), rows_after_join = n_join, shared_variants = nrow(m), N_eqtl = max(m$an) / 2,
    H0_1e5 = a[1], H1_1e5 = a[2], H2_1e5 = a[3], H3_1e5 = a[4], H4_1e5 = a[5], H0_1e6 = b[1], H1_1e6 = b[2], H2_1e6 = b[3], H3_1e6 = b[4], H4_1e6 = b[5],
    tier_1e5 = grade(a), tier_1e6 = grade(b), label_default = lab(grade(a)), label_conservative = lab(grade(b)),
    eqtl_lead_shared = m$variant[ie], eqtl_lead_shared_rsid = m$rsid[ie], eqtl_lead_shared_p = m$pvalue[ie],
    eqtl_lead_region = e$variant[ia], eqtl_lead_region_p = e$pvalue[ia], eqtl_lead_region_is_shared = e$variant[ia] %in% m$variant,
    outcome_lead = m$variant[io], outcome_lead_rsid = m$rsid[io], outcome_lead_p = 2 * pnorm(-abs(zo[io])),
    top_snp_H4 = r1$results$snp[it], top_snp_PP_H4 = r1$results$SNP.PP.H4[it])
  fwrite(m[, .(variant, rsid, position, maf, beta_e, se_e, pvalue, an, beta_o, se_o, eaf)], file.path(HERE, paste0("harm_MYOZ1_eqtl_", o, ".tsv")), sep = "\t")
}
R <- rbindlist(res); fwrite(R, file.path(HERE, "myoz1_eqtl_coloc.tsv"), sep = "\t")

# ---- TRAP1: existing rows, not recomputed ----
pc <- fread(file.path(ROOT, "results", "phase2", "p26_dnase1", "pairwise_coloc.tsv"))
tr <- pc[trait1 == "eQTL:TRAP1:Adipose-Subcutaneous" & grepl("^GWAS:eGFR", trait2)]
stopifnot(nrow(tr) >= 1)
tr[, `:=`(tier_default_by_grade = mapply(function(a, b, c, d, e) grade(c(a, b, c, d, e)), H0_1e5, H1_1e5, H2_1e5, H3_1e5, H4_1e5),
          tier_conservative_by_grade = mapply(function(a, b, c, d, e) grade(c(a, b, c, d, e)), H0_1e6, H1_1e6, H2_1e6, H3_1e6, H4_1e6))]
tr[, `:=`(label_default = sapply(tier_default_by_grade, lab), label_conservative = sapply(tier_conservative_by_grade, lab))]
fwrite(tr, file.path(HERE, "trap1_eqtl_egfr_existing_rows.tsv"), sep = "\t")
options(width = 250)
print(R[, .(outcome, eqtl_variants_after_filters, shared_variants, N_eqtl, H3_1e5, H4_1e5, H3_1e6, H4_1e6, label_default, label_conservative)])
print(R[, .(outcome, eqtl_lead_shared_rsid, eqtl_lead_shared_p, eqtl_lead_region_p, eqtl_lead_region_is_shared, outcome_lead_rsid, outcome_lead_p, top_snp_H4, top_snp_PP_H4)])
print(R[, .(outcome, H0_1e5, H1_1e5, H2_1e5, H0_1e6, H1_1e6, H2_1e6)])
print(tr[, .(window_kb, input2, scale, se_multiplier1, se_multiplier2, nSNP, H3_1e5, H4_1e5, H3_1e6, H4_1e6, label_default, label_conservative, lead1_rsid, lead1_p, lead2_rsid, lead2_p)])
cat("coloc version", as.character(packageVersion("coloc")), "\n")
