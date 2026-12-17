# Phase 1 (review C04/C08): re-run the Stage-B coloc.abf grid with the IDENTICAL inputs, loop and
# priors as 11_coloc_stageB.R, but keep the FULL posterior (H0-H4) at the default prior
# (p12 = 1e-5) AND the conservative prior (p12 = 1e-6), plus the per-record lead variants and
# the top shared-variant SNP. Reproduction of the stored results is asserted downstream
# (36_build_registry.py). Resumable: rows are appended per record and finished keys skipped.
# Run from edQTL_CKM/:  Rscript scripts/35_coloc_full_posteriors.R
suppressMessages({library(coloc); library(data.table)})
SB <- "results/stageB"
OUTF <- file.path(SB, "coloc_full_posteriors.tsv"); PART <- paste0(OUTF, ".partial")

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

hits <- fread(file.path(SB, "..", "mr_screen_hits_annotated.tsv"))
otab <- list()
for (o in names(OUT)) { f <- file.path(SB, paste0("outcome_", o, ".tsv"))
  if (file.exists(f)) { d <- fread(f); d <- d[grepl("^rs", rsid) & !is.na(beta) & !is.na(se) & se > 0 & eaf > 0 & eaf < 1]
    otab[[o]] <- d[!duplicated(rsid)] } }
etab <- list()
for (t in unique(hits$tissue)) { f <- file.path(SB, paste0("edqtl_cis_", t, ".tsv"))
  if (file.exists(f)) { d <- fread(f); d <- d[grepl("^rs", rsid) & !is.na(slope_se) & slope_se > 0 & maf > 0 & maf < 1]
    etab[[t]] <- d } }

done <- character()
if (file.exists(PART)) { p <- fread(PART); done <- p[, paste(editing_site, tissue, outcome)] }
cat(sprintf("resume: %d records already done\n", length(done)))

pp <- function(r) as.numeric(r$summary[c("PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")])
hh <- unique(hits[, .(editing_site, tissue, outcome, gene, recoding)])
n_new <- 0
for (k in seq_len(nrow(hh))) {
  es <- hh$editing_site[k]; ti <- hh$tissue[k]; oc <- hh$outcome[k]
  if (paste(es, ti, oc) %in% done) next
  ed <- etab[[ti]]; od <- otab[[oc]]; if (is.null(ed) || is.null(od)) next
  e <- ed[editing_site == es]; if (nrow(e) < 20) next
  m <- merge(e, od, by = "rsid"); if (nrow(m) < 20) next
  D1 <- list(snp=m$rsid, beta=m$slope, varbeta=m$slope_se^2, type="quant", N=unname(Ned[ti]), MAF=m$maf)
  oo <- OUT[[oc]]
  D2 <- if (oo$type == "cc") list(snp=m$rsid, beta=m$beta, varbeta=m$se^2, type="cc", N=oo$N, s=oo$s, MAF=m$eaf) else
                             list(snp=m$rsid, beta=m$beta, varbeta=m$se^2, type="quant", N=oo$N, MAF=m$eaf)
  r1 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2))), error = function(e) NULL)
  r2 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6))), error = function(e) NULL)
  if (is.null(r1) || is.null(r2)) next
  a <- pp(r1); b <- pp(r2)
  zo <- m$beta / m$se
  top <- r1$results
  row <- data.table(editing_site=es, tissue=ti, outcome=oc, gene=hh$gene[k], recoding=hh$recoding[k], nSNP=nrow(m),
    H0_1e5=a[1], H1_1e5=a[2], H2_1e5=a[3], H3_1e5=a[4], H4_1e5=a[5],
    H0_1e6=b[1], H1_1e6=b[2], H2_1e6=b[3], H3_1e6=b[4], H4_1e6=b[5],
    ed_lead=m$rsid[which.min(m$pval)], ed_lead_p=min(m$pval),
    out_lead=m$rsid[which.max(abs(zo))], out_lead_p=2 * pnorm(-max(abs(zo))),
    top_snp_H4=top$snp[which.max(top$SNP.PP.H4)], top_snp_PP=max(top$SNP.PP.H4))
  fwrite(row, PART, sep = "\t", append = file.exists(PART))
  n_new <- n_new + 1
  if (n_new %% 50 == 0) cat(sprintf("progress: %d new records (%d/%d keys scanned)\n", n_new, k, nrow(hh)))
}
res <- fread(PART)
stopifnot(!anyDuplicated(res[, paste(editing_site, tissue, outcome)]))
fwrite(res, OUTF, sep = "\t")
cat(sprintf("WROTE %s: %d records (%d new this run)\n", OUTF, nrow(res), n_new))
