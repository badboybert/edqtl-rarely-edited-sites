# Coloc proof-of-concept: PNMT recoding-edQTL (Heart-Atrial-Appendage, editing site chr17_39670286)
# vs AF and HF. Program rule: colocalized iff PP.H4>=0.80 AND PP.H4/PP.H3>=5.
suppressMessages({library(coloc); library(data.table)})
E <- "data/edqtl/allpairs_extracts"
ed <- fread(file.path(E,"PNMT_edqtl.tsv"))
setnames(ed,"variant_id","rsid")
ed <- ed[grepl("^rs",rsid) & !is.na(slope_se) & slope_se>0 & maf>0 & maf<1]
ed <- ed[!duplicated(rsid)]
cat("edQTL PNMT cis SNPs:",nrow(ed),"\n")

run <- function(f, Ncase, Ntot, label){
  o <- fread(file.path(E,f))
  o <- o[!is.na(beta) & !is.na(se) & se>0 & eaf>0 & eaf<1]
  o <- o[!duplicated(rsid)]
  m <- merge(ed, o, by="rsid")
  D1 <- list(snp=m$rsid, beta=m$slope, varbeta=m$slope_se^2, type="quant", N=372, MAF=m$maf)
  D2 <- list(snp=m$rsid, beta=m$beta, varbeta=m$se^2, type="cc", N=Ntot, s=Ncase/Ntot, MAF=m$eaf)
  r <- suppressWarnings(coloc.abf(D1, D2))
  s <- r$summary
  h4 <- s["PP.H4.abf"]; h3 <- s["PP.H3.abf"]
  pass <- (h4>=0.80) && (h4/max(h3,1e-12)>=5)
  cat(sprintf("\n=== %s ===\n nSNP=%d  PP.H0=%.3f H1=%.3f H2=%.3f H3=%.3f H4=%.3f  H4/H3=%.1f  => %s\n",
      label, nrow(m), s["PP.H0.abf"],s["PP.H1.abf"],s["PP.H2.abf"],h3,h4, h4/max(h3,1e-12),
      ifelse(pass,"COLOCALIZED","not colocalized")))
  res <- as.data.table(r$results)
  h4col <- grep("PP.H4", names(res), value=TRUE)[1]
  if(!is.na(h4col)){ setorderv(res, h4col, order=-1)
    cat(" top SNP by PP.H4:", res$snp[1], sprintf("(%.3f)\n", res[[h4col]][1])) }
  invisible(s)
}
run("PNMT_AF.tsv", 60620, 1030836, "PNMT edQTL x AF")
run("PNMT_HF.tsv", 26184, 241501,  "PNMT edQTL x HF")
