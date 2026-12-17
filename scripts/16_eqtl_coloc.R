# eQTL/sQTL-coloc confirmation for survivors covered by the eQTL Catalogue mirror.
# If eQTL/sQTL does NOT coloc with the outcome (while edQTL does) -> editing-specific confirmed by coloc.
suppressMessages({library(coloc); library(data.table)})
EC <- "results/stageB/eqtlcat"; OUTP <- "results/stageB"
OUT <- list(HF=list(N=241501,s=0.108), AF=list(N=1030836,s=0.059),
            Stroke=list(N=1308460,s=0.084), NAFLD=list(N=778614,s=0.011))
Nqtl <- c(artery_tibial=584, adipose_subcutaneous=581, pancreas=305, liver=208, artery_aorta=387)

col <- function(qfile, tis, outcome, edPP4, label){
  q <- fread(file.path(EC,qfile))
  q <- q[grepl("^rs",rsid) & !is.na(beta) & !is.na(se) & se>0 & maf>0 & maf<1]
  o <- fread(file.path(OUTP,paste0("outcome_",outcome,".tsv")))
  o <- o[grepl("^rs",rsid) & !is.na(beta) & !is.na(se) & se>0 & eaf>0 & eaf<1][!duplicated(rsid)]
  oo <- OUT[[outcome]]
  best <- -1; bestpheno <- NA; nsnp<-0
  phenos <- if("molecular_trait_id" %in% names(q)) unique(q$molecular_trait_id) else "gene"
  for(ph in phenos){
    qq <- if(ph=="gene") q else q[molecular_trait_id==ph]
    qq <- qq[!duplicated(rsid)]
    m <- merge(qq, o, by="rsid", suffixes=c(".q",".o"))
    if(nrow(m)<20) next
    D1 <- list(snp=m$rsid, beta=m$beta.q, varbeta=m$se.q^2, type="quant", N=unname(Nqtl[tis]), MAF=m$maf)
    D2 <- list(snp=m$rsid, beta=m$beta.o, varbeta=m$se.o^2, type="cc", N=oo$N, s=oo$s, MAF=m$eaf)
    r <- suppressWarnings(coloc.abf(D1,D2)); h4<-r$summary["PP.H4.abf"]
    if(h4>best){best<-h4; bestpheno<-ph; nsnp<-nrow(m)}
  }
  cat(sprintf("%-28s nSNP=%d  QTL-coloc PP.H4=%.3f  vs edQTL PP.H4=%.2f  => %s\n",
      label, nsnp, best, edPP4,
      ifelse(best<0.5,"QTL does NOT coloc -> editing-specific supported",
             ifelse(best>=0.8,"QTL ALSO colocalizes -> shared/expression","ambiguous"))))
}
cat("=== eQTL/sQTL-coloc confirmation (eQTL Catalogue GTEx mirror) ===\n")
col("EIF2AK2_artery_tibial_eqtl.tsv","artery_tibial","HF",0.69,"EIF2AK2 eQTL x HF")
col("MYO1C_adipose_subcutaneous_sqtl.tsv","adipose_subcutaneous","Stroke",0.93,"MYO1C sQTL x Stroke")
col("TCEA3_pancreas_sqtl.tsv","pancreas","AF",0.77,"TCEA3 sQTL x AF")
cat("\nNOT COVERED by mirror (no eQTL/sQTL returned): APOC1, BPNT1, RUFY3, MDM4 -> variant-overlap specificity stands; full eQTL-coloc needs GTEx allpairs (requester-pays).\n")
