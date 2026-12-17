# Item 2: p12 prior-sensitivity for the 4-locus kidney causal core (all eGFR).
# coloc.abf is LD-free (uses z^2) => robust to LD panel by construction; the one
# tunable that can move PP.H4 is the shared-prior p12. Sweep it and report stability.
suppressMessages({library(coloc); library(data.table)})
SB <- "results/stageB"
Ned <- c("Adipose-Subcutaneous"=581,"Artery-Tibial"=584,"Pancreas"=305)
# 4 core loci (from causal_candidates.tsv / tiered_candidates.tsv), all eGFR/quant
core <- data.table(
  gene    =c("CELA2B","ALDOA","DNASE1","RABGEF1"),
  tissue  =c("Pancreas","Artery-Tibial","Adipose-Subcutaneous","Artery-Tibial"),
  site    =c("chr1_15490612","chr16_30068553","chr16_3678761","chr7_66740097"),
  reported=c(0.934,0.627,0.986,0.843))
Neg <- 567460  # eGFR quant

egfr <- fread(file.path(SB,"outcome_eGFR.tsv"))
egfr <- egfr[grepl("^rs",rsid)&!is.na(beta)&!is.na(se)&se>0&eaf>0&eaf<1][!duplicated(rsid)]
p12grid <- c(1e-7,5e-7,1e-6,5e-6,1e-5)

out <- list(); i<-0
for(k in 1:nrow(core)){
  ed <- fread(file.path(SB,paste0("edqtl_cis_",core$tissue[k],".tsv")))
  ed <- ed[grepl("^rs",rsid)&!is.na(slope_se)&slope_se>0&maf>0&maf<1]
  e  <- ed[editing_site==core$site[k]]
  m  <- merge(e,egfr,by="rsid")
  if(nrow(m)<20){ cat(core$gene[k],"SKIP nSNP=",nrow(m),"\n"); next }
  D1 <- list(snp=m$rsid,beta=m$slope,varbeta=m$slope_se^2,type="quant",N=unname(Ned[core$tissue[k]]),MAF=m$maf)
  D2 <- list(snp=m$rsid,beta=m$beta,varbeta=m$se^2,type="quant",N=Neg,MAF=m$eaf)
  for(p12 in p12grid){
    r <- suppressWarnings(coloc.abf(D1,D2,p12=p12))
    s <- r$summary
    i<-i+1; out[[i]] <- data.table(gene=core$gene[k],tissue=core$tissue[k],nSNP=nrow(m),
      p12=p12, PP.H3=round(s["PP.H3.abf"],3), PP.H4=round(s["PP.H4.abf"],3),
      reported=core$reported[k])
  }
}
res <- rbindlist(out)
fwrite(res,file.path(SB,"p12_sensitivity.tsv"),sep="\t")
cat("\n=== p12 sensitivity (PP.H4 by prior) ===\n")
print(dcast(res, gene+tissue+nSNP+reported ~ p12, value.var="PP.H4"))
cat("\nRange of PP.H4 across p12 in [1e-7,1e-5]:\n")
print(res[,.(minH4=min(PP.H4),maxH4=max(PP.H4),span=round(max(PP.H4)-min(PP.H4),3)),by=gene])
cat("\nWROTE",file.path(SB,"p12_sensitivity.tsv"),"\n")
