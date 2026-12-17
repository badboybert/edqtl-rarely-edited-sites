# Is the p12=1e-6 "collapse" evidence-AGAINST coloc (H3/distinct) or just under-power (H0-H2)?
# Re-run the 218 Strong/Moderate loci at p12=1e-6 capturing the FULL PP vector, then classify
# by the power-robust RCP = H4/(H3+H4). Distinguishes "shared-underpowered" from "distinct-leaning".
suppressMessages({library(coloc); library(data.table)})
SB <- "results/stageB"
Ned <- c("Adipose-Subcutaneous"=581,"Artery-Tibial"=584,"Whole-Blood"=670,"Liver"=208,
  "Pancreas"=305,"Adipose-Visceral-Omentum"=469,"Artery-Aorta"=387,"Heart-Atrial-Appendage"=372,
  "Heart-Left-Ventricle"=386,"Artery-Coronary"=213,"Kidney-Cortex"=73)
OUT <- list(HF=list(type="cc",N=241501,s=0.108),AF=list(type="cc",N=1030836,s=0.059),
  Stroke=list(type="cc",N=1308460,s=0.084),NAFLD=list(type="cc",N=778614,s=0.011),
  eGFR=list(type="quant",N=567460),CKD=list(type="cc",N=480698,s=0.086))
res <- fread(file.path(SB,"coloc_stageB_results.tsv")); sm <- res[tier %in% c("Strong","Moderate")]
otab<-list(); for(o in names(OUT)){f<-file.path(SB,paste0("outcome_",o,".tsv"))
  if(file.exists(f)){d<-fread(f);otab[[o]]<-d[grepl("^rs",rsid)&!is.na(beta)&se>0&eaf>0&eaf<1][!duplicated(rsid)]}}
etab<-list(); for(t in unique(sm$tissue)){f<-file.path(SB,paste0("edqtl_cis_",t,".tsv"))
  if(file.exists(f)){d<-fread(f);etab[[t]]<-d[grepl("^rs",rsid)&!is.na(slope_se)&slope_se>0&maf>0&maf<1]}}
rows<-list(); i<-0
for(k in seq_len(nrow(sm))){
  es<-sm$editing_site[k]; ti<-sm$tissue[k]; oc<-sm$outcome[k]
  ed<-etab[[ti]]; od<-otab[[oc]]; if(is.null(ed)||is.null(od)) next
  e<-ed[editing_site==es]; if(nrow(e)<20) next
  m<-merge(e,od,by="rsid"); if(nrow(m)<20) next
  D1<-list(snp=m$rsid,beta=m$slope,varbeta=m$slope_se^2,type="quant",N=unname(Ned[ti]),MAF=m$maf)
  oo<-OUT[[oc]]
  D2<-if(oo$type=="cc") list(snp=m$rsid,beta=m$beta,varbeta=m$se^2,type="cc",N=oo$N,s=oo$s,MAF=m$eaf) else
      list(snp=m$rsid,beta=m$beta,varbeta=m$se^2,type="quant",N=oo$N,MAF=m$eaf)
  r<-tryCatch(suppressWarnings(coloc.abf(D1,D2,p12=1e-6)),error=function(e)NULL); if(is.null(r))next
  s<-r$summary; h3<-s["PP.H3.abf"]; h4<-s["PP.H4.abf"]; lp<-s["PP.H0.abf"]+s["PP.H1.abf"]+s["PP.H2.abf"]
  rcp<-if((h3+h4)>0) h4/(h3+h4) else NA
  cls<-if(!is.na(rcp)&&rcp>=0.66) "shared-leaning(RCP>=.66)" else if(h3>=h4) "distinct-leaning(H3>=H4)" else "ambiguous"
  i<-i+1; rows[[i]]<-data.table(gene=sm$gene[k],outcome=oc,tier_1e5=sm$tier[k],
    H4_1e6=round(h4,3),H3_1e6=round(h3,3),lowpower=round(lp,3),RCP_1e6=round(rcp,3),class_1e6=cls)
}
o<-rbindlist(rows); fwrite(o,file.path(SB,"p12_rcp_resource.tsv"),sep="\t")
cat("\n=== At conservative p12=1e-6: is the drop evidence-against or under-power? ===\n")
cat("Strong@1e-5 (n=",sum(o$tier_1e5=="Strong"),"):\n",sep="")
print(o[tier_1e5=="Strong",.N,by=class_1e6][order(-N)])
cat("\nStrong@1e-5 with lowpower>=0.5 (pure under-power):",sum(o$tier_1e5=="Strong"&o$lowpower>=0.5),"\n")
cat("Strong@1e-5 that become DISTINCT (H3>=0.8, real evidence-against):",sum(o$tier_1e5=="Strong"&o$H3_1e6>=0.8),"\n")
cat("Strong@1e-5 still shared-leaning RCP>=0.66:",sum(o$tier_1e5=="Strong"&o$RCP_1e6>=0.66),"\n")
cat("\nAll 218 S/M: RCP>=0.66:",sum(o$RCP_1e6>=0.66,na.rm=T)," distinct-leaning(H3>=H4):",sum(o$H3_1e6>=o$H4_1e6)," Distinct(H3>=.8):",sum(o$H3_1e6>=0.8),"\n")
cat("WROTE",file.path(SB,"p12_rcp_resource.tsv"),"\n")
