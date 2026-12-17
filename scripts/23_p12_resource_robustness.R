# Item 2 (resource-wide): re-run coloc.abf at the CONSERVATIVE p12=1e-6 for every
# Strong/Moderate locus from the stored resource (which used the coloc default p12=1e-5),
# and tabulate tier migration. Answers "is the Strong tier prior-robust?"
suppressMessages({library(coloc); library(data.table)})
SB <- "results/stageB"
Ned <- c("Adipose-Subcutaneous"=581,"Artery-Tibial"=584,"Whole-Blood"=670,"Liver"=208,
  "Pancreas"=305,"Adipose-Visceral-Omentum"=469,"Artery-Aorta"=387,"Heart-Atrial-Appendage"=372,
  "Heart-Left-Ventricle"=386,"Artery-Coronary"=213,"Kidney-Cortex"=73)
OUT <- list(
  HF=list(type="cc",N=241501,s=0.108), AF=list(type="cc",N=1030836,s=0.059),
  Stroke=list(type="cc",N=1308460,s=0.084), NAFLD=list(type="cc",N=778614,s=0.011),
  eGFR=list(type="quant",N=567460), CKD=list(type="cc",N=480698,s=0.086))
grade <- function(h3,h4,low){
  rcp <- if((h3+h4)>0) h4/(h3+h4) else NA_real_
  tier <- if(!is.na(h4)&&h4>=0.80&&h4/max(h3,1e-9)>=5) "Strong"
    else if(!is.na(h4)&&h4>=0.50&&!is.na(rcp)&&rcp>=0.66) "Moderate"
    else if(!is.na(rcp)&&rcp>=0.50&&h4>=0.20) "Suggestive"
    else if(!is.na(h3)&&h3>=0.80) "Distinct"
    else if(low) "LowPower" else "Ambiguous"
  list(rcp=rcp,tier=tier)
}
res <- fread(file.path(SB,"coloc_stageB_results.tsv"))
sm  <- res[tier %in% c("Strong","Moderate")]
otab<-list(); for(o in names(OUT)){f<-file.path(SB,paste0("outcome_",o,".tsv"))
  if(file.exists(f)){d<-fread(f);d<-d[grepl("^rs",rsid)&!is.na(beta)&!is.na(se)&se>0&eaf>0&eaf<1];otab[[o]]<-d[!duplicated(rsid)]}}
etab<-list(); for(t in unique(sm$tissue)){f<-file.path(SB,paste0("edqtl_cis_",t,".tsv"))
  if(file.exists(f)){d<-fread(f);d<-d[grepl("^rs",rsid)&!is.na(slope_se)&slope_se>0&maf>0&maf<1];etab[[t]]<-d}}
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
  s<-r$summary; low<-(s["PP.H0.abf"]+s["PP.H1.abf"]+s["PP.H2.abf"])>=0.80
  g<-grade(s["PP.H3.abf"],s["PP.H4.abf"],low)
  i<-i+1; rows[[i]]<-data.table(editing_site=es,tissue=ti,outcome=oc,gene=sm$gene[k],
    tier_1e5=sm$tier[k],PP.H4_1e5=sm$PP.H4[k],PP.H4_1e6=round(s["PP.H4.abf"],3),tier_1e6=g$tier)
}
o<-rbindlist(rows)
fwrite(o,file.path(SB,"p12_resource_robustness.tsv"),sep="\t")
cat("\n=== tier migration 1e-5 (default) -> 1e-6 (conservative) ===\n")
print(o[,.N,by=.(tier_1e5,tier_1e6)][order(tier_1e5,-N)])
cat("\n=== survival: of Strong@1e-5, how many stay Strong/Moderate@1e-6 ===\n")
st<-o[tier_1e5=="Strong"]; mo<-o[tier_1e5=="Moderate"]
cat(sprintf("Strong@1e-5 n=%d -> Strong@1e-6=%d, Moderate@1e-6=%d, below=%d\n",
  nrow(st),sum(st$tier_1e6=="Strong"),sum(st$tier_1e6=="Moderate"),sum(!st$tier_1e6%in%c("Strong","Moderate"))))
cat(sprintf("Moderate@1e-5 n=%d -> S/M@1e-6=%d, below=%d\n",
  nrow(mo),sum(mo$tier_1e6%in%c("Strong","Moderate")),sum(!mo$tier_1e6%in%c("Strong","Moderate"))))
cat("\nWROTE",file.path(SB,"p12_resource_robustness.tsv"),"\n")
