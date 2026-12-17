# Stage B graded coloc (coloc.abf) across all MR-screen hits.
# Relaxed-but-principled scheme for underpowered edQTLs: report tiers + RCP=H4/(H3+H4),
# never a single hard gate. coloc.abf is allele-orientation invariant (uses z^2).
suppressMessages({library(coloc); library(data.table)})
# run from edQTL_CKM/
SB <- "results/stageB"

# GTEx v8 tissue sample sizes (approx) for edQTL (type=quant)
Ned <- c("Adipose-Subcutaneous"=581,"Artery-Tibial"=584,"Whole-Blood"=670,"Liver"=208,
  "Pancreas"=305,"Adipose-Visceral-Omentum"=469,"Artery-Aorta"=387,"Heart-Atrial-Appendage"=372,
  "Heart-Left-Ventricle"=386,"Artery-Coronary"=213,"Kidney-Cortex"=73)
# outcome N and case-fraction s (cc) or type quant
OUT <- list(
  HF   =list(type="cc",  N=241501, s=0.108),
  AF   =list(type="cc",  N=1030836,s=0.059),
  Stroke=list(type="cc", N=1308460,s=0.084),
  NAFLD=list(type="cc",  N=778614, s=0.011),
  eGFR =list(type="quant",N=567460),
  CKD  =list(type="cc",  N=480698, s=0.086))

hits <- fread(file.path(SB,"..","mr_screen_hits_annotated.tsv"))
# cache outcome tables
otab <- list()
for(o in names(OUT)){ f<-file.path(SB,paste0("outcome_",o,".tsv"))
  if(file.exists(f)){ d<-fread(f); d<-d[grepl("^rs",rsid)&!is.na(beta)&!is.na(se)&se>0&eaf>0&eaf<1]
    otab[[o]]<-d[!duplicated(rsid)] } }
# cache edQTL cis per tissue
etab <- list()
for(t in unique(hits$tissue)){ f<-file.path(SB,paste0("edqtl_cis_",t,".tsv"))
  if(file.exists(f)){ d<-fread(f); d<-d[grepl("^rs",rsid)&!is.na(slope_se)&slope_se>0&maf>0&maf<1]
    etab[[t]]<-d } }

grade <- function(h3,h4,low){
  rcp <- if((h3+h4)>0) h4/(h3+h4) else NA_real_
  tier <- if(!is.na(h4)&&h4>=0.80&&h4/max(h3,1e-9)>=5) "Strong"
    else if(!is.na(h4)&&h4>=0.50&&!is.na(rcp)&&rcp>=0.66) "Moderate"
    else if(!is.na(rcp)&&rcp>=0.50&&h4>=0.20) "Suggestive"
    else if(!is.na(h3)&&h3>=0.80) "Distinct"
    else if(low) "LowPower" else "Ambiguous"
  list(rcp=rcp,tier=tier)
}

rows <- list(); i<-0
hh <- unique(hits[,.(editing_site,tissue,outcome,gene,recoding)])
for(k in seq_len(nrow(hh))){
  es<-hh$editing_site[k]; ti<-hh$tissue[k]; oc<-hh$outcome[k]
  ed<-etab[[ti]]; od<-otab[[oc]]; if(is.null(ed)||is.null(od)) next
  e<-ed[editing_site==es]; if(nrow(e)<20) next
  m<-merge(e,od,by="rsid"); if(nrow(m)<20) next
  D1<-list(snp=m$rsid,beta=m$slope,varbeta=m$slope_se^2,type="quant",N=unname(Ned[ti]),MAF=m$maf)
  oo<-OUT[[oc]]
  if(oo$type=="cc"){
    D2<-list(snp=m$rsid,beta=m$beta,varbeta=m$se^2,type="cc",N=oo$N,s=oo$s,MAF=m$eaf)
  } else {
    D2<-list(snp=m$rsid,beta=m$beta,varbeta=m$se^2,type="quant",N=oo$N,MAF=m$eaf)
  }
  r<-tryCatch(suppressWarnings(coloc.abf(D1,D2)),error=function(e) NULL); if(is.null(r)) next
  s<-r$summary; low<-(s["PP.H0.abf"]+s["PP.H1.abf"]+s["PP.H2.abf"])>=0.80
  g<-grade(s["PP.H3.abf"],s["PP.H4.abf"],low)
  i<-i+1; rows[[i]]<-data.table(editing_site=es,tissue=ti,outcome=oc,gene=hh$gene[k],
    recoding=hh$recoding[k],nSNP=nrow(m),PP.H3=round(s["PP.H3.abf"],3),PP.H4=round(s["PP.H4.abf"],3),
    RCP=round(g$rcp,3),tier=g$tier)
}
res<-rbindlist(rows)
setorder(res,-PP.H4)
fwrite(res,file.path(SB,"coloc_stageB_results.tsv"),sep="\t")
cat("\n=== tier counts overall ===\n"); print(res[,.N,by=tier][order(-N)])
cat("\n=== tier x outcome ===\n"); print(dcast(res,outcome~tier,value.var="editing_site",fun.aggregate=length))
cat("\n=== Strong/Moderate hits (gene-level, best PP.H4) ===\n")
top<-res[tier %in% c("Strong","Moderate")][order(outcome,-PP.H4)]
print(top[,.(best=max(PP.H4),tier=tier[which.max(PP.H4)],recoding=any(recoding)),by=.(outcome,gene)][order(outcome,-best)])
cat("\nWROTE",file.path(SB,"coloc_stageB_results.tsv"),"\n")
