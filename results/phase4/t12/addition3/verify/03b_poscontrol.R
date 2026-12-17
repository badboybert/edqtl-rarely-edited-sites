# positive control (C3): identify the nine tissues from the counts and reproduce 6998/7567, 2029/4066
load("results/phase4/t12/addition3/verify/agg.RData")
for (flt in c("existing-table sites only","all host sites")) {
  e <- st[st$assessable & (flt=="all host sites" | (!is.na(st$in_existing) & st$in_existing=="Y")),]
  a <- aggregate(cbind(mz=e$median==0, mz_opp=e$median==0&e$opp, mp=e$median>0, mp_opp=e$median>0&e$opp) ~ tissue, data=e, FUN=sum)
  cand <- a$tissue[grepl("Adipose|Artery|Heart|Kidney|Liver|Pancreas|Whole|Muscle|Spleen|Thyroid|Nerve|Lung|Colon|Stomach|Small|Adrenal", a$tissue)]
  cb <- combn(length(cand), 9); A <- as.matrix(a[match(cand,a$tissue),-1])
  s <- sapply(1:4, function(j) colSums(matrix(A[cb, j], 9)))
  hit <- which(s[,1]==7567 & s[,2]==6998 & s[,3]==4066 & s[,4]==2029)
  cat(flt, ": candidate tissues", length(cand), "; 9-subsets", ncol(cb), "; exact hits", length(hit), "\n")
  for (h in hit) cat("   ", paste(cand[cb[,h]], collapse=", "), "\n")
}
