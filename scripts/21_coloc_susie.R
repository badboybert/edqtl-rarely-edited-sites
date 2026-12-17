# Step 2: coloc.susie (multi-causal-variant) for the BUN-validated causal core: editing x eGFR.
# Allele-harmonize edQTL (effect=alt), eGFR (effect=ea), and 1000G LD to the 1000G A1 allele.
suppressMessages({library(coloc); library(data.table); library(susieR)})
REFDIR <- paste0(Sys.getenv("EDQTL_EXTERNAL", "."), "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
Ned <- c(CELA2B=305, ALDOA=584)  # GTEx Pancreas / Artery-Tibial
NegFR <- 567460

run <- function(gene, chr){
  ed <- fread(sprintf("results/stageB/susie/%s_ed.tsv", gene))       # rsid,ref,alt,maf,slope,slope_se
  eg <- fread(sprintf("results/stageB/susie/%s_egfr.tsv", gene))     # rsid,ea,oa,beta,se
  snps <- readLines(sprintf("results/stageB/susie/%s_ld2.snplist", gene))
  R <- as.matrix(fread(sprintf("results/stageB/susie/%s_ld2.ld", gene)))
  bim <- fread(sprintf("%s/1000G.EUR.QC.%s.bim", REFDIR, chr))       # V2=rsid,V5=A1,V6=A2
  bim <- bim[V2 %in% snps]; setkey(bim, V2)
  colnames(R) <- snps; rownames(R) <- snps
  # common SNPs across all three, in snplist order
  common <- snps[snps %in% ed$rsid & snps %in% eg$rsid]
  ed <- ed[match(common, rsid)]; eg <- eg[match(common, rsid)]
  a1 <- bim[common, V5]; a2 <- bim[common, V6]
  R <- R[common, common]
  # align to 1000G A1: edQTL effect=alt -> flip if alt != A1 ; eGFR effect=ea -> flip if ea != A1
  ed_b <- ifelse(toupper(ed$alt)==toupper(a1), ed$slope, -ed$slope)
  eg_b <- ifelse(toupper(eg$ea)==toupper(a1), eg$beta, -eg$beta)
  # drop SNPs where alleles don't match 1000G {A1,A2} (indels/multiallelic)
  ok <- (toupper(ed$alt)==toupper(a1)|toupper(ed$alt)==toupper(a2)) &
        (toupper(eg$ea)==toupper(a1)|toupper(eg$ea)==toupper(a2))
  common<-common[ok]; ed<-ed[ok]; eg<-eg[ok]; ed_b<-ed_b[ok]; eg_b<-eg_b[ok]; R<-R[ok,ok]
  maf <- pmin(ed$maf, 1-ed$maf); maf <- pmin(pmax(maf, 1e-4), 0.4999)
  D1 <- list(beta=ed_b, varbeta=ed$slope_se^2, snp=common, LD=R, N=unname(Ned[gene]), type="quant", MAF=maf)
  D2 <- list(beta=eg_b, varbeta=eg$se^2,       snp=common, LD=R, N=NegFR,             type="quant", MAF=maf)
  cat(sprintf("\n=== %s (chr%s): %d harmonized SNPs ===\n", gene, chr, length(common)))
  s1 <- tryCatch(runsusie(D1, repeat_until_convergence=FALSE, max_iter=200), error=function(e){cat("edQTL susie err:",conditionMessage(e),"\n");NULL})
  s2 <- tryCatch(runsusie(D2, repeat_until_convergence=FALSE, max_iter=200), error=function(e){cat("eGFR susie err:",conditionMessage(e),"\n");NULL})
  if(is.null(s1)||is.null(s2)){cat("  susie failed; fallback coloc.abf:\n"); print(coloc.abf(D1,D2)$summary[c("PP.H3.abf","PP.H4.abf")]); return(invisible())}
  cat(sprintf("  edQTL credible sets: %d ; eGFR credible sets: %d\n",
      length(s1$sets$cs), length(s2$sets$cs)))
  cs <- tryCatch(coloc.susie(s1,s2), error=function(e){cat("coloc.susie err:",conditionMessage(e),"\n");NULL})
  if(!is.null(cs) && nrow(cs$summary)>0){
    print(cs$summary[,c("idx1","idx2","PP.H3.abf","PP.H4.abf")])
  } else cat("  no credible-set pairs to colocalize\n")
}
run("CELA2B","1")
run("ALDOA","16")
