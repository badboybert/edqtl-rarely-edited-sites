suppressMessages(library(readxl))
f <- "data/edqtl/M5.xlsx"; out <- "results/phase4/t12/addition3/verify"
rd <- function(s){
  raw <- read_excel(f, sheet=s, col_names=FALSE, col_types="text", .name_repair="minimal")
  raw <- as.data.frame(raw, stringsAsFactors=FALSE)
  h <- which(raw[[1]]=="gene_name"); stopifnot(length(h)==1)
  d <- raw[(h+1):nrow(raw),]; names(d) <- as.character(raw[h,])
  for (c in grep("COLOC",names(d),value=TRUE)) d[[c]] <- as.numeric(d[[c]])
  cat(s, "rows", nrow(d), "NA any:", sum(!complete.cases(d)), " H4>=0.9:", sum(d$COLOC_h4>=0.9), "\n")
  d
}
ed <- rd("edQTL_gwas_coloc"); eq <- rd("eQTL_gwas_coloc")
write.table(ed, file.path(out,"sheet_edQTL_gwas_coloc.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(eq, file.path(out,"sheet_eQTL_gwas_coloc.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("distinct labels all:", length(unique(ed$GWAS_trait)), " in H4>=0.9:", length(unique(ed$GWAS_trait[ed$COLOC_h4>=0.9])),"\n")
print(table(ed$GWAS_trait))
cat("tissues:", length(unique(ed$tissue)), "\n"); print(sort(unique(ed$tissue)))
cat("eq labels:", length(unique(eq$GWAS_trait)), "; not in ed:", setdiff(unique(eq$GWAS_trait), unique(ed$GWAS_trait)), "\n")
cat("dup rows ed:", sum(duplicated(ed[,1:4])), " full-dup:", sum(duplicated(ed)), "\n")
g <- unique(ed$gene_name); cat("gene_names:", length(g), " site-like:", sum(grepl("^chr",g)|grepl("^[0-9XY]+_[0-9]+$",g)), "\n"); print(head(g[grepl("_|,|;|/",g)],40))
print(head(ed)); print(summary(ed$COLOC_h4)); print(head(sort(ed$COLOC_h4[ed$COLOC_h4>=0.9]),5)); print(head(unique(ed$ref_SNP[!grepl("^[0-9XY]+_[0-9]+$",ed$ref_SNP)])))
