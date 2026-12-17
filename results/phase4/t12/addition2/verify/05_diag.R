root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition2/verify")
P <- readRDS(file.path(out, "pairs_entering.rds"))
h <- read.delim(file.path(root, "results/phase4/t12/strand_step/site_host_v3_t12.tsv"), stringsAsFactors = FALSE, quote = "", na.strings = character(0))
i <- match(P$site, h$editing_site)
P$exist <- h$in_existing_table[i]; P$p45 <- h$in_p45[i]; P$ntied <- h$n_tied[i]; P$support <- h$host_support[i]; P$type <- h$host_v3_type[i]
cat("in_existing_table x median-zero:\n"); print(addmargins(table(P$exist, P$med0)))
for (e in c("Y","N")) for (m in c(TRUE,FALSE)) { s <- P$exist==e & P$med0==m; cat(e, m, sum(P$opp[s]), "/", sum(s), "\n") }
print(table(P$exist, P$region)); print(table(P$exist, P$ntied)); print(table(P$exist, P$support))
print(table(table(paste(P$tissue, P$site))))
cat("\n(a) grid restricted to sites of the pre-existing host table (in_existing_table = Y), unit host x tissue x cell, ties dropped\n")
P$Zc <- as.character(P$Z)
for (r in c("exonic","intronic")) for (z in c("Z1","Z2","Z3","Z4")) { D <- P[P$exist=="Y" & P$region==r & P$Zc==z,]
  k <- paste(D$tissue, D$host); no <- tapply(D$opp, k, sum); n <- tapply(D$opp, k, length); t <- no*2==n
  cat(r, z, "pairs", nrow(D), "units", sum(!t), "opp", sum(no*2>n), sprintf("%.4f", sum(no*2>n)/sum(!t)), "\n") }
S <- read.delim(file.path(out, "sim_cells_seed2.tsv")); print(S[, c("variant","zero","impute","norm","kept","sig","sig_opp","opp","status")])
