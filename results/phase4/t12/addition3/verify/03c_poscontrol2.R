# compare my nine-tissue entering pairs to the T11 pair table (the source of 6998/7567) to locate the control gap
load("results/phase4/t12/addition3/verify/agg.RData")
fs <- list.files("results/phase4/t11/A2_expression_adjustment/ckpt", pattern="pairs.tsv", full.names=TRUE)
t11 <- do.call(rbind, lapply(fs, read.delim, comment.char="#", stringsAsFactors=FALSE))
cat("T11 rows", nrow(t11), "\n"); print(table(t11$host_source, useNA="a")); print(table(sig=t11$significant, eq=t11$lead_is_host_eqtl, mat=t11$in_matrix, useNA="a"))
e11 <- t11[t11$significant=="True" & t11$lead_is_host_eqtl=="True" & t11$in_matrix=="True",]
cat("T11 entering:", nrow(e11), " median0:", sum(e11$median_ratio==0), " opp:", sum(e11$median_ratio==0 & sign(e11$edqtl_slope)!=sign(e11$eqtl_slope)), "\n"); print(table(e11$host_source))
mine <- st[st$tissue %in% unique(t11$tissue) & st$assessable,]
k11 <- paste(e11$tissue,e11$site); km <- paste(mine$tissue,mine$site)
cat("mine entering (all t12 hosts):", nrow(mine), "; T11 only:", sum(!k11 %in% km), "; mine only:", sum(!km %in% k11), "\n")
print(table(T11only_source=e11$host_source[!k11 %in% km]))
x <- e11[!k11 %in% km,]; m <- match(paste(x$tissue,x$site), paste(st$tissue,st$site)); cat("T11-only: in my signif set", sum(!is.na(m)), "; my has_host", sum(st$has_host[m],na.rm=TRUE), "; same host", sum(st$host_id[m]==x$host,na.rm=TRUE), "; my matrix", sum(st$has_matrix[m],na.rm=TRUE), "; my eqtl", sum(st$eqtl_sig[m],na.rm=TRUE), "\n")
print(head(x[,c("tissue","site","lead","host","host_source")],5)); print(head(st[m,],5))
y <- mine[!km %in% k11,]; cat("mine-only in_existing:", table(y$in_existing), "\n")
b <- merge(e11, mine, by=c("tissue","site")); cat("common:", nrow(b), "; same host:", sum(b$host==b$host_id), "; same lead:", sum(b$lead.x==b$lead.y), "; median equal:", sum(abs(b$median_ratio-b$median)<1e-12), "; ed slope equal:", sum(abs(b$edqtl_slope-b$ed_slope)<1e-9), "; eqtl slope equal:", sum(abs(b$eqtl_slope.x-b$eqtl_slope.y)<1e-9), "\n")
