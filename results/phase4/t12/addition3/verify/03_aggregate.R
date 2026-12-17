# Addition 3 independent re-derivation: aggregation (reads only verify/per_tissue + the two sheet TSVs)
out <- "results/phase4/t12/addition3/verify"; pt <- file.path(out, "per_tissue")
P <- function(...) cat(..., "\n", sep = "")
ed <- read.delim(file.path(out, "sheet_edQTL_gwas_coloc.tsv"), stringsAsFactors = FALSE, quote = "")
ed$row_id <- seq_len(nrow(ed)); prim <- ed[ed$COLOC_h4 >= 0.9, ]
eqs <- read.delim(file.path(out, "sheet_eQTL_gwas_coloc.tsv"), stringsAsFactors = FALSE, quote = "")
gt <- read.delim(file.path(out, "gencode_v26_symbols.tsv"), stringsAsFactors = FALSE, quote = "")

## ---- trait grouping (plan section 5) ----
trait_of <- function(x) {
  t <- x
  t[grepl("^Amyotrophic-Lateral-Sclerosis", x)] <- "ALS"
  t[grepl("^Asthma-", x)] <- "Asthma"
  t[grepl("^High-Density-Lipoprotein", x)] <- "HDL"
  t[grepl("^Low-Density-Lipoprotein", x)] <- "LDL"
  t[grepl("^Total-Cholesterol", x)] <- "Total-Cholesterol"
  t[grepl("^Triglycerides", x)] <- "Triglycerides"
  t[grepl("^Rheumatoid-Arthritis", x)] <- "Rheumatoid-Arthritis"
  t[grepl("^Schizophrenia", x)] <- "Schizophrenia"
  t[grepl("^Type-1-Diabetes", x)] <- "Type-1-Diabetes"
  t
}
labs <- sort(unique(ed$GWAS_trait)); tm <- data.frame(label = labs, trait = trait_of(labs))
write.table(tm, file.path(out, "trait_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
P("labels in sheet: ", length(labs), " -> traits: ", length(unique(tm$trait)))
stopifnot(length(labs) == 42, length(unique(tm$trait)) == 30)
mg <- table(tm$trait); P("merged groups: ", paste(names(mg)[mg > 1], mg[mg > 1], sep = "=", collapse = "; "))
prim$trait <- trait_of(prim$GWAS_trait)
P("primary rows (H4>=0.9): ", nrow(prim), "; labels: ", length(unique(prim$GWAS_trait)), "; traits: ", length(unique(prim$trait)),
  "; tissues: ", length(unique(prim$tissue)), "; H4 exactly 0.9: ", sum(ed$COLOC_h4 == 0.9))

## ---- load per-tissue ----
sf <- list.files(pt, pattern = "[.]sites[.]tsv$", full.names = TRUE); rf <- list.files(pt, pattern = "[.]rows[.]tsv$", full.names = TRUE)
stopifnot(length(sf) == 49, length(rf) == 49)
st <- do.call(rbind, lapply(sf, read.delim, stringsAsFactors = FALSE, quote = ""))
rw <- do.call(rbind, lapply(rf, read.delim, stringsAsFactors = FALSE, quote = ""))
stopifnot(setequal(unique(rw$row_id), prim$row_id))
st$has_host <- !is.na(st$host_id)
st$zero_slope <- (!is.na(st$ed_slope) & st$ed_slope == 0) | (!is.na(st$eqtl_slope) & st$eqtl_slope == 0)
st$assessable <- st$has_host & st$has_matrix & st$eqtl_sig & !st$zero_slope & !is.na(st$median)
st$opp <- sign(st$ed_slope) != sign(st$eqtl_slope)
st$profile <- st$assessable & st$median == 0 & st$opp
P("\n== site-tissue pairs over 49 tissues ==")
P("significant site-tissue pairs: ", nrow(st), "; not in host table: ", sum(!st$in_host_table), "; with strand-aware host: ", sum(st$has_host),
  "; host+matrix: ", sum(st$has_host & st$has_matrix), "; host+matrix+lead eQTL of host (entering): ", sum(st$has_host & st$has_matrix & st$eqtl_sig),
  "; zero slope among entering: ", sum(st$has_host & st$has_matrix & st$eqtl_sig & st$zero_slope), "; matrix row with no measured value: ", sum(st$has_matrix & is.na(st$median)),
  "; lead not itself in signif pairs: ", sum(!st$lead_in_signif))

## ---- positive control (C3): nine tissues, existing host table ----
nine <- c("Adipose-Subcutaneous","Adipose-Visceral-Omentum","Artery-Aorta","Artery-Tibial","Heart-Atrial-Appendage","Heart-Left-Ventricle","Kidney-Cortex","Liver","Pancreas")
nd <- sub("[.]v8[.].*$", "", list.files("data/eqtl_sqtl/GTEx_Analysis_v8_eQTL", pattern = "signif_variant_gene"))
P("\n== positive control ==\nnine tissues taken from the pre-extracted eQTL folder: ", paste(nd, collapse = ", "))
nine <- gsub("_", "-", nd); stopifnot(length(nine) == 9, all(nine %in% st$tissue))
pc <- st[st$tissue %in% nine & st$assessable & !is.na(st$in_existing) & st$in_existing == "Y", ]
P("median zero: ", sum(pc$opp & pc$median == 0), " of ", sum(pc$median == 0), " (expected 6998 of 7567); median above zero: ",
  sum(pc$opp & pc$median > 0), " of ", sum(pc$median > 0), " (expected 2029 of 4066)")

## ---- rows ----
key <- paste(st$tissue, st$site); tis_h <- gsub("_", "-", prim$tissue)  # sheet tissue -> edQTL tissue via normalised match
nrm <- function(x) gsub("[-_]", "", x); tmap <- setNames(unique(st$tissue), nrm(unique(st$tissue)))
prim$tissue_ed <- tmap[nrm(prim$tissue)]; stopifnot(!any(is.na(prim$tissue_ed)))
rw$tissue <- prim$tissue_ed[match(rw$row_id, prim$row_id)]
k <- match(paste(rw$tissue, rw$site), key); stopifnot(all(!is.na(k[!is.na(rw$site)])))
rw$has_matrix <- st$has_matrix[k]; rw$eqtl_sig <- st$eqtl_sig[k]; rw$zero_slope <- st$zero_slope[k]
rw$assessable <- st$assessable[k]; rw$profile <- st$profile[k]; rw$median <- st$median[k]; rw$opp <- st$opp[k]
rowsum1 <- do.call(rbind, lapply(split(rw, rw$row_id), function(d) {
  reason <- d$reason[1]; route <- d$route[1]
  if (is.na(reason) && !any(d$assessable)) {
    reason <- if (!any(d$has_matrix)) "no_assessable_site: no site has a matrix row"
      else if (!any(d$has_matrix & d$eqtl_sig)) { if (any(d$eqtl_sig)) "no_assessable_site: matrix row and lead-eQTL never at the same site" else "no_assessable_site: lead of no site is a significant eQTL of the host" }
      else "no_assessable_site: zero slope"
  }
  data.frame(row_id = d$row_id[1], route = route, reason = reason, n_sites = sum(!is.na(d$site)), n_assessable = sum(d$assessable, na.rm = TRUE),
             n_profile = sum(d$profile, na.rm = TRUE), stringsAsFactors = FALSE)
}))
prim <- merge(prim, rowsum1, by = "row_id"); prim$assessable <- is.na(prim$reason)
P("\n== (1) rows ==")
P("rows H4>=0.9: ", nrow(prim), "; assessable: ", sum(prim$assessable), "; unassessable: ", sum(!prim$assessable))
print(table(reason = prim$reason, useNA = "no"))
x <- prim$reason; x[grepl("^no_assessable", x)] <- "no_assessable_site"; print(table(reason_collapsed = x))
P("rows that reached the site stage (gene resolved, >=1 site of host in tissue): ", sum(!is.na(prim$route)))
print(table(route = prim$route, assessable = prim$assessable, useNA = "no"))
P("row-level profile among assessable rows: every assessable site ", sum(prim$assessable & prim$n_profile == prim$n_assessable), "; any ", sum(prim$assessable & prim$n_profile > 0))

## ---- units ----
gid1 <- function(g) { i <- which(gt$gene_name == g); if (length(i) == 1) gt$gene_id[i] else NA_character_ }
prim$gene_id <- vapply(prim$gene_name, gid1, "")
prim$unit <- paste(prim$gene_name, prim$trait, sep = " | ")
rw$unit <- prim$unit[match(rw$row_id, prim$row_id)]
us <- unique(rw[!is.na(rw$site), c("unit", "tissue", "site", "assessable", "profile", "median", "opp")])
ua <- aggregate(cbind(n_pairs = 1, n_assessable = us$assessable, n_profile = us$profile, n_medzero = us$assessable & us$median == 0, n_opp = us$assessable & us$opp) ~ unit, data = us, FUN = sum)
units <- unique(prim[, c("unit", "gene_name", "gene_id", "trait")])
ur <- aggregate(cbind(n_rows = 1, n_rows_assessable = prim$assessable) ~ unit, data = prim, FUN = sum)
ut <- aggregate(tissue ~ unit, data = prim, FUN = function(z) length(unique(z))); names(ut)[2] <- "n_tissues"
units <- merge(merge(merge(units, ur, by = "unit"), ut, by = "unit"), ua, by = "unit", all.x = TRUE)
for (c in c("n_pairs", "n_assessable", "n_profile", "n_medzero", "n_opp")) units[[c]][is.na(units[[c]])] <- 0
units$kind <- ifelse(grepl("^chr[0-9XYM]+_[0-9]+$", units$gene_name), "site_identifier", ifelse(!(units$gene_name %in% gt$gene_name), "not_in_gencode_v26", ifelse(is.na(units$gene_id), "ambiguous_symbol", "gene")))
units$assessable <- units$n_assessable > 0
units$profile_cons <- units$assessable & units$n_profile == units$n_assessable
units$profile_any <- units$n_profile > 0
stopifnot(nrow(units) == length(unique(prim$unit)))
write.table(units[order(units$gene_name, units$trait), ], file.path(out, "verify_units.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(prim[order(prim$row_id), ], file.path(out, "verify_rows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rw, file.path(out, "verify_row_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
wording <- function(n, d) { if (d < 20) return("too few (C5)"); s <- n / d; if (s >= 0.20) "a fifth or more" else if (s < 0.10) "confined to a minority" else "no label (10% to <20%)" }
nA <- sum(units$assessable); nC <- sum(units$profile_cons); nY <- sum(units$profile_any); nU <- nrow(units)
P("\n== (2) units (gene_name x trait) ==")
P("all units from the ", nrow(prim), " rows: ", nU); print(table(kind = units$kind))
P("units whose gene resolves to one GENCODE v26 gene: ", sum(units$kind == "gene"), "; of these with >=1 site pair: ", sum(units$kind == "gene" & units$n_pairs > 0))
P("assessable units: ", nA, "; profile conservative: ", nC, "; profile any site: ", nY)
P(sprintf("conservative share of assessable: %d/%d = %.2f%%; any-site: %d/%d = %.2f%%", nC, nA, 100 * nC / nA, nY, nA, 100 * nY / nA))
P(sprintf("lower bound over all units: %d/%d = %.2f%%; over gene-resolved units only: %d/%d = %.2f%%; over units excluding site identifiers: %d/%d = %.2f%%",
  nC, nU, 100 * nC / nU, nC, sum(units$kind == "gene"), 100 * nC / sum(units$kind == "gene"), nC, sum(units$kind != "site_identifier"), 100 * nC / sum(units$kind != "site_identifier")))
P("wording category (conservative): ", wording(nC, nA), "; (any site): ", wording(nY, nA))
bt <- binom.test(nC, nA); P(sprintf("exact binomial 95%% CI of conservative share (not in plan; for scale only): %.1f%% to %.1f%%", 100 * bt$conf.int[1], 100 * bt$conf.int[2]))
au <- units[units$assessable, ]
P("assessable units: assessable pairs per unit: 1 = ", sum(au$n_assessable == 1), "; 2+ = ", sum(au$n_assessable > 1), "; mixed (some but not all pairs with profile): ", sum(au$n_profile > 0 & au$n_profile < au$n_assessable))
P("assessable units where every assessable pair has median zero: ", sum(au$n_medzero == au$n_assessable), "; every pair opposite sign: ", sum(au$n_opp == au$n_assessable))
ap <- unique(us[us$assessable, c("tissue", "site", "median", "opp", "profile")])
P("distinct assessable site-tissue pairs behind assessable units: ", nrow(ap), "; median zero: ", sum(ap$median == 0), "; opposite among median zero: ", sum(ap$profile), "; opposite among median above zero: ", sum(ap$opp & ap$median > 0), " of ", sum(ap$median > 0))

P("\n== (3) traits and genes ==")
P("distinct traits: primary rows ", length(unique(prim$trait)), " (labels ", length(unique(prim$GWAS_trait)), "); assessable rows ", length(unique(prim$trait[prim$assessable])),
  "; assessable units ", length(unique(au$trait)), "; units with profile (conservative) ", length(unique(units$trait[units$profile_cons])), "; (any) ", length(unique(units$trait[units$profile_any])))
P("traits with conservative profile: ", paste(sort(unique(units$trait[units$profile_cons])), collapse = ", "))
P("labels absent from the primary rows: ", paste(setdiff(labs, unique(prim$GWAS_trait)), collapse = ", "))
P("host genes: in gene-resolved units ", length(unique(units$gene_id[units$kind == "gene"])), "; assessable ", length(unique(au$gene_id)), "; with profile conservative (>=1 unit) ", length(unique(units$gene_id[units$profile_cons])),
  "; any-site ", length(unique(units$gene_id[units$profile_any])), "; genes with profile in every one of their assessable units ", sum(tapply(au$profile_cons, au$gene_id, all)))
P("genes with conservative profile: ", paste(sort(unique(units$gene_name[units$profile_cons])), collapse = ", "))

P("\n== (4) highlighted loci ==")
li <- read.delim("results/phase4/t12/addition3/li_highlighted.tsv", comment.char = "#", stringsAsFactors = FALSE, quote = "")
for (g in unique(li$gene)) {
  u <- units[units$gene_name == g, ]
  P(g, ": in GENCODE v26 = ", g %in% gt$gene_name, "; rows in sheet (any H4) = ", sum(ed$gene_name == g), "; rows H4>=0.9 = ", sum(prim$gene_name == g), "; units = ", nrow(u), "; assessable = ", sum(u$assessable),
    "; profile conservative = ", sum(u$profile_cons), "; any = ", sum(u$profile_any))
  if (nrow(u)) print(u[, c("trait", "n_rows", "n_tissues", "n_pairs", "n_assessable", "n_profile", "assessable", "profile_cons", "profile_any")], row.names = FALSE)
  pr <- prim[prim$gene_name == g, ]; if (nrow(pr)) print(table(reason = ifelse(is.na(pr$reason), "assessable", pr$reason)))
}
P("case-insensitive / substring check for the highlighted names in sheet gene_name: ", paste(unique(grep("TNFRSF14|CTSA|PLTP|CSTA", ed$gene_name, value = TRUE, ignore.case = TRUE)), collapse = ", "))

P("\n== (5) secondary ==")
eq9 <- eqs[eqs$COLOC_h4 >= 0.9, ]
P("eQTL sheet rows: ", nrow(eqs), "; H4>=0.9: ", nrow(eq9), "; labels: ", length(unique(eqs$GWAS_trait)), "; labels not in edQTL sheet: ", paste(setdiff(unique(eqs$GWAS_trait), labs), collapse = ", "))
tr2 <- function(x, dep_merge) { t <- trait_of(x); if (dep_merge) t[x == "Depressive-Symptoms_Okbay_2016"] <- "Depression-Meta-Analysis"; t }
sec <- function(prof, dep_merge = FALSE, lab = "") {
  ek <- unique(paste(eq9$gene_name, tr2(eq9$GWAS_trait, dep_merge), sep = " | ")); has <- au$unit %in% ek
  m <- matrix(c(sum(prof & has), sum(prof & !has), sum(!prof & has), sum(!prof & !has)), 2, byrow = TRUE, dimnames = list(c("profile", "no_profile"), c("eQTL_coloc", "no_eQTL_coloc")))
  f2 <- fisher.test(m); f1 <- fisher.test(m, alternative = "greater")
  P(lab); print(m)
  P(sprintf("sample OR = %s; conditional MLE OR = %.3f (95%% CI %.3f to %.3f); Fisher two-sided P = %.4g; one-sided (greater) P = %.4g",
    format((m[1, 1] * m[2, 2]) / (m[1, 2] * m[2, 1]), digits = 4), f2$estimate, f2$conf.int[1], f2$conf.int[2], f2$p.value, f1$p.value))
}
sec(au$profile_cons, FALSE, "conservative profile; eQTL-sheet labels grouped by the section-5 rule (Depressive-Symptoms kept separate; ALS_Nicolas joins ALS)")
sec(au$profile_any, FALSE, "any-site profile")
sec(au$profile_cons, TRUE, "conservative; alternative: Depressive-Symptoms_Okbay_2016 merged into Depression")
ekl <- unique(paste(eq9$gene_name, eq9$GWAS_trait)); pl <- prim[prim$assessable, ]
hl <- tapply(paste(pl$gene_name, pl$GWAS_trait) %in% ekl, pl$unit, any); has2 <- hl[au$unit]
P("alternative: exact label match only (no grouping across labels): units with eQTL coloc = ", sum(has2), " (profile ", sum(has2 & au$profile_cons), ", no profile ", sum(has2 & !au$profile_cons), ")")
P("eQTL-sheet gene_name of assessable units present anywhere in eQTL sheet: ", sum(au$gene_name %in% eqs$gene_name), " of ", nrow(au), " units")

P("\n== (6) alternatives ==")
P("unit-level, labels not grouped (gene x label): all ", length(unique(paste(prim$gene_name, prim$GWAS_trait))), "; see 04 for the remaining alternatives")
ul <- unique(merge(rw[!is.na(rw$site), ], prim[, c("row_id", "gene_name", "GWAS_trait")], by = "row_id")[, c("gene_name", "GWAS_trait", "tissue", "site", "assessable", "profile")])
ul$u <- paste(ul$gene_name, ul$GWAS_trait); a <- tapply(ul$assessable, ul$u, sum); p <- tapply(ul$profile, ul$u, sum)
P(sprintf("  gene x label: assessable %d; conservative %d (%.2f%%); any %d", sum(a > 0), sum(a > 0 & p == a), 100 * sum(a > 0 & p == a) / sum(a > 0), sum(p > 0)))
# gene-level
gl <- unique(us[, c("unit", "tissue", "site", "assessable", "profile")]); gl$g <- sub(" [|] .*$", "", gl$unit); gl <- unique(gl[, c("g", "tissue", "site", "assessable", "profile")])
a <- tapply(gl$assessable, gl$g, sum); p <- tapply(gl$profile, gl$g, sum)
P(sprintf("  gene level (traits pooled): assessable genes %d; conservative %d (%.2f%%); any %d", sum(a > 0), sum(a > 0 & p == a), 100 * sum(a > 0 & p == a) / sum(a > 0), sum(p > 0)))
P(sprintf("  row level: assessable rows %d; every assessable site with profile %d (%.2f%%); any %d (%.2f%%)", sum(prim$assessable), sum(prim$assessable & prim$n_profile == prim$n_assessable),
  100 * sum(prim$assessable & prim$n_profile == prim$n_assessable) / sum(prim$assessable), sum(prim$n_profile > 0), 100 * sum(prim$n_profile > 0) / sum(prim$assessable)))
nn <- sort(table(prim$gene_name[prim$reason == "not_in_gencode_v26"]), decreasing = TRUE); P("not-in-GENCODE names (rows): ", paste(names(nn), nn, sep = "=", collapse = ", "))
nn <- sort(table(prim$gene_name[prim$reason == "ambiguous_symbol"]), decreasing = TRUE); P("ambiguous names (rows): ", paste(names(nn), nn, sep = "=", collapse = ", "))
save(st, rw, prim, units, us, gt, ed, eqs, file = file.path(out, "agg.RData"))
P("DONE")
