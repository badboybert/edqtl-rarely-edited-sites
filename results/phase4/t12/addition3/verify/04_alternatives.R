# Addition 3 re-derivation: alternative readings of the plan, each quantified at unit level
out <- "results/phase4/t12/addition3/verify"; load(file.path(out, "agg.RData"))
P <- function(...) cat(..., "\n", sep = "")
# per-tissue significant pairs are needed again for the ref_SNP alternatives: re-read (base R, gz)
key <- paste(st$tissue, st$site)
shares <- function(d, lab) {  # d: data.frame(unit, tissue, site) ; units_all: number of all units for the lower bound
  d <- unique(d); k <- match(paste(d$tissue, d$site), key); d$a <- st$assessable[k]; d$p <- st$profile[k]
  a <- tapply(d$a, d$unit, sum); p <- tapply(d$p, d$unit, sum)
  P(sprintf("%-78s assessable units %4d; conservative %4d (%.2f%%); any %4d (%.2f%%)", lab, sum(a > 0), sum(a > 0 & p == a), 100 * sum(a > 0 & p == a) / sum(a > 0), sum(p > 0), 100 * sum(p > 0) / sum(a > 0)))
  invisible(names(a)[a > 0])
}
base <- merge(rw[!is.na(rw$site), c("row_id", "site", "tissue", "route")], prim[, c("row_id", "unit", "gene_name", "gene_id", "trait", "ref_SNP")], by = "row_id")
b0 <- shares(base[, c("unit", "tissue", "site")], "PLAN AS WRITTEN")

## A. all sites of the gene in the tissue, ref_SNP ignored
hs <- st[st$has_host, c("tissue", "site", "host_id")]
pr <- prim[!is.na(prim$gene_id), c("row_id", "unit", "gene_id", "tissue_ed", "ref_SNP", "gene_name", "trait")]
allg <- merge(pr, hs, by.x = c("gene_id", "tissue_ed"), by.y = c("host_id", "tissue")); names(allg)[names(allg) == "tissue_ed"] <- "tissue"
shares(allg[, c("unit", "tissue", "site")], "A. ref_SNP ignored: all significant sites of the gene in the row's tissue")
ra <- tapply(st$assessable[match(paste(allg$tissue, allg$site), key)], allg$row_id, any)
P("   rows assessable under A: ", sum(ra), " (plan: ", sum(prim$assessable), "); rows reached through ref_SNP, unassessable by plan, but with an assessable other site of the gene: ",
  sum(prim$route == "ref_SNP" & !prim$assessable & prim$row_id %in% names(ra)[ra], na.rm = TRUE))

## B. ref_SNP route only (rows whose ref_SNP is not a significant variant of the gene's sites are dropped)
shares(base[base$route == "ref_SNP", c("unit", "tissue", "site")], "B. only rows reached through ref_SNP")
shares(base[base$route == "gene", c("unit", "tissue", "site")], "B2. only rows reached through all sites of the gene")

## C. site-identifier rows given the strand-aware host of that site (when the site is significant in the row's tissue)
si <- prim[grepl("^chr[0-9XYM]+_[0-9]+$", prim$gene_name), ]
k <- match(paste(si$tissue_ed, si$gene_name), key)
P("C. site-identifier rows: ", nrow(si), "; identifier is a significant site in the row's tissue: ", sum(!is.na(k)), "; of those with a strand-aware host in the strand-step table: ", sum(st$has_host[k], na.rm = TRUE),
  "; and assessable: ", sum(st$assessable[k], na.rm = TRUE))
anysig <- si$gene_name %in% st$site; P("   identifier is a significant site in ANY tissue: ", sum(anysig), " rows; never significant: ", sum(!anysig), " rows")
sih <- si[!is.na(k) & st$has_host[k] %in% TRUE, ]; kk <- match(paste(sih$tissue_ed, sih$gene_name), key)
hn <- st$host_name[kk]; cdat <- data.frame(unit = paste(hn, sih$trait, sep = " | "), tissue = sih$tissue_ed, site = sih$gene_name)
P("   host genes these identifiers map to: ", length(unique(hn)), "; units (host x trait) they form: ", length(unique(cdat$unit)), "; of which already a unit under the plan: ", sum(unique(cdat$unit) %in% units$unit))
shares(rbind(base[, c("unit", "tissue", "site")], cdat), "C. plan + site-identifier rows joined to the site's own host")
shares(cdat, "C2. site-identifier rows alone, by their site's host")

## D. ambiguous symbols resolved when exactly one GENCODE id is a host of a significant site in the tissue
am <- prim[prim$reason %in% "ambiguous_symbol", ]
for (i in seq_len(nrow(am))) { ids <- gt$gene_id[gt$gene_name == am$gene_name[i]]; h <- st[st$tissue == am$tissue_ed[i] & st$host_id %in% ids, ]
  P("D. ambiguous row ", am$gene_name[i], " / ", am$tissue[i], " / ", am$trait[i], ": candidate ids ", paste(ids, collapse = ","), "; host ids with sites in tissue: ", paste(unique(h$host_id), collapse = ","), "; sites ", nrow(h), "; assessable ", sum(h$assessable), "; profile ", sum(h$profile)) }

## E. symbols absent from GENCODE v26: bounds
nu <- sum(units$kind == "not_in_gencode_v26"); nA <- sum(units$assessable); nC <- sum(units$profile_cons)
P(sprintf("E. %d units have a name absent from GENCODE v26 (60 rows). Bounds if all were assessable: none with profile %d/%d = %.2f%%; all with profile %d/%d = %.2f%%", nu, nC, nA + nu, 100 * nC / (nA + nu), nC + nu, nA + nu, 100 * (nC + nu) / (nA + nu)))
P("   names matching a host_v3 symbol in the strand-step table although absent from the GTF gene_name list: ", paste(intersect(unique(prim$gene_name[prim$reason %in% "not_in_gencode_v26"]), unique(st$host_name)), collapse = ", "))
P("   check: for gene-resolved rows, host_v3 symbol equals sheet gene_name at every reached site: ", all(st$host_name[match(paste(base$tissue, base$site), key)] == base$gene_name))

## F. gene named in the sheet vs strand-aware host: rows where the gene has significant sites only as a NON-host
nos <- prim[prim$reason %in% "no_site_of_host_in_tissue", ]
anyt <- nos$gene_id %in% st$host_id
P("F. rows 'no site of that host in the tissue': ", nrow(nos), "; gene is the host of a significant site in some OTHER tissue: ", sum(anyt), "; in no tissue: ", sum(!anyt))
# ref_SNP is a significant edQTL variant in the tissue for sites of some other host / no host?
P("   (these rows cannot be placed without a strand-unaware host; the plan forbids one)")

## G. units pooled differently
P("G. see 03_aggregate.log section 6 for gene x label, gene-level and row-level shares")

## H. 'profile' if the unit's sites are judged by majority rather than all/any
d <- unique(base[, c("unit", "tissue", "site")]); k <- match(paste(d$tissue, d$site), key); d$a <- st$assessable[k]; d$p <- st$profile[k]
a <- tapply(d$a, d$unit, sum); p <- tapply(d$p, d$unit, sum); ok <- a > 0
P(sprintf("H. majority rule (more than half of assessable site-tissue pairs): %d/%d = %.2f%%; pair-weighted share of assessable pairs with profile: %d/%d = %.2f%%", sum(p[ok] > a[ok] / 2), sum(ok), 100 * sum(p[ok] > a[ok] / 2) / sum(ok), sum(p[ok]), sum(a[ok]), 100 * sum(p[ok]) / sum(a[ok])))
dd <- unique(d[d$a, c("tissue", "site", "p")]); P("   distinct assessable site-tissue pairs: ", nrow(dd), "; with profile: ", sum(dd$p), sprintf(" (%.2f%%)", 100 * mean(dd$p)))
ds <- unique(d[d$a, c("unit", "site", "p")]); P("   'site' read as coordinate (tissues pooled): the all/any unit calls cannot change; distinct coordinates among assessable pairs: ", length(unique(ds$site)))

## I. why units fail the conservative rule
au <- units[units$assessable, ]; f <- au[!au$profile_cons, ]
P("I. assessable units without the conservative profile: ", nrow(f), "; of these: no pair with profile ", sum(f$n_profile == 0), "; mixed ", sum(f$n_profile > 0),
  "; all pairs median zero but not all opposite ", sum(f$n_medzero == f$n_assessable), "; all pairs opposite but not all median zero ", sum(f$n_opp == f$n_assessable & f$n_medzero < f$n_assessable))
P("   conservative share by number of assessable pairs in the unit: 1 pair ", sum(au$profile_cons & au$n_assessable == 1), "/", sum(au$n_assessable == 1), "; 2-5 pairs ", sum(au$profile_cons & au$n_assessable %in% 2:5), "/", sum(au$n_assessable %in% 2:5),
  "; 6+ pairs ", sum(au$profile_cons & au$n_assessable > 5), "/", sum(au$n_assessable > 5))
## J. nine tissues vs held-out
nine <- c("Adipose-Subcutaneous","Adipose-Visceral-Omentum","Artery-Aorta","Artery-Tibial","Heart-Atrial-Appendage","Heart-Left-Ventricle","Liver","Pancreas","Whole-Blood")
shares(base[!(base$tissue %in% nine), c("unit", "tissue", "site")], "J. rows of the 40 held-out tissues only")
shares(base[base$tissue %in% nine, c("unit", "tissue", "site")], "J2. rows of the nine T11 tissues only")
P("DONE")
