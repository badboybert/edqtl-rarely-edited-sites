# Addition 6 independent re-derivation, stage 2: all counts. Author: Bertrand Chin-Ming Tan (second analyst script).
# usage: Rscript 02_counts.R <project root>
suppressMessages({library(data.table); library(readr); library(readxl)})
root <- commandArgs(TRUE)[1]
out <- file.path(root, "results/phase4/t12/addition6/verify"); pt <- file.path(out, "per_tissue_raw")
P <- function(...) cat(..., "\n", sep = "")
W <- function(d, f) fwrite(d, file.path(out, f), sep = "\t", quote = FALSE, na = "NA")
nrm <- function(x) gsub("[-_]", "", x)

## ---------- site tables ----------
rawf <- list.files(pt, pattern = "[.]sites[.]tsv$", full.names = TRUE)
raw <- rbindlist(lapply(rawf, fread, sep = "\t", quote = "", na.strings = "NA"))
raw[, src := "raw_this_run"]
P("raw site tables (this run): ", length(rawf), " tissues: ", paste(unique(raw$tissue), collapse = ", "))
oldf <- list.files(file.path(root, "results/phase4/t12/addition3/verify/per_tissue"), pattern = "[.]sites[.]tsv$", full.names = TRUE)
old <- rbindlist(lapply(oldf, fread, sep = "\t", quote = "", na.strings = "NA")); stopifnot(length(oldf) == 49)
## concordance of the earlier second analyst's tables with this run, on the tissues extracted here
cmp <- merge(raw, old, by = c("tissue", "site"), all = TRUE, suffixes = c("", ".o"))[tissue %in% raw$tissue]
P("== check of the earlier second-analyst tables (addition3/verify/per_tissue) against this run ==")
P("pairs in this run: ", nrow(raw), "; in earlier tables for the same tissues: ", nrow(old[tissue %in% raw$tissue]), "; in both: ", sum(!is.na(cmp$lead) & !is.na(cmp$lead.o)))
eqn <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
P("mismatches: lead ", sum(!eqn(cmp$lead, cmp$lead.o)), "; ed_slope ", sum(!eqn(cmp$ed_slope, cmp$ed_slope.o)), "; host_id ", sum(!eqn(cmp$host_id, cmp$host_id.o)),
  "; has_matrix ", sum(!eqn(cmp$has_matrix, cmp$has_matrix.o)), "; median ", sum(!eqn(cmp$median, cmp$median.o)), "; n_zero ", sum(!eqn(cmp$n_zero, cmp$n_zero.o)),
  "; n_meas ", sum(!eqn(cmp$n_meas, cmp$n_meas.o)), "; eqtl_sig ", sum(!eqn(cmp$eqtl_sig, cmp$eqtl_sig.o)), "; eqtl_slope ", sum(!eqn(cmp$eqtl_slope, cmp$eqtl_slope.o)))
old[, src := "earlier_second_analyst_table"]
cols <- c("tissue", "site", "lead", "ed_slope", "host_id", "host_name", "has_matrix", "n_samp", "n_meas", "median", "n_zero", "eqtl_sig", "eqtl_slope", "src")
st <- rbind(raw[, ..cols], old[!(tissue %in% raw$tissue), ..cols]); stopifnot(length(unique(st$tissue)) == 49, !anyDuplicated(st[, paste(tissue, site)]))
st[, zero_share := n_zero / n_meas]
st[, zero_slope := (!is.na(ed_slope) & ed_slope == 0) | (!is.na(eqtl_slope) & eqtl_slope == 0)]
st[, has_host := !is.na(host_id)]
st[, has_level := has_matrix & !is.na(median)]
st[, assessable := has_host & has_level & eqtl_sig & !zero_slope]
st[, site_class := ifelse(!has_level, "class not available", ifelse(median == 0, "rarely edited", "other"))]
st[, direction := ifelse(has_host & eqtl_sig & !zero_slope, ifelse(sign(ed_slope) != sign(eqtl_slope), "inverse", "same"), NA_character_)]
st[, pattern := assessable & median == 0 & direction == "inverse"]
P("all 49 tissues: significant site-tissue pairs ", nrow(st), "; assessable ", sum(st$assessable), "; zero slope among host+level+eQTL ", sum(st$has_host & st$has_level & st$eqtl_sig & st$zero_slope),
  "; matrix row with no measured value ", sum(st$has_matrix & is.na(st$median)), "; negative median ", sum(st$median < 0, na.rm = TRUE))

## ---------- gene symbols ----------
gl <- read_lines(file.path(root, "data/gencode.v26.genes.gtf.gz")); gl <- gl[!startsWith(gl, "#")]
gl <- gl[vapply(strsplit(gl, "\t", fixed = TRUE), `[`, "", 3) == "gene"]
gt <- unique(data.table(gene_id_full = sub('.*gene_id "([^"]+)".*', "\\1", gl), gene_name = sub('.*gene_name "([^"]+)".*', "\\1", gl)))
gt <- gt[!grepl("_PAR_Y", gene_id_full)]; gt[, gene_id := sub("[.].*$", "", gene_id_full)]; stopifnot(!anyDuplicated(gt$gene_id))
nid <- table(gt$gene_name)
P("GENCODE v26 genes (PAR_Y copies dropped): ", nrow(gt), "; symbols ", length(nid), "; symbols with more than one identifier ", sum(nid > 1))
sym <- function(id) gt$gene_name[match(id, gt$gene_id)]

## =====================================================================
## (a) screen
## =====================================================================
reg <- fread(file.path(root, "registry/coloc_records.tsv"), sep = "\t", quote = "", na.strings = NULL,
             select = c("record_key", "editing_site", "tissue", "outcome", "gene", "gene_id", "host_status", "tier_1e5", "tier_1e6", "H4_1e5", "H4_1e6", "edqtl_lead_official"))
stopifnot(nrow(reg) == 883, !anyDuplicated(reg$record_key), !anyDuplicated(reg[, paste(editing_site, tissue, outcome)]))
reg[, H4_1e5 := as.numeric(H4_1e5)]; reg[, H4_1e6 := as.numeric(H4_1e6)]
reg[, supported := tier_1e5 %in% c("Strong", "Moderate")]; reg[, supported_cons := tier_1e6 %in% c("Strong", "Moderate")]
P("\n== (a) screen ==")
P("records: ", nrow(reg), "; tissues: ", length(unique(reg$tissue)), "; outcomes: ", paste(sort(unique(reg$outcome)), collapse = ", "))
print(table(tier_default = reg$tier_1e5, tier_conservative = reg$tier_1e6))
k <- match(paste(reg$tissue, reg$editing_site), paste(st$tissue, st$site)); stopifnot(!any(is.na(k)), all(st$src[k] == "raw_this_run"))
sc <- cbind(reg, st[k, .(lead, ed_slope, host_id, has_host, has_matrix, has_level, n_samp, n_meas, median, n_zero, zero_share, eqtl_sig, eqtl_slope, zero_slope, site_class, direction, assessable, pattern)])
sc[, host_symbol := sym(host_id)]
P("registry official lead equals .edsite lead: ", sum(sc$edqtl_lead_official == sc$lead), " of ", nrow(sc))
P("registry host gene_id equals strand-step host (records where either is a host): agree ", sum(sc$has_host & sc$gene_id == sc$host_id), "; strand-step host but registry differs ", sum(sc$has_host & sc$gene_id != sc$host_id),
  "; registry host_status==host but no strand-step host ", sum(!sc$has_host & sc$host_status == "host"))
S <- sc[supported == TRUE]
n1 <- nrow(S); n1h <- sum(S$has_host); n1hl <- sum(S$has_host & S$has_level)
E <- S[has_host & has_level & eqtl_sig]   # entering tests (before the zero-slope drop)
P("supported tests: ", n1, " (Strong ", sum(S$tier_1e5 == "Strong"), ", Moderate ", sum(S$tier_1e5 == "Moderate"), ")")
P("  with strand-aware host: ", n1h, "; with host and editing levels (matrix row): ", n1hl, "; host but no matrix row: ", sum(S$has_host & !S$has_level), "; no host: ", sum(!S$has_host))
P("  lead is host-gene eQTL (host + levels): ", nrow(E), "; lead is host-gene eQTL ignoring the matrix condition: ", sum(S$has_host & S$eqtl_sig), "; zero slopes among them: ", sum(E$zero_slope))
E <- E[zero_slope == FALSE]
P("  rarely edited with inverse effects: ", sum(E$pattern))
rep_counts <- data.table(count = c("records in screen", "supported tests (Strong or Moderate, default prior)", "supported, strand-aware host", "supported, host and editing levels",
                                   "supported, lead is host-gene eQTL (host, levels)", "supported, rarely edited with inverse effects"),
                         n = c(nrow(reg), n1, n1h, n1hl, nrow(E), sum(E$pattern)), expected = c(883, 218, NA, 205, 97, 56))
W(rep_counts, "a_reproduction_counts.tsv"); print(rep_counts)
cell <- function(d) data.table(tests = nrow(d), sites_in_tissue = uniqueN(d[, paste(tissue, editing_site)]), distinct_coordinates = uniqueN(d$editing_site), host_genes = uniqueN(d$host_id),
                               Strong = sum(d$tier_1e5 == "Strong"), Moderate = sum(d$tier_1e5 == "Moderate"), supported_at_conservative = sum(d$supported_cons),
                               H4_cons_under_0.5 = sum(d$H4_1e6 < 0.5))
E[, site_class := factor(site_class, c("rarely edited", "other"))]; E[, direction := factor(direction, c("inverse", "same"))]
tw <- rbind(E[, cell(.SD), by = .(site_class, direction)][order(site_class, direction)],
            cbind(site_class = "rarely edited", direction = "(both)", cell(E[site_class == "rarely edited"])), cbind(site_class = "other", direction = "(both)", cell(E[site_class == "other"])),
            cbind(site_class = "(both)", direction = "inverse", cell(E[direction == "inverse"])), cbind(site_class = "(both)", direction = "same", cell(E[direction == "same"])),
            cbind(site_class = "(both)", direction = "(both)", cell(E)))
W(tw, "a_two_by_two.tsv"); print(tw)
gc_ <- E[, .(n_cells = uniqueN(paste(site_class, direction)), cells = paste(sort(unique(paste(site_class, direction, sep = "/"))), collapse = "; ")), by = .(host_id, host_symbol)]
P("host genes in more than one cell: ", sum(gc_$n_cells > 1), " of ", nrow(gc_)); print(gc_[n_cells > 1][order(host_symbol)])
W(gc_[n_cells > 1][order(host_symbol)], "a_genes_in_more_than_one_cell.tsv")
# sites spanning cells? (a site-in-tissue has one class and one direction, so it cannot; a coordinate can)
cc <- E[, .(n = uniqueN(paste(site_class, direction))), by = editing_site]; P("distinct coordinates in more than one cell: ", sum(cc$n > 1))
# other-class sites: inverse by gene
ot <- E[site_class == "other"]
P("better-edited (other) tests: inverse ", sum(ot$direction == "inverse"), " of ", nrow(ot), "; genes with any inverse test ", uniqueN(ot[direction == "inverse", host_id]), " of ", uniqueN(ot$host_id),
  "; sites-in-tissue inverse ", uniqueN(ot[direction == "inverse", paste(tissue, editing_site)]), " of ", uniqueN(ot[, paste(tissue, editing_site)]))
# fragility of the pattern count
pp <- E[pattern == TRUE]
bg <- pp[, .N, by = .(host_symbol)][order(-N)]; bt <- pp[, .N, by = tissue][order(-N)]; bo <- pp[, .N, by = outcome][order(-N)]
P("pattern tests: ", nrow(pp), "; sites-in-tissue ", uniqueN(pp[, paste(tissue, editing_site)]), "; coordinates ", uniqueN(pp$editing_site), "; genes ", uniqueN(pp$host_id))
P("by gene: ", paste(bg$host_symbol, bg$N, sep = "=", collapse = ", ")); P("three largest genes: ", sum(head(bg$N, 3)), " of ", nrow(pp))
P("by tissue: ", paste(bt$tissue, bt$N, sep = "=", collapse = ", ")); P("by outcome: ", paste(bo$outcome, bo$N, sep = "=", collapse = ", "))
P("pattern tests: Strong ", sum(pp$tier_1e5 == "Strong"), ", Moderate ", sum(pp$tier_1e5 == "Moderate"), "; supported at the conservative prior ", sum(pp$supported_cons), "; H4 (conservative) under 0.5: ", sum(pp$H4_1e6 < 0.5))
frag <- rbind(data.table(by = "host gene", level = bg$host_symbol, pattern_tests = bg$N), data.table(by = "tissue", level = bt$tissue, pattern_tests = bt$N), data.table(by = "outcome", level = bo$outcome, pattern_tests = bo$N))
W(frag, "a_pattern_tests_by_gene_tissue_outcome.tsv")
# sensitivity: near-zero medians / ties of the definition
P("entering tests with median exactly 0: ", sum(E$median == 0), "; median > 0 and <= 0.005: ", sum(E$median > 0 & E$median <= 0.005), "; smallest positive median: ", min(E$median[E$median > 0]))
W(E[order(host_symbol, tissue, editing_site, outcome), .(record_key, editing_site, tissue, outcome, host_id, host_symbol, tier_1e5, tier_1e6, H4_1e5, H4_1e6, lead, ed_slope, eqtl_slope, n_samp, n_meas, median, zero_share, site_class, direction, pattern)], "a_entering_tests.tsv")

## =====================================================================
## (b) by host gene
## =====================================================================
P("\n== (b) by host gene ==")
allsup <- S[has_host == TRUE, .(n_supported_tests_any = .N, n_cons_any = sum(supported_cons)), by = host_id]
G <- E[, {
  sites <- unique(data.table(k = paste(tissue, editing_site), p = pattern))
  .(outcomes = paste(sort(unique(outcome)), collapse = ","), tissues = paste(sort(unique(tissue)), collapse = ","), n_tests = .N, n_sites_in_tissue = nrow(sites), n_distinct_coordinates = uniqueN(editing_site),
    n_sites_pattern = sum(sites$p), n_tests_pattern = sum(pattern), pattern = if (all(sites$p)) "ALL" else if (any(sites$p)) "SOME" else "NONE",
    best_support = if (any(tier_1e5 == "Strong")) "Strong" else "Moderate", n_Strong = sum(tier_1e5 == "Strong"), n_Moderate = sum(tier_1e5 == "Moderate"),
    n_tests_conservative = sum(supported_cons), holds_conservative = if (any(supported_cons)) "yes" else "no",
    n_pattern_tests_conservative = sum(supported_cons & pattern), max_H4_default = max(H4_1e5), max_H4_conservative = max(H4_1e6))
}, by = .(host_id, host_symbol)]
G <- merge(G, allsup, by = "host_id", all.x = TRUE)[order(factor(pattern, c("ALL", "SOME", "NONE")), host_symbol)]
G[, holds_conservative_any_supported_test := ifelse(n_cons_any > 0, "yes", "no")]
W(G, "b_by_host_gene.tsv"); print(G[, .(host_symbol, outcomes, n_tests, n_sites_in_tissue, n_distinct_coordinates, n_sites_pattern, pattern, best_support, n_tests_conservative, holds_conservative, holds_conservative_any_supported_test)])
gcnt <- G[, .(genes = .N, hold_conservative = sum(holds_conservative == "yes"), hold_conservative_alt_any_supported_test = sum(holds_conservative_any_supported_test == "yes"),
              hold_conservative_on_a_pattern_test = sum(n_pattern_tests_conservative > 0), tests = sum(n_tests), sites_in_tissue = sum(n_sites_in_tissue)), by = .(pattern, best_support)]
gcnt <- merge(CJ(pattern = c("ALL", "SOME", "NONE"), best_support = c("Strong", "Moderate")), gcnt, by = c("pattern", "best_support"), all.x = TRUE); for (c in names(gcnt)[-(1:2)]) set(gcnt, which(is.na(gcnt[[c]])), c, 0L)
gcnt[, pattern := factor(pattern, c("ALL", "SOME", "NONE"))]; gcnt[, best_support := factor(best_support, c("Strong", "Moderate"))]; setorder(gcnt, pattern, best_support)
tot <- gcnt[, c(.(best_support = "(both)"), lapply(.SD, sum)), by = pattern, .SDcols = names(gcnt)[-(1:2)]]
gcnt2 <- rbind(gcnt, tot, cbind(pattern = "(all)", best_support = "(both)", gcnt[, lapply(.SD, sum), .SDcols = names(gcnt)[-(1:2)]]))
W(gcnt2, "b_gene_level_counts.tsv"); print(gcnt2)
P("host genes: ", nrow(G), "; genes with any pattern site: ", sum(G$pattern != "NONE"), "; pattern sites-in-tissue summed over genes: ", sum(G$n_sites_pattern))
P("alternative reading of ALL/SOME/NONE over every supported site of the gene with host+levels (pattern requires lead host eQTL, so a site without it is not a pattern site):")
alt <- S[has_host & has_level, { s <- unique(data.table(k = paste(tissue, editing_site), p = pattern %in% TRUE)); .(pat = if (all(s$p)) "ALL" else if (any(s$p)) "SOME" else "NONE") }, by = host_id]
print(table(alt$pat[alt$host_id %in% G$host_id]))

## =====================================================================
## (c) published pairs by trait group
## =====================================================================
P("\n== (c) published pairs ==")
rd <- function(s) {
  r <- as.data.frame(read_excel(file.path(root, "data/edqtl/M5.xlsx"), sheet = s, col_names = FALSE, col_types = "text", .name_repair = "minimal"), stringsAsFactors = FALSE)
  h <- which(r[[1]] == "gene_name"); pre <- r[[1]][seq_len(h - 1)]; stopifnot(length(h) == 1, all(is.na(pre) | startsWith(pre, "#")))
  d <- r[(h + 1):nrow(r), ]; names(d) <- as.character(r[h, ]); d <- as.data.table(d); for (c in grep("COLOC", names(d), value = TRUE)) set(d, j = c, value = as.numeric(d[[c]])); d
}
ed <- rd("edQTL_gwas_coloc"); stopifnot(!anyNA(ed$COLOC_h4), !anyNA(ed$gene_name)); ed[, row_id := .I]
P("sheet rows: ", nrow(ed), "; H4 >= 0.9: ", sum(ed$COLOC_h4 >= 0.9), "; H4 within 1e-9 of 0.9: ", sum(abs(ed$COLOC_h4 - 0.9) < 1e-9), "; labels: ", uniqueN(ed$GWAS_trait), "; tissues: ", uniqueN(ed$tissue))
tm <- data.table(label = sort(unique(ed$GWAS_trait)))
tmap <- c("^Alzheimers" = "Alzheimer's disease", "^Amyotrophic-Lateral-Sclerosis" = "amyotrophic lateral sclerosis", "^Asthma-" = "asthma", "^Atopic-Dermatitis" = "atopic dermatitis",
          "^Autoimmune-Thyroid" = "autoimmune thyroid disease", "^BMI$" = "body mass index", "^Celiac" = "celiac disease", "^Coronary-Artery" = "coronary artery disease", "^Crohns" = "Crohn's disease",
          "^Depression" = "depression", "^Exfoliation" = "exfoliation syndrome", "^Height$" = "height", "^High-Density" = "HDL cholesterol", "^Inflammatory-Bowel" = "inflammatory bowel disease",
          "^Low-Density" = "LDL cholesterol", "^Lupus" = "lupus", "^Multiple-Sclerosis" = "multiple sclerosis", "^Neuroticism" = "neuroticism", "^Parkinsons" = "Parkinson's disease",
          "^Primary-Biliary" = "primary biliary cirrhosis", "^Primary-Sclerosing" = "primary sclerosing cholangitis", "^Psoriasis" = "psoriasis", "^Rheumatoid" = "rheumatoid arthritis",
          "^Schizophrenia" = "schizophrenia", "^Systemic-Sclerosis" = "systemic sclerosis", "^T2D" = "type 2 diabetes", "^Total-Cholesterol" = "total cholesterol", "^Triglycerides" = "triglycerides",
          "^Type-1-Diabetes" = "type 1 diabetes", "^Ulcerative" = "ulcerative colitis")
tm[, trait := { z <- rep(NA_character_, .N); for (p in names(tmap)) { hit <- grepl(p, label); stopifnot(all(is.na(z[hit]))); z[hit] <- tmap[[p]] }; z }]
stopifnot(!anyNA(tm$trait), nrow(tm) == 42, uniqueN(tm$trait) == 30)
grp <- list(Anthropometric = c("height", "body mass index"),
            `Immune-mediated` = c("asthma", "atopic dermatitis", "autoimmune thyroid disease", "celiac disease", "Crohn's disease", "inflammatory bowel disease", "ulcerative colitis", "lupus", "multiple sclerosis",
                                  "primary biliary cirrhosis", "primary sclerosing cholangitis", "psoriasis", "rheumatoid arthritis", "systemic sclerosis", "type 1 diabetes"),
            Cardiometabolic = c("coronary artery disease", "HDL cholesterol", "LDL cholesterol", "total cholesterol", "triglycerides", "type 2 diabetes"),
            `Neurological and psychiatric` = c("Alzheimer's disease", "amyotrophic lateral sclerosis", "Parkinson's disease", "depression", "neuroticism", "schizophrenia"),
            Other = "exfoliation syndrome")
gm <- data.table(trait = unlist(grp), group = rep(names(grp), lengths(grp))); stopifnot(nrow(gm) == 30, setequal(gm$trait, tm$trait))
tm <- merge(tm, gm, by = "trait"); W(tm[order(group, trait, label)], "c_trait_map.tsv")
ed[, trait := tm$trait[match(GWAS_trait, tm$label)]]; ed[, group := tm$group[match(GWAS_trait, tm$label)]]
prim <- ed[COLOC_h4 >= 0.9]; stopifnot(nrow(prim) == 1974)
tis <- unique(st$tissue); prim[, tissue_ed := tis[match(nrm(tissue), nrm(tis))]]; stopifnot(!anyNA(prim$tissue_ed))
prim[, kind := ifelse(grepl("^chr[0-9XYM]+_[0-9]+$", gene_name), "site identifier", ifelse(!(gene_name %in% gt$gene_name), "not a GENCODE v26 symbol", ifelse(nid[gene_name] > 1, "ambiguous symbol", "gene")))]
prim[, gene_id := ifelse(kind == "gene", gt$gene_id[match(gene_name, gt$gene_name)], NA_character_)]
print(table(kind = prim$kind)); P("names that are not GENCODE v26 symbols (distinct): ", paste(head(sort(unique(prim[kind == "not a GENCODE v26 symbol", gene_name])), 60), collapse = ", "))
# row -> sites, from the raw significant-pair files of all 49 tissues
rows <- list()
for (T in sort(unique(prim$tissue_ed))) {
  pr <- prim[tissue_ed == T & kind == "gene"]; if (!nrow(pr)) next
  stT <- st[tissue == T & has_host == TRUE]
  sg <- as.data.table(read_tsv(file.path(root, "data/edqtl/extracted", paste0(T, ".signif_variant_site_pairs.txt.gz")), col_types = cols_only(variant_id = "c", gene_id = "c"), progress = FALSE))
  stopifnot(setequal(unique(sg$gene_id), st[tissue == T, site]))
  sg <- sg[gene_id %in% stT$site]; vp <- tstrsplit(sg$variant_id, "_", fixed = TRUE); sg[, chrpos := paste0(sub("^chr", "", vp[[1]]), "_", vp[[2]])]; sg[, hid := stT$host_id[match(gene_id, stT$site)]]
  for (j in seq_len(nrow(pr))) {
    gs <- stT[host_id == pr$gene_id[j], site]
    if (!length(gs)) { rows[[length(rows) + 1]] <- data.table(row_id = pr$row_id[j], route = "no site of host in tissue", site = NA_character_); next }
    rs <- unique(sg[hid == pr$gene_id[j] & chrpos == pr$ref_SNP[j], gene_id])
    rows[[length(rows) + 1]] <- if (length(rs)) data.table(row_id = pr$row_id[j], route = "ref_SNP", site = rs) else data.table(row_id = pr$row_id[j], route = "gene", site = gs)
  }
}
rw <- rbindlist(rows); rw <- merge(rw, prim[, .(row_id, gene_name, gene_id, trait, group, tissue_ed, GWAS_trait, ref_SNP, COLOC_h4)], by = "row_id")
k <- match(paste(rw$tissue_ed, rw$site), paste(st$tissue, st$site)); stopifnot(!any(is.na(k[!is.na(rw$site)])))
rw <- cbind(rw, st[k, .(lead, ed_slope, eqtl_slope, has_level, n_samp, n_meas, median, zero_share, eqtl_sig, zero_slope, site_class, direction, assessable, pattern, src)])
P("ref_SNP format check: rows whose ref_SNP is not chr_pos: ", sum(!grepl("^[0-9XY]+_[0-9]+$", prim$ref_SNP)))
P("rows with gene resolved: ", sum(prim$kind == "gene"), "; reaching one or more sites: ", uniqueN(rw[!is.na(site), row_id]), " (through ref_SNP ", uniqueN(rw[route == "ref_SNP", row_id]), ", through the gene ", uniqueN(rw[route == "gene", row_id]),
  "); rows with an assessable site: ", uniqueN(rw[assessable == TRUE, row_id]))
prim[, unit := paste(gene_name, trait, sep = " | ")]; rw[, unit := paste(gene_name, trait, sep = " | ")]
us <- unique(rw[!is.na(site), .(unit, tissue_ed, site, assessable, pattern)])
ua <- us[, .(n_site_tissue = .N, n_assessable = sum(assessable), n_pattern = sum(pattern)), by = unit]
U <- unique(prim[, .(unit, gene_name, gene_id, kind, trait, group)]); stopifnot(!anyDuplicated(U$unit))
U <- merge(U, prim[, .(n_rows = .N, n_tissues = uniqueN(tissue_ed), max_H4 = max(COLOC_h4)), by = unit], by = "unit"); U <- merge(U, ua, by = "unit", all.x = TRUE)
for (c in c("n_site_tissue", "n_assessable", "n_pattern")) set(U, which(is.na(U[[c]])), c, 0L)
U[, assessable := n_assessable > 0]; U[, pattern_every := assessable & n_pattern == n_assessable]; U[, pattern_any := n_pattern > 0]
W(U[order(group, trait, gene_name)], "c_units.tsv")
P("units (gene_name x trait) from the 1,974 rows: ", nrow(U), "; of which gene_name is a site identifier: ", sum(U$kind == "site identifier"), "; not a GENCODE symbol: ", sum(U$kind == "not a GENCODE v26 symbol"),
  "; ambiguous: ", sum(U$kind == "ambiguous symbol"), "; resolved gene: ", sum(U$kind == "gene"))
P("assessable units: ", sum(U$assessable), "; pattern at every assessable site: ", sum(U$pattern_every), "; at one or more: ", sum(U$pattern_any))
P("assessable units relying on a site table not rebuilt in this run (earlier second-analyst table): ", uniqueN(rw[assessable == TRUE & src != "raw_this_run", unit]),
  "; relying only on this run's raw tables: ", sum(U$assessable) - uniqueN(rw[assessable == TRUE & src != "raw_this_run", unit]))
agg <- function(d) d[, .(pairs_all = .N, pairs_excluding_site_identifiers = sum(kind != "site identifier"), pairs_gene_resolved = sum(kind == "gene"), assessable = sum(assessable), pattern_every_site = sum(pattern_every), pattern_one_or_more = sum(pattern_any),
                         distinct_genes_assessable = uniqueN(gene_name[assessable]), distinct_genes_pattern_every = uniqueN(gene_name[pattern_every]))]
go <- names(grp)
ct <- rbind(U[, cbind(level = "trait", agg(.SD)), by = .(group, trait)], U[, cbind(trait = "(group total)", level = "group", agg(.SD)), by = group], cbind(group = "(all)", trait = "(all)", level = "all", agg(U)), use.names = TRUE)
miss <- gm[!(trait %in% U$trait)]; P("traits with no row at H4 >= 0.9: ", paste(miss$trait, collapse = ", "), "; traits present: ", uniqueN(U$trait))
if (nrow(miss)) { z <- cbind(miss[, .(group, trait)], level = "trait", agg(U[0])); ct <- rbind(ct, z, use.names = TRUE)
  mg <- setdiff(miss$group, U$group); if (length(mg)) ct <- rbind(ct, cbind(group = mg, trait = "(group total)", level = "group", agg(U[0])), use.names = TRUE) }
ct[, go_ := match(group, c(go, "(all)"))]; ct <- ct[order(go_, level != "group", -pairs_all, trait)]; ct[, go_ := NULL]
stopifnot(sum(ct$level == "trait") == 30, sum(ct[level == "trait", pairs_all]) == nrow(U), sum(ct[level == "group", pairs_all]) == nrow(U))
W(ct, "c_published_pairs_by_trait_group.tsv"); print(ct[], nrows = 100)
ap <- U[assessable == TRUE]
P("assessable pairs: height ", sum(ap$trait == "height"), ", body mass index ", sum(ap$trait == "body mass index"), "; immune-mediated ", sum(ap$group == "Immune-mediated"))
tg <- ap[, .N, by = gene_name][order(-N)]; P("assessable pairs: distinct genes ", nrow(tg), "; largest genes: ", paste(head(tg$gene_name, 8), head(tg$N, 8), sep = "=", collapse = ", "))
tg2 <- ap[pattern_every == TRUE, .N, by = gene_name][order(-N)]; P("pattern-every pairs: distinct genes ", nrow(tg2), "; largest: ", paste(head(tg2$gene_name, 8), head(tg2$N, 8), sep = "=", collapse = ", "))

## =====================================================================
## (d) pilot pairs
## =====================================================================
P("\n== (d) pilot pairs ==")
pil <- fread(file.path(root, "results/phase4/t11/A6_coloc_call_pilot/pairs.tsv"), sep = "\t", quote = "", skip = "editing_site", na.strings = NULL, select = c("editing_site", "tissue", "host", "gene", "lookup_call_r1_3way", "call_1e5_rel", "status"))
stopifnot(!anyDuplicated(pil[, paste(editing_site, tissue)]))
k <- match(paste(pil$tissue, pil$editing_site), paste(st$tissue, st$site)); stopifnot(!any(is.na(k)), all(st$src[k] == "raw_this_run"))
pil <- cbind(pil, st[k, .(host_id, has_matrix, median, zero_share, site_class, eqtl_sig, direction)])
P("pairs: ", nrow(pil), "; call values: ", paste(names(table(pil$call_1e5_rel)), table(pil$call_1e5_rel), sep = "=", collapse = "; "), "; empty call: ", sum(pil$call_1e5_rel == ""))
P("status values: ", paste(names(table(pil$status)), table(pil$status), sep = "=", collapse = "; "))
pil[, coloc := factor(ifelse(call_1e5_rel == "NOT ASSESSABLE", "undecided", call_1e5_rel), c("SHARED", "DISTINCT", "undecided"))]; stopifnot(!anyNA(pil$coloc))
lv <- c("lead is host eQTL", "lead is host sQTL only", "editing-specific"); stopifnot(all(pil$lookup_call_r1_3way %in% lv)); pil[, lookup := factor(lookup_call_r1_3way, lv)]
mk <- function(d, lab) { x <- as.data.table(as.data.frame.matrix(table(d$lookup, d$coloc)), keep.rownames = "lookup_call"); x[, total := SHARED + DISTINCT + undecided]; cbind(site_class = lab, x) }
dt <- rbind(mk(pil, "(all pairs)"), mk(pil[site_class == "rarely edited"], "rarely edited"), mk(pil[site_class == "other"], "other"), mk(pil[site_class == "class not available"], "class not available"))
W(dt, "d_pilot_lookup_by_coloc.tsv"); print(dt)
P("pilot lookup call 'lead is host eQTL' against this run's raw flag (lead is significant eQTL of strand-step host): agree ", sum((pil$lookup == "lead is host eQTL") == pil$eqtl_sig), " of ", nrow(pil))
P("pilot host column equals strand-step host: ", sum(!is.na(pil$host_id) & pil$host == pil$host_id), " of ", nrow(pil), "; site class by tissue:"); print(table(pil$tissue, pil$site_class))
W(pil[order(tissue, editing_site), .(editing_site, tissue, host, gene, lookup_call_r1_3way, call_1e5_rel, median, zero_share, site_class, raw_lead_is_host_eqtl = eqtl_sig, direction)], "d_pilot_pairs_with_class.tsv")

## =====================================================================
## (e) TRAP1 and TNFRSF14
## =====================================================================
P("\n== (e) TRAP1 and TNFRSF14 ==")
el <- list()
for (g in c("TRAP1", "TNFRSF14")) {
  stopifnot(nid[[g]] == 1); id <- gt$gene_id[gt$gene_name == g]
  a <- S[has_host == TRUE & host_id == id, .(gene = g, source = "screen", site = editing_site, tissue, trait_or_outcome = outcome, tier_default = tier_1e5, tier_conservative = tier_1e6, H4_default = H4_1e5, H4_conservative = H4_1e6, H4_published = NA_real_,
                                             route = NA_character_, ref_SNP = NA_character_, n_samp, n_meas, median, zero_share, site_class, lead, lead_is_host_eqtl = eqtl_sig, ed_slope, eqtl_slope, direction, pattern, site_table = "raw_this_run")]
  P(g, " (", id, "): screen records at sites hosted by the gene: ", sum(sc$has_host & sc$host_id == id), "; supported: ", nrow(a), "; registry records labelled with the symbol in column gene: ", sum(reg$gene == g),
    "; of those supported: ", sum(reg$gene == g & reg$supported))
  b <- rw[gene_name == g, .(gene = g, source = "published", site, tissue = tissue_ed, trait_or_outcome = GWAS_trait, tier_default = NA_character_, tier_conservative = NA_character_, H4_default = NA_real_, H4_conservative = NA_real_, H4_published = COLOC_h4,
                            route, ref_SNP, n_samp, n_meas, median, zero_share, site_class, lead, lead_is_host_eqtl = eqtl_sig, ed_slope, eqtl_slope, direction, pattern, site_table = src)]
  P(g, ": published rows H4>=0.9 with this gene_name: ", sum(prim$gene_name == g), " (any H4: ", sum(ed$gene_name == g), "); site-rows listed: ", nrow(b), "; rows with no site of the host in the tissue: ", sum(is.na(b$site)))
  el[[g]] <- rbind(a, b)
}
EL <- rbindlist(el)
EL[, assessed := ifelse(is.na(site), "not assessed: no significant site of the host in the tissue", ifelse(site_class == "class not available", "not assessed: no matrix row", ifelse(!lead_is_host_eqtl, "class only: lead is not a significant eQTL of the host", "assessed")))]
setorder(EL, gene, source, site, tissue, trait_or_outcome)
W(EL, "e_TRAP1_TNFRSF14_sites.tsv")
for (g in c("TRAP1", "TNFRSF14")) {
  d <- EL[gene == g]; u <- unique(d[!is.na(site), .(source, site, tissue, median, zero_share, site_class, lead_is_host_eqtl, direction, pattern, site_table)])
  P("\n", g, ": list rows ", nrow(d), " (screen ", sum(d$source == "screen"), ", published ", sum(d$source == "published"), "); distinct site-in-tissue: screen ", nrow(u[source == "screen"]), ", published ", nrow(u[source == "published"]),
    "; distinct coordinates ", uniqueN(u$site), "; tissues ", uniqueN(u$tissue))
  print(u[order(source, site, tissue)], nrows = 300)
  P("traits/outcomes: ", paste(names(table(d$trait_or_outcome)), table(d$trait_or_outcome), sep = "=", collapse = "; "))
  P("site tables not rebuilt in this run used for: ", paste(unique(u[site_table != "raw_this_run", tissue]), collapse = ", "))
}
P("\nDONE")
