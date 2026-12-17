# Addition 6 re-derivation: positive control of the raw site tables (PLAN_COMMON C3) and coverage checks.
suppressMessages(library(data.table)); root <- commandArgs(TRUE)[1]
out <- file.path(root, "results/phase4/t12/addition6/verify")
f <- list.files(file.path(out, "per_tissue_raw"), pattern = "[.]sites[.]tsv$", full.names = TRUE); cat("raw site tables:", length(f), "\n")
st <- rbindlist(lapply(f, fread, sep = "\t", quote = "", na.strings = "NA"))
host <- fread(file.path(root, "results/phase4/t12/strand_step/site_host_v3_t12.tsv"), sep = "\t", quote = "", na.strings = NULL, colClasses = "character", select = c("editing_site", "in_existing_table"))
st[, inex := host$in_existing_table[match(site, host$editing_site)]]
nine <- gsub("_", "-", sub("[.]v8[.].*$", "", list.files(file.path(root, "data/eqtl_sqtl/GTEx_Analysis_v8_eQTL"), pattern = "signif_variant_gene")))
cat("nine tissues (pre-extracted eQTL folder):", paste(nine, collapse = ", "), "\n"); stopifnot(length(nine) == 9, all(nine %in% st$tissue))
a <- st[!is.na(host_id) & has_matrix & !is.na(median) & eqtl_sig & ed_slope != 0 & eqtl_slope != 0]
a[, opp := sign(ed_slope) != sign(eqtl_slope)]
pc <- a[tissue %in% nine & inex == "Y"]; t11 <- c(setdiff(nine, "Whole-Blood"), "Kidney-Cortex"); pk <- a[tissue %in% t11 & inex == "Y"]
cat(sprintf("same control with Kidney-Cortex in place of Whole-Blood: median zero %d of %d; above zero %d of %d
", sum(pk$opp & pk$median == 0), sum(pk$median == 0), sum(pk$opp & pk$median > 0), sum(pk$median > 0)))
cat(sprintf("positive control: median zero %d of %d (expected 6998 of 7567); median above zero %d of %d (expected 2029 of 4066)\n", sum(pc$opp & pc$median == 0), sum(pc$median == 0), sum(pc$opp & pc$median > 0), sum(pc$median > 0)))
cat(sprintf("all 49 tissues: assessable site-tissue pairs %d; median zero %d (inverse %d); above zero %d (inverse %d)\n", nrow(a), sum(a$median == 0), sum(a$opp & a$median == 0), sum(a$median > 0), sum(a$opp & a$median > 0)))
# reader liveness: strings known to be in the files
stopifnot(st[tissue == "Liver" & site == "chr1_632450", lead] == "chr1_893953_G_A_b38", abs(st[tissue == "Liver" & site == "chr1_632450", ed_slope] + 1.46588) < 1e-9)
cat("liveness probe (Liver chr1_632450 lead and slope as in the .edsite file head): OK\n")
cat("median distribution among matrix rows: n", sum(st$has_matrix), " zero", sum(st$median == 0, na.rm = TRUE), " min", min(st$median, na.rm = TRUE), " max", max(st$median, na.rm = TRUE), "\n")
