# Positive control (C3). The T11 figures (6,998 of 7,567; 2,029 of 4,066) came from T11's host rule: existing strand-aware
# table, PLUS, for sites outside it, the single GENCODE gene spanning the site on either strand ("GTF unique-span").
# Here: nine tissues; existing-table host, else unique entry of span_gene_ids from the strand-step table.
suppressMessages(library(readr))
a <- commandArgs(TRUE); root <- a[1]; eqdir <- a[2]; out <- a[3]
nine <- c("Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial", "Heart-Atrial-Appendage",
          "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood")
tot <- NULL
for (t in nine) {
  p <- read.delim(file.path(out, "per_tissue", paste0(t, ".pairs.tsv")), quote = "", stringsAsFactors = FALSE)
  ns <- lengths(strsplit(ifelse(is.na(p$span_gene_ids), "", p$span_gene_ids), "+", fixed = TRUE))
  p$h <- ifelse(p$in_existing == "Y", p$host_gene, ifelse(ns == 1, p$span_gene_ids, NA))
  p$src <- ifelse(p$in_existing == "Y", "existing", "gtf_unique_span")
  eq <- read_tsv(file.path(eqdir, paste0(gsub("-", "_", t), ".v8.signif_variant_gene_pairs.txt.gz")),
                 col_types = cols_only(variant_id = col_character(), gene_id = col_character(), slope = col_double()), progress = FALSE)
  eq <- eq[eq$variant_id %in% p$lead, ]
  p$a <- eq$slope[match(paste(p$lead, p$h), paste(eq$variant_id, sub("[.].*$", "", eq$gene_id)))]
  p <- p[!is.na(p$h) & !is.na(p$a), ]
  p$opp <- sign(p$ed_slope) != sign(p$a)
  tot <- rbind(tot, p[, c("tissue", "site", "src", "has_matrix", "med", "opp")])
  cat(t, nrow(p), "\n"); flush.console()
}
r <- function(d, l) cat(sprintf("%s: all %d (opp %d) | with matrix row %d | median 0: %d of %d | median > 0: %d of %d\n", l, nrow(d), sum(d$opp),
  sum(d$has_matrix), sum(d$opp & d$has_matrix & d$med == 0), sum(d$has_matrix & d$med == 0), sum(d$opp & d$has_matrix & d$med > 0), sum(d$has_matrix & d$med > 0)))
r(tot, "T11 rule (existing + GTF unique-span)   [T11: 11814 pairs, opp 9134; 11633 matrix; 6998/7567; 2029/4066]")
r(tot[tot$src == "existing", ], "existing strand-aware table only        [T11: 11302 pairs, opp 8750]")
r(tot[tot$src != "existing", ], "GTF unique-span only                    [T11: 512 pairs, opp 384]")
