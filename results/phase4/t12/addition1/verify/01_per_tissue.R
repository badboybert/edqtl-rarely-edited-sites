# Addition 1 independent re-derivation (second analyst, R). Step 1: per-tissue tables from raw files.
# Usage: Rscript 01_per_tissue.R <project_root> <eqtl_dir> <matrix_dir> <out_dir>
# Resumable: one checkpoint (three TSVs + .done) per tissue; finished tissues are skipped.
suppressMessages(library(readr))
a <- commandArgs(TRUE)
root <- a[1]; eqdir <- a[2]; matdir <- a[3]; out <- a[4]
ck <- file.path(out, "per_tissue"); dir.create(ck, showWarnings = FALSE, recursive = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }

host <- read.delim(file.path(root, "results/phase4/t12/strand_step/site_host_v3_t12.tsv"),
                   quote = "", comment.char = "", stringsAsFactors = FALSE, na.strings = "NA")
stopifnot(!anyDuplicated(host$editing_site))
host <- host[, c("editing_site", "host_status_v3", "host_v3_gene_id_versionless", "span_gene_ids", "in_existing_table")]

edfiles <- list.files(file.path(root, "data/edqtl/extracted"), pattern = "\\.edsite\\.txt\\.gz$")
tissues <- sub("\\.edsite\\.txt\\.gz$", "", edfiles)
stopifnot(length(tissues) == 49)
eqfiles <- list.files(eqdir, pattern = "signif_variant_gene_pairs\\.txt\\.gz$")
norm <- function(x) gsub("[-_]", "", x)
eqkey <- norm(sub("\\.v8\\.signif_variant_gene_pairs\\.txt\\.gz$", "", eqfiles))
stopifnot(length(eqfiles) == 49, !anyDuplicated(eqkey), setequal(eqkey, norm(tissues)))

for (i in seq_along(tissues)) {
  t <- tissues[i]
  done <- file.path(ck, paste0(t, ".done"))
  if (file.exists(done)) { say(i, "/49", t, "skip (checkpoint)"); next }
  # --- edQTL
  ed <- read.delim(gzfile(file.path(root, "data/edqtl/extracted", paste0(t, ".edsite.txt.gz"))),
                   quote = "", stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(ed$gene_id))
  sg <- read.delim(gzfile(file.path(root, "data/edqtl/extracted", paste0(t, ".signif_variant_site_pairs.txt.gz"))),
                   quote = "", stringsAsFactors = FALSE)
  sigsites <- unique(sg$gene_id)
  stopifnot(all(sigsites %in% ed$gene_id))
  n_q05 <- sum(ed$qval <= 0.05, na.rm = TRUE)
  p <- ed[ed$gene_id %in% sigsites, c("gene_id", "variant_id", "tss_distance", "slope", "qval")]
  names(p) <- c("site", "lead", "tss_distance", "ed_slope", "ed_qval")
  # is the .edsite lead itself among the site's significant pairs?
  p$lead_in_signif <- paste(p$lead, p$site) %in% paste(sg$variant_id, sg$gene_id)
  rm(sg)
  m <- match(p$site, host$editing_site)
  p$in_host_table <- !is.na(m)
  p$host_status <- host$host_status_v3[m]
  p$host_gene <- ifelse(!is.na(p$host_status) & p$host_status == "host", host$host_v3_gene_id_versionless[m], NA)
  p$span_gene_ids <- host$span_gene_ids[m]
  p$in_existing <- host$in_existing_table[m]
  # --- matrix (matrix position + 1 = site position; exact match)
  L <- readLines(gzfile(file.path(matdir, paste0(t, ".20cov.60samps.txt.gz"))))
  hdr <- strsplit(L[1], "\t", fixed = TRUE)[[1]]
  stopifnot(hdr[1] == "site")
  samples <- hdr[-1]
  L <- L[-1]
  key <- sub("\t.*$", "", L)
  kchr <- sub("_[0-9]+$", "", key); kpos <- as.numeric(sub("^.*_", "", key))
  stopifnot(!any(is.na(kpos)))
  key1 <- paste0(kchr, "_", format(kpos + 1, scientific = FALSE, trim = TRUE))
  stopifnot(!anyDuplicated(key1))
  mm <- match(p$site, key1)
  p$has_matrix <- !is.na(mm)
  p$n_all <- NA_integer_; p$n_meas <- NA_integer_; p$n_zero <- NA_integer_; p$med <- NA_real_
  for (j in which(p$has_matrix)) {
    f <- strsplit(L[mm[j]], "\t", fixed = TRUE)[[1]][-1]
    stopifnot(length(f) == length(samples))
    isna <- f == "NA"
    v <- as.numeric(f[!isna])
    stopifnot(!any(is.na(v)))
    p$n_all[j] <- length(f); p$n_meas[j] <- length(v); p$n_zero[j] <- sum(v == 0)
    p$med[j] <- if (length(v)) median(v) else NA_real_
  }
  n_matrix_rows <- length(L); rm(L, key, key1)
  # --- eQTL (significant variant-gene pairs of the same tissue)
  ef <- file.path(eqdir, eqfiles[match(norm(t), eqkey)])
  eq <- read_tsv(ef, col_types = cols_only(variant_id = col_character(), gene_id = col_character(), slope = col_double()),
                 progress = FALSE)
  n_eq <- nrow(eq)
  stopifnot(n_eq > 1000, !any(is.na(eq$slope)))
  eq <- eq[eq$variant_id %in% p$lead, ]
  eq$gene <- sub("\\..*$", "", eq$gene_id)
  # versionless ids must stay unique per variant (e.g. _PAR_Y)
  stopifnot(!anyDuplicated(paste(eq$variant_id, eq$gene)))
  p$host_eqtl_slope <- eq$slope[match(paste(p$lead, p$host_gene), paste(eq$variant_id, eq$gene))]
  # all eQTL genes of each lead, for significant sites with host + matrix row + host eQTL (entering) -> control (i)
  ent <- p[!is.na(p$host_gene) & p$has_matrix & !is.na(p$host_eqtl_slope), c("site", "lead")]
  oth <- merge(ent, as.data.frame(eq[, c("variant_id", "gene", "slope")]), by.x = "lead", by.y = "variant_id")
  names(oth)[names(oth) == "slope"] <- "eqtl_slope"
  p$tissue <- t; if (nrow(oth)) oth$tissue <- t else oth$tissue <- character(0)
  write.table(p, file.path(ck, paste0(t, ".pairs.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(oth, file.path(ck, paste0(t, ".eqtl_at_leads.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(samples, file.path(ck, paste0(t, ".samples.txt")))
  writeLines(sprintf("%s\t%d\t%d\t%d\t%d\t%d\t%d", t, nrow(ed), length(sigsites), n_q05, n_matrix_rows, n_eq, nrow(ent)), done)
  say(i, "/49", t, "edsite", nrow(ed), "signif", length(sigsites), "q<=0.05", n_q05, "matrix rows", n_matrix_rows,
      "eQTL rows", n_eq, "entering", nrow(ent))
}
say("ALL DONE")
