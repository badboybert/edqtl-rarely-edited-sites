# Addition 6 independent re-derivation, stage 1: per-tissue site table from the raw GTEx files.
# Author: Bertrand Chin-Ming Tan (second analyst script). Resumable: one output per tissue, skipped when present.
# usage: Rscript 01_sites.R <project root> <scratch dir with eqtl/GTEx_Analysis_v8_eQTL and mat/> <tissue> [<tissue> ...]
suppressMessages({library(data.table); library(readr)})
args <- commandArgs(TRUE); root <- args[1]; S <- args[2]; tissues <- args[-(1:2)]
out <- file.path(root, "results/phase4/t12/addition6/verify"); pt <- file.path(out, "per_tissue_raw"); dir.create(pt, showWarnings = FALSE)
host <- fread(file.path(root, "results/phase4/t12/strand_step/site_host_v3_t12.tsv"), sep = "\t", quote = "", na.strings = NULL, colClasses = "character")
stopifnot(!anyDuplicated(host$editing_site))
reg <- fread(file.path(root, "registry/coloc_records.tsv"), sep = "\t", quote = "", colClasses = "character", select = c("editing_site", "tissue"))
pil <- fread(file.path(root, "results/phase4/t11/A6_coloc_call_pilot/pairs.tsv"), sep = "\t", quote = "", colClasses = "character", skip = "editing_site", select = c("editing_site", "tissue"))
extra <- unique(rbind(reg, pil))
for (T in tissues) {
  f1 <- file.path(pt, paste0(T, ".sites.tsv"))
  if (file.exists(f1)) { cat("[skip]", T, "\n"); next }
  t0 <- Sys.time()
  sg <- as.data.table(read_tsv(file.path(root, "data/edqtl/extracted", paste0(T, ".signif_variant_site_pairs.txt.gz")), col_types = cols_only(variant_id = "c", gene_id = "c"), progress = FALSE))
  es <- as.data.table(read_tsv(file.path(root, "data/edqtl/extracted", paste0(T, ".edsite.txt.gz")), col_types = cols_only(gene_id = "c", variant_id = "c", slope = "d", qval = "d", pval_nominal = "d"), progress = FALSE))
  stopifnot(!anyDuplicated(es$gene_id), nrow(sg) > 0, nrow(es) > 0)
  sig <- unique(sg$gene_id); stopifnot(all(sig %in% es$gene_id))
  ex <- setdiff(extra[tissue == T, editing_site], sig)
  st <- data.table(tissue = T, site = c(sig, ex), significant = c(rep(TRUE, length(sig)), rep(FALSE, length(ex))))
  m <- match(st$site, es$gene_id); st[, in_edsite := !is.na(m)]; st[, lead := es$variant_id[m]]; st[, ed_slope := es$slope[m]]
  h <- match(st$site, host$editing_site)
  st[, host_status := host$host_status_v3[h]]
  st[, host_id := ifelse(!is.na(h) & host$host_status_v3[h] == "host", host$host_v3_gene_id_versionless[h], NA_character_)]
  st[, host_name := ifelse(is.na(host_id), NA_character_, host$host_v3[h])]
  stopifnot(all(is.na(st$host_id) | grepl("^ENSG[0-9]+$", st$host_id)))
  # matrix
  mf <- file.path(S, "mat", paste0(T, ".20cov.60samps.txt.gz"))
  ml <- read_lines(mf, progress = FALSE)
  hd <- strsplit(ml[1], "\t", fixed = TRUE)[[1]]; nsamp <- length(hd) - 1
  mid <- sub("\t.*$", "", ml[-1]); stopifnot(!anyDuplicated(mid), all(grepl("^chr.+_[0-9]+$", mid)))
  msite <- paste0(sub("_[0-9]+$", "", mid), "_", format(as.numeric(sub("^.*_", "", mid)) + 1, scientific = FALSE, trim = TRUE))
  k <- match(st$site, msite); st[, has_matrix := !is.na(k)]; st[, n_samp := nsamp]
  nm <- rep(NA_integer_, nrow(st)); md <- rep(NA_real_, nrow(st)); nz <- rep(NA_integer_, nrow(st)); mx <- rep(NA_real_, nrow(st))
  for (i in which(!is.na(k))) {
    v <- strsplit(ml[k[i] + 1], "\t", fixed = TRUE)[[1]][-1]; stopifnot(length(v) == nsamp)
    x <- suppressWarnings(as.numeric(v)); stopifnot(all(is.na(x) == (v == "NA")))
    nm[i] <- sum(!is.na(x)); md[i] <- median(x, na.rm = TRUE); nz[i] <- sum(x == 0, na.rm = TRUE); mx[i] <- suppressWarnings(max(x, na.rm = TRUE))
  }
  st[, n_meas := nm]; st[, median := md]; st[, n_zero := nz]; st[, max_level := mx]
  n_mat <- length(mid); rm(ml); gc()
  # eQTL
  efs <- list.files(file.path(S, "eqtl/GTEx_Analysis_v8_eQTL"), pattern = "signif_variant_gene_pairs"); ef <- file.path(S, "eqtl/GTEx_Analysis_v8_eQTL", efs[gsub("[-_]", "", sub("[.]v8[.].*$", "", efs)) == gsub("[-_]", "", T)]); stopifnot(length(ef) == 1, file.exists(ef))
  eq <- as.data.table(read_tsv(ef, col_types = cols_only(variant_id = "c", gene_id = "c", slope = "d"), progress = FALSE))
  n_eq <- nrow(eq); stopifnot(n_eq > 1e4)
  eq <- eq[variant_id %in% st$lead]; eq[, gene_id := sub("[.].*$", "", gene_id)]
  stopifnot(!anyDuplicated(eq[, paste(variant_id, gene_id)]))
  ek <- match(paste(st$lead, st$host_id), paste(eq$variant_id, eq$gene_id))
  st[, eqtl_sig := !is.na(ek) & !is.na(host_id) & !is.na(lead)]; st[, eqtl_slope := eq$slope[ek]]
  st[, lead_is_any_eqtl := lead %in% eq$variant_id]
  fwrite(st, paste0(f1, ".tmp"), sep = "\t", quote = FALSE, na = "NA"); file.rename(paste0(f1, ".tmp"), f1)
  cat(sprintf("[done] %s signif_sites=%d extra_nonsignif=%d host=%d matrix_rows=%d samp=%d has_matrix=%d eqtl_rows=%d lead_host_eqtl=%d %.0fs\n", T, length(sig), length(ex),
              sum(!is.na(st$host_id)), n_mat, nsamp, sum(st$has_matrix), n_eq, sum(st$eqtl_sig), as.numeric(difftime(Sys.time(), t0, units = "secs")))); flush.console()
}
cat("STAGE 1 DONE\n")
