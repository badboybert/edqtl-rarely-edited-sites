# Step 2: LD block of every lead of an entering pair (GTEx v8 lookup -> b37 -> ldetect EUR block).
# Usage: Rscript 02_blocks.R <project_root> <out_dir>
# Resumable: the lookup stream is checkpointed every 5M lines (hits appended, offset recorded).
a <- commandArgs(TRUE); root <- a[1]; out <- a[2]
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
fs <- list.files(file.path(out, "per_tissue"), pattern = "\\.pairs\\.tsv$", full.names = TRUE)
stopifnot(length(fs) == 49)
leads <- unique(unlist(lapply(fs, function(f) {
  p <- read.delim(f, quote = "", stringsAsFactors = FALSE)
  p$lead[!is.na(p$host_gene) & p$has_matrix & !is.na(p$host_eqtl_slope)]
})))
say("leads of entering pairs (49 tissues):", length(leads))
hitf <- file.path(out, "lookup_hits.tsv"); offf <- file.path(out, "lookup_offset.txt")
lk <- file.path(root, "data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz")
off <- if (file.exists(offf)) as.numeric(readLines(offf)[1]) else 0
if (!is.finite(off) || off >= 0) {
  con <- gzfile(lk, "r")
  h <- readLines(con, 1)
  stopifnot(identical(strsplit(h, "\t")[[1]][c(1, 8)], c("variant_id", "variant_id_b37")))
  if (off == 0) { if (file.exists(hitf)) file.remove(hitf) } else {
    say("resuming after", off, "lines"); left <- off
    while (left > 0) { n <- min(left, 2e6); x <- readLines(con, n); left <- left - length(x); if (!length(x)) break }
  }
  chunk <- 1e6; nsince <- 0; buf <- character(0)
  repeat {
    x <- readLines(con, chunk)
    if (!length(x)) break
    id <- sub("\t.*$", "", x)
    k <- id %in% leads
    if (any(k)) buf <- c(buf, paste(id[k], sub("^.*\t", "", x[k]), sep = "\t"))
    off <- off + length(x); nsince <- nsince + length(x)
    if (nsince >= 5e6) {
      if (length(buf)) cat(buf, file = hitf, sep = "\n", append = TRUE)
      buf <- character(0); writeLines(as.character(off), offf); nsince <- 0
      say("lookup lines", off)
    }
  }
  if (length(buf)) cat(buf, file = hitf, sep = "\n", append = TRUE)
  close(con)
  writeLines(c("-1", as.character(off)), offf)   # -1 = complete
  say("lookup complete, lines", off)
}
hit <- read.delim(hitf, header = FALSE, col.names = c("lead", "b37"), stringsAsFactors = FALSE, na.strings = character(0))
stopifnot(!anyDuplicated(hit$lead))
say("leads found in lookup:", nrow(hit), "of", length(leads))
bed <- read.table(file.path(root, "data/phase2_downloads/ldetect_eur_blocks/fourier_ls-all.bed"), header = TRUE,
                  stringsAsFactors = FALSE, strip.white = TRUE)
names(bed) <- c("chr", "start", "stop"); bed$chr <- trimws(bed$chr)
res <- data.frame(lead = leads, stringsAsFactors = FALSE)
res$b37 <- hit$b37[match(res$lead, hit$lead)]
pp <- strsplit(ifelse(is.na(res$b37), "NA_NA", res$b37), "_", fixed = TRUE)
res$chr37 <- sapply(pp, `[`, 1); res$pos37 <- suppressWarnings(as.numeric(sapply(pp, `[`, 2)))
res$chr37[is.na(res$pos37)] <- NA
res$block <- NA_character_
for (c in unique(na.omit(res$chr37))) {
  b <- bed[bed$chr == paste0("chr", c), ]; b <- b[order(b$start), ]
  w <- which(res$chr37 == c)
  if (!nrow(b)) next
  # BED half-open [start, stop)
  k <- findInterval(res$pos37[w], b$start)
  ok <- k >= 1; ok[ok] <- res$pos37[w][ok] < b$stop[k[ok]]
  res$block[w[ok]] <- paste0("chr", c, ":", b$start[k[ok]])
}
res$mapped <- !is.na(res$block)
# a lead that maps to no block is its own block
res$block[!res$mapped] <- paste0("own:", res$lead[!res$mapped])
# ordering key for tie-breaks (lower coordinate): chromosome index, then block start (own blocks: b38 position of the lead)
lp <- strsplit(res$lead, "_", fixed = TRUE)
chrn <- sub("^chr", "", sapply(lp, `[`, 1)); chrn[chrn == "X"] <- "23"; chrn[chrn == "Y"] <- "24"
res$ord_chr <- as.numeric(chrn)
res$ord_pos <- ifelse(res$mapped, as.numeric(sub("^.*:", "", res$block)), as.numeric(sapply(lp, `[`, 2)))
write.table(res, file.path(out, "lead_blocks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("mapped to a block:", sum(res$mapped), "| own block:", sum(!res$mapped), "(not in lookup:", sum(is.na(res$b37)),
    ", b37 NA/unparsed:", sum(!is.na(res$b37) & is.na(res$pos37)), ")")
say("distinct blocks:", length(unique(res$block)))
