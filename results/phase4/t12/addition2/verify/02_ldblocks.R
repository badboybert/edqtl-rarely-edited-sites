# Step 2: LD block of every lead (ldetect EUR, GRCh37) through the GTEx v8 lookup table. Streams the lookup.
# Resumable: checkpoint every chunk (lines consumed + hits so far).
root <- Sys.getenv("EDQTL_ROOT", ".")
out <- file.path(root, "results/phase4/t12/addition2/verify")
ck <- file.path(out, "ckpt")
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
fs <- list.files(ck, pattern = "\\.rds$", full.names = TRUE); fs <- fs[!grepl("lookup", fs)]
stopifnot(length(fs) == 9)
leads <- unique(unlist(lapply(fs, function(f) readRDS(f)$pairs$lead)))
say("distinct leads", length(leads))
cf <- file.path(ck, "lookup_progress.rds")
st <- if (file.exists(cf)) readRDS(cf) else list(done = 0, hits = character(0), finished = FALSE)
if (!st$finished) {
  lf <- file.path(root, "data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz")
  con <- gzfile(lf, "r")
  chunk <- 2e6
  if (st$done > 0) { left <- st$done; while (left > 0) { n <- min(left, chunk); invisible(readLines(con, n)); left <- left - n }; say("resumed after", st$done) }
  repeat {
    x <- readLines(con, chunk)
    if (!length(x)) break
    id <- sub("\t.*", "", x, perl = TRUE)
    st$hits <- c(st$hits, x[id %in% leads]); st$done <- st$done + length(x)
    saveRDS(st, cf)
    say("lines", st$done, "hits", length(st$hits))
  }
  close(con); st$finished <- TRUE; saveRDS(st, cf)
}
h <- do.call(rbind, strsplit(st$hits, "\t", fixed = TRUE))
lk <- data.frame(lead = h[, 1], b37 = h[, 8], stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(lk$lead))
say("leads found in lookup", nrow(lk), "of", length(leads), "; b37 NA:", sum(lk$b37 %in% c("NA", "")))
bed <- read.delim(file.path(root, "data/phase2_downloads/ldetect_eur_blocks/fourier_ls-all.bed"), strip.white = TRUE, stringsAsFactors = FALSE)
names(bed) <- c("chr", "start", "stop"); bed$chr <- trimws(bed$chr)
res <- data.frame(lead = leads, stringsAsFactors = FALSE)
res$b37 <- lk$b37[match(res$lead, lk$lead)]
p <- strsplit(ifelse(is.na(res$b37), "NA_NA", res$b37), "_", fixed = TRUE)
res$chr37 <- paste0("chr", sapply(p, `[`, 1)); res$pos37 <- suppressWarnings(as.numeric(sapply(p, `[`, 2)))
res$block <- NA_character_
for (i in seq_len(nrow(res))) {
  if (is.na(res$pos37[i])) next
  j <- which(bed$chr == res$chr37[i] & bed$start <= res$pos37[i] & res$pos37[i] < bed$stop)
  if (length(j) == 1) res$block <- replace(res$block, i, paste0(bed$chr[j], ":", bed$start[j]))
}
say("leads with no block (own block):", sum(is.na(res$block)))
res$own <- is.na(res$block)
res$block[res$own] <- paste0("own:", res$lead[res$own])
write.table(res, file.path(out, "lead_blocks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("DONE blocks; distinct blocks", length(unique(res$block)))
