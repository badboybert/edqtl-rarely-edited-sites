# 45_host_v3_03_verify_R.R -- INDEPENDENT re-implementation of rules R1-R6 in R/data.table (different language, different
# parser, different interval logic from scripts/45_host_v3_01_annotate.py). Written from the rule text, not from the Python code.
# Input : GENCODE v26 transcript-level GTF (MD5-verified), p44 edited strand per site, MR-hit site list.
# Output: results/phase2/p45_host_v3/verify_R/site_host_v3_R.tsv  (compared to the Python table by 45_host_v3_04_claims_and_compare.py)
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("EDQTL_ROOT", ".")
outdir <- file.path(root, "results/phase2/p45_host_v3/verify_R"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
logf <- file(file.path(root, "logs/phase2b_S1A_verifyR.log"), open = "at")
say <- function(...) { m <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste(..., collapse = " ")); cat(m, "\n"); cat(m, "\n", file = logf); flush(logf) }
gtf <- file.path(root, "data/phase2_downloads/p23_kidney_gencode_v26/gencode.v26.annotation.gtf.gz")
say("reading GTF ...")
x <- readLines(gzfile(gtf)); x <- x[!startsWith(x, "#")]
d <- fread(text = x, sep = "\t", header = FALSE, quote = "", col.names = c("chr", "src", "feat", "s", "e", "score", "strand", "frame", "attr"),
           colClasses = list(character = c(1, 2, 3, 6, 7, 8, 9), integer = c(4, 5)))
rm(x); gc()
say("rows:", nrow(d))
gx <- function(a, key) sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", a)   # first occurrence
genes <- d[feat == "gene", .(chr, gs = s, ge = e, gstrand = strand, gid = gx(attr, "gene_id"), gname = gx(attr, "gene_name"), gtype = gx(attr, "gene_type"))]
tr <- d[feat == "transcript", .(chr, ts = s, te = e, strand, gid = gx(attr, "gene_id"), tid = gx(attr, "transcript_id"),
                                 basic = grepl('tag "basic"', attr, fixed = TRUE), rt = grepl('tag "readthrough_transcript"', attr, fixed = TRUE))]
stopifnot(nrow(genes) == 58219, nrow(tr) == 199324, !anyDuplicated(genes$gid), !anyDuplicated(tr$tid))
feat <- d[feat %in% c("exon", "CDS", "UTR", "start_codon", "stop_codon"), .(chr, fs = s, fe = e, ftype = feat, tid = gx(attr, "transcript_id"))]
rm(d); gc()
cdsb <- feat[ftype %in% c("CDS", "start_codon", "stop_codon"), .(clo = min(fs), chi = max(fe)), by = tid]
setkey(cdsb, tid)

sites <- fread(file.path(root, "results/phase2/p44_strand/site_strand_host.tsv"), select = c("editing_site", "edited_strand"))
sites[, c("chr", "pos") := tstrsplit(editing_site, "_", fixed = TRUE)]; sites[, pos := as.integer(pos)]
stopifnot(nrow(sites) == 1607, !anyDuplicated(sites$editing_site))
LNC <- c("lincRNA", "antisense", "sense_intronic", "sense_overlapping", "processed_transcript", "3prime_overlapping_ncRNA", "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding")
cls_of <- function(t) ifelse(t == "protein_coding", 0L, ifelse(t %in% LNC, 1L, 2L))

# features that contain a site (interval join), used for R4
sq <- sites[, .(chr, fs = pos, fe = pos, site = editing_site)]
setkey(feat, chr, fs, fe); setkey(sq, chr, fs, fe)
fh <- foverlaps(sq, feat, by.x = c("chr", "fs", "fe"), by.y = c("chr", "fs", "fe"), type = "within", nomatch = NULL)
fh <- fh[, .(site, tid, ftype)]
say("site-feature hits:", nrow(fh))

res <- list()
for (i in seq_len(nrow(sites))) {
  s <- sites$editing_site[i]; ch <- sites$chr[i]; p <- sites$pos[i]; st <- sites$edited_strand[i]
  g_here <- genes[chr == ch & gs <= p & ge >= p]
  out <- data.table(editing_site = s, edited_strand = st)
  if (nrow(g_here) == 0) {                                   # R5
    gc_ <- genes[chr == ch]; gc_[, dist := pmax(gs - p, p - ge, 0L)]
    dm <- min(gc_$dist); nb <- gc_[dist == dm][order(gid)]
    out[, `:=`(status = "intergenic", host_gid = NA_character_, host_name = NA_character_, support = "intergenic", n_tied = 0L, tied = NA_character_,
               tx_used = NA_character_, loc = "intergenic", loc_detail = "intergenic", near_gid = nb$gid[1], near_dist = dm, near_n = nrow(nb))]
  } else {
    cand <- tr[chr == ch & ts <= p & te >= p & strand == st & !rt]                       # R1
    if (nrow(cand) == 0) {
      out[, `:=`(status = "none", host_gid = NA_character_, host_name = NA_character_, support = "none", n_tied = 0L, tied = NA_character_,
                 tx_used = NA_character_, loc = "not assessed", loc_detail = "not assessed", near_gid = NA_character_, near_dist = NA_integer_, near_n = NA_integer_)]
    } else {
      if (any(cand$basic)) { cand <- cand[basic == TRUE]; sup <- "basic" } else sup <- "non-basic only"   # R2
      cg <- cand[, .(nb = sum(basic)), by = gid]
      cg <- merge(cg, genes[, .(gid, gname, gtype, span = ge - gs + 1L)], by = "gid")
      cg[, cl := cls_of(gtype)]
      top <- cg[cl == min(cl)]
      top <- top[order(-nb, span, gid)]                                                    # R3
      h <- top$gid[1]; hn <- top$gname[1]
      used <- sort(cand[gid == h]$tid)
      # R4
      per <- vapply(used, function(t) {
        f <- fh[site == s & tid == t, ftype]; cb <- cdsb[t]
        if (any(f %in% c("CDS", "start_codon", "stop_codon"))) return("CDS")
        if ("UTR" %in% f) {
          if (is.na(cb$clo)) return("UTR (unresolved: transcript has no CDS)")
          tstr <- tr[tid == t, strand]
          before <- p < cb$clo
          if (tstr == "+") return(if (before) "5'UTR" else "3'UTR") else return(if (before) "3'UTR" else "5'UTR")
        }
        if ("exon" %in% f) return(if (is.na(cb$clo)) "exon (non-coding transcript)" else "exon (coding transcript; no CDS/UTR feature)")
        "intron"
      }, character(1))
      kinds <- unique(per)
      det <- if ("CDS" %in% kinds) "CDS" else if (any(kinds %in% c("5'UTR", "3'UTR"))) paste0("UTR (", paste(c("5'", "3'")[c("5'UTR", "3'UTR") %in% kinds], collapse = "/"), ")") else
        if (any(startsWith(kinds, "UTR (unresolved"))) "UTR (unresolved)" else if ("exon (non-coding transcript)" %in% kinds) "exon (non-coding transcript)" else
        if (any(startsWith(kinds, "exon (coding"))) "exon (coding transcript; no CDS/UTR feature)" else "intronic"
      out[, `:=`(status = "host", host_gid = h, host_name = hn, support = sup, n_tied = nrow(top), tied = paste(top$gid, collapse = ";"),
                 tx_used = paste(used, collapse = ";"), loc = if (det == "intronic") "intronic" else "exonic", loc_detail = det,
                 near_gid = NA_character_, near_dist = NA_integer_, near_n = NA_integer_)]
      out[, loc_by_tx := paste(paste0(used, ":", per), collapse = ";")]
    }
  }
  # R6 (opposite-strand gene records spanning the site with >=1 basic spanning transcript)
  og <- g_here[gstrand != st]
  nob <- 0L
  if (nrow(og) > 0) for (gg in og$gid) nob <- nob + as.integer(any(tr[gid == gg & chr == ch & ts <= p & te >= p, basic]))
  out[, `:=`(n_opp_genes = nrow(og), n_opp_basic = nob)]
  res[[i]] <- out
  if (i %% 200 == 0) say("  sites:", i)
}
R <- rbindlist(res, fill = TRUE)
fwrite(R, file.path(outdir, "site_host_v3_R.tsv"), sep = "\t")
say("wrote", nrow(R), "rows;", "host:", sum(R$status == "host"), "none:", sum(R$status == "none"), "intergenic:", sum(R$status == "intergenic"))
