# Independent spot check of site_edited_strand_new.tsv against Ensembl REST (GRCh38).
# Run from project root: Rscript results/phase4/t12/strand_step/verify_refbase/verify_refbase.R
out_dir <- "results/phase4/t12/strand_step/verify_refbase"
f_new   <- "results/phase4/t12/strand_step/site_edited_strand_new.tsv"
f_old   <- "results/phase2/p48_rederive/site_host_v3_allsites.tsv"

d <- read.delim(f_new, colClasses = "character", na.strings = character(0), quote = "", check.names = FALSE)
stopifnot(identical(names(d), c("editing_site", "ref_base_plus", "edited_strand")))
n_lines <- length(readLines(f_new))
cat("rows:", nrow(d), " file lines:", n_lines, "\n")

## ---- whole-file checks ----
wf <- list()
wf$n_rows          <- nrow(d)
wf$lines_minus_hdr <- n_lines - 1L
wf$n_dup_site      <- sum(duplicated(d$editing_site))
wf$n_bad_site_fmt  <- sum(!grepl("^chr([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)_[1-9][0-9]*$", d$editing_site))
wf$n_bad_base      <- sum(!d$ref_base_plus %in% c("A", "C", "G", "T"))
exp_strand <- ifelse(d$ref_base_plus == "A", "+", ifelse(d$ref_base_plus == "T", "-", "nonAT"))
wf$n_strand_rule_violations <- sum(d$edited_strand != exp_strand)
wf$n_ws_or_empty   <- sum(grepl("^[[:space:]]|[[:space:]]$", unlist(d)) | unlist(d) == "")
old <- read.delim(f_old, colClasses = "character", quote = "", check.names = FALSE)
stopifnot("editing_site" %in% names(old), nrow(old) > 0)
wf$n_old_sites     <- nrow(old)
wf$n_overlap_old   <- sum(d$editing_site %in% old$editing_site)
# liveness of the overlap test: old sites must share the same naming format
wf$old_fmt_ok      <- all(grepl("^chr[0-9XYM]+_[0-9]+$", old$editing_site))
cat("base table:\n"); print(table(d$ref_base_plus, d$edited_strand, useNA = "ifany"))
cat("chrom table:\n"); print(table(sub("_.*", "", d$editing_site)))
print(unlist(wf))

## ---- sample ----
set.seed(4812)
idx <- sample(nrow(d), 300)
s <- d[idx, ]
s$row_index <- idx
s$chrom <- sub("^chr", "", sub("_.*", "", s$editing_site))
s$pos   <- sub(".*_", "", s$editing_site)

## ---- fetch (resumable: cache appended per site) ----
cache_f <- file.path(out_dir, "fetch_cache.tsv")
cache <- if (file.exists(cache_f)) read.delim(cache_f, colClasses = "character", header = FALSE,
                                              col.names = c("editing_site", "ensembl_base")) else
  data.frame(editing_site = character(0), ensembl_base = character(0))
fetch1 <- function(chrom, pos) {
  u <- sprintf("https://rest.ensembl.org/sequence/region/human/%s:%s..%s:1?content-type=text/plain", chrom, pos, pos)
  for (att in 1:6) {
    r <- tryCatch({ con <- url(u, open = "rb"); on.exit(try(close(con), silent = TRUE), add = TRUE)
                    x <- readLines(con, warn = FALSE); close(con); x },
                  error = function(e) NULL, warning = function(w) NULL)
    if (!is.null(r) && length(r) == 1 && grepl("^[ACGTNacgtn]$", r)) return(toupper(r))
    Sys.sleep(1.5 * att)
  }
  NA_character_
}
for (i in seq_len(nrow(s))) {
  if (s$editing_site[i] %in% cache$editing_site) next
  b <- fetch1(s$chrom[i], s$pos[i])
  if (!is.na(b)) {
    cat(s$editing_site[i], "\t", b, "\n", sep = "", file = cache_f, append = TRUE)
    cache <- rbind(cache, data.frame(editing_site = s$editing_site[i], ensembl_base = b))
  }
  if (i %% 25 == 0) { cat(format(Sys.time(), "%H:%M:%S"), "done", i, "/ 300; fetched", nrow(cache), "\n"); flush.console() }
  Sys.sleep(0.1)
}
s$ensembl_base <- cache$ensembl_base[match(s$editing_site, cache$editing_site)]
s$fetched      <- !is.na(s$ensembl_base)
s$base_agree   <- s$fetched & s$ensembl_base == s$ref_base_plus
s$strand_expected <- ifelse(s$ref_base_plus == "A", "+", ifelse(s$ref_base_plus == "T", "-", "nonAT"))
s$strand_rule_ok  <- s$edited_strand == s$strand_expected
write.table(s[, c("row_index", "editing_site", "ref_base_plus", "edited_strand", "ensembl_base",
                  "fetched", "base_agree", "strand_expected", "strand_rule_ok")],
            file.path(out_dir, "sample_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nSAMPLE: n =", nrow(s), " fetched =", sum(s$fetched), " agree =", sum(s$base_agree),
    " disagree =", sum(s$fetched & !s$base_agree), " not fetched =", sum(!s$fetched),
    " strand rule violations =", sum(!s$strand_rule_ok), "\n")
cat("sample base composition (file):\n"); print(table(s$ref_base_plus))
cat("sample base composition (Ensembl):\n"); print(table(s$ensembl_base, useNA = "ifany"))
if (any(s$fetched & !s$base_agree)) print(s[s$fetched & !s$base_agree, c("editing_site", "ref_base_plus", "ensembl_base")])
saveRDS(list(wf = wf, s = s), file.path(out_dir, "result.rds"))
