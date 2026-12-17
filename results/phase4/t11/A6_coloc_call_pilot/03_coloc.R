# Author: Bertrand Chin-Ming Tan
# A6 pilot step 3: coloc.abf (R package coloc) of each site's edQTL against its host gene's eQTL in the same tissue.
# Inputs: work/harm_<T>.tsv (exact GRCh38 chr_pos_ref_alt joins, step 2), work/units.tsv,
#         results/phase2/p46_calib883/c_factors_site_tissue.tsv (calibration factor c; SE x c as scripts/46_calib883_02).
# Settings as the project (scripts/35, 39 b2, 42 step 07): type quant for both traits, sdY estimated by coloc from N and
# MAF, p1 = p2 = 1e-4 (default), p12 = 1e-5 and 1e-6, minimum 20 shared variants. N edQTL = project Ned; N eQTL = max(an)/2.
# Three-state call fixed in PRESPEC.txt. Resumable: one row per site x tissue appended to work/coloc_runs.tsv.partial;
# finished pairs are skipped. Log: work/coloc.log.
# Run: "C:/Program Files/R/R-4.4.1/bin/Rscript.exe" 03_coloc.R
suppressMessages({library(coloc); library(data.table)})
args <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
ROOT <- normalizePath(file.path(HERE, "..", "..", "..", ".."))
W <- file.path(HERE, "work"); LOGF <- file.path(W, "coloc.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
stopifnot(as.character(packageVersion("coloc")) >= "5.2")
Ned <- c("Whole-Blood" = 670, "Pancreas" = 305, "Artery-Aorta" = 387, "Adipose-Subcutaneous" = 581)   # scripts/35 constants
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")])
call3 <- function(h) {                       # h = H0..H4 ; PRESPEC rule
  if (anyNA(h)) return(c(NA_character_, NA_character_))
  if (h[5] >= 0.8) return(c("SHARED", ""))
  if (h[4] >= 0.8) return(c("DISTINCT", ""))
  if (sum(h[1:3]) >= 0.8) {
    w <- which.max(h[1:3])
    return(c("NOT ASSESSABLE", c("NA3 low power: neither trait (H0 largest)", "NA3 low power: edQTL only, no eQTL signal (H1 largest)",
                                 "NA3 low power: eQTL only, no edQTL signal (H2 largest)")[w]))
  }
  c("NOT ASSESSABLE", "NA4 ambiguous")
}
run1 <- function(d, Ne, k) {
  D1 <- list(snp = d$vid, beta = d$e_beta, varbeta = (k * d$e_se)^2, type = "quant", N = Ne, MAF = d$e_maf)
  D2 <- list(snp = d$vid, beta = d$q_beta, varbeta = d$q_se^2, type = "quant", N = max(d$q_an) / 2, MAF = d$q_maf)
  r1 <- suppressWarnings(suppressMessages(coloc.abf(D1, D2)))
  r2 <- suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6)))
  a <- pp(r1); b <- pp(r2); stopifnot(abs(sum(a) - 1) < 1e-6, abs(sum(b) - 1) < 1e-6)
  i <- which.max(r1$results$SNP.PP.H4)
  list(a = a, b = b, top = r1$results$snp[i], toppp = r1$results$SNP.PP.H4[i])
}

U <- fread(file.path(W, "units.tsv"), colClasses = "character")
CF <- fread(file.path(ROOT, "results/phase2/p46_calib883/c_factors_site_tissue.tsv"))
stopifnot(!anyDuplicated(CF[, paste(editing_site, tissue)]))
PART <- file.path(W, "coloc_runs.tsv.partial"); FINAL <- file.path(W, "coloc_runs.tsv")
done <- character()
if (file.exists(PART)) done <- fread(PART, colClasses = "character")$pair_key
say("resume: ", length(done), " of ", nrow(U), " pairs already done")
hn <- function(x, s) setNames(as.list(x), paste0(c("H0", "H1", "H2", "H3", "H4"), s))
for (T in unique(U$tissue)) {
  stopifnot(file.exists(file.path(W, paste0("harm_", T, ".done.json"))))
  H <- fread(file.path(W, paste0("harm_", T, ".tsv")))
  A <- fread(file.path(W, paste0("join_audit_", T, ".tsv")))
  u <- U[tissue == T]; nn <- 0
  for (i in seq_len(nrow(u))) {
    key <- paste(u$editing_site[i], T, sep = "|")
    if (key %in% done) next
    d <- H[editing_site == u$editing_site[i]]
    au <- A[editing_site == u$editing_site[i]]; stopifnot(nrow(au) == 1, au$host == u$host[i], nrow(d) == au$n_shared)
    cf <- CF[editing_site == u$editing_site[i] & tissue == T]; stopifnot(nrow(cf) == 1)
    cval <- if (cf$calib_status == "calibrated") cf$c else NA_real_
    row <- data.table(pair_key = key, editing_site = u$editing_site[i], tissue = T, host = u$host[i], eq_rows = au$eq_rows,
                      nSNP = nrow(d), c_factor = cval, calib_status = cf$calib_status, calib_n_shared = cf$n_shared)
    na5 <- rep(NA_real_, 5)                     # fixed column set for every row (append-safe)
    row <- cbind(row, as.data.table(c(hn(na5, "_1e5_rel"), hn(na5, "_1e6_rel"), hn(na5, "_1e5_cal"), hn(na5, "_1e6_cal"))))
    row[, `:=`(status = NA_character_, n_eqtl = NA_real_, ed_lead = NA_character_, ed_lead_p = NA_real_, eq_lead = NA_character_,
               eq_lead_p = NA_real_, top_snp_H4 = NA_character_, top_snp_PP_H4 = NA_real_)]
    if (au$eq_rows == 0) row[, status := "NA1 host gene has no rows in the eQTL file"]
    else if (nrow(d) < 20) row[, status := "NA2 fewer than 20 shared variants"]
    else {
      stopifnot(!anyDuplicated(d$vid), all(d$e_se > 0), all(d$q_se > 0))
      x <- run1(d, unname(Ned[T]), 1)
      set(row, j = names(hn(x$a, "_1e5_rel")), value = as.list(x$a)); set(row, j = names(hn(x$b, "_1e6_rel")), value = as.list(x$b))
      row[, `:=`(status = "coloc.abf returned posteriors", n_eqtl = max(d$q_an) / 2,
                 ed_lead = d$vid[which.min(d$e_p)], ed_lead_p = min(d$e_p), eq_lead = d$vid[which.min(d$q_p)], eq_lead_p = min(d$q_p),
                 top_snp_H4 = x$top, top_snp_PP_H4 = x$toppp)]
      if (!is.na(cval)) { y <- run1(d, unname(Ned[T]), cval)
        set(row, j = names(hn(y$a, "_1e5_cal")), value = as.list(y$a)); set(row, j = names(hn(y$b, "_1e6_cal")), value = as.list(y$b)) }
    }
    fwrite(row, PART, sep = "\t", append = file.exists(PART), col.names = !file.exists(PART))
    nn <- nn + 1
    if (nn %% 25 == 0) say(T, ": ", nn, " pairs run this session (", i, "/", nrow(u), ")")
  }
  say(T, " DONE: ", nrow(u), " pairs")
}
R <- fread(PART, sep = "\t")
stopifnot(nrow(R) == nrow(U), !anyDuplicated(R$pair_key))
fwrite(R, FINAL, sep = "\t")
say("WROTE coloc_runs.tsv: ", nrow(R), " pairs; status: ", paste(names(table(R$status)), table(R$status), collapse = "; "))

# ---- engine sanity: chr16_3678761 x TRAP1 eQTL, Adipose-Subcutaneous, +/-250 kb (project: 744 SNPs, H4 0.999475 / 0.994771)
S <- fread(file.path(W, "harm_SANITY_TRAP1_adipose_250kb.tsv"))
x <- run1(S, 581, 1)
proj <- fread(file.path(ROOT, "results/phase2/p26_dnase1/pairwise_coloc.tsv"))
pr <- proj[grepl("^edQTL:chr16_3678761:Adipose-Subcutaneous", trait1) & trait2 == "eQTL:TRAP1:Adipose-Subcutaneous" & window_kb == 250 & scale == "published"]
stopifnot(nrow(pr) == 1)
san <- data.table(check = "engine sanity: edQTL chr16_3678761 x TRAP1 eQTL, Adipose-Subcutaneous, +/-250 kb, released scale",
                  nSNP_pilot_code = nrow(S), nSNP_project = pr$nSNP, n_eqtl = max(S$q_an) / 2,
                  H = c("H0_1e5", "H1_1e5", "H2_1e5", "H3_1e5", "H4_1e5", "H0_1e6", "H1_1e6", "H2_1e6", "H3_1e6", "H4_1e6"),
                  pilot_code = c(x$a, x$b),
                  project = unlist(pr[, .(H0_1e5, H1_1e5, H2_1e5, H3_1e5, H4_1e5, H0_1e6, H1_1e6, H2_1e6, H3_1e6, H4_1e6)]))
san[, absdiff := abs(pilot_code - project)]
fwrite(san, file.path(W, "sanity_trap1.tsv"), sep = "\t")
say("SANITY TRAP1: nSNP ", nrow(S), " vs project ", pr$nSNP, "; H4 ", signif(x$a[5], 7), "/", signif(x$b[5], 7), " vs project ", pr$H4_1e5, "/", pr$H4_1e6,
    "; max |dH| ", signif(max(san$absdiff), 3))
# The project run (scripts/42 step 06) kept edQTL rows without an rsID (variant ID given directly); the pilot applies the
# registry filter (rsID required, scripts/35), so it has one variant fewer here (chr16_3616545 indel, no rsID; checked).
stopifnot(pr$nSNP - nrow(S) == 1, max(san$absdiff) < 1e-5)
say("SANITY PASS")
