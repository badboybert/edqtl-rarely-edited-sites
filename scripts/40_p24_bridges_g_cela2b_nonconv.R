# 40_p24_bridges_g_cela2b_nonconv.R  (P2.4 part c: diagnose the ORIGINAL CELA2B eGFR SuSiE non-convergence)
# scripts/21 reported (and 40_p24_bridges_f reproduced) that eGFR SuSiE at CELA2B does not converge in 200 iterations
# on the cached inputs (results/stageB/susie/CELA2B_*), which the ledger attributed to 1000G reference LD. The P2.4
# rebuilt input (same +-200 kb window, rule in script e) converges. This script asks WHY, on the cached input:
#  1. LD/allele diagnostics: estimate_s_rss + kriging_rss (flag logLR>2 & |z|>2) on the cached eGFR z;
#  2. susie_rss (L=10) at max_iter 200 (as scripts/21), 1000 and 3000: converged? iterations?;
#  3. which SNPs differ between the cached set and the P2.4 set, by reason (palindromic with panel freq 0.4-0.6;
#     absent from BUN; other), and refits after removing each class.
# Output: results/phase2/p24_bridges/susie/CELA2B_cached_nonconvergence.tsv (+ _snpdiff.tsv)
suppressMessages({library(coloc); library(susieR); library(data.table)})
ROOT <- Sys.getenv("EDQTL_ROOT", "."); setwd(ROOT)
P24 <- file.path(ROOT, "results/phase2/p24_bridges")
REFDIR <- paste0(Sys.getenv("EDQTL_EXTERNAL", "."), "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
ed <- fread("results/stageB/susie/CELA2B_ed.tsv"); eg <- fread("results/stageB/susie/CELA2B_egfr.tsv")
snps <- readLines("results/stageB/susie/CELA2B_ld2.snplist")
R <- as.matrix(fread("results/stageB/susie/CELA2B_ld2.ld")); colnames(R) <- rownames(R) <- snps
bim <- fread(sprintf("%s/1000G.EUR.QC.1.bim", REFDIR)); bim <- bim[V2 %in% snps]; setkey(bim, V2)
common <- snps[snps %in% ed$rsid & snps %in% eg$rsid]
ed <- ed[match(common, rsid)]; eg <- eg[match(common, rsid)]
a1 <- bim[common, V5]; a2 <- bim[common, V6]; R <- R[common, common]
eg_b <- ifelse(toupper(eg$ea) == toupper(a1), eg$beta, -eg$beta)
ok <- (toupper(ed$alt) == toupper(a1) | toupper(ed$alt) == toupper(a2)) & (toupper(eg$ea) == toupper(a1) | toupper(eg$ea) == toupper(a2))
common <- common[ok]; eg <- eg[ok]; eg_b <- eg_b[ok]; R <- R[ok, ok]; a1 <- a1[ok]; a2 <- a2[ok]
z <- eg_b / eg$se; names(z) <- common; n <- 567460
# NB: plink was run WITHOUT --keep-allele-order for the cached LD (results/stageB/susie/CELA2B_ld2.log), so the
# sign of r refers to plink's in-memory A1; scripts/21 aligned z to the .bim A1. Check whether these agree:
frq <- tempfile(); system2(paste0(Sys.getenv("EDQTL_EXTERNAL", "."), "/paper 6/analysis/tools/plink19/plink.exe"),
  c("--bfile", shQuote(sprintf("%s/1000G.EUR.QC.1", REFDIR)), "--extract", shQuote("results/stageB/susie/CELA2B_ld2.snplist"),
    "--freq", "--out", shQuote(frq)), stdout = FALSE, stderr = FALSE)
fr <- fread(paste0(frq, ".frq")); setkey(fr, SNP)
a1_mem <- fr[common, A1]
n_swapped <- sum(toupper(a1_mem) != toupper(a1))
PART <- file.path(P24, "susie/CELA2B_cached_nonconvergence.tsv.partial")
LOGF <- file.path(ROOT, "logs", "phase2_p24_bridges_g.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
done <- if (file.exists(PART)) fread(PART)[, paste(analysis, max_iter)] else character()
fit <- function(lab, zz, RR, maxit) {   # checkpointed: one row appended per finished refit; finished refits skipped
  if (paste(lab, maxit) %in% done) { say("skip (done): ", lab, " max_iter=", maxit); return(invisible()) }
  t0 <- Sys.time(); w <- character()
  f <- withCallingHandlers(tryCatch(susie_rss(z = zz, R = RR, n = n, L = 10, max_iter = maxit), error = function(e) e),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  row <- if (inherits(f, "error")) data.table(analysis = lab, n_snp = length(zz), max_iter = maxit, converged = NA, niter = NA, n_cs = NA, cs_sizes = NA,
                                              elbo_final = NA, seconds = el, cs_members = NA, note = conditionMessage(f)) else
    data.table(analysis = lab, n_snp = length(zz), max_iter = maxit, converged = f$converged, niter = f$niter, n_cs = length(f$sets$cs),
               cs_sizes = paste(lengths(f$sets$cs), collapse = ";"), elbo_final = tail(f$elbo, 1), seconds = el,
               cs_members = paste(vapply(f$sets$cs, function(ix) paste(names(zz)[ix][order(-f$pip[ix])][1:min(3, length(ix))], collapse = ","), ""), collapse = " / "),
               note = paste(substr(gsub("\\s+", " ", unique(w)), 1, 80), collapse = " | "))
  fwrite(row, PART, sep = "\t", append = file.exists(PART))
  say(lab, " max_iter=", maxit, ": converged=", row$converged, " niter=", row$niter, " n_cs=", row$n_cs, " (", round(el, 1), " s)")
}
s0 <- estimate_s_rss(z, R, n); kr <- as.data.table(kriging_rss(z, R, n, s = s0)$conditional_dist); kr[, snp := common]
kr[, flagged := logLR > 2 & abs(z) > 2]
diag_note <- sprintf("s_est=%.4g; kriging flagged=%d (%s); plink in-memory A1 differs from .bim A1 for %d SNPs", s0, sum(kr$flagged),
                 paste(kr[flagged == TRUE]$snp, collapse = ","), n_swapped)
say("diagnostics on cached eGFR input: ", diag_note)
for (mi in c(200, 1000, 3000)) fit("cached input as scripts/21 (z aligned to .bim A1)", z, R, mi)
# realign z to plink's in-memory A1 (the allele the cached r signs refer to)
z_mem <- ifelse(toupper(a1_mem) == toupper(a1), z, -z)
fit("cached input, z re-aligned to the A1 that the cached LD signs refer to", z_mem, R, 1000)
# SNP-set difference vs the P2.4 input
p24 <- fread(file.path(P24, "susie_inputs/CELA2B_z.tsv"))
bun <- fread(file.path(P24, "extract_v2/gwas_BUN_region.tsv"))
pal <- (paste0(toupper(a1), toupper(a2)) %in% c("AT","TA","CG","GC"))
pf <- fr[common, MAF]  # A1 frequency (in-memory A1 = minor) -> palindromic ambiguity if 0.4-0.6 either way
amb <- pal & pf >= 0.4 & pf <= 0.6
inbun <- common %in% bun$RSID
diffs <- data.table(snp = common, in_P24_set = common %in% p24$variant_id, palindromic_ambiguous = amb, in_BUN = inbun,
                    kriging_flagged = kr$flagged, z = z, z_memA1 = z_mem)
egr <- fread(file.path(P24, "extract_v2/gwas_eGFR_region.tsv"))[, .(snp = RSID, eGFR_n_total_sum = n_total_sum)][!duplicated(snp)]
diffs <- merge(diffs, egr, by = "snp", all.x = TRUE, sort = FALSE)
stopifnot(nrow(diffs) == length(common), setequal(diffs$snp, common))   # one row per cached SNP after the join
fwrite(diffs[in_P24_set == FALSE], file.path(P24, "susie/CELA2B_cached_snpdiff.tsv"), sep = "\t")
q <- function(v) sprintf("n=%d min=%g median=%g max=%g", length(v), min(v), median(v), max(v))
say("eGFR n_total_sum: cached SNPs absent from BUN ", q(diffs[in_BUN == FALSE]$eGFR_n_total_sum),
    "; cached SNPs present in BUN ", q(diffs[in_BUN == TRUE]$eGFR_n_total_sum))
fit("cached input as scripts/21 (z aligned to .bim A1), CS members recorded", z, R, 200)
keep1 <- !amb
fit("cached input minus palindromic-ambiguous SNPs (z .bim-A1 aligned)", z[keep1], R[keep1, keep1], 1000)
keep2 <- inbun
fit("cached input restricted to SNPs present in BUN (z .bim-A1 aligned)", z[keep2], R[keep2, keep2], 1000)
out <- rbind(data.table(analysis = "diagnostics on cached eGFR input (scripts/21 alignment)", n_snp = length(z), note = diag_note), fread(PART), fill = TRUE)
fwrite(out, file.path(P24, "susie/CELA2B_cached_nonconvergence.tsv"), sep = "\t")
print(out)
cat(sprintf("cached SNPs not in P2.4 set: %d (palindromic-ambiguous %d, absent from BUN %d)\n", sum(!diffs$in_P24_set),
            sum(!diffs$in_P24_set & diffs$palindromic_ambiguous), sum(!diffs$in_P24_set & !diffs$in_BUN)))
