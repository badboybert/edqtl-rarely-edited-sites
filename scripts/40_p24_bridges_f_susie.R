# 40_p24_bridges_f_susie.R  (P2.4 part c: SuSiE diagnostics + coloc.susie for the 4 kidney-core loci)
# Inputs: results/phase2/p24_bridges/susie_inputs/<GENE>_{z.tsv, ld.ld, ld.snplist} (script e; z aligned to the
#   1000G EUR .bim A1 allele; LD signed on A1 dosage, plink --keep-allele-order) = the 3-trait COMMON SNP set;
#   results/phase2/p24_bridges/susie_inputs_full/<GENE>_<trait>_{z.tsv, ld.ld, ld.snplist} (script l) = each trait's
#   OWN harmonised SNP set in the same window (FIX ROUND 1).
# Per locus x trait (edQTL in the record tissue, eGFR, BUN):
#   LD/allele diagnostics: s = susieR::estimate_s_rss(z, R, n) ('null-mle'; 0 = z consistent with R);
#     susieR::kriging_rss(z, R, n, s): flagged = logLR > 2 & |z| > 2 (susieR vignette rule); a flagged SNP is
#     'flip-consistent' if -z is closer than z to its conditional mean. FIX ROUND 1: also |z_std_diff| > 3 (alternative
#     rule), and the POWER of the vignette rule: each of the top-5 |z| SNPs is flipped in turn (s re-estimated) and we
#     count how many planted flips are flagged; the gate is 'uninformative' for a trait whose max |z| < 3.
#     LD matrix: numerical rank (eigenvalues > 1e-8 x largest), smallest eigenvalue, number of negative eigenvalues
#     (n = 489 < p, so R is rank-deficient; estimate_s_rss/kriging_rss emit 'R is not positive semidefinite' via message(),
#     now captured in col non_psd_warning).
#   Fine-mapping: susieR::susie_rss(z, R, n, L = 10, max_iter = 1000), other arguments at package defaults
#     (coverage 0.95, min_abs_corr 0.5, estimate_residual_variance = FALSE, check_prior = TRUE).
#     Reported: converged flag, iterations, final ELBO, credible sets (size, purity = min |r|, members + PIP, lbf),
#     'CS lead PIP' = max PIP inside a CS; 'global max PIP' = max PIP over all SNPs (can sit outside every CS);
#     per-effect prior variance V and lbf; n_cs at L = 1 (sensitivity). A fit with 0 CS is labelled
#     'no signal (0 CS)', not counted as evidence of convergence-to-something.
#   FULL-SET fits (FIX ROUND 1): each trait refit on its own full SNP set; converged / n_cs / CS lead reported.
#   coloc.susie (coloc 5.2.3) for each trait pair where both fits have >= 1 credible set, at p12 = 1e-5, 1e-6 and
#     5e-6; FIX ROUND 1: coloc.abf on the IDENTICAL SNP set beside it (edQTL slope/se + GTEx MAF; eGFR and BUN as
#     P-value from z + GWAS allele frequency + scalar N, i.e. sdY = 1).
#   CALIBRATION SENSITIVITY for SuSiE (FIX ROUND 1; never replaces the primary): edQTL z / c for c in
#     {c_min, c_median, c_max} (calib_factors.tsv), refit, coloc.susie vs eGFR (and BUN where BUN has a CS);
#     rows appended to calib_sensitivity.tsv with method = 'SuSiE + coloc.susie'.
# STATUS per locus x trait pair (definitions; FIX ROUND 1 relabels):
#   flagged    = selected for multi-signal analysis (all 4 by the P2.4 brief; original pipeline flag reported alongside)
#   attempted  = susie_rss returned a fit (no error) for both traits on the common set
#   converged  = both common-set fits converged within max_iter; convergence_scope adds whether each trait's
#                FULL-SET fit also converged ('set-dependent' if not)
#   cs_level_result (replaces 'resolved') = 'CS-level shared (not fine-mapped)' if coloc.susie PP.H4 >= 0.8 for some
#                credible-set pair at p12 = 1e-5; 'CS-level distinct' if PP.H3 >= 0.8; 'not resolved' otherwise;
#                'no credible set in <trait>' when a trait has 0 CS.
#   qualifiers = prior-dependent (PP.H4 < 0.8 at p12 = 1e-6), method-dependent (coloc.abf on the same SNPs PP.H4 < 0.8
#                at 1e-5), set-dependent (a full-set fit did not converge), calibration-dependent (calibrated
#                coloc.susie PP.H4 crosses 0.8 at either p12), weak outcome signal (outcome lead P > 5e-8 in window),
#                truncated outcome peak (the +-1 Mb eGFR lead lies outside the SuSiE window).
#   state      = positive (CS-level shared, no qualifier) / dependent (<qualifier tags>) (CS-level shared at 1e-5 with
#                >= 1 qualifier) / screened-negative (not resolved, or CS-level distinct) / screened-negative -
#                uninformative (a trait has no credible set).
# POSITIVE CONTROL: the cached CELA2B/ALDOA inputs are re-run exactly as scripts/21_coloc_susie.R did.
# Outputs: results/phase2/p24_bridges/{susie_diagnostics.tsv, susie_coloc.tsv, susie_status.tsv,
#   susie_fullset_fits.tsv, susie_positive_control_cached.tsv, susie/<GENE>_credible_sets.tsv,
#   susie/<GENE>_kriging_flagged.tsv}; appends SuSiE rows to calib_sensitivity.tsv (idempotent).
# Run: Rscript scripts/40_p24_bridges_f_susie.R      Log: logs/phase2_p24_bridges_f.log
suppressMessages({library(coloc); library(susieR); library(data.table); library(jsonlite)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
P24 <- file.path(ROOT, "results/phase2/p24_bridges"); SI <- file.path(P24, "susie_inputs"); OD <- file.path(P24, "susie")
SF <- file.path(P24, "susie_inputs_full")
dir.create(OD, showWarnings = FALSE)
LOGF <- file.path(ROOT, "logs", "phase2_p24_bridges_f.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
L <- 10; MAXIT <- 1000
Ned <- c("Adipose-Subcutaneous"=581, "Artery-Tibial"=584, "Pancreas"=305)   # as scripts/35
N_eGFR <- 567460
N_BUN <- as.numeric(fromJSON(file.path(P24, "extract_v2", "verify_other.json"))$gwas_BUN$max_n_total_sum_genomewide)
LOCI <- data.table(gene = c("CELA2B","ALDOA","DNASE1","RABGEF1"), chr = c("1","16","16","7"),
                   site = c("chr1_15490612","chr16_30068553","chr16_3678761","chr7_66740097"),
                   tissue = c("Pancreas","Artery-Tibial","Adipose-Subcutaneous","Artery-Tibial"))
LOCI[, record_key := paste(site, tissue, "eGFR", sep = "|")]
gl <- fread(file.path(ROOT, "results/stageB/gene_level_all.tsv"))[outcome == "eGFR", .(gene, needs_susie)]
ran21 <- c("CELA2B", "ALDOA")   # scripts/21_coloc_susie.R lines 42-43
calib <- fread(file.path(P24, "calib_factors.tsv"))

run_susie <- function(z, R, n, Lx = L) {
  warns <- character(); msgs <- character()
  fit <- withCallingHandlers(tryCatch(susie_rss(z = z, R = R, n = n, L = Lx, max_iter = MAXIT), error = function(e) e),
                             warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
                             message = function(m) { msgs <<- c(msgs, trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
  list(fit = fit, warns = warns, msgs = msgs)
}
krig <- function(z, R, n) {   # estimate_s_rss / kriging_rss emit the non-PSD warning via message(): captured here
  msgs <- character()
  out <- capture.output(withCallingHandlers({ s_est <- estimate_s_rss(z, R, n)
                          kr <- suppressWarnings(as.data.table(kriging_rss(z, R, n, s = s_est)$conditional_dist)) },
                          message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }))
  list(s = s_est, kr = kr, psd_print = any(grepl("positive semidefinite", c(out, msgs))))
}
fit_trait <- function(z, R, n, snp) {
  K <- krig(z, R, n); kr <- K$kr
  kr[, snp := snp]
  kr[, flagged := logLR > 2 & abs(z) > 2]
  kr[, flip_consistent := abs(-z - condmean) < abs(z - condmean)]
  kr[, flagged_zstd3 := abs(z_std_diff) > 3]
  # power of the vignette rule: plant a sign flip at each of the top-5 |z| SNPs in turn
  top <- order(-abs(z))[1:min(5, length(z))]
  pw <- vapply(top, function(k) { z2 <- z; z2[k] <- -z2[k]; K2 <- krig(z2, R, n)
    isTRUE(K2$kr$logLR[k] > 2 & abs(K2$kr$z[k]) > 2) }, TRUE)
  S <- run_susie(z, R, n); S1 <- run_susie(z, R, n, Lx = 1)
  list(s = K$s, kr = kr, fit = S$fit, warns = S$warns, msgs = S$msgs, power = sum(pw), power_n = length(pw), fitL1 = S1$fit,
       psd_print = K$psd_print)
}
eff_stats <- function(f) {   # per-effect prior variance V and lbf; effects with V > 1e-8
  V <- as.numeric(f$V); lbf <- as.numeric(f$lbf)
  list(V_max = max(V), lbf_max = max(lbf), n_effects_V_pos = sum(V > 1e-8))
}
summ_fit <- function(F, gene, trait, snp, z, n) {
  base <- data.table(gene = gene, trait = trait, set = "common", n_snp = length(snp), n = n, L = L, max_iter = MAXIT,
                     lead_snp = snp[which.max(abs(z))], lead_absz = max(abs(z)), s_est_null_mle = F$s,
                     kriging_flagged = sum(F$kr$flagged), kriging_flagged_flip_consistent = sum(F$kr$flagged & F$kr$flip_consistent),
                     kriging_flagged_snps = paste(F$kr[flagged == TRUE][order(-logLR)]$snp, collapse = ";"),
                     kriging_flagged_zstd3 = sum(F$kr$flagged_zstd3), kriging_zstd3_with_absz_gt2 = sum(F$kr$flagged_zstd3 & abs(F$kr$z) > 2),
                     kriging_max_logLR = max(F$kr$logLR),
                     kriging_power_planted_flips = sprintf("%d/%d", F$power, F$power_n),
                     kriging_gate = if (max(abs(z)) < 3) "uninformative (max |z| < 3: rule needs |z| > 2 at a flagged SNP)" else
                                    sprintf("informative (planted flips flagged %d/%d)", F$power, F$power_n),
                     warnings = paste(unique(F$warns), collapse = " | "),
                     messages = paste(unique(F$msgs), collapse = " | "),
                     non_psd_warning = F$psd_print || any(grepl("positive semidefinite", F$msgs)))
  if (inherits(F$fit, "error")) return(cbind(base, data.table(fit_status = paste("ERROR:", conditionMessage(F$fit)), converged = NA,
        niter = NA, elbo_final = NA, n_cs = NA, cs_sizes = NA, cs_purity_min_abs_corr = NA, cs_lead_snps = NA, cs_lead_pips = NA)))
  f <- F$fit; cs <- f$sets$cs
  pur <- if (length(cs)) f$sets$purity$min.abs.corr else numeric()
  leads <- vapply(cs, function(ix) snp[ix][which.max(f$pip[ix])], ""); lpip <- vapply(cs, function(ix) max(f$pip[ix]), 0)
  cslbf <- if (length(cs)) f$lbf[f$sets$cs_index] else numeric()
  es <- eff_stats(f)
  ncs1 <- if (inherits(F$fitL1, "error")) NA_integer_ else length(F$fitL1$sets$cs)
  cbind(base, data.table(fit_status = "fit returned", converged = isTRUE(f$converged), niter = f$niter,
        elbo_final = tail(f$elbo, 1), n_cs = length(cs), cs_sizes = paste(lengths(cs), collapse = ";"),
        cs_purity_min_abs_corr = paste(signif(pur, 4), collapse = ";"), cs_lead_snps = paste(leads, collapse = ";"),
        cs_lead_pips = paste(signif(lpip, 4), collapse = ";"), cs_lbf = paste(signif(cslbf, 4), collapse = ";"),
        global_max_pip_snp = snp[which.max(f$pip)], global_max_pip = max(f$pip),
        global_max_pip_in_a_cs = which.max(f$pip) %in% unlist(cs),
        V_max = es$V_max, effect_lbf_max = es$lbf_max, n_effects_V_pos = es$n_effects_V_pos, n_cs_L1 = ncs1,
        fit_label = if (length(cs) == 0) sprintf("no signal (0 CS; max effect lbf %.3g, max V %.3g)", es$lbf_max, es$V_max) else
                    sprintf("%d CS", length(cs))))
}
ld_diag <- function(R) { ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  data.table(ld_p = nrow(R), ld_rank = sum(ev > 1e-8 * max(ev)), ld_min_eig = min(ev), ld_n_neg_eig = sum(ev < -1e-10)) }
abf_same <- function(x, a, b, ti) {   # coloc.abf on the identical SNP set
  mk <- function(tr) {
    if (tr == "edQTL") list(snp = x$variant_id, beta = x$slope, varbeta = x$slope_se^2, type = "quant", N = unname(Ned[ti]), MAF = x$maf)
    else { fq <- x[[paste0("freqA1_", tr)]]; list(snp = x$variant_id, pvalues = 2 * pnorm(-abs(x[[paste0("z_", tr)]])), type = "quant",
                N = if (tr == "eGFR") N_eGFR else N_BUN, MAF = pmin(fq, 1 - fq)) } }
  r5 <- suppressWarnings(suppressMessages(coloc.abf(mk(a), mk(b), p12 = 1e-5)))$summary
  r6 <- suppressWarnings(suppressMessages(coloc.abf(mk(a), mk(b), p12 = 1e-6)))$summary
  data.table(abf_same_set_nsnps = r5[["nsnps"]], abf_same_set_H1_1e5 = r5[["PP.H1.abf"]], abf_same_set_H2_1e5 = r5[["PP.H2.abf"]],
             abf_same_set_H3_1e5 = r5[["PP.H3.abf"]], abf_same_set_H4_1e5 = r5[["PP.H4.abf"]],
             abf_same_set_H3_1e6 = r6[["PP.H3.abf"]], abf_same_set_H4_1e6 = r6[["PP.H4.abf"]])
}
csus <- function(A, B, p12) { cs <- tryCatch(suppressWarnings(suppressMessages(coloc.susie(A, B, p12 = p12))), error = function(e) e)
  if (inherits(cs, "error") || !nrow(as.data.table(cs$summary))) return(NULL); as.data.table(cs$summary) }

diag <- list(); csrows <- list(); colocrows <- list(); status <- list(); krf <- list(); fullrows <- list(); calrows <- list()
for (i in seq_len(nrow(LOCI))) {
  g <- LOCI$gene[i]; ti <- LOCI$tissue[i]
  x <- fread(file.path(SI, paste0(g, "_z.tsv")))
  snp <- readLines(file.path(SI, paste0(g, "_ld.snplist")))
  R <- as.matrix(fread(file.path(SI, paste0(g, "_ld.ld")), header = FALSE)); dimnames(R) <- list(snp, snp)
  stopifnot(identical(x$variant_id, snp), nrow(R) == length(snp), isSymmetric(unname(R), tol = 1e-6))
  ldd <- ld_diag(R)
  flog <- fromJSON(file.path(SF, paste0(g, "_full_log.json")))
  ns <- c(edQTL = unname(Ned[ti]), eGFR = N_eGFR, BUN = N_BUN)
  fits <- list(); ann <- list(); full <- list()
  for (tr in c("edQTL", "eGFR", "BUN")) {
    z <- x[[paste0("z_", tr)]]; names(z) <- snp
    F <- fit_trait(z, R, ns[[tr]], snp); fits[[tr]] <- F
    d <- cbind(summ_fit(F, g, tr, snp, z, ns[[tr]]), ldd); diag[[length(diag) + 1]] <- d
    kk <- F$kr[flagged == TRUE | flagged_zstd3 == TRUE]; if (nrow(kk)) krf[[length(krf) + 1]] <- cbind(data.table(gene = g, trait = tr), kk)
    if (!inherits(F$fit, "error")) {
      f <- F$fit
      for (j in seq_along(f$sets$cs)) { ix <- f$sets$cs[[j]]
        csrows[[length(csrows) + 1]] <- data.table(gene = g, trait = tr, cs = names(f$sets$cs)[j], cs_size = length(ix),
          purity_min_abs_corr = f$sets$purity$min.abs.corr[j], purity_mean_abs_corr = f$sets$purity$mean.abs.corr[j],
          coverage = f$sets$coverage[j], cs_lbf = f$lbf[f$sets$cs_index[j]], variant = snp[ix], pip = f$pip[ix], z = z[ix],
          pos37 = x$pos37[ix], pos38 = x$pos38[ix]) }
      ann[[tr]] <- coloc:::annotate_susie(f, snp, R)
    }
    # ---- full-set fit (this trait's own harmonised SNP set) ----
    xf <- fread(file.path(SF, paste0(g, "_", tr, "_z.tsv"))); sf <- readLines(file.path(SF, paste0(g, "_", tr, "_ld.snplist")))
    Rf <- as.matrix(fread(file.path(SF, paste0(g, "_", tr, "_ld.ld")), header = FALSE)); dimnames(Rf) <- list(sf, sf)
    stopifnot(identical(xf$variant_id, sf))
    zf <- xf[[paste0("z_", tr)]]; names(zf) <- sf
    Sf <- run_susie(zf, Rf, ns[[tr]]); ff <- Sf$fit
    sff <- estimate_s_rss(zf, Rf, ns[[tr]])
    common_lead <- if (!inherits(F$fit, "error") && length(F$fit$sets$cs)) snp[F$fit$sets$cs[[1]]][which.max(F$fit$pip[F$fit$sets$cs[[1]]])] else NA
    fr <- data.table(gene = g, trait = tr, set = "full (trait's own harmonised SNP set)", n_snp = length(sf),
                     n_not_in_common_set = length(setdiff(sf, snp)), lead_snp = sf[which.max(abs(zf))], lead_absz = max(abs(zf)),
                     s_est_null_mle = sff)
    if (inherits(ff, "error")) fr <- cbind(fr, data.table(fit_status = paste("ERROR:", conditionMessage(ff)))) else {
      csf <- ff$sets$cs
      fr <- cbind(fr, data.table(fit_status = "fit returned", converged = isTRUE(ff$converged), niter = ff$niter, n_cs = length(csf),
        cs_sizes = paste(lengths(csf), collapse = ";"),
        cs_purity_min_abs_corr = if (length(csf)) paste(signif(ff$sets$purity$min.abs.corr, 4), collapse = ";") else "",
        cs_lead_snps = paste(vapply(csf, function(ix) sf[ix][which.max(ff$pip[ix])], ""), collapse = ";"),
        cs_lead_pips = paste(signif(vapply(csf, function(ix) max(ff$pip[ix]), 0), 4), collapse = ";"),
        common_set_cs_lead = common_lead,
        common_set_cs_lead_in_a_full_set_cs = if (is.na(common_lead)) NA else common_lead %in% sf[unlist(csf)],
        non_psd_message = any(grepl("positive semidefinite", Sf$msgs)),
        warnings = paste(unique(Sf$warns), collapse = " | ")))
    }
    full[[tr]] <- fr; fullrows[[length(fullrows) + 1]] <- fr
    say(g, " ", tr, ": common n_snp=", length(snp), " converged=", d$converged, " niter=", d$niter, " ", d$fit_label,
        " sizes=", d$cs_sizes, " purity=", d$cs_purity_min_abs_corr, " s=", signif(d$s_est_null_mle, 3), " krig(vignette)=", d$kriging_flagged,
        " krig(zstd>3)=", d$kriging_flagged_zstd3, " power=", d$kriging_power_planted_flips, " nonPSD=", d$non_psd_warning,
        " | FULL n_snp=", fr$n_snp, " converged=", fr$converged, " niter=", fr$niter, " n_cs=", fr$n_cs, " sizes=", fr$cs_sizes)
  }
  # ---------------- trait pairs ----------------
  egfr_out <- flog$cis_window_eGFR_lead
  for (pr in list(c("edQTL","eGFR"), c("edQTL","BUN"), c("eGFR","BUN"))) {
    a <- pr[1]; b <- pr[2]; fa <- fits[[a]]$fit; fb <- fits[[b]]$fit
    att <- !inherits(fa, "error") && !inherits(fb, "error")
    conv <- att && isTRUE(fa$converged) && isTRUE(fb$converged)
    fconv <- c(isTRUE(full[[a]]$converged), isTRUE(full[[b]]$converged)); names(fconv) <- c(a, b)
    conv_scope <- if (!conv) "not converged on the common set" else if (all(fconv)) sprintf("converged on the common set (%d SNPs) and on each trait's full set", length(snp)) else
      sprintf("converged on the 3-trait common set (%d SNPs) only; full-set fit NOT converged for %s (%s)", length(snp),
              paste(names(fconv)[!fconv], collapse = ", "),
              paste(sprintf("%s: %d SNPs, %d iterations", names(fconv)[!fconv], sapply(full[names(fconv)[!fconv]], `[[`, "n_snp"),
                            sapply(full[names(fconv)[!fconv]], `[[`, "niter")), collapse = "; "))
    nca <- if (att) length(fa$sets$cs) else NA; ncb <- if (att) length(fb$sets$cs) else NA
    res_lab <- "not resolved"; why <- ""; H <- list()
    abf <- abf_same(x, a, b, ti)
    if (!att) why <- "fit error" else if (!conv) why <- "a fit did not converge" else if (nca == 0 || ncb == 0) {
      res_lab <- sprintf("no credible set in %s", paste(c(a, b)[c(nca == 0, ncb == 0)], collapse = " and "))
    } else {
      for (p12 in c(1e-5, 1e-6, 5e-6)) {
        sm <- csus(ann[[a]], ann[[b]], p12)
        if (is.null(sm)) { colocrows[[length(colocrows) + 1]] <- data.table(gene = g, pair = paste(a, b, sep = "_vs_"), p12 = p12, note = "no credible-set pairs returned / error"); next }
        colocrows[[length(colocrows) + 1]] <- cbind(data.table(gene = g, pair = paste(a, b, sep = "_vs_"), p12 = p12, note = ""),
                                                    sm[, .(nsnps, hit1, hit2, idx1, idx2, PP.H0.abf, PP.H1.abf, PP.H2.abf, PP.H3.abf, PP.H4.abf)])
        H[[as.character(p12)]] <- sm
      }
      h4_5 <- max(H[["1e-05"]]$PP.H4.abf); h3_5 <- max(H[["1e-05"]]$PP.H3.abf)
      res_lab <- if (h4_5 >= 0.8) "CS-level shared (not fine-mapped)" else if (h3_5 >= 0.8) "CS-level distinct" else "not resolved"
      if (res_lab == "not resolved") why <- "no credible-set pair with PP.H4 or PP.H3 >= 0.8 at p12=1e-5"
    }
    h4_5 <- if (length(H)) max(H[["1e-05"]]$PP.H4.abf) else NA; h3_5 <- if (length(H)) max(H[["1e-05"]]$PP.H3.abf) else NA
    h4_6 <- if (length(H)) max(H[["1e-06"]]$PP.H4.abf) else NA; h3_6 <- if (length(H)) max(H[["1e-06"]]$PP.H3.abf) else NA
    # ---- calibration sensitivity (edQTL pairs only, CS present in both) ----
    cal_h4 <- c(); if (a == "edQTL" && length(H)) {
      cf <- calib[editing_site == LOCI$site[i]]; stopifnot(nrow(cf) == 1)
      for (cch in c("min", "median", "max")) {
        cc <- switch(cch, median = cf$c_median_zratio, min = cf$zratio_min, max = cf$zratio_max)
        zc <- x$z_edQTL / cc; names(zc) <- snp
        Sc <- run_susie(zc, R, ns[["edQTL"]]); fc <- Sc$fit
        row <- data.table(record_key = LOCI$record_key[i], versus = b, method = "SuSiE + coloc.susie (edQTL z / c; common SNP set)",
                          c_choice = cch, c_value = cc, c_median = cf$c_median_zratio, disagreement_label = cf$disagreement_label,
                          label = "CALIBRATION SENSITIVITY (edQTL z / c in SuSiE; does not replace primary)",
                          H4_1e5_primary = h4_5, H3_1e5_primary = h3_5, H4_1e6_primary = h4_6, H3_1e6_primary = h3_6,
                          susie_edQTL_converged_primary = isTRUE(fa$converged),
                          susie_edQTL_cs_sizes_primary = paste(lengths(fa$sets$cs), collapse = ";"),
                          susie_edQTL_cs_lead_pip_primary = max(fa$pip[unlist(fa$sets$cs)]),
                          susie_edQTL_cs_lbf_primary = paste(signif(fa$lbf[fa$sets$cs_index], 4), collapse = ";"))
        if (inherits(fc, "error")) row[, note := paste("ERROR:", conditionMessage(fc))] else {
          csc <- fc$sets$cs
          row[, `:=`(susie_edQTL_converged = isTRUE(fc$converged), susie_edQTL_n_cs = length(csc),
                     susie_edQTL_cs_sizes = paste(lengths(csc), collapse = ";"),
                     susie_edQTL_cs_lead = if (length(csc)) paste(vapply(csc, function(ix) snp[ix][which.max(fc$pip[ix])], ""), collapse = ";") else "",
                     susie_edQTL_cs_lead_pip = if (length(csc)) max(fc$pip[unlist(csc)]) else NA_real_,
                     susie_edQTL_global_max_pip = max(fc$pip), susie_edQTL_global_max_pip_snp = snp[which.max(fc$pip)],
                     susie_edQTL_cs_lbf = paste(signif(fc$lbf[fc$sets$cs_index], 4), collapse = ";"))]
          if (length(csc)) { ac <- coloc:::annotate_susie(fc, snp, R)
            s5 <- csus(ac, ann[[b]], 1e-5); s6 <- csus(ac, ann[[b]], 1e-6)
            row[, `:=`(H4_1e5_calibrated = if (is.null(s5)) NA_real_ else max(s5$PP.H4.abf), H3_1e5_calibrated = if (is.null(s5)) NA_real_ else max(s5$PP.H3.abf),
                       H4_1e6_calibrated = if (is.null(s6)) NA_real_ else max(s6$PP.H4.abf), H3_1e6_calibrated = if (is.null(s6)) NA_real_ else max(s6$PP.H3.abf))]
            row[, `:=`(dH4_1e5 = H4_1e5_calibrated - H4_1e5_primary, dH4_1e6 = H4_1e6_calibrated - H4_1e6_primary)]
            cal_h4 <- c(cal_h4, row$H4_1e5_calibrated, row$H4_1e6_calibrated) }
        }
        calrows[[length(calrows) + 1]] <- row
      }
    }
    # ---- qualifiers and state ----
    q <- character()
    if (res_lab == "CS-level shared (not fine-mapped)") {
      if (!is.na(h4_6) && h4_6 < 0.8) q <- c(q, sprintf("prior-dependent (PP.H4 %.3g at p12=1e-6)", h4_6))
      if (abf$abf_same_set_H4_1e5 < 0.8) q <- c(q, sprintf("method-dependent (coloc.abf on the same %d SNPs: H4 %.3g, H1 %.3g at 1e-5; H4 %.3g at 1e-6)",
                                                       abf$abf_same_set_nsnps, abf$abf_same_set_H4_1e5, abf$abf_same_set_H1_1e5, abf$abf_same_set_H4_1e6))
      if (!all(fconv)) q <- c(q, sprintf("set-dependent (full-set %s fit not converged)", paste(names(fconv)[!fconv], collapse = ", ")))
      cal5 <- cal_h4[c(TRUE, FALSE)]; cal6 <- cal_h4[c(FALSE, TRUE)]   # (1e-5, 1e-6) pairs per swept c
      if (length(cal_h4) && (any((cal5 >= 0.8) != (h4_5 >= 0.8)) || any((cal6 >= 0.8) != (h4_6 >= 0.8))))
        q <- c(q, sprintf("calibration-dependent (calibrated PP.H4 range %.3g-%.3g at 1e-5, %.3g-%.3g at 1e-6)",
                          min(cal5), max(cal5), min(cal6), max(cal6)))
      for (tr in c(a, b)) if (tr != "edQTL") { lz <- max(abs(x[[paste0("z_", tr)]]))
        if (lz < qnorm(1 - 5e-8 / 2)) q <- c(q, sprintf("weak %s signal (window lead |z| %.3g, P %.2g; CS lbf %s)", tr, lz, 2 * pnorm(-lz),
                                                         paste(signif(fits[[tr]]$fit$lbf[fits[[tr]]$fit$sets$cs_index], 3), collapse = ";"))) }
      if ("eGFR" %in% c(a, b) && !isTRUE(egfr_out$inside_susie_window))
        q <- c(q, sprintf("truncated eGFR peak (+-1 Mb eGFR lead %s, |z| %.3g, lies outside the +-200 kb window)", egfr_out$rsid, egfr_out$absz))
    }
    tags <- sub(" .*", "", q); tags[tags == "weak"] <- "weak-outcome-signal"; tags[tags == "truncated"] <- "truncated-eGFR-peak"
    state <- if (grepl("^no credible set", res_lab)) "screened-negative - uninformative" else
             if (res_lab == "CS-level shared (not fine-mapped)") (if (length(q)) sprintf("dependent (%s)", paste(unique(tags), collapse = ", ")) else "positive") else "screened-negative"
    status[[length(status) + 1]] <- data.table(gene = g, record_key = LOCI$record_key[i], trait_pair = paste(a, b, sep = "_vs_"),
      flagged = "yes (P2.4 brief: kidney-core locus)",
      original_needs_susie_flag_gene_eGFR = gl[gene == g]$needs_susie, original_susie_run_scripts21 = g %in% ran21,
      attempted = att, converged = conv, convergence_scope = conv_scope,
      full_set_converged_a = fconv[[a]], full_set_converged_b = fconv[[b]],
      n_cs_a = nca, n_cs_b = ncb,
      fit_label_a = diag[[length(diag) - (3 - match(a, c("edQTL","eGFR","BUN")))]]$fit_label,
      fit_label_b = diag[[length(diag) - (3 - match(b, c("edQTL","eGFR","BUN")))]]$fit_label,
      coloc_susie_max_PP_H4_1e5 = h4_5, coloc_susie_max_PP_H3_1e5 = h3_5,
      coloc_susie_max_PP_H4_1e6 = h4_6, coloc_susie_max_PP_H3_1e6 = h3_6,
      abf, cs_level_result = res_lab, qualifiers = paste(q, collapse = "; "), state = state, reason_if_not = why,
      ld_caveat = sprintf("out-of-sample LD (1000G EUR n=489; LD rank %d of p=%d, min eigenvalue %.2g); kriging (vignette rule) flagged %s=%d, %s=%d; |z_std_diff|>3 flagged %s=%d, %s=%d; s(%s)=%.3g, s(%s)=%.3g",
                          ldd$ld_rank, ldd$ld_p, ldd$ld_min_eig, a, sum(fits[[a]]$kr$flagged), b, sum(fits[[b]]$kr$flagged),
                          a, sum(fits[[a]]$kr$flagged_zstd3), b, sum(fits[[b]]$kr$flagged_zstd3), a, fits[[a]]$s, b, fits[[b]]$s))
  }
  fwrite(rbindlist(csrows[vapply(csrows, function(d) d$gene[1] == g, TRUE)]), file.path(OD, paste0(g, "_credible_sets.tsv")), sep = "\t")
  kg <- krf[vapply(krf, function(d) d$gene[1] == g, TRUE)]
  fwrite(if (length(kg)) rbindlist(kg, fill = TRUE) else data.table(gene = g, note = "no SNP flagged (logLR>2 & |z|>2, or |z_std_diff|>3) in any trait"),
         file.path(OD, paste0(g, "_kriging_flagged.tsv")), sep = "\t")
}
D <- rbindlist(diag, fill = TRUE); S <- rbindlist(status, fill = TRUE); CO <- rbindlist(colocrows, fill = TRUE); FU <- rbindlist(fullrows, fill = TRUE)
fwrite(D, file.path(P24, "susie_diagnostics.tsv"), sep = "\t")
fwrite(S, file.path(P24, "susie_status.tsv"), sep = "\t")
fwrite(CO, file.path(P24, "susie_coloc.tsv"), sep = "\t")
fwrite(FU, file.path(P24, "susie_fullset_fits.tsv"), sep = "\t")
# calibration rows appended to calib_sensitivity.tsv (idempotent: previous SuSiE rows dropped first)
CS0 <- fread(file.path(P24, "calib_sensitivity.tsv"))
if ("method" %in% names(CS0)) CS0 <- CS0[!grepl("^SuSiE", method)]
fwrite(rbindlist(list(CS0, rbindlist(calrows, fill = TRUE)), fill = TRUE), file.path(P24, "calib_sensitivity.tsv"), sep = "\t")
say("status:\n", paste(capture.output(print(S[, .(gene, trait_pair, converged, full_set_converged_a, full_set_converged_b, cs_level_result, state, qualifiers)])), collapse = "\n"))

# ---------------- POSITIVE CONTROL: cached inputs, exactly as scripts/21_coloc_susie.R ----------------
REFDIR <- paste0(Sys.getenv("EDQTL_EXTERNAL", "."), "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
run21 <- function(gene, chr) {
  setwd(ROOT)
  ed <- fread(sprintf("results/stageB/susie/%s_ed.tsv", gene)); eg <- fread(sprintf("results/stageB/susie/%s_egfr.tsv", gene))
  snps <- readLines(sprintf("results/stageB/susie/%s_ld2.snplist", gene))
  R <- as.matrix(fread(sprintf("results/stageB/susie/%s_ld2.ld", gene)))
  bim <- fread(sprintf("%s/1000G.EUR.QC.%s.bim", REFDIR, chr)); bim <- bim[V2 %in% snps]; setkey(bim, V2)
  colnames(R) <- snps; rownames(R) <- snps
  common <- snps[snps %in% ed$rsid & snps %in% eg$rsid]
  ed <- ed[match(common, rsid)]; eg <- eg[match(common, rsid)]
  a1 <- bim[common, V5]; a2 <- bim[common, V6]; R <- R[common, common]
  ed_b <- ifelse(toupper(ed$alt) == toupper(a1), ed$slope, -ed$slope)
  eg_b <- ifelse(toupper(eg$ea) == toupper(a1), eg$beta, -eg$beta)
  ok <- (toupper(ed$alt) == toupper(a1) | toupper(ed$alt) == toupper(a2)) & (toupper(eg$ea) == toupper(a1) | toupper(eg$ea) == toupper(a2))
  common <- common[ok]; ed <- ed[ok]; eg <- eg[ok]; ed_b <- ed_b[ok]; eg_b <- eg_b[ok]; R <- R[ok, ok]
  maf <- pmin(ed$maf, 1 - ed$maf); maf <- pmin(pmax(maf, 1e-4), 0.4999)
  D1 <- list(beta = ed_b, varbeta = ed$slope_se^2, snp = common, LD = R, N = unname(c(CELA2B = 305, ALDOA = 584)[gene]), type = "quant", MAF = maf)
  D2 <- list(beta = eg_b, varbeta = eg$se^2, snp = common, LD = R, N = 567460, type = "quant", MAF = maf)
  s1 <- tryCatch(suppressMessages(runsusie(D1, repeat_until_convergence = FALSE, max_iter = 200)), error = function(e) e)
  s2 <- tryCatch(suppressMessages(runsusie(D2, repeat_until_convergence = FALSE, max_iter = 200)), error = function(e) e)
  st <- function(s) if (inherits(s, "error")) paste("ERROR:", conditionMessage(s)) else sprintf("converged=%s niter=%d n_cs=%d", s$converged, s$niter, length(s$sets$cs))
  out <- data.table(gene = gene, n_harmonized = length(common), edQTL_fit = st(s1), eGFR_fit = st(s2), coloc_susie = NA_character_, abf_fallback_H4 = NA_real_)
  if (inherits(s1, "error") || inherits(s2, "error")) {
    out$abf_fallback_H4 <- coloc.abf(D1, D2)$summary[["PP.H4.abf"]]
  } else {
    cs <- coloc.susie(s1, s2)
    out$coloc_susie <- if (nrow(cs$summary)) paste(sprintf("%s~%s H3=%.4f H4=%.4f", cs$summary$hit1, cs$summary$hit2, cs$summary$PP.H3.abf, cs$summary$PP.H4.abf), collapse = "; ") else "no CS pairs"
  }
  out
}
PC <- rbindlist(list(run21("CELA2B", "1"), run21("ALDOA", "16")))
fwrite(PC, file.path(P24, "susie_positive_control_cached.tsv"), sep = "\t")
say("positive control (cached inputs, scripts/21 settings):\n", paste(capture.output(print(PC)), collapse = "\n"))
say("WROTE susie_diagnostics.tsv (", nrow(D), "), susie_status.tsv (", nrow(S), "), susie_coloc.tsv (", nrow(CO), "), susie_fullset_fits.tsv (", nrow(FU), "), calib_sensitivity.tsv (+", length(calrows), " SuSiE rows)")
