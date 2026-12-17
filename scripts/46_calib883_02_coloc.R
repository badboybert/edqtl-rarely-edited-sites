# 46_calib883_02_coloc.R  (Phase 2b, S1B step 2)
# Re-runs coloc.abf for all 883 registry records EXACTLY as scripts/35_coloc_full_posteriors.R builds the inputs
# (same constants N/s, same cached edQTL rows results/stageB/edqtl_cis_<T>.tsv with 35's filters, same outcome tables and
# filters, same SNP merge by rsid, default p1/p2, p12 = 1e-5 and 1e-6), but with the edQTL SE multiplied by a per-site
# factor c:  varbeta_edQTL = (slope_se * c)^2   (slopes unchanged; coloc's own sdY estimate scales with c, so this is z/c).
# Scenarios per record: c1 (c = 1: POSITIVE CONTROL), and for calibratable records cmed (c), cmin, cmax (from step 1).
# Statuses (explicit): attempted -> resolved (coloc returned) | error (message kept). Nothing is silently skipped.
# Positive control (asserted): c1 reproduces results/stageB/coloc_full_posteriors.tsv (full precision) and the registry
# (6 significant digits) for all 883 records.
# Resumable: rows appended per record to <out>.partial; finished record_keys skipped. Log flushed to
#   logs/phase2b_S1B_coloc.log.
# Run:  Rscript scripts/46_calib883_02_coloc.R           (from anywhere; ROOT is absolute)
suppressMessages({library(coloc); library(data.table)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
SB <- file.path(ROOT, "results/stageB"); OD <- file.path(ROOT, "results/phase2/p46_calib883")
LOGF <- file.path(ROOT, "logs", "phase2b_S1B_coloc.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
RAW <- file.path(OD, "coloc_runs_raw.tsv"); PART <- paste0(RAW, ".partial")

# ---- constants copied verbatim from scripts/35_coloc_full_posteriors.R ----
Ned <- c("Adipose-Subcutaneous"=581,"Artery-Tibial"=584,"Whole-Blood"=670,"Liver"=208,
  "Pancreas"=305,"Adipose-Visceral-Omentum"=469,"Artery-Aorta"=387,"Heart-Atrial-Appendage"=372,
  "Heart-Left-Ventricle"=386,"Artery-Coronary"=213,"Kidney-Cortex"=73)
OUT <- list(
  HF   =list(type="cc",  N=241501, s=0.108),
  AF   =list(type="cc",  N=1030836,s=0.059),
  Stroke=list(type="cc", N=1308460,s=0.084),
  NAFLD=list(type="cc",  N=778614, s=0.011),
  eGFR =list(type="quant",N=567460),
  CKD  =list(type="cc",  N=480698, s=0.086))
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")])

reg <- fread(file.path(ROOT, "registry/coloc_records.tsv"))
stopifnot(nrow(reg) == 883, !anyDuplicated(reg$record_key),
          all(reg$record_key == paste(reg$editing_site, reg$tissue, reg$outcome, sep = "|")))
cf <- fread(file.path(OD, "c_factors_site_tissue.tsv"))
stopifnot(nrow(cf) == 799, !anyDuplicated(cf[, paste(editing_site, tissue)]))
full <- fread(file.path(SB, "coloc_full_posteriors.tsv"))
full[, record_key := paste(editing_site, tissue, outcome, sep = "|")]
stopifnot(nrow(full) == 883, setequal(full$record_key, reg$record_key))

# ---- tables exactly as 35 builds them ----
hits <- fread(file.path(SB, "..", "mr_screen_hits_annotated.tsv"))
otab <- list()
for (o in names(OUT)) { f <- file.path(SB, paste0("outcome_", o, ".tsv"))
  if (file.exists(f)) { d <- fread(f); d <- d[grepl("^rs", rsid) & !is.na(beta) & !is.na(se) & se > 0 & eaf > 0 & eaf < 1]
    otab[[o]] <- d[!duplicated(rsid)] } }
etab <- list()
for (t in unique(hits$tissue)) { f <- file.path(SB, paste0("edqtl_cis_", t, ".tsv"))
  if (file.exists(f)) { d <- fread(f); d <- d[grepl("^rs", rsid) & !is.na(slope_se) & slope_se > 0 & maf > 0 & maf < 1]
    etab[[t]] <- d } }

done <- character()
if (file.exists(PART)) { p <- fread(PART); done <- unique(p$record_key) }
say("resume: ", length(done), " of ", nrow(reg), " records already done")

run2 <- function(D1, D2) {
  r1 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2))), error = function(e) e)
  r2 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6))), error = function(e) e)
  if (inherits(r1, "error") || inherits(r2, "error")) {
    msg <- paste(c(if (inherits(r1, "error")) conditionMessage(r1), if (inherits(r2, "error")) conditionMessage(r2)), collapse = " | ")
    return(list(ok = FALSE, msg = msg))
  }
  list(ok = TRUE, a = pp(r1), b = pp(r2), msg = "")
}
n_new <- 0
for (k in seq_len(nrow(reg))) {
  R <- reg[k]; key <- R$record_key
  if (key %in% done) next
  es <- R$editing_site; ti <- R$tissue; oc <- R$outcome
  e <- etab[[ti]][editing_site == es]; od <- otab[[oc]]
  stopifnot(nrow(e) >= 20)
  m <- merge(e, od, by = "rsid"); stopifnot(nrow(m) >= 20, !anyDuplicated(m$rsid))
  stopifnot(nrow(m) == R$nSNP)                       # inputs reproduce the registry's SNP set
  oo <- OUT[[oc]]
  D2 <- if (oo$type == "cc") list(snp = m$rsid, beta = m$beta, varbeta = m$se^2, type = "cc", N = oo$N, s = oo$s, MAF = m$eaf) else
                             list(snp = m$rsid, beta = m$beta, varbeta = m$se^2, type = "quant", N = oo$N, MAF = m$eaf)
  D1f <- function(sc) list(snp = m$rsid, beta = m$slope, varbeta = (m$slope_se * sc)^2, type = "quant", N = unname(Ned[ti]), MAF = m$maf)
  f1 <- cf[editing_site == es & tissue == ti]; stopifnot(nrow(f1) == 1)
  scen <- data.table(scenario = "c1", c_value = 1)
  if (f1$calib_status == "calibrated")
    scen <- rbind(scen, data.table(scenario = c("cmed", "cmin", "cmax"), c_value = c(f1$c, f1$c_min, f1$c_max)))
  rows <- vector("list", nrow(scen))
  for (i in seq_len(nrow(scen))) {
    x <- run2(D1f(scen$c_value[i]), D2)
    rows[[i]] <- if (x$ok) data.table(record_key = key, scenario = scen$scenario[i], c_value = scen$c_value[i], nSNP = nrow(m),
        H0_1e5=x$a[1], H1_1e5=x$a[2], H2_1e5=x$a[3], H3_1e5=x$a[4], H4_1e5=x$a[5],
        H0_1e6=x$b[1], H1_1e6=x$b[2], H2_1e6=x$b[3], H3_1e6=x$b[4], H4_1e6=x$b[5], model_status = "resolved", msg = "") else
      data.table(record_key = key, scenario = scen$scenario[i], c_value = scen$c_value[i], nSNP = nrow(m),
        H0_1e5=NA_real_, H1_1e5=NA_real_, H2_1e5=NA_real_, H3_1e5=NA_real_, H4_1e5=NA_real_,
        H0_1e6=NA_real_, H1_1e6=NA_real_, H2_1e6=NA_real_, H3_1e6=NA_real_, H4_1e6=NA_real_, model_status = "error", msg = x$msg)
  }
  fwrite(rbindlist(rows), PART, sep = "\t", append = file.exists(PART))
  n_new <- n_new + 1
  if (n_new %% 50 == 0) say("progress: ", n_new, " new records; ", k, "/", nrow(reg), " scanned")
}
res <- fread(PART)
stopifnot(!anyDuplicated(res[, paste(record_key, scenario)]), setequal(unique(res$record_key), reg$record_key))
say("coloc runs: ", nrow(res), " rows; model_status: ", paste(names(table(res$model_status)), table(res$model_status), collapse = ", "))
stopifnot(all(res$model_status == "resolved"))

# ---- POSITIVE CONTROL: c = 1 reproduces the stored posteriors ----
H <- c("H0_1e5","H1_1e5","H2_1e5","H3_1e5","H4_1e5","H0_1e6","H1_1e6","H2_1e6","H3_1e6","H4_1e6")
c1 <- res[scenario == "c1"]; stopifnot(nrow(c1) == 883)
a <- merge(c1[, c("record_key", H), with = FALSE], full[, c("record_key", H), with = FALSE], by = "record_key", suffixes = c("", "_full"))
b <- merge(c1[, c("record_key", H), with = FALSE], reg[, c("record_key", H), with = FALSE], by = "record_key", suffixes = c("", "_reg"))
stopifnot(nrow(a) == 883, nrow(b) == 883)
dfull <- sapply(H, function(h) abs(a[[h]] - a[[paste0(h, "_full")]]))
dreg  <- sapply(H, function(h) abs(b[[h]] - b[[paste0(h, "_reg")]]))
relreg <- sapply(H, function(h) abs(b[[h]] - b[[paste0(h, "_reg")]]) / pmax(abs(b[[paste0(h, "_reg")]]), 1e-300))
pcdt <- data.table(record_key = a$record_key, max_abs_dH_vs_stageB_full = apply(dfull, 1, max),
                   max_abs_dH_vs_registry = apply(dreg, 1, max), max_rel_dH_vs_registry = apply(relreg, 1, max))
fwrite(pcdt, file.path(OD, "positive_control_c1.tsv"), sep = "\t")
say(sprintf("POSITIVE CONTROL c=1, 883 records x 10 posteriors: max|dH| vs stageB/coloc_full_posteriors.tsv = %.3g; vs registry (6 s.f.) = %.3g (max rel %.3g)",
            max(pcdt$max_abs_dH_vs_stageB_full), max(pcdt$max_abs_dH_vs_registry), max(pcdt$max_rel_dH_vs_registry)))
stopifnot(max(pcdt$max_abs_dH_vs_stageB_full) < 1e-9, max(pcdt$max_abs_dH_vs_registry) < 1e-5)
fwrite(res, RAW, sep = "\t")
say("WROTE ", RAW, " (", nrow(res), " rows)")
