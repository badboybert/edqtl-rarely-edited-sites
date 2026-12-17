# 46_calib883_06_verify_tiers_R.R  (Phase 2b, S1B step 6: verification on a DIFFERENT tool stack)
# Re-grades EVERY run in coloc_runs_raw.tsv (883 c=1 + 863 x {cmed, cmin, cmax}) in R using the ORIGINAL grade() copied
# verbatim from scripts/11_coloc_stageB.R (the Python step 3 used a port of scripts/36's Python grade()), re-derives the class
# rule, and compares tier_1e5 / tier_1e6 / class_1e6 with the columns of calibrated_coloc_883.tsv, plus the transition
# counts and S/M leave/enter counts. Output: tier_recount_R.json. Log: logs/phase2b_S1B_tierR.log
suppressMessages({library(data.table); library(jsonlite)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
OD <- file.path(ROOT, "results/phase2/p46_calib883"); LOGF <- file.path(ROOT, "logs", "phase2b_S1B_tierR.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
grade <- function(h3,h4,low){            # verbatim from scripts/11_coloc_stageB.R
  rcp <- if((h3+h4)>0) h4/(h3+h4) else NA_real_
  tier <- if(!is.na(h4)&&h4>=0.80&&h4/max(h3,1e-9)>=5) "Strong"
    else if(!is.na(h4)&&h4>=0.50&&!is.na(rcp)&&rcp>=0.66) "Moderate"
    else if(!is.na(rcp)&&rcp>=0.50&&h4>=0.20) "Suggestive"
    else if(!is.na(h3)&&h3>=0.80) "Distinct"
    else if(low) "LowPower" else "Ambiguous"
  list(rcp=rcp,tier=tier)
}
raw <- fread(file.path(OD, "coloc_runs_raw.tsv")); stopifnot(all(raw$model_status == "resolved"))
for (p in c("1e5", "1e6")) {
  h <- function(i) raw[[paste0("H", i, "_", p)]]
  tt <- character(nrow(raw)); rc <- numeric(nrow(raw))
  for (i in seq_len(nrow(raw))) { g <- grade(h(3)[i], h(4)[i], (h(0)[i] + h(1)[i] + h(2)[i]) >= 0.80); tt[i] <- g$tier; rc[i] <- g$rcp }
  raw[[paste0("tier_", p)]] <- tt; raw[[paste0("rcp_", p)]] <- rc
}
raw[, class_1e6 := ifelse(rcp_1e6 >= 0.66, "shared-leaning", ifelse(H3_1e6 >= H4_1e6, "distinct-leaning", "ambiguous"))]
py <- fread(file.path(OD, "calibrated_coloc_883.tsv"))
reg <- fread(file.path(ROOT, "registry/coloc_records.tsv"))
cmp <- function(sc, suf) {
  r <- raw[scenario == sc]; q <- if (sc == "c1") reg[, .(record_key, tier_1e5_py = tier_1e5, tier_1e6_py = tier_1e6, class_1e6_py = class_1e6)] else
    py[calib_status == "calibrated", .(record_key, tier_1e5_py = get(paste0("tier_1e5_", suf)), tier_1e6_py = get(paste0("tier_1e6_", suf)), class_1e6_py = get(paste0("class_1e6_", suf)))]
  m <- merge(r[, .(record_key, tier_1e5, tier_1e6, class_1e6)], q, by = "record_key"); stopifnot(nrow(m) == nrow(r), nrow(m) == nrow(q))
  data.table(scenario = sc, n = nrow(m), mismatch_tier_1e5 = sum(m$tier_1e5 != m$tier_1e5_py), mismatch_tier_1e6 = sum(m$tier_1e6 != m$tier_1e6_py),
             mismatch_class_1e6 = sum(m$class_1e6 != m$class_1e6_py))
}
cm <- rbind(cmp("c1", NA), cmp("cmed", "cal"), cmp("cmin", "cmin"), cmp("cmax", "cmax"))
print(cm); say("R-vs-Python tier/class mismatches: ", paste(capture.output(print(cm)), collapse = " / "))
stopifnot(all(cm[, .(mismatch_tier_1e5, mismatch_tier_1e6, mismatch_class_1e6)] == 0))
# independent recount of the headline counts at the median c
pr <- reg[, .(record_key, tier_1e5, tier_1e6)]; md <- raw[scenario == "cmed", .(record_key, c5 = tier_1e5, c6 = tier_1e6, k = class_1e6)]
m <- merge(pr, md, by = "record_key"); stopifnot(nrow(m) == 863)
smf <- function(x) x %in% c("Strong", "Moderate")
res <- list(n_calibrated = nrow(m),
  tier_changed_1e5 = sum(m$tier_1e5 != m$c5), tier_changed_1e6 = sum(m$tier_1e6 != m$c6),
  SM_leave_1e5 = sum(smf(m$tier_1e5) & !smf(m$c5)), SM_enter_1e5 = sum(!smf(m$tier_1e5) & smf(m$c5)),
  SM_leave_1e6 = sum(smf(m$tier_1e6) & !smf(m$c6)), SM_enter_1e6 = sum(!smf(m$tier_1e6) & smf(m$c6)),
  mismatches = as.list(setNames(as.numeric(unlist(cm[, .(mismatch_tier_1e5 + mismatch_tier_1e6 + mismatch_class_1e6)])), cm$scenario)))
tr <- fread(file.path(OD, "transitions.tsv"))
chk <- tr[measure == "tier" & scenario == "cmed" & stratum == "all calibratable", .(n = sum(n_records[primary != calibrated])), by = prior]
res$transitions_tsv_changed_1e5 <- chk[prior == "p12=1e-5", n]; res$transitions_tsv_changed_1e6 <- chk[prior == "p12=1e-6", n]
stopifnot(res$transitions_tsv_changed_1e5 == res$tier_changed_1e5, res$transitions_tsv_changed_1e6 == res$tier_changed_1e6)
write_json(res, file.path(OD, "tier_recount_R.json"), auto_unbox = TRUE, pretty = TRUE)
say("R recount: ", toJSON(res, auto_unbox = TRUE))
