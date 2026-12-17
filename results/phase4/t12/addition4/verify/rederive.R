# Author: Bertrand Chin-Ming Tan
# Addition 4, independent re-derivation in R (PLAN.md section 9; PLAN_COMMON C6). Second analyst.
# Usage: Rscript rederive.R <project root> analysis   -> verify/rederive_results.json, verify/rederive_per_pair.tsv
#        Rscript rederive.R <project root> reread     -> verify/reread_20.tsv (20 depths re-read from recount3 with an R bigWig reader over HTTP ranges)
suppressMessages({library(data.table); library(jsonlite)})
args <- commandArgs(trailingOnly = TRUE); ROOT <- args[1]; MODE <- args[2]
T12 <- file.path(ROOT, "results", "phase4", "t12"); A4 <- file.path(T12, "addition4"); V <- file.path(A4, "verify")
TIS <- c("Adipose-Subcutaneous", "Pancreas", "Heart-Atrial-Appendage", "Whole-Blood")
PROJ <- c("Adipose-Subcutaneous" = "ADIPOSE_TISSUE", "Pancreas" = "PANCREAS", "Heart-Atrial-Appendage" = "HEART", "Whole-Blood" = "BLOOD")
TAR <- file.path(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")
TPMDIRS <- file.path(ROOT, "results", "phase4", c("t9_measurement/downloads", "t11/A2_expression_adjustment/downloads"))
SEED <- 20261128; NBOOT <- 2000; MINN <- 20
STR <- c("median_zero", "median_above_zero")

read_npy <- function(fp) {
  con <- file(fp, "rb"); on.exit(close(con))
  magic <- readBin(con, "raw", 6); stopifnot(identical(magic[2:6], charToRaw("NUMPY")))
  ver <- readBin(con, "integer", 2, size = 1)
  hl <- if (ver[1] == 1) readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little") else readBin(con, "integer", 1, size = 4, endian = "little")
  hdr <- rawToChar(readBin(con, "raw", hl))
  stopifnot(grepl("'descr': '<f4'", hdr, fixed = TRUE), grepl("'fortran_order': False", hdr, fixed = TRUE))
  n <- as.integer(sub(".*'shape': \\((\\d+),\\).*", "\\1", hdr))
  x <- readBin(con, "numeric", n, size = 4, endian = "little"); stopifnot(length(x) == n, length(readBin(con, "raw", 1)) == 0); x
}
blk_key <- function(b) {   # numeric coordinate order of an LD block label "chrN:pos" (others: after, alphabetical)
  ch <- sub("^chr", "", sub(":.*", "", b)); p <- suppressWarnings(as.numeric(sub(".*:", "", b)))
  cn <- suppressWarnings(as.numeric(ch)); cn[is.na(cn)] <- 100 + match(ch[is.na(cn)], sort(unique(ch[is.na(cn)])))
  list(cn, p)
}
unit_block <- function(unit, block, numeric_tie = TRUE) {   # block holding most of the unit's pairs; ties: lower coordinate
  d <- data.table(unit = unit, block = block)[, .(c = .N), by = .(unit, block)]
  if (numeric_tie) { k <- blk_key(d$block); d[, `:=`(k1 = k[[1]], k2 = k[[2]])]; setorder(d, unit, -c, k1, k2, block) } else setorder(d, unit, -c, block)
  d[, .SD[1], by = unit][, .(unit, block)]
}
boot_share <- function(vote, block) {   # C4: resample LD blocks with replacement, 2,000 resamples, percentile interval
  n <- length(vote); k <- sum(vote); if (n == 0) return(list(k = 0, n = 0, share = NA, lo = NA, hi = NA))
  bl <- sort(unique(block)); ix <- match(block, bl)
  num <- tabulate(rep(ix, vote), nbins = length(bl)); den <- tabulate(ix, nbins = length(bl))
  set.seed(SEED); W <- rmultinom(NBOOT, length(bl), rep(1 / length(bl), length(bl)))
  bs <- as.numeric(crossprod(W, num) / crossprod(W, den)); q <- quantile(bs, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  list(k = k, n = n, share = k / n, lo = q[1], hi = q[2])
}

if (MODE == "analysis") {
  blocks <- fread(file.path(T12, "run", "ext", "lead_blocks.tsv"), sep = "\t", na.strings = NULL); stopifnot(!anyDuplicated(blocks$lead))
  PAIRS <- list(); EXS <- list(); CNT <- list()
  EXAMPLES <- c("chr16_3678761|Adipose-Subcutaneous" = "TRAP1", "chr1_2561775|Pancreas" = "TNFRSF14", "chr10_73637911|Heart-Atrial-Appendage" = "MYOZ1")
  for (t in TIS) {
    s <- fread(file.path(T12, "run", "ext", paste0(t, ".sites.tsv")), sep = "\t", colClasses = "character", na.strings = NULL)
    num <- function(x) suppressWarnings(as.numeric(x))
    s[, `:=`(ed = num(edqtl_slope), eq = num(host_sa_eqtl_slope), med = num(median))]
    n_all <- nrow(s)
    e <- s[host_sa != "" & !is.na(eq) & in_matrix == "1" & !is.na(med)]; n_pre <- nrow(e)
    e <- e[ed != 0 & eq != 0]; stopifnot(!anyDuplicated(e$site))
    e[, stratum_ext := ifelse(med == 0, "median_zero", "median_above_zero")]
    e <- merge(e, blocks[, .(lead, block)], by = "lead", all.x = TRUE, sort = FALSE); stopifnot(!is.na(e$block), e$block != "")
    od <- file.path(A4, "depth", t); sites <- readLines(file.path(od, "_sites.txt")); sites <- sites[sites != ""]
    same_set <- setequal(sites, e$site) && !anyDuplicated(sites)
    stopifnot(same_set); e <- e[match(sites, site)]
    # matrix
    tmp <- file.path(tempdir(), t); dir.create(tmp, showWarnings = FALSE); mem <- paste0(t, ".20cov.60samps.txt.gz")
    untar(TAR, files = mem, exdir = tmp); con <- gzfile(file.path(tmp, mem), "rt")
    cols <- strsplit(readLines(con, 1), "\t", fixed = TRUE)[[1]][-1]; stopifnot(!anyDuplicated(cols))
    sp <- tstrsplit(sites, "_", fixed = TRUE); want <- paste0(sp[[1]], "_", as.integer(sp[[2]]) - 1L)
    X <- matrix(NA_real_, length(sites), length(cols), dimnames = list(sites, cols)); found <- 0L; nrowm <- 0L; plus0 <- 0L
    repeat {
      L <- readLines(con, 20000); if (!length(L)) break
      nrowm <- nrowm + length(L); key <- sub("\t.*", "", L); plus0 <- plus0 + sum(key %in% sites); hit <- which(key %in% want)
      for (i in hit) { v <- strsplit(L[i], "\t", fixed = TRUE)[[1]][-1]; stopifnot(length(v) == length(cols)); X[match(key[i], want), ] <- suppressWarnings(as.numeric(v)); found <- found + 1L }
    }
    close(con); stopifnot(found == length(sites))
    have <- cols[file.exists(file.path(od, paste0(cols, ".npy")))]
    npy <- sub("\\.npy$", "", list.files(od, pattern = "\\.npy$"))
    D <- sapply(have, function(c) { d <- read_npy(file.path(od, paste0(c, ".npy"))); stopifnot(length(d) == length(sites), d >= 0); d })   # sites x samples
    rownames(D) <- sites; Xh <- X[, have, drop = FALSE]
    # own median over all matrix samples (C1) against the extraction table
    med_own <- apply(X, 1, median, na.rm = TRUE)
    e[, stratum := ifelse(med_own == 0, "median_zero", "median_above_zero")]
    # TPM
    fn <- sprintf("gene_tpm_2017-06-05_v8_%s.gct.gz", gsub("-", "_", tolower(t))); fp <- file.path(TPMDIRS, fn); fp <- fp[file.exists(fp)][1]
    g <- fread(fp, skip = 2, sep = "\t", header = TRUE); g <- g[!grepl("_PAR_Y", Name)]; g[, gid := sub("\\..*", "", Name)]
    g <- g[gid %in% e$host_sa]; stopifnot(!anyDuplicated(g$gid)); stopifnot(length(setdiff(have, names(g))) == 0)
    TP <- as.matrix(g[, ..have]); rownames(TP) <- g$gid
    CNT[[t]] <- list(rows_in_sites_tsv = n_all, entering_before_zero_slope_drop = n_pre, entering = nrow(e), matrix_samples = length(cols), samples_with_depth = length(have),
                     npy_files = length(npy), npy_not_in_matrix = length(setdiff(npy, cols)), matrix_rows = nrowm, hosts_without_tpm_row = length(setdiff(unique(e$host_sa), g$gid)),
                     sites_tsv_set_equals_depth_site_list = same_set, stratum_own_median_differs_from_ext = sum(e$stratum != e$stratum_ext),
                     max_abs_median_diff = max(abs(med_own - e$med)), site_ids_found_in_matrix_without_minus_one = plus0,
                     n_missing_matches_ext = all(rowSums(is.na(X)) == as.integer(e$n_missing)), n_zero_matches_ext = all(rowSums(X == 0, na.rm = TRUE) == as.integer(e$n_zero)),
                     host_genes = uniqueN(e$host_sa), blocks = uniqueN(e$block))
    for (j in seq_along(sites)) {
      x <- Xh[j, ]; dep <- D[j, ]; meas <- !is.na(x); nz <- meas & x > 0; h <- e$host_sa[j]; tp <- if (h %in% rownames(TP)) TP[h, ] else NULL
      rho <- NA_real_
      if (!is.null(tp) && sum(meas) >= 10 && length(unique(dep[meas])) > 1 && length(unique(tp[meas])) > 1) rho <- cor(dep[meas], tp[meas], method = "spearman")
      rrd <- NA_real_
      if (sum(nz) >= 10 && length(unique(x[nz])) > 1 && length(unique(dep[nz])) > 1) rrd <- cor(x[nz], dep[nz], method = "spearman")
      prod <- x[nz] * dep[nz]
      PAIRS[[length(PAIRS) + 1]] <- list(tissue = t, site = sites[j], host = h, stratum = e$stratum[j], block = e$block[j], n_measured = sum(meas), n_nonzero = sum(nz),
        rho_depth_tpm = rho, rho_ratio_depth = rrd, n_prod = length(prod), n_prod_le25 = sum(prod > 0 & prod <= 2.5), n_prod_zero = sum(prod == 0), n_prod_le25_literal = sum(prod <= 2.5),
        n_prod_near25 = sum(abs(prod - 2.5) < 1e-6 & prod != 2.5), n_meas_ge20 = sum(dep[meas] >= 20), n_miss = sum(!meas), n_miss_lt20 = sum(dep[!meas] < 20),
        median_depth_measured = if (any(meas)) median(dep[meas]) else NA_real_)
      ek <- paste(sites[j], t, sep = "|")
      if (ek %in% names(EXAMPLES)) { zr <- meas & x == 0; md <- function(m) if (any(m)) median(dep[m]) else NA
        EXS[[EXAMPLES[[ek]]]] <- list(site = sites[j], tissue = t, host = h, stratum = e$stratum[j], samples = length(have), measured = sum(meas), zero = sum(zr), nonzero = sum(nz), missing = sum(!meas),
          median_depth_measured = md(meas), median_depth_zero = md(zr), median_depth_nonzero = md(nz), median_depth_missing = md(!meas), rho_depth_tpm = rho, n_products = length(prod),
          products_le25 = sum(prod > 0 & prod <= 2.5), products_zero = sum(prod == 0), share_products_le25 = if (length(prod)) sum(prod > 0 & prod <= 2.5) / length(prod) else NA,
          median_product = if (length(prod)) median(prod) else NA, rho_ratio_depth = rrd) }
    }
    cat(t, "pairs", length(sites), "samples", length(have), "\n"); flush.console()
  }
  P <- rbindlist(PAIRS); fwrite(P, file.path(V, "rederive_per_pair.tsv"), sep = "\t")
  R <- list(note = "Author: Bertrand Chin-Ming Tan. Independent R re-derivation of Addition 4.")
  # ---- item 1
  R$counts <- list(pairs = nrow(P), by_tissue = as.list(table(P$tissue)[TIS]), by_stratum = as.list(table(P$stratum)[STR]),
                   by_tissue_and_stratum = lapply(split(P, P$tissue)[TIS], function(z) as.list(table(factor(z$stratum, STR)))),
                   samples = CNT, host_genes = uniqueN(P$host), host_tissue_units = uniqueN(P[, .(host, tissue)]), blocks = uniqueN(P$block),
                   host_genes_by_stratum = lapply(split(P, P$stratum)[STR], function(z) uniqueN(z$host)))
  # ---- output 1
  o1 <- function(x, unit, numeric_tie = TRUE) {
    hg <- x[, .(med = median(rho_depth_tpm)), by = .(unit = get(unit))]; ub <- unit_block(x[[unit]], x$block, numeric_tie); hg[, block := ub$block[match(unit, ub$unit)]]
    r <- boot_share(as.integer(hg$med > 0), hg$block)
    c(r, list(median_of_unit_medians = median(hg$med), label = if (r$n >= MINN && r$share >= 0.80) "DEPTH RISES WITH EXPRESSION" else if (r$n < MINN) "too few" else "no label"))
  }
  P[, ht := paste(host, tissue)]
  R$output1 <- lapply(setNames(STR, STR), function(st) { x <- P[stratum == st & !is.na(rho_depth_tpm)]
    list(pairs_in_stratum = P[stratum == st, .N], pairs_with_undefined_correlation = P[stratum == st & is.na(rho_depth_tpm), .N],
         host_genes_pooled = o1(x, "host"), host_genes_pooled_string_tie = o1(x, "host", FALSE)[c("lo", "hi")], host_gene_within_tissue_units = o1(x, "ht"),
         pairs = c(boot_share(as.integer(x$rho_depth_tpm > 0), x$block), list(median_rho = median(x$rho_depth_tpm))),
         by_tissue = lapply(setNames(TIS, TIS), function(t) { z <- x[tissue == t]; hg <- z[, .(med = median(rho_depth_tpm)), by = host]
           list(pairs_k = sum(z$rho_depth_tpm > 0), pairs_n = nrow(z), median_rho_pairs = median(z$rho_depth_tpm), host_genes_k = sum(hg$med > 0), host_genes_n = nrow(hg), median_of_host_gene_medians = median(hg$med)) })) })
  # ---- output 2
  o2 <- function(st, literal = FALSE, unit = "host") { x <- P[stratum == st & n_prod > 0]; x[, k := if (literal) n_prod_le25_literal else n_prod_le25]
    hg <- x[, .(n = sum(n_prod), k = sum(k)), by = .(unit = get(unit))][, share := k / n]; use <- hg[n >= (if (literal) 1 else 10)]
    list(values = sum(x$n_prod), values_le25 = sum(x$k), overall_share = sum(x$k) / sum(x$n_prod), values_with_zero_product = sum(x$n_prod_zero), values_within_1e6_of_2.5_not_equal = sum(x$n_prod_near25),
         host_genes = nrow(use), host_genes_below_minimum = nrow(hg) - nrow(use), median_share_over_host_genes = median(use$share),
         quartiles_over_host_genes = quantile(use$share, c(0.25, 0.75), names = FALSE), host_genes_with_share_ge_0_70 = sum(use$share >= 0.70),
         label = if (nrow(use) >= MINN && median(use$share) >= 0.70) "ONE OR TWO READS" else if (nrow(use) < MINN) "too few" else "no label") }
  R$output2 <- list(median_zero = o2("median_zero"), median_above_zero_reference = o2("median_above_zero"))
  R$output2_literal <- list(median_zero = o2("median_zero", TRUE), median_above_zero_reference = o2("median_above_zero", TRUE))
  R$output2_within_tissue_units <- list(median_zero = o2("median_zero", unit = "ht"), median_above_zero_reference = o2("median_above_zero", unit = "ht"))
  # ---- supplementary (a)
  x <- P[stratum == "median_zero" & !is.na(rho_ratio_depth)]; hg <- x[, .(med = median(rho_ratio_depth)), by = host]; ub <- unit_block(x$host, x$block); hg[, block := ub$block[match(host, ub$unit)]]
  R$supp_ratio_against_depth_median_zero <- list(pairs_negative = boot_share(as.integer(x$rho_ratio_depth < 0), x$block), host_genes_negative = boot_share(as.integer(hg$med < 0), hg$block),
    median_rho_pairs = median(x$rho_ratio_depth), median_of_host_gene_medians = median(hg$med), median_zero_pairs_with_ge10_nonzero = P[stratum == "median_zero" & n_nonzero >= 10, .N])
  # ---- supplementary (b)
  ag <- function(z) list(measured_records = sum(z$n_measured), measured_with_depth_ge_20 = sum(z$n_meas_ge20), share_measured_ge_20 = sum(z$n_meas_ge20) / sum(z$n_measured),
                         missing_records = sum(z$n_miss), missing_with_depth_lt_20 = sum(z$n_miss_lt20), share_missing_lt_20 = sum(z$n_miss_lt20) / sum(z$n_miss))
  R$supp_threshold_agreement <- list(all = ag(P), by_tissue = lapply(setNames(TIS, TIS), function(t) ag(P[tissue == t])), by_stratum = lapply(setNames(STR, STR), function(s) ag(P[stratum == s])))
  R$supp_examples <- EXS
  write_json(R, file.path(V, "rederive_results.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
  cat(toJSON(R, auto_unbox = TRUE, digits = 6, pretty = TRUE, na = "null"), "\n")
}

if (MODE == "reread") {
  # First route tried: rtracklayer 1.66.0, import(BigWigFile(<https URL>)). It reads a local bigWig on this machine but fails on the
  # remote address ("UCSC library operation failed ... Couldn't open https://..."). Second route, used here: a bigWig reader written
  # for this check in R (HTTP range requests with the curl package, zlib blocks with memDecompress). bw.py was not opened.
  suppressMessages(library(curl))
  BASE <- "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/gtex"
  H <- new_handle(); NREQ <- 0L
  rng <- function(u, off, len) { handle_setheaders(H, Range = sprintf("bytes=%.0f-%.0f", off, off + len - 1)); r <- NULL
    for (a in 1:4) { r <- tryCatch(curl_fetch_memory(u, H), error = function(e) NULL); if (!is.null(r) && r$status_code == 206) break; Sys.sleep(2) }
    stopifnot(!is.null(r), r$status_code == 206); NREQ <<- NREQ + 1L; r$content }
  u16 <- function(b, o) sum(as.integer(b[o + 1:2]) * c(1, 256))
  u32 <- function(b, o) sum(as.numeric(b[o + 1:4]) * 256^(0:3))
  u64 <- function(b, o) sum(as.numeric(b[o + 1:8]) * 256^(0:7))
  f32 <- function(b, o) readBin(b[o + 1:4], "numeric", 1, size = 4, endian = "little")
  bw_depth <- function(u, chrom, p0s) {   # values of the bases at zero-based positions p0s (one chromosome); 0 when no interval covers a base
    h <- rng(u, 0, 64); stopifnot(u32(h, 0) == 0x888FFC26); ctOff <- u64(h, 8); dataOff <- u64(h, 16); ixOff <- u64(h, 24); zbuf <- u32(h, 52)
    ct <- rng(u, ctOff, min(dataOff - ctOff, 4e6)); stopifnot(u32(ct, 0) == 0x78CA8C91); ks <- u32(ct, 8); vs <- u32(ct, 12); stopifnot(vs == 8)
    cid <- NA; walk <- function(o) { leaf <- as.integer(ct[o + 1]); n <- u16(ct, o + 2); o <- o + 4
      for (k in seq_len(n)) { kb <- ct[o + 1:ks]; key <- rawToChar(kb[kb != as.raw(0)])
        if (leaf == 1) { if (key == chrom) cid <<- u32(ct, o + ks) } else walk(u64(ct, o + ks) - ctOff)
        o <- o + ks + 8 } }
    walk(32); stopifnot(!is.na(cid))
    ih <- rng(u, ixOff, 48); stopifnot(u32(ih, 0) == 0x2468ACE0); bs <- u32(ih, 4); blocks <- list(); lo <- min(p0s); hi <- max(p0s)
    before <- function(c1, b1, c2, b2) c1 < c2 || (c1 == c2 && b1 < b2)
    node <- function(off) { b <- rng(u, off, 4 + bs * 32); leaf <- as.integer(b[1]); n <- u16(b, 2); isz <- if (leaf == 1) 32 else 24
      for (k in seq_len(n)) { o <- 4 + (k - 1) * isz; sc <- u32(b, o); sb <- u32(b, o + 4); ec <- u32(b, o + 8); eb <- u32(b, o + 12)
        if (before(sc, sb, cid, hi + 1) && before(cid, lo, ec, eb)) { if (leaf == 1) blocks[[length(blocks) + 1]] <<- c(u64(b, o + 16), u64(b, o + 24)) else node(u64(b, o + 16)) } } }
    node(ixOff + 48); val <- rep(0, length(p0s)); nhit <- rep(0L, length(p0s))
    for (bl in blocks) { d <- rng(u, bl[1], bl[2]); if (zbuf > 0) d <- memDecompress(d, type = "gzip")
      stopifnot(length(d) >= 24); ch <- u32(d, 0); st <- u32(d, 4); step <- u32(d, 12); span <- u32(d, 16); ty <- as.integer(d[21]); n <- u16(d, 22)
      if (ch != cid) next
      if (ty == 1) { m <- matrix(as.numeric(d[24 + seq_len(n * 12)]), nrow = 12); s <- colSums(m[1:4, , drop = FALSE] * 256^(0:3)); e <- colSums(m[5:8, , drop = FALSE] * 256^(0:3))
      } else if (ty == 2) { m <- matrix(as.numeric(d[24 + seq_len(n * 8)]), nrow = 8); s <- colSums(m[1:4, , drop = FALSE] * 256^(0:3)); e <- s + span
      } else if (ty == 3) { s <- st + (seq_len(n) - 1) * step; e <- s + span
      } else stop("unknown section type")
      isz <- c(12, 8, 4)[ty]; vo <- c(8, 4, 0)[ty]
      for (q in seq_along(p0s)) { k <- which(s <= p0s[q] & e > p0s[q]); if (length(k)) { stopifnot(length(k) == 1); val[q] <- f32(d, 24 + (k - 1) * isz + vo); nhit[q] <- nhit[q] + 1L } } }
    stopifnot(nhit <= 1); val
  }
  set.seed(20261129); tr <- list()
  for (i in 1:20) { t <- sample(TIS, 1); od <- file.path(A4, "depth", t); sm <- sort(sub("[.]npy$", "", list.files(od, pattern = "[.]npy$"))); st <- readLines(file.path(od, "_sites.txt")); st <- st[st != ""]
    sid <- sample(sm, 1); j <- sample(length(st), 1); tr[[i]] <- data.table(i = i, tissue = t, sample = sid, site = st[j], checkpoint = read_npy(file.path(od, paste0(sid, ".npy")))[j]) }
  tr <- rbindlist(tr); MD <- list(); dl <- file.path(V, "reread_downloads"); dir.create(dl, showWarnings = FALSE)
  for (p in unique(PROJ[tr$tissue])) { f <- file.path(dl, paste0(p, ".MD.gz"))
    if (!file.exists(f)) curl::curl_download(sprintf("%s/metadata/%s/%s/gtex.gtex.%s.MD.gz", BASE, substr(p, nchar(p) - 1, nchar(p)), p, p), f)
    MD[[p]] <- fread(f, sep = "\t", quote = "", select = c("SAMPID", "external_id"), colClasses = "character") }
  out <- file.path(V, "reread_20.tsv"); done <- if (file.exists(out)) fread(out, sep = "\t") else NULL
  for (i in seq_len(nrow(tr))) { if (!is.null(done) && i %in% done$i) next
    p <- PROJ[[tr$tissue[i]]]; sid <- tr$sample[i]; ids <- sort(MD[[p]][SAMPID == sid, external_id]); stopifnot(length(ids) >= 1)
    sp <- strsplit(tr$site[i], "_", fixed = TRUE)[[1]]; p0 <- as.numeric(sp[2]) - 1
    # the site (zero-based pos-1) and, as a control on the coordinate, the base before and the base after; every recount3 id of the sample
    vals <- lapply(ids, function(id) bw_depth(sprintf("%s/base_sums/%s/%s/%s/gtex.base_sums.%s_%s.ALL.bw", BASE, substr(p, nchar(p) - 1, nchar(p)), p, substr(sid, nchar(sid) - 1, nchar(sid)), p, id), sp[1], p0 + c(0, -1, 1)))
    row <- cbind(tr[i], n_external_ids = length(ids), external_id_used = ids[1], reread = vals[[1]][1], reread_all_ids = paste(sapply(vals, `[`, 1), collapse = ";"),
                 reread_base_before = vals[[1]][2], reread_base_after = vals[[1]][3])
    fwrite(row, out, sep = "\t", append = file.exists(out)); cat(i, tr$tissue[i], sid, tr$site[i], "checkpoint", tr$checkpoint[i], "reread", row$reread_all_ids, "before/after", vals[[1]][2:3], "requests so far", NREQ, "\n"); flush.console() }
}
