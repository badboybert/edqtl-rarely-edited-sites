# Addition 3 independent re-derivation: per-tissue stage (resumable; one checkpoint pair per tissue)
suppressMessages({library(readr)})
args <- commandArgs(TRUE); S <- args[1]            # scratch dir holding eqtl/ and mat/ extractions
out <- "results/phase4/t12/addition3/verify"; pt <- file.path(out,"per_tissue"); dir.create(pt, showWarnings=FALSE)
ed <- read.delim(file.path(out,"sheet_edQTL_gwas_coloc.tsv"), stringsAsFactors=FALSE, quote="")
ed$row_id <- seq_len(nrow(ed)); prim <- ed[ed$COLOC_h4 >= 0.9,]
cat("primary rows:", nrow(prim), "\n")
# GENCODE v26 gene symbols
gl <- readLines(gzfile("data/gencode.v26.genes.gtf.gz")); gl <- gl[!startsWith(gl,"#")]
f <- strsplit(gl, "\t", fixed=TRUE); gl <- gl[vapply(f, `[`, "", 3)=="gene"]
gid <- sub('.*gene_id "([^"]+)".*', "\\1", gl); gnm <- sub('.*gene_name "([^"]+)".*', "\\1", gl)
keep <- !grepl("_PAR_Y", gid); gid <- sub("[.].*$","",gid[keep]); gnm <- gnm[keep]
gt <- unique(data.frame(gene_name=gnm, gene_id=gid, stringsAsFactors=FALSE))
cat("GTF gene records (non-PAR_Y):", length(gid), " symbols:", length(unique(gnm)), " symbols with >1 id:", sum(table(gt$gene_name)>1), "\n")
write.table(gt, file.path(out,"gencode_v26_symbols.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
nid <- table(gt$gene_name)
host <- read.delim("results/phase4/t12/strand_step/site_host_v3_t12.tsv", stringsAsFactors=FALSE, quote="")
stopifnot(!anyDuplicated(host$editing_site)); allhostsites <- host$editing_site
host <- host[host$host_status_v3=="host", c("editing_site","host_v3","host_v3_gene_id_versionless","in_existing_table")]
stopifnot(all(nzchar(host$host_v3_gene_id_versionless)), !any(is.na(host$host_v3_gene_id_versionless)))
norm <- function(x) gsub("[-_]","",x)
edt <- sub("[.]edsite[.]txt[.]gz$","",list.files("data/edqtl/extracted", pattern="edsite"))
eqf <- list.files(file.path(S,"eqtl"), pattern="signif_variant_gene_pairs", recursive=TRUE, full.names=TRUE)
names(eqf) <- norm(sub("[.]v8[.].*$","",basename(eqf)))
stopifnot(length(edt)==49, all(norm(edt) %in% names(eqf)), all(norm(unique(ed$tissue)) %in% norm(edt)), !anyDuplicated(norm(edt)))
for (T in edt) {
  f1 <- file.path(pt, paste0(T,".sites.tsv")); f2 <- file.path(pt, paste0(T,".rows.tsv"))
  if (file.exists(f1) && file.exists(f2)) { cat("[skip]", T, "\n"); next }
  t0 <- Sys.time()
  sg <- read.delim(gzfile(file.path("data/edqtl/extracted", paste0(T,".signif_variant_site_pairs.txt.gz"))), stringsAsFactors=FALSE)[,c("variant_id","gene_id")]
  es <- read.delim(gzfile(file.path("data/edqtl/extracted", paste0(T,".edsite.txt.gz"))), stringsAsFactors=FALSE)[,c("gene_id","variant_id","slope")]
  stopifnot(!anyDuplicated(es$gene_id)); sigsites <- unique(sg$gene_id); stopifnot(all(sigsites %in% es$gene_id))
  st <- data.frame(tissue=T, site=sigsites, stringsAsFactors=FALSE)
  m <- match(st$site, es$gene_id); st$lead <- es$variant_id[m]; st$ed_slope <- es$slope[m]
  st$lead_in_signif <- paste(st$lead, st$site) %in% paste(sg$variant_id, sg$gene_id)
  h <- match(st$site, host$editing_site); st$in_host_table <- !is.na(h)
  st$host_id <- host$host_v3_gene_id_versionless[h]; st$host_name <- host$host_v3[h]; st$in_existing <- host$in_existing_table[h]
  n_sig <- nrow(st); n_nohostrow <- sum(!(st$site %in% allhostsites))
  # matrix
  ml <- readLines(gzfile(file.path(S,"mat",paste0(T,".20cov.60samps.txt.gz"))))
  mid <- sub("\t.*$","",ml[-1]); stopifnot(!anyDuplicated(mid))
  mchr <- sub("_.*$","",mid); mpos <- as.numeric(sub("^.*_","",mid)); msite <- paste0(mchr,"_",format(mpos+1, scientific=FALSE, trim=TRUE))
  nsamp <- length(strsplit(ml[1],"\t",fixed=TRUE)[[1]]) - 1
  k <- match(st$site, msite); st$has_matrix <- !is.na(k); st$n_samp <- nsamp
  st$n_meas <- NA_integer_; st$median <- NA_real_; st$n_zero <- NA_integer_
  for (i in which(st$has_matrix)) {
    v <- strsplit(ml[k[i]+1], "\t", fixed=TRUE)[[1]][-1]; stopifnot(length(v)==nsamp)
    x <- suppressWarnings(as.numeric(v)); stopifnot(all(is.na(x) == (v=="NA")))
    st$n_meas[i] <- sum(!is.na(x)); st$median[i] <- median(x, na.rm=TRUE); st$n_zero[i] <- sum(x==0, na.rm=TRUE)
  }
  rm(ml); 
  # eQTL
  eq <- read_tsv(eqf[[norm(T)]], col_types=cols_only(variant_id="c", gene_id="c", slope="d"), progress=FALSE)
  n_eq <- nrow(eq); eq <- eq[eq$variant_id %in% st$lead,]; eq$gene_id <- sub("[.].*$","",eq$gene_id)
  ek <- match(paste(st$lead, st$host_id), paste(eq$variant_id, eq$gene_id))
  st$eqtl_sig <- !is.na(ek) & !is.na(st$host_id); st$eqtl_slope <- eq$slope[ek]
  st$lead_is_any_eqtl <- st$lead %in% eq$variant_id
  # rows of this tissue
  pr <- prim[norm(prim$tissue)==norm(T),]
  sgh <- sg[sg$gene_id %in% st$site[!is.na(st$host_id)],]; vp <- strsplit(sgh$variant_id,"_",fixed=TRUE)
  sgh$chrpos <- paste0(sub("^chr","",vapply(vp,`[`,"",1)),"_",vapply(vp,`[`,"",2)); sgh$hid <- st$host_id[match(sgh$gene_id, st$site)]
  rows <- list()
  for (j in seq_len(nrow(pr))) {
    g <- pr$gene_name[j]; r <- data.frame(row_id=pr$row_id[j], route=NA, reason=NA, site=NA, stringsAsFactors=FALSE)
    if (grepl("^chr[0-9XYM]+_[0-9]+$", g)) r$reason <- "site_identifier"
    else if (!(g %in% gt$gene_name)) r$reason <- "not_in_gencode_v26"
    else if (nid[[g]] > 1) r$reason <- "ambiguous_symbol"
    else {
      id <- gt$gene_id[gt$gene_name==g]; gs <- st$site[!is.na(st$host_id) & st$host_id==id]
      if (!length(gs)) r$reason <- "no_site_of_host_in_tissue"
      else {
        rs <- unique(sgh$gene_id[sgh$hid==id & sgh$chrpos==pr$ref_SNP[j]])
        if (length(rs)) r <- data.frame(row_id=pr$row_id[j], route="ref_SNP", reason=NA, site=rs, stringsAsFactors=FALSE)
        else r <- data.frame(row_id=pr$row_id[j], route="gene", reason=NA, site=gs, stringsAsFactors=FALSE)
      }
    }
    rows[[j]] <- r
  }
  rw <- if (length(rows)) do.call(rbind, rows) else data.frame(row_id=integer(), route=character(), reason=character(), site=character())
  write.table(rw, f2, sep="\t", quote=FALSE, row.names=FALSE)
  write.table(st, paste0(f1,".tmp"), sep="\t", quote=FALSE, row.names=FALSE); file.rename(paste0(f1,".tmp"), f1)
  cat(sprintf("[done] %s signif_sites=%d not_in_host_table=%d host=%d matrix_rows=%d(%d samp) host&matrix=%d eqtl_rows=%d entering=%d primary_rows=%d  %.0fs\n", T, n_sig, n_nohostrow, sum(!is.na(st$host_id)), length(mid), nsamp,
      sum(!is.na(st$host_id)&st$has_matrix), n_eq, sum(st$eqtl_sig & st$has_matrix), nrow(pr), as.numeric(difftime(Sys.time(),t0,units="secs")))); flush.console()
}
cat("ALL TISSUES DONE\n")
