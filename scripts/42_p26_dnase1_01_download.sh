#!/usr/bin/env bash
# P2.6 (DNASE1/TRAP1) - downloads, each into its own directory under data/phase2_downloads/.
# Resumable (curl -C -), verified against the server's Content-Length and published MD5 where one exists.
# Results of every check are appended to logs/phase2_p26_dnase1_download.log and to
# results/phase2/p26_dnase1/download_integrity.tsv (one row per file).
# Usage (from anywhere):  bash scripts/42_p26_dnase1_01_download.sh
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DL="$ROOT/data/phase2_downloads"
LOG="$ROOT/logs/phase2_p26_dnase1_download.log"
OUT="$ROOT/results/phase2/p26_dnase1/download_integrity.tsv"
mkdir -p "$ROOT/results/phase2/p26_dnase1"
[ -s "$OUT" ] || printf "name\turl\tlocal_bytes\tserver_content_length\tbytes_match\tpublished_md5\tlocal_md5\tmd5_match\tgzip_test\n" > "$OUT"

fetch () {  # name url published_md5(or -) gz(1/0)
  local name="$1" url="$2" pmd5="$3" gz="$4"
  local d="$DL/p26_$name"; mkdir -p "$d"
  local f="$d/$(basename "$url")"
  local clen; clen=$(curl -sSIL --fail "$url" | tr -d '\r' | awk -F': ' 'tolower($1)=="content-length"{v=$2} END{print v}')
  local have=0; [ -f "$f" ] && have=$(stat -c %s "$f")
  if [ "$have" != "$clen" ]; then
    echo "[$(date +%T)] $name start have=$have/$clen" | tee -a "$LOG"
    for i in 1 2 3 4 5; do
      curl -sS --fail -C - --retry 5 --retry-delay 5 -o "$f" "$url" 2>>"$LOG"
      have=$(stat -c %s "$f"); [ "$have" = "$clen" ] && break
      echo "[$(date +%T)] $name attempt $i ended $have/$clen" | tee -a "$LOG"
    done
  fi
  have=$(stat -c %s "$f")
  local lmd5; lmd5=$(md5sum "$f" | cut -d' ' -f1)
  local mm="not published"; [ "$pmd5" != "-" ] && { [ "$lmd5" = "$pmd5" ] && mm=PASS || mm=FAIL; }
  local gt="not gzip"; [ "$gz" = 1 ] && { gzip -t "$f" 2>>"$LOG" && gt=PASS || gt=FAIL; }
  local bm=FAIL; [ "$have" = "$clen" ] && bm=PASS
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$name" "$url" "$have" "$clen" "$bm" "$pmd5" "$lmd5" "$mm" "$gt" >> "$OUT"
  echo "[$(date +%T)] $name done bytes=$have content_length=$clen md5=$mm gzip=$gt" | tee -a "$LOG"
}

# GENCODE v26 comprehensive annotation (transcript level; the release GTEx v8 used). MD5 from the release MD5SUMS.
GMD5=$(curl -sS --fail "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/MD5SUMS" | awk '$2=="gencode.v26.annotation.gtf.gz"{print $1}')
fetch gencode_v26_annotation "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz" "${GMD5:--}" 1
# eQTL Catalogue tabix index for the GTEx adipose-subcutaneous gene-expression dataset (region bytes are fetched by
# 42_p26_dnase1_02_tabix_region.py with HTTP range requests; no MD5 is published for either file).
fetch eqtlcat_QTD000116 "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000116/QTD000116.all.tsv.gz.tbi" - 1
# Same for the kidney-cortex dataset: used to cross-check the identity of the local QTD000261 file.
fetch eqtlcat_QTD000261 "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000261/QTD000261.all.tsv.gz.tbi" - 1
