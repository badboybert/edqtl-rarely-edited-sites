#!/usr/bin/env bash
# P2.6 (DNASE1/TRAP1) downloads, v2 (written after the 2026-10-14 18:53 crash).
# The crashed run's GENCODE file (data/phase2_downloads/p26_gencode_v26_annotation/) stopped at
# 12,414,976 of 37,607,127 bytes; it is left untouched and the file is re-fetched into a NEW sibling dir.
# Each file goes into its own new directory; every file is checked for: bytes == server Content-Length,
# gzip -t (when gzip/BGZF), and a published checksum where one exists (GENCODE MD5SUMS, GCS md5,
# GitHub git-blob SHA1). One row per file -> results/phase2/p26_dnase1/download_integrity_v2.tsv.
# Also VERIFIES (read-only, never rewrites) the shared GTEx v8 lookup table another item downloaded,
# and checks the identity of the local eQTL Catalogue QTD000261 file by size.
# Usage:  bash scripts/42_p26_dnase1_01b_download_v2.sh
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DL="$ROOT/data/phase2_downloads"
LOG="$ROOT/logs/phase2_p26_dnase1_download_v2.log"
OUT="$ROOT/results/phase2/p26_dnase1/download_integrity_v2.tsv"
mkdir -p "$ROOT/results/phase2/p26_dnase1" "$ROOT/logs"
printf "name\tlocal_path\turl\tlocal_bytes\tserver_content_length\tbytes_match\tpublished_checksum\tlocal_checksum\tchecksum_match\tgzip_test\n" > "$OUT"
log () { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

clen_of () { curl -sSIL --fail --max-time 120 "$1" | tr -d '\r' | awk -F': ' 'tolower($1)=="content-length"{v=$2} END{print v}'; }

record () { # name path url clen pubsum locsum gz
  local name="$1" f="$2" url="$3" clen="$4" ps="$5" ls="$6" gz="$7"
  local have; have=$(stat -c %s "$f")
  local bm=FAIL; [ "$have" = "$clen" ] && bm=PASS
  local cm="not published"; [ "$ps" != "-" ] && { [ "$ls" = "$ps" ] && cm=PASS || cm=FAIL; }
  local gt="not gzip"; [ "$gz" = 1 ] && { gzip -t "$f" 2>>"$LOG" && gt=PASS || gt=FAIL; }
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$name" "${f#$ROOT/}" "$url" "$have" "$clen" "$bm" "$ps" "$ls" "$cm" "$gt" >> "$OUT"
  log "$name bytes=$have/$clen($bm) checksum=$cm gzip=$gt"
}

fetch () { # dirname url -> echoes local path; fresh download into a new dir (resumable within this dir)
  local d="$DL/$1" url="$2"; mkdir -p "$d"
  local f="$d/$(basename "$url")"; local clen; clen=$(clen_of "$url")
  local have=0; [ -f "$f" ] && have=$(stat -c %s "$f")
  if [ "$have" != "$clen" ]; then
    for i in 1 2 3 4 5; do
      curl -sS --fail -C - --retry 5 --retry-delay 5 --max-time 1800 -o "$f" "$url" 2>>"$LOG"
      have=$(stat -c %s "$f"); [ "$have" = "$clen" ] && break
      log "$1 attempt $i ended at $have/$clen"
    done
  fi
  echo "$f|$clen"
}

# 1. GENCODE v26 comprehensive annotation (transcript level; GTEx v8 used GENCODE v26)
U=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz
GMD5=$(curl -sS --fail "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/MD5SUMS" | awk '$2=="gencode.v26.annotation.gtf.gz"{print $1}')
r=$(fetch p26_gencode_v26_annotation_r2 "$U"); f=${r%|*}; c=${r#*|}
record gencode_v26_annotation "$f" "$U" "$c" "${GMD5:--}" "$(md5sum "$f" | cut -d' ' -f1)" 1

# 2. eQTL Catalogue tabix indexes (GTEx adipose subcutaneous ge = QTD000116; kidney cortex ge = QTD000261).
#    No checksum is published for these; BGZF CRCs are checked by gzip -t.
for q in QTD000116 QTD000261; do
  U=https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/$q/$q.all.tsv.gz.tbi
  r=$(fetch p26_eqtlcat_tbi_$q "$U"); f=${r%|*}; c=${r#*|}
  record eqtlcat_${q}_tbi "$f" "$U" "$c" - "$(md5sum "$f" | cut -d' ' -f1)" 1
done

# 3. eQTL Catalogue dataset metadata (r7) from GitHub; checksum = git blob SHA1 reported by the GitHub API.
U=https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r7.tsv
API=$(curl -sS --fail "https://api.github.com/repos/eQTL-Catalogue/eQTL-Catalogue-resources/contents/data_tables/dataset_metadata_r7.tsv")
BSHA=$(echo "$API" | python -I -c "import json,sys; print(json.load(sys.stdin)['sha'])")
BSIZE=$(echo "$API" | python -I -c "import json,sys; print(json.load(sys.stdin)['size'])")
d="$DL/p26_eqtlcat_metadata"; mkdir -p "$d"; f="$d/dataset_metadata_r7.tsv"
curl -sS --fail --retry 5 -o "$f" "$U" 2>>"$LOG"
LSHA=$( (printf "blob %s\0" "$(stat -c %s "$f")"; cat "$f") | sha1sum | cut -d' ' -f1)
record eqtlcat_dataset_metadata_r7 "$f" "$U" "$BSIZE" "$BSHA" "$LSHA" 0

# 4. VERIFY ONLY (shared, another item's download; never rewritten): GTEx v8 WGS variant lookup table.
U=https://storage.googleapis.com/adult-gtex/references/v8/reference-tables/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz
f="$DL/gtex_v8_lookup/$(basename "$U")"
H=$(curl -sSI --fail "$U" | tr -d '\r')
c=$(echo "$H" | awk -F': ' 'tolower($1)=="content-length"{print $2}')
GB64=$(echo "$H" | awk -F'md5=' '/x-goog-hash: md5=/{print $2}')
GHEX=$(echo "$GB64" | python -I -c "import base64,sys; print(base64.b64decode(sys.stdin.read().strip()).hex())")
record gtex_v8_lookup_table_SHARED_verify_only "$f" "$U" "$c" "$GHEX" "$(md5sum "$f" | cut -d' ' -f1)" 1

# 5. Identity of the local eQTL Catalogue kidney file (not downloaded here): size vs server Content-Length.
#    (Byte-level identity is checked again in 42_p26_dnase1_03_eqtlcat_region.py by comparing remote byte ranges.)
U=https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000261/QTD000261.all.tsv.gz
f="${EDQTL_EXTERNAL:-.}/paper 6/analysis/data/eqtl/QTD000261.all.tsv.gz"
c=$(clen_of "$U"); have=$(stat -c %s "$f"); bm=FAIL; [ "$have" = "$c" ] && bm=PASS
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" eqtlcat_QTD000261_LOCAL_identity "$f" "$U" "$have" "$c" "$bm" - - "not published" "not run (2.5 GB; BGZF CRC of the fetched region checked in script 03)" >> "$OUT"
log "QTD000261 local identity: bytes=$have server=$c ($bm)"
log "DONE"
