#!/usr/bin/env bash
# P2.6 step 2b: POSITIVE CONTROL for "site chr16_3678761 absent from the public allpairs file" claims.
# For every CKM tissue whose allpairs extraction (step 2) returned 0 rows for the site, re-stream the whole file and
# count rows per editing site for EVERY chr16 site (v2: v1 counted only chr16:3.60-3.76 Mb and found no site at all
# in visceral adipose, which left the absence without a positive control). The tissue's official .edsite chr16
# sites (with num_var and qval) are listed alongside. An absence is credible only if the same stream DOES contain
# other chr16 sites (positive control) and completed (pipe status 0).
# Output: results/phase2/p26_dnase1/absence_control.tsv (per tissue x chr16 site) and absence_control_summary.tsv
# Tissues run 3 at a time; resumable per tissue (.part -> final). Log: logs/phase2_p26_dnase1_absence_control.log
# Usage: bash scripts/42_p26_dnase1_02b_absence_control.sh
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
O="$ROOT/results/phase2/p26_dnase1"; D="$O/absence_control"; mkdir -p "$D"
export ROOT D LOG="$ROOT/logs/phase2_p26_dnase1_absence_control.log"
one () {
  t="$1"; out="$D/$t.tsv"
  # fix round 1: a finished v2 file must carry the __TOTAL_ROWS__ trailer. At 21:16 an orphaned v1 process (window-only
  # count, killed at the v2 restart but still running) overwrote Artery-Coronary.tsv with a v1-format file; the summary
  # written at 21:05 was correct but the cached per-tissue file was not. A file without the trailer is moved aside and redone.
  if [ -s "$out" ] && grep -q '^__TOTAL_ROWS__' "$out"; then echo "[$(date '+%F %T')] $t done already" >> "$LOG"; return; fi
  [ -s "$out" ] && { mv "$out" "$out.stale_v1_$(date '+%H%M%S').orphan"; echo "[$(date '+%F %T')] $t: cached file lacked v2 trailer - moved aside, redoing" >> "$LOG"; }
  ap="$ROOT/data/gtex_allpairs/$t/$t.nominal.allpairs.txt.gz"
  echo "[$(date '+%F %T')] $t: full re-stream (all chr16 sites)" >> "$LOG"
  set -o pipefail
  gzip -dc "$ap" | awk -F'\t' -v OFS='\t' 'NR>1 && substr($1,1,6)=="chr16_"{ c[$1]++ }
      END{ for(s in c) print s, c[s]; print "__TOTAL_ROWS__", NR }' > "$out.part"
  st=$?
  echo -e "__GZIP_PIPE_STATUS__\t$st" >> "$out.part"
  gzip -dc "$ROOT/data/edqtl/extracted/$t.edsite.txt.gz" | awk -F'\t' -v OFS='\t' \
    'NR==1{for(i=1;i<=NF;i++){if($i=="num_var")k=i; if($i=="qval")q=i}; next} substr($1,1,6)=="chr16_"{print "__EDSITE__", $1, $k, $q}' >> "$out.part"
  mv "$out.part" "$out"
  echo "[$(date '+%F %T')] $t: status=$st chr16 sites in allpairs=$(grep -c '^chr16_' "$out")" >> "$LOG"
}
export -f one
TS=""
for f in "$O"/edqtl_allpairs/*.tsv; do
  t=$(basename "$f" .tsv); [ $(($(wc -l < "$f")-1)) -eq 0 ] && TS="$TS $t"
done
echo $TS | tr ' ' '\n' | xargs -P 3 -I{} bash -c 'one "$@"' _ {}
python -I - "$D" "$O" <<'EOF'
import os, sys, pandas as pd
d, o = sys.argv[1], sys.argv[2]
SITE, rows, summ = "chr16_3678761", [], []
for f in sorted(os.listdir(d)):
    if not f.endswith(".tsv"): continue
    t = f[:-4]; ap, ed, tot, st = {}, {}, None, None
    for ln in open(os.path.join(d, f)):
        x = ln.rstrip("\n").split("\t")
        if x[0] == "__TOTAL_ROWS__": tot = int(x[1])
        elif x[0] == "__GZIP_PIPE_STATUS__": st = int(x[1])
        elif x[0] == "__EDSITE__": ed[x[1]] = (int(x[2]), float(x[3]))
        else: ap[x[0]] = int(x[1])
    for s in set(ap) | set(ed):
        rows.append(dict(tissue=t, site=s, pos=int(s.split("_")[1]), allpairs_rows=ap.get(s, 0), in_edsite=s in ed,
                         edsite_num_var=ed.get(s, (None, None))[0], edsite_qval=ed.get(s, (None, None))[1]))
    both = set(ap) & set(ed)
    near = [s for s in ed if abs(int(s.split("_")[1]) - 3678761) <= 1_000_000]
    summ.append(dict(tissue=t, file_rows_read=tot, pipe_status=st, chr16_sites_in_allpairs=len(ap),
                     chr16_sites_in_edsite=len(ed), chr16_edsite_sites_also_in_allpairs=len(both),
                     frac_edsite_sites_in_allpairs=round(len(both) / len(ed), 4) if ed else None,
                     edsite_sites_within_1Mb=len(near), of_which_in_allpairs=sum(s in ap for s in near),
                     target_site_in_edsite=SITE in ed, target_site_allpairs_rows=ap.get(SITE, 0),
                     positive_control_pass=(st == 0 and len(ap) > 0)))
pd.DataFrame(rows).sort_values(["tissue", "pos"]).to_csv(os.path.join(o, "absence_control.tsv"), sep="\t", index=False)
S = pd.DataFrame(summ); S.to_csv(os.path.join(o, "absence_control_summary.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); print(S.to_string(index=False))
EOF
echo "[$(date '+%F %T')] ALL DONE" >> "$LOG"
