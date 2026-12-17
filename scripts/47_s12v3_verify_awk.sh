#!/usr/bin/env bash
# 47_s12v3_verify_awk.sh -- independent re-computation (different tool stack: GNU tar | gzip | gawk, no Python)
# of (a) the per-tissue id-offset overlap counts and (b) the exact-coordinate row statistics of the four core sites.
# Lookup ids are written out here from the formula "edsite pos - 1" (the offset being tested), NOT read from the build outputs.
# Output: results/phase2/p47_s12v3/verify_awk/{awk_offset_counts.tsv,awk_exact_rows.tsv}
set -euo pipefail
ROOT="${EDQTL_ROOT:-.}"
TAR="$ROOT/data/edqtl/phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar"
EDX="$ROOT/data/edqtl/extracted"
OUTD="$ROOT/results/phase2/p47_s12v3/verify_awk"
mkdir -p "$OUTD"
OFF="$OUTD/awk_offset_counts.tsv"
EXA="$OUTD/awk_exact_rows.tsv"
printf 'tissue\tk\tn_matrix_id_plus_k_in_edsite\tn_matrix_rows\n' > "$OFF"
printf 'tissue\tlookup_id\tn_rows_with_id\tn_cols\tn_quantified\tn_gt0\tn_ge_0_01\tmean\tmedian\tmin\tmax\n' > "$EXA"

# tissue list from the tar itself
mapfile -t MEMBERS < <(tar --force-local -tf "$TAR" | grep '\.txt\.gz$' | sort)
echo "members: ${#MEMBERS[@]}"
for M in "${MEMBERS[@]}"; do
  T="${M%%.*}"
  # (a) offset counts: edsite ids (col 1 of .edsite, gene_id = chr_pos) vs matrix ids
  tar --force-local -xOf "$TAR" "$M" | gzip -dc | gawk -F'\t' -v tissue="$T" -v edfile="$EDX/$T.edsite.txt.gz" '
    BEGIN {
      cmd = "gzip -dc \"" edfile "\""
      while ((cmd | getline line) > 0) { split(line, a, "\t"); if (a[1] != "gene_id") E[a[1]] = 1 }
      close(cmd)
    }
    NR > 1 {
      n++
      i = match($1, /_[0-9]+$/); chr = substr($1, 1, i - 1); pos = substr($1, i + 1) + 0
      for (k = -3; k <= 3; k++) if ((chr "_" (pos + k)) in E) C[k]++
    }
    END { for (k = -3; k <= 3; k++) printf "%s\t%d\t%d\t%d\n", tissue, k, C[k] + 0, n }' >> "$OFF"
  # (b) exact rows: ids = edsite pos - 1
  tar --force-local -xOf "$TAR" "$M" | gzip -dc | gawk -F'\t' -v tissue="$T" '
    BEGIN { split("chr1_15490611 chr16_30068552 chr16_3678760 chr7_66740096", ids, " "); for (j in ids) want[ids[j]] = 1 }
    NR > 1 && ($1 in want) {
      id = $1; cnt[id]++; ncol[id] = NF - 1
      for (i = 2; i <= NF; i++) {
        v = $i; sub(/\r$/, "", v)
        if (v == "NA") continue
        x = v + 0; q[id]++; s[id] += x
        if (x > 0) g0[id]++
        if (x >= 0.01 - 1e-12) g01[id]++
        if (!(id in mn) || x < mn[id]) mn[id] = x
        if (!(id in mx) || x > mx[id]) mx[id] = x
        vals[id, q[id]] = x
      }
    }
    END {
      for (j = 1; j <= 4; j++) {
        id = ids[j]
        if (cnt[id] + 0 == 0) { printf "%s\t%s\t0\t\t\t\t\t\t\t\t\n", tissue, id; continue }
        n = q[id] + 0; delete arr; for (i = 1; i <= n; i++) arr[i] = vals[id, i]
        asort(arr)
        med = (n % 2) ? arr[(n + 1) / 2] : (arr[n / 2] + arr[n / 2 + 1]) / 2
        printf "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%.12g\t%.12g\t%.12g\t%.12g\n", tissue, id, cnt[id], ncol[id], n, g0[id] + 0, g01[id] + 0, (n ? s[id] / n : 0), med, mn[id], mx[id]
      }
    }' >> "$EXA"
  echo "done $T"
done
wc -l "$OFF" "$EXA"
