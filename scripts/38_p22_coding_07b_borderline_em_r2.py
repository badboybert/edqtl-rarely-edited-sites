"""P2.2 step 7b - estimator sensitivity for the borderline protein-altering pairs (FIX R1, minor defect "estimator not stated").

The primary screen thresholds the unphased genotype-correlation r^2 (plink 1.9 --r2).  A pair sitting within 0.03 of the 0.8 cut can
flip with a different estimator.  For every lead-proxy pair of coding_screen_core_pairs.tsv that (a) carries a protein-altering /
canonical-splice hit on a panel allele, (b) is a real pair (lead != proxy, lead in panel) and (c) has |r2 - 0.8| <= 0.03, re-estimate r^2
with plink 1.9 --ld (EM haplotype-frequency estimate on the same 489 samples) and tabulate both next to each other.
Writes results/phase2/p22_coding/ld_verify/borderline_pairs_em_vs_genotype_r2.tsv.  Does NOT change any label: it reports whether the
threshold side would change under the EM estimator.
"""
import importlib.util
import pathlib
import re
import subprocess

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("07b_borderline_em_r2")
VER = C.OUT / "ld_verify"
VER.mkdir(parents=True, exist_ok=True)

P = pd.read_csv(C.OUT / "coding_screen_core_pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
pl = pd.read_csv(C.OUT / "panel_lookup.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("variant")
P = P[(P.scope == "core") & (P.lead_in_panel == "True") & (P.lead != P.proxy) & (P.PA_or_canonical_splice_hits_panel_alleles != "")].copy()
P["r2"] = P.r2_plink_1000G_EUR.astype(float)
B = P[(P.r2 - 0.8).abs() <= 0.03].drop_duplicates(["lead", "proxy"]).sort_values(["proxy", "lead"])
log(f"{len(P)} protein-altering/splice lead-proxy pairs in the core tables; {len(B)} within 0.03 of r2=0.8")
rows = []
for r in B.itertuples():
    chrom = pl.loc[r.lead, "panel_chr"]
    # the proxy is on the lead's chromosome by construction (plink --r2 window in step 02); plink --ld fails loudly if it is not in the .bim
    out = VER / f"em_{r.lead}_{r.proxy}"
    cmd = [str(C.PLINK), "--bfile", C.PANEL.format(chr=chrom), "--ld", r.lead, r.proxy, "--out", str(out)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    txt = p.stdout + (pathlib.Path(str(out) + ".log").read_text() if pathlib.Path(str(out) + ".log").exists() else "")
    m = re.search(r"R-sq\s*=\s*([0-9.eE+-]+)\s+D'\s*=\s*([0-9.eE+-]+)", txt)
    assert p.returncode == 0 and m, f"plink --ld failed for {r.lead} {r.proxy}: {txt[-400:]}"
    em = float(m.group(1))
    for ext in (".log", ".nosex"):
        pathlib.Path(str(out) + ext).unlink(missing_ok=True)
    rows.append({"lead": r.lead, "proxy": r.proxy, "hit": r.PA_or_canonical_splice_hits_panel_alleles, "r2_genotype_correlation_plink_r2": r.r2,
                 "r2_EM_haplotype_plink_ld": em, "diff_EM_minus_genotype": em - r.r2,
                 "side_genotype": ">=0.8" if r.r2 >= 0.8 else "<0.8", "side_EM": ">=0.8" if em >= 0.8 else "<0.8",
                 "side_changes_with_EM": (r.r2 >= 0.8) != (em >= 0.8)})
    log(f"{r.lead} - {r.proxy}: genotype-correlation r2={r.r2:.4f}, EM r2={em:.4f}, side {rows[-1]['side_genotype']} -> {rows[-1]['side_EM']}")
X = pd.DataFrame(rows)
X.to_csv(VER / "borderline_pairs_em_vs_genotype_r2.tsv", sep="\t", index=False)
log(f"pairs={len(X)}; EM - genotype: min={X.diff_EM_minus_genotype.min():.4f} median={X.diff_EM_minus_genotype.median():.4f} "
    f"max={X.diff_EM_minus_genotype.max():.4f}; pairs whose side of 0.8 changes under EM: {int(X.side_changes_with_EM.sum())}")
log("done")
