# Addition 7 re-derivation, extra checks on the MYOZ1 join: outcome rsIDs listed more than once with different
# statistics (the screen keeps the first row), and the stated cohort size against the outcome standard errors.
# Run: python -X utf8 -I rederive_extra.py
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import abf_engine as E  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
assert os.path.basename(ROOT) == "edQTL_CKM"
out = []
for oc, N, s in (("HF", 241501, 0.108), ("AF", 1030836, 0.059)):
    m = pd.read_csv(os.path.join(HERE, "myoz1_%s_shared_variants.tsv" % oc), sep="\t")
    o = pd.read_csv(os.path.join(ROOT, "results", "stageB", "outcome_%s.tsv" % oc), sep="\t")
    o = o[o.rsid.fillna("").str.startswith("rs") & o.beta.notna() & o.se.notna() & (o.se > 0) & (o.eaf > 0) & (o.eaf < 1)]
    d = o[o.rsid.isin(m.rsid)]
    dd = d[d.rsid.duplicated(keep=False)]
    dup = sorted(dd.rsid.unique())
    print(oc, "shared rsIDs listed >1x in the outcome extract:", len(dup))
    print(dd.merge(m[["rsid", "vkey", "pvalue", "pp4"]], on="rsid").to_string(index=False))

    def run(mm):
        r = E.coloc(mm.beta.values, mm.se.values, "quant", mm.beta_o.values, mm.se_o.values, "cc", maf1=mm.maf.values, n1=372.0)
        return r

    base = run(m)
    # (a) drop the duplicated rsIDs
    ra = run(m[~m.rsid.isin(dup)])
    # (b) take the LAST row per rsID instead of the first
    last = o[~o.rsid.duplicated(keep="last")].set_index("rsid")
    mb = m.copy()
    mb["beta_o"] = last.loc[mb.rsid, "beta"].values
    mb["se_o"] = last.loc[mb.rsid, "se"].values
    rb = run(mb)
    for tag, r, n in (("first row per rsID (plan)", base, len(m)), ("duplicated rsIDs dropped", ra, len(m) - len(dup)), ("last row per rsID", rb, len(m))):
        row = dict(outcome=oc, variant=tag, nSNP=n)
        for i in range(5):
            row["H%d_1e5" % i] = r["h5"][i]
        for i in range(5):
            row["H%d_1e6" % i] = r["h6"][i]
        row["label_1e5"] = E.label(r["h5"])
        row["label_1e6"] = E.label(r["h6"])
        out.append(row)
        print("  %-28s n=%d | 1e-5 H3=%.6g H4=%.6g %s | 1e-6 H3=%.6g H4=%.6g %s" % (tag, n, r["h5"][3], r["h5"][4], row["label_1e5"], r["h6"][3], r["h6"][4], row["label_1e6"]))
    exp = np.sqrt(1.0 / (2.0 * N * m.eaf * (1 - m.eaf) * s * (1 - s)))
    ratio = (m.se_o / exp).median()
    print("  median outcome SE / SE expected from N=%d, s=%.3f: %.3f (implied effective N multiple %.2f)" % (N, s, ratio, 1 / ratio ** 2))
    print("  outcome variants with P<5e-8 in shared set:", int((m.p_o < 5e-8).sum()))
pd.DataFrame(out).to_csv(os.path.join(HERE, "myoz1_duplicate_rsid_sensitivity.tsv"), sep="\t", index=False)
