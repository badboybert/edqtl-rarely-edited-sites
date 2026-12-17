# Author: Bertrand Chin-Ming Tan
# Code check: chr16_3678761 edQTL x TRAP1 eQTL, subcutaneous adipose, +/-250 kb. Project: H4 0.9995 / 0.9948.
import gzip, csv, sys, numpy as np
from abf import labf_quant, coloc_pp
ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
E, T = {}, {}
with gzip.open(ROOT + "/results/phase2/p26_dnase1/harmonised_tracks_1Mb.tsv.gz", "rt") as f:
    for d in csv.DictReader(f, delimiter="\t"):
        if d["tissue"] != "Adipose-Subcutaneous" or abs(int(d["dist_to_site"])) > 250000: continue
        tgt = E if (d["trait"], d["feature"]) == ("edQTL", "chr16_3678761") else T if (d["trait"], d["feature"]) == ("eQTL", "TRAP1") else None
        if tgt is None or d["beta"] in ("", "NA") or d["se"] in ("", "NA"): continue
        b, s, m = float(d["beta"]), float(d["se"]), float(d["maf"])
        if s > 0 and 0 < m <= 0.5:
            assert d["variant_id"] not in tgt
            tgt[d["variant_id"]] = (b, s, m)
k = sorted(set(E) & set(T))
a = np.array([E[v] for v in k]); b = np.array([T[v] for v in k])
l1 = labf_quant(a[:, 0], a[:, 1], a[:, 2], 581); l2 = labf_quant(b[:, 0], b[:, 1], b[:, 2], 581)
p5, p6 = coloc_pp(l1, l2, p12=1e-5), coloc_pp(l1, l2, p12=1e-6)
print("nE", len(E), "nT", len(T), "shared", len(k)); print("1e-5", np.round(p5, 6)); print("1e-6", np.round(p6, 6))
ok = abs(p5[4] - 0.9995) < 5e-5 and abs(p6[4] - 0.9948) < 5e-5
print("CHECK", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
