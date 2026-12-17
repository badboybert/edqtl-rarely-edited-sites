# Author: Bertrand Chin-Ming Tan
# Diagnostics of the variant matching: MAF agreement and rsID agreement on shared variants; where the official lead went.
import json, collections, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import analyze as A      # all tissues checkpointed -> only loads units + lookup
from common import OUT, EXT, TISSUES
out = []
for t in TISSUES:
    S, _ = A.load_edqtl(t); G, _, _ = A.load_eqtl(t)
    rs = collections.defaultdict(set)
    with open(EXT / f"{t}.eqtl.tsv", encoding="utf-8") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
        for line in f:
            q = line.rstrip("\n").split("\t")
            rs[q[ix["variant"]] + "_b38"].add(q[ix["rsid"]])
    ers = collections.defaultdict(dict)       # site -> variant -> rsid (recomputed)
    with open(EXT / f"{t}.edqtl.tsv", encoding="utf-8") as f:
        f.readline()
        for line in f:
            q = line.split("\t"); c, s = q[0].split("_"); pos = int(s) + int(q[2])
            cand = [v for r, v in A.LK.get((c, pos), ()) if r == q[1]]
            if len(cand) == 1:
                ers[q[0]][cand[0]] = q[1]
    d1, d2, okrs, nrs = [], [], 0, 0
    lead = collections.Counter(); zr = []
    for (tt, site), p in A.pairs.items():
        if tt != t: continue
        E = S.get(site, {}); Q = G.get(p["ensg"], {}); sh = set(E) & set(Q)
        for v in sh:
            d1.append(E[v][2]); d2.append(Q[v][2]); nrs += 1; okrs += ers[site][v] in rs[v]
        if not Q: lead["host gene absent"] += 1; continue
        lead["official lead in shared set" if p["lead"] in sh else ("official lead in edQTL set, not in eQTL rows" if p["lead"] in E else "official lead not recovered in edQTL set")] += 1
        zall = max(abs(b / s) for b, s, m in E.values()); zsh = max(abs(E[v][0] / E[v][1]) for v in sh)
        zr.append(zsh / zall)
    d1, d2 = np.array(d1), np.array(d2)
    out.append(f"{t}: shared (pair,variant) rows {len(d1):,}; MAF edQTL vs eQTL Pearson {np.corrcoef(d1, d2)[0, 1]:.5f}, |diff| < 0.02 in {np.mean(np.abs(d1 - d2) < 0.02):.4f}, "
               f"max |diff| {np.abs(d1 - d2).max():.3f}; edQTL rsID among the eQTL file's rsIDs for the matched variant {okrs / nrs:.5f}; "
               f"official lead: {dict(lead)}; pairs whose strongest edQTL variant is not in the shared set {sum(x < 0.999999 for x in zr)} of {len(zr)}")
(OUT / "diag.txt").write_text("Author: Bertrand Chin-Ming Tan\n" + "\n".join(out) + "\n", encoding="utf-8")
print("\n".join(out))
