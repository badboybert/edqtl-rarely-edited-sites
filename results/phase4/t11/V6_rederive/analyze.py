# Author: Bertrand Chin-Ming Tan
# Colocalization of each site's edQTL (released allpairs scale) with the host gene's eQTL in the same tissue.
# Per-tissue checkpoint in ck/<Tissue>.json (re-run skips finished tissues). Usage: python -X utf8 analyze.py
import json, math, time, collections
import numpy as np
from common import OUT, EXT, TISSUES, units
from abf import labf_quant, coloc_pp, call3
CK = OUT / "ck"; CK.mkdir(exist_ok=True)
LOG = open(OUT / "analyze.log", "a", encoding="utf-8")
MINSNP = 20


def say(*a):
    s = time.strftime("%F %T ") + " ".join(str(x) for x in a)
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def fnum(x):
    try:
        v = float(x)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


U = units()
pairs = collections.OrderedDict()
for u in U:
    p = pairs.setdefault((u["tissue"], u["site"]), dict(tissue=u["tissue"], site=u["site"], ensg=u["ensg"], gene=u["gene"], lookup=u["lookup"],
                                                       calib_c=u["calib_c"], lead=u["lead"], n_tests=0, n_supported=0))
    assert (p["ensg"], p["lookup"], p["lead"]) == (u["ensg"], u["lookup"], u["lead"]), "host / lookup call / lead not constant within a pair"
    if p["calib_c"] != u["calib_c"]:
        p["calib_c"] = "varies"
    p["n_tests"] += 1; p["n_supported"] += u["supported"]

# GTEx WGS lookup: (chr, pos) -> [(rsid, variant_id)]
LK = collections.defaultdict(list)
with open(EXT / "lookup.tsv", encoding="utf-8") as f:
    h = f.readline().rstrip("\n").split("\t")
    assert h[:7] == ["variant_id", "chr", "variant_pos", "ref", "alt", "num_alt_per_site", "rs_id_dbSNP151_GRCh38p7"], h
    for line in f:
        q = line.rstrip("\n").split("\t")
        assert q[0] == f"{q[1]}_{q[2]}_{q[3]}_{q[4]}_b38"
        LK[(q[1], int(q[2]))].append((q[6], q[0]))
say("lookup positions", len(LK))


def load_edqtl(t):
    """site -> {variant_id: (slope, se, maf)}; alleles from the GTEx lookup at (rsID, site position + tss_distance)."""
    S = collections.defaultdict(dict); rep = collections.Counter(); dup = set()
    with open(EXT / f"{t}.edqtl.tsv", encoding="utf-8") as f:
        h = f.readline().rstrip("\n").split("\t")
        assert h == ["gene_id", "variant_id", "tss_distance", "ma_samples", "ma_count", "maf", "pval_nominal", "slope", "slope_se"], h
        for line in f:
            q = line.rstrip("\n").split("\t"); rep["rows"] += 1
            c, s = q[0].split("_"); pos = int(s) + int(q[2])
            cand = [v for r, v in LK.get((c, pos), ()) if r == q[1]]
            if not cand:
                rep["dropped: no GTEx lookup variant with this rsID at site+tss_distance" if (c, pos) in LK else "dropped: position absent from GTEx lookup"] += 1; continue
            if len(cand) > 1:
                rep["dropped: rsID maps to >1 allele pair at the position (multi-allelic)"] += 1; continue
            b, se, maf = fnum(q[7]), fnum(q[8]), fnum(q[5])
            if b is None or se is None or maf is None or se <= 0 or not (0 < maf <= 0.5):
                rep["dropped: missing/invalid slope, SE or MAF"] += 1; continue
            if cand[0] in S[q[0]]:
                dup.add((q[0], cand[0])); rep["duplicate (site, variant) rows"] += 1; continue
            S[q[0]][cand[0]] = (b, se, maf); rep["kept"] += 1
    for s, v in dup:                      # a duplicated variant is ambiguous: drop every copy
        del S[s][v]; rep["kept"] -= 1; rep["dropped: duplicated (site, variant)"] += 1
    return S, rep


def load_eqtl(t):
    """gene -> {variant_id: (beta, se, maf)}; rows that differ only in rsid are collapsed (statistics asserted identical)."""
    G = collections.defaultdict(dict); rep = collections.Counter(); an = collections.Counter(); bad = set()
    with open(EXT / f"{t}.eqtl.tsv", encoding="utf-8") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
        for line in f:
            q = line.rstrip("\n").split("\t"); rep["rows"] += 1
            g = q[ix["molecular_trait_id"]]
            assert q[ix["gene_id"]] == g, "molecular_trait_id != gene_id"
            vid = f"chr{q[ix['chromosome']]}_{q[ix['position']]}_{q[ix['ref']]}_{q[ix['alt']]}_b38"
            assert q[ix["variant"]] + "_b38" == vid, (q[ix["variant"]], vid)
            st = (q[ix["beta"]], q[ix["se"]], q[ix["maf"]], q[ix["pvalue"]], q[ix["an"]])
            if vid in G[g]:
                rep["rows collapsed (same gene+variant, other rsid)"] += 1
                if G[g][vid] != st:
                    bad.add((g, vid)); rep["collapsed rows with DIFFERENT statistics"] += 1
                continue
            G[g][vid] = st; an[q[ix["an"]]] += 1
    for g, v in bad:
        del G[g][v]
    out = collections.defaultdict(dict)
    for g, d in G.items():
        for vid, st in d.items():
            b, se, maf = fnum(st[0]), fnum(st[1]), fnum(st[2])
            if b is None or se is None or maf is None or se <= 0 or not (0 < maf <= 0.5):
                rep["dropped: missing/invalid beta, SE or MAF"] += 1; continue
            out[g][vid] = (b, se, maf); rep["kept"] += 1
    return out, rep, an


def load_signif(t):
    d = {}
    with open(EXT / f"{t}.signif.tsv", encoding="utf-8") as f:
        f.readline()
        for line in f:
            q = line.rstrip("\n").split("\t")
            d[(q[1][:15], q[0])] = (float(q[7]), float(q[8]))
    return d


def run(E, Q, vids, n1, n2, c=1.0):
    a = np.array([E[v] for v in vids]); b = np.array([Q[v] for v in vids])
    l1 = labf_quant(a[:, 0], a[:, 1] * c, a[:, 2], n1); l2 = labf_quant(b[:, 0], b[:, 1], b[:, 2], n2)
    p5, p6 = coloc_pp(l1, l2, p12=1e-5), coloc_pp(l1, l2, p12=1e-6)
    assert abs(p5.sum() - 1) < 1e-9 and abs(p6.sum() - 1) < 1e-9
    z1 = np.abs(a[:, 0] / (a[:, 1] * c)); z2 = np.abs(b[:, 0] / b[:, 1])
    return p5, p6, vids[int(np.argmax(z1))], float(z1.max()), vids[int(np.argmax(z2))], float(z2.max()), vids[int(np.argmax(l1 + l2))]


def reason(p, n, present):
    if not present:
        return "host gene absent from eQTL file"
    if n < MINSNP:
        return "fewer than 20 shared variants"
    if p[4] >= 0.8 or p[3] >= 0.8:
        return ""
    a1, a2 = p[1] + p[3] + p[4], p[2] + p[3] + p[4]
    if a1 < 0.8 and a2 < 0.8:
        return "neither trait has a clear signal on the shared variants"
    if a2 < 0.8:
        return "no clear host eQTL signal (H2+H3+H4 < 0.8)"
    if a1 < 0.8:
        return "no clear edQTL signal (H1+H3+H4 < 0.8)"
    return "both signals present, H3 and H4 both < 0.8"


for t, (qtd, gt, ned) in TISSUES.items():
    ck = CK / f"{t}.json"
    if ck.exists():
        say("SKIP (checkpoint)", t); continue
    S, repE = load_edqtl(t); G, repQ, an = load_eqtl(t)
    say(t, "edQTL", dict(repE)); say(t, "eQTL", dict(repQ), "an", dict(an))
    an_mode = int(an.most_common(1)[0][0]); n2 = an_mode / 2
    rows = []
    for (tt, site), p in pairs.items():
        if tt != t:
            continue
        E = S.get(site, {}); Q = G.get(p["ensg"], {})
        vids = sorted(set(E) & set(Q))
        r = dict(p, supported=p["n_supported"] > 0, n_edqtl=len(E), n_eqtl=len(Q), n_variants=len(vids), N_edqtl=ned, N_eqtl=n2)
        pos0 = int(site.split("_")[1])
        if len(vids) >= MINSNP:
            p5, p6, le, ze, lq, zq, top = run(E, Q, vids, ned, n2)
            r.update({f"H{i}_1e5": float(p5[i]) for i in range(5)}); r.update({f"H{i}_1e6": float(p6[i]) for i in range(5)})
            r.update(edqtl_top=le, edqtl_top_absz=ze, eqtl_top=lq, eqtl_top_absz=zq, top_joint=top, same_top=le == lq)
            r.update(call=call3(p5), call_1e6=call3(p6), reason=reason(p5, len(vids), True), reason_1e6=reason(p6, len(vids), True))
            v250 = [v for v in vids if abs(int(v.split("_")[1]) - pos0) <= 250000]
            r["n_variants_250kb"] = len(v250)
            if len(v250) >= MINSNP:
                q5, q6 = run(E, Q, v250, ned, n2)[:2]
                r.update(H3_1e5_250kb=float(q5[3]), H4_1e5_250kb=float(q5[4]), call_250kb=call3(q5))
            else:
                r.update(call_250kb="NOT ASSESSABLE")
            try:
                c = float(p["calib_c"])
                q5, q6 = run(E, Q, vids, ned, n2, c=c)[:2]
                r.update(H3_1e5_cal=float(q5[3]), H4_1e5_cal=float(q5[4]), call_cal=call3(q5), call_cal_1e6=call3(q6))
            except ValueError:
                r.update(call_cal="no calibration factor")
        else:
            rs = reason(None, len(vids), p["ensg"] in G)
            r.update(call="NOT ASSESSABLE", call_1e6="NOT ASSESSABLE", reason=rs, reason_1e6=rs, call_250kb="NOT ASSESSABLE", call_cal="NOT ASSESSABLE")
        rows.append(r)
    # identity of the eQTL file: this file's host-gene rows against each tissue's GTEx v8 significant pairs
    ident = {"an_counts": dict(an), "N_eqtl": n2, "edqtl_report": dict(repE), "eqtl_report": dict(repQ), "vs_signif": {}}
    for t2 in TISSUES:
        sg = load_signif(t2); zc, zs = [], []
        for (g, v), (b, se) in sg.items():
            x = G.get(g, {}).get(v)
            if x:
                zc.append(x[0] / x[1]); zs.append(b / se)
        zc, zs = np.array(zc), np.array(zs)
        ident["vs_signif"][t2] = dict(signif_pairs=len(sg), found=len(zc), sign_concordant=float(np.mean(np.sign(zc) == np.sign(zs))) if len(zc) else None,
                                      z_pearson=float(np.corrcoef(zc, zs)[0, 1]) if len(zc) > 2 else None,
                                      median_absz_ratio_file_over_signif=float(np.median(np.abs(zc) / np.abs(zs))) if len(zc) else None,
                                      frac_absz_within_2pct=float(np.mean(np.abs(np.abs(zc) / np.abs(zs) - 1) < 0.02)) if len(zc) else None)
    tmp = CK / f"{t}.json.tmp"
    tmp.write_text(json.dumps(dict(rows=rows, ident=ident), indent=1), encoding="utf-8"); tmp.replace(ck)
    say("CHECKPOINT", t, len(rows), "pairs", dict(collections.Counter(r["call"] for r in rows)))
say("analysis done")
