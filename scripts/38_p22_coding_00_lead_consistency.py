"""P2.2 step 0 - do the two GTEx files that define 'the edQTL lead' agree for the in-scope sites?

For every in-scope (editing_site, tissue): take the official lead from data/edqtl/extracted/<Tissue>.edsite.txt.gz
(pval_nominal, slope, slope_se, maf for the lead variant) and compare with the SAME rsID in the coloc-input rows
results/stageB/edqtl_cis_<Tissue>.tsv (streamed from GTEx all_associations). Also report the minimum-p variant in the
coloc input and the rank of the official lead there.
Join: exact (editing_site, rsID) in both files; one row each asserted.
Writes results/phase2/p22_coding/official_vs_coloc_input_lead.tsv
"""
import gzip
import importlib.util
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("00_lead_consistency")

recs = pd.read_csv(C.OUT / "records_in_scope.tsv", sep="\t", dtype=str, keep_default_na=False)
SB = C.ROOT / "results" / "stageB"
out = []
pairs = sorted(set(zip(recs.editing_site, recs.tissue)))
for site, tissue in pairs:
    with gzip.open(C.EDSITE / f"{tissue}.edsite.txt.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        row = None
        for ln in fh:
            if ln.startswith(site + "\t"):
                assert row is None, f"site {site} appears twice in {tissue}.edsite"
                row = dict(zip(hdr, ln.rstrip("\n").split("\t")))
    assert row is not None
    rs = row["rs_id_dbSNP151_GRCh38p7"]
    sub = []
    for ch in pd.read_csv(SB / f"edqtl_cis_{tissue}.tsv", sep="\t", chunksize=2_000_000,
                          dtype={"editing_site": str, "rsid": str}):
        sub.append(ch[ch.editing_site == site])
    sub = pd.concat(sub)
    assert not sub.duplicated("rsid").any(), "duplicate rsid within a site in the coloc input"
    sub = sub.sort_values(["pval", "rsid"]).reset_index(drop=True)
    x = sub[sub.rsid == rs]
    assert len(x) <= 1
    out.append({
        "editing_site": site, "tissue": tissue, "official_lead_rsid": rs, "official_variant_id": row["variant_id"],
        "official_pval_nominal": float(row["pval_nominal"]), "official_slope": float(row["slope"]),
        "official_slope_se": float(row["slope_se"]), "official_maf": float(row["maf"]),
        "official_lead_in_coloc_input": len(x) == 1,
        "coloc_input_pval_same_variant": float(x.pval.iloc[0]) if len(x) else float("nan"),
        "coloc_input_slope_same_variant": float(x.slope.iloc[0]) if len(x) else float("nan"),
        "coloc_input_slope_se_same_variant": float(x.slope_se.iloc[0]) if len(x) else float("nan"),
        "coloc_input_rank_of_official_lead": int(x.index[0] + 1) if len(x) else -1,
        "coloc_input_n_variants": len(sub),
        "coloc_input_min_p_rsid": sub.rsid.iloc[0], "coloc_input_min_p": float(sub.pval.iloc[0]),
        "coloc_input_min_p_ties": int((sub.pval == sub.pval.iloc[0]).sum()),
    })
    o = out[-1]
    log(f"{site}|{tissue}: official lead {rs} p={o['official_pval_nominal']:.3g} slope={o['official_slope']:.3f} se={o['official_slope_se']:.3f}; "
        f"same variant in coloc input p={o['coloc_input_pval_same_variant']:.3g} slope={o['coloc_input_slope_same_variant']:.3f} "
        f"se={o['coloc_input_slope_se_same_variant']:.3f} (rank {o['coloc_input_rank_of_official_lead']} of {o['coloc_input_n_variants']}); "
        f"coloc-input min-p {o['coloc_input_min_p_rsid']} p={o['coloc_input_min_p']:.3g}")
R = pd.DataFrame(out)
R.to_csv(C.OUT / "official_vs_coloc_input_lead.tsv", sep="\t", index=False)
log(f"wrote {len(R)} rows")
