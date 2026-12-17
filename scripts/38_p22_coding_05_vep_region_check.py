"""P2.2 step 5 - second reader for the VEP annotation: coordinate + allele input instead of rsID input.

Step 3/4 annotate by rsID (/vep/human/id).  Here every variant is re-submitted to /vep/human/region as
"chr start end ref/alt1/alt2 strand" built from the Ensembl GRCh38 mapping, and the two sets of transcript
consequences are compared (transcript, gene, variant_allele, consequence terms).  An rsID that resolved to the wrong
site, or a merged-ID mishap, would show up as a disagreement.
Writes results/phase2/p22_coding/vep_region_crosscheck.tsv (one row per variant) and logs the agreement.
"""
import glob
import importlib.util
import json
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("05_vep_region_check")

va = pd.read_csv(C.OUT / "variant_annotation.tsv", sep="\t", dtype=str, keep_default_na=False)
tc = pd.read_csv(C.OUT / "vep_transcript_consequences_all.tsv", sep="\t", dtype=str, keep_default_na=False)
v38 = {}
for f in glob.glob(str(C.DL / "variation38_*.json")):
    v38.update(json.load(open(f)))

inputs = {}
for r in va.itertuples():
    k = r.ens_primary_name
    maps = [m for m in v38[k]["mappings"] if m["coord_system"] == "chromosome" and m["seq_region_name"] in
            [str(i) for i in range(1, 23)] + ["X", "Y"]]
    assert len(maps) == 1, (r.variant, maps)
    m = maps[0]
    inputs[r.variant] = f"{m['seq_region_name']} {m['start']} {m['end']} {m['allele_string']} 1"
assert len(set(inputs.values())) == len(inputs), "two requested variants share one coordinate string"
inv = {v: k for k, v in inputs.items()}

region = {}
ids = sorted(inputs)
for ch in C.chunks(ids, 150):
    body = {"variants": [inputs[i] for i in ch]}
    body.update(C.VEP_PARAMS)
    res = C.rest(f"{C.REST38}/vep/human/region", body, tag="vepregion", log=log)
    for rec in res:
        region[inv[rec["input"]]] = rec
assert set(region) == set(ids), set(ids) - set(region)
log(f"region-VEP returned {len(region)}/{len(ids)} variants")


def keyset(trs):
    return {(t["transcript_id"], t["gene_id"], t["variant_allele"], ";".join(sorted(t["consequence_terms"]))) for t in trs}


id_sets = {}
for r in tc.itertuples():
    id_sets.setdefault(r.variant, set()).add((r.transcript_id, r.gene_id, r.variant_allele, ";".join(sorted(r.consequence_terms.split(";")))))
rows = []
for v in ids:
    a = id_sets.get(v, set())
    b = keyset(region[v].get("transcript_consequences", []))
    rows.append({"variant": v, "region_input": inputs[v], "n_tc_by_id": len(a), "n_tc_by_region": len(b),
                 "identical": a == b, "only_by_id": len(a - b), "only_by_region": len(b - a),
                 "most_severe_by_id": va.set_index("variant").loc[v, "ens_most_severe_vep"],
                 "most_severe_by_region": region[v]["most_severe_consequence"]})
X = pd.DataFrame(rows)
X.to_csv(C.OUT / "vep_region_crosscheck.tsv", sep="\t", index=False)
log(f"transcript-consequence sets identical for {int(X.identical.sum())}/{len(X)} variants; "
    f"most_severe identical for {int((X.most_severe_by_id == X.most_severe_by_region).sum())}/{len(X)}; "
    f"sum only_by_id={int(X.only_by_id.sum())}, only_by_region={int(X.only_by_region.sum())}")
bad = X[~X.identical]
for r in bad.head(15).itertuples():
    log(f"  DIFF {r.variant}: by_id={r.n_tc_by_id} by_region={r.n_tc_by_region} only_id={r.only_by_id} only_region={r.only_by_region}")
# the screening-relevant subset: PA / splice-canonical rows must agree exactly
PA = C.PA_TERMS | C.SPLICE_CANON
pa_id = {(v,) + k for v, s in id_sets.items() for k in s if set(k[3].split(";")) & PA}
pa_rg = {(v,) + k for v in ids for k in keyset(region[v].get("transcript_consequences", [])) if set(k[3].split(";")) & PA}
log(f"protein-altering / canonical-splice rows: by id={len(pa_id)}, by region={len(pa_rg)}, symmetric difference={len(pa_id ^ pa_rg)}")
assert len(pa_id ^ pa_rg) == 0, "screening-relevant consequences differ between the two readers"
log("done")
