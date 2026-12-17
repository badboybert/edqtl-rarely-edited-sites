#!/usr/bin/env python
"""
40_p24_bridges_n_bun_concordance.py  (P2.4 fix round 1: BUN at the eGFR lead, beside the BUN coloc posterior)

Verifier defect (bridge_bun, minor): the edQTL-BUN coloc label 'screened-negative' conflated a powered negative with
an uninformative one, and the single-variant BUN concordance test that Findings_Ledger section 14 calls
'BUN-validated' (ALDOA) was not reported or reconciled with the coloc result. This script reports, per core locus,
BUN at the eGFR lead (the registry's 'BUN test variant', registry/core_bridges.tsv), allele-aligned:
  join eGFR and BUN regional rows (extract_v2, server-size-verified) on RSID + Pos_b37 (GRCh37, build_check.tsv) +
  identical allele set; BUN effect re-expressed for the eGFR effect allele; z_BUN = sign(Effect)*Phi^-1(1-P/2)
  (BUN Effect/StdErr are rounded, gwas_precision_check.tsv) and also Effect/StdErr; concordant = eGFR-lowering allele
  raises BUN; one-sided P in the concordant direction. Compared with results/stageB/BUN_dumbbell_sourcedata.tsv
  (the source of the Ledger's section 14 values).
Output: results/phase2/p24_bridges/bun_at_egfr_lead.tsv
Run: python -I scripts/40_p24_bridges_n_bun_concordance.py
"""
import os
import numpy as np, pandas as pd
from scipy.stats import norm

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges"); EX = os.path.join(P24, "extract_v2")
SB = pd.read_csv(os.path.join(P24, "source_bridge.tsv"), sep="\t")
CB = pd.read_csv(os.path.join(ROOT, "registry", "core_bridges.tsv"), sep="\t")
DB = pd.read_csv(os.path.join(ROOT, "results", "stageB", "BUN_dumbbell_sourcedata.tsv"), sep="\t").set_index("gene")
BUN = pd.read_csv(os.path.join(P24, "bun_coloc.tsv"), sep="\t")
G = {}
for nm in ("eGFR", "BUN"):
    d = pd.read_csv(os.path.join(EX, f"gwas_{nm}_region.tsv"), sep="\t", dtype={"Chr": str})
    d["Allele1"] = d.Allele1.str.upper(); d["Allele2"] = d.Allele2.str.upper()
    G[nm] = d
rows = []
for _, r in SB[SB.outcome == "eGFR"].iterrows():
    gene = r.gene; lead = r.egfr_lead.split(";")[0]
    tv = CB[(CB.gene == gene) & (CB.role == "BUN test variant")].rsid.iloc[0]
    e = G["eGFR"][G["eGFR"].RSID == lead]; b = G["BUN"][G["BUN"].RSID == lead]
    assert len(e) == 1 and len(b) == 1, (gene, len(e), len(b))
    e = e.iloc[0]; b = b.iloc[0]
    assert e.Chr == b.Chr and int(e.Pos_b37) == int(b.Pos_b37), "position mismatch between eGFR and BUN rows"
    assert {e.Allele1, e.Allele2} == {b.Allele1, b.Allele2}, "allele sets differ"
    flip = b.Allele1 != e.Allele1
    beta_b = -b.Effect if flip else b.Effect
    zb_p = np.sign(beta_b) * norm.isf(b["P-value"] / 2)
    zb_bs = beta_b / b.StdErr
    ze = e.Effect / e.StdErr
    conc = bool(np.sign(beta_b) == -np.sign(ze))
    p1 = norm.sf(abs(zb_p)) if conc else 1 - norm.sf(abs(zb_p))
    bp = BUN[(BUN.record_key == r.record_key) & (BUN.analysis == "edQTL_vs_BUN") & BUN.input.str.startswith("primary")].iloc[0]
    d0 = DB.loc[gene] if gene in DB.index else None
    rows.append(dict(record_key=r.record_key, gene=gene, egfr_lead=lead, registry_BUN_test_variant=tv, lead_equals_registry_test_variant=(lead == tv),
                     chr=e.Chr, pos_b37=int(e.Pos_b37), effect_allele_eGFR=e.Allele1, other_allele=e.Allele2,
                     eGFR_beta=e.Effect, eGFR_se=e.StdErr, eGFR_p=e["P-value"], eGFR_z=ze,
                     BUN_beta_aligned=beta_b, BUN_se=b.StdErr, BUN_p_two_sided=b["P-value"], BUN_z_from_P=zb_p, BUN_z_beta_over_se=zb_bs,
                     BUN_n=b.n_total_sum, concordant_kidney_direction=conc, BUN_p_one_sided_concordant=p1,
                     BUN_window_lead=bp.lead2, BUN_window_lead_absz=bp.lead2_absz,
                     edQTL_BUN_coloc_H1_1e5=bp.H1_1e5, edQTL_BUN_coloc_H3_1e5=bp.H3_1e5, edQTL_BUN_coloc_H4_1e5=bp.H4_1e5,
                     dumbbell_BUN_p=(d0.BUN_p if d0 is not None else np.nan), dumbbell_rsid=(d0.rsid if d0 is not None else ""),
                     dumbbell_concordant=(d0.kidney_concordant if d0 is not None else ""),
                     dumbbell_matches=(d0 is not None and d0.rsid == lead and np.isclose(d0.BUN_p, b["P-value"], rtol=1e-3)),
                     note=("single-variant concordance test at the eGFR lead (Wuttke-style), not a colocalization: it asks whether the "
                           "eGFR-lowering allele raises BUN, not whether BUN and the edQTL share a causal variant")))
O = pd.DataFrame(rows)
O.to_csv(os.path.join(P24, "bun_at_egfr_lead.tsv"), sep="\t", index=False)
print(O[["gene", "egfr_lead", "eGFR_z", "BUN_z_from_P", "BUN_p_two_sided", "BUN_p_one_sided_concordant", "concordant_kidney_direction",
         "BUN_n", "dumbbell_BUN_p", "dumbbell_matches", "edQTL_BUN_coloc_H1_1e5", "edQTL_BUN_coloc_H4_1e5"]].to_string())
