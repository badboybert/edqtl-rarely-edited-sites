#!/usr/bin/env python
"""Open kidney-tissue anchoring via eQTL Catalogue GTEx Kidney-Cortex (QTD000261, full summary stats).
 (1) cisNAT test IN KIDNEY: is the DNASE1 editing-lead variant (chr16_3678516) a TRAP1 (antisense) eQTL in kidney?
 (2) are CELA2B/ALDOA/RABGEF1/DNASE1 kidney eGenes (any sig cis-eQTL for the host gene in kidney)?
"""
import urllib.request, json, time
DS="QTD000261"  # GTEx Kidney-Cortex, gene expression
API="https://www.ebi.ac.uk/eqtl/api/v2/datasets/%s/associations"%DS
genes={"CELA2B":"ENSG00000215704","ALDOA":"ENSG00000149925","DNASE1":"ENSG00000213918",
       "RABGEF1":"ENSG00000154710","TRAP1":"ENSG00000126602"}
# Phase 2b S2 (2026-10-15): RABGEF1 was ENSG00000284461, the GENCODE v26 duplicate 'RABGEF1' record (no GTEx rows),
# picked by a symbol -> first-gene_id lookup; ENSG00000154710 is the canonical RABGEF1 gene. NOT re-run in S2 (prints
# only; live eQTL Catalogue API; superseded by P2.3 results/phase2/p23_kidney). Note: under host v3 the editing site
# chr7_66740097 is hosted by the antisense lncRNA RP11-792A8.4 (ENSG00000272831), not RABGEF1.
EDIT_LEAD="chr16_3678516"  # DNASE1 edit-lead / rs4786429 (b38)
def fetch(params):
    u=API+"?"+ "&".join(f"{k}={v}" for k,v in params.items())
    for _ in range(3):
        try: return json.load(urllib.request.urlopen(u,timeout=45))
        except Exception as e:
            last=e; time.sleep(2)
    print("  ERR",u,last); return []
print("=== (2) host-gene kidney eGene test (min cis-eQTL p per gene in kidney) ===")
for g,ens in genes.items():
    rows=fetch({"molecular_trait_id":ens,"size":"1000"})
    if not rows: print(f"  {g:8s} ({ens}): no rows returned (not tested/expressed in kidney?)"); continue
    ps=[(r.get("pvalue"),r.get("position"),r.get("variant")) for r in rows if r.get("pvalue") is not None]
    if not ps: print(f"  {g:8s}: rows but no pvalues"); continue
    mn=min(ps)
    print(f"  {g:8s} ({ens}): {len(rows)} cis assoc; min eQTL p={mn[0]:.2e} at pos {mn[1]} ({mn[2]}); sig(<1e-4)={'YES' if mn[0]<1e-4 else 'no'}")
    time.sleep(0.4)
print("\n=== (1) cisNAT-in-kidney: TRAP1 eQTL at the DNASE1 edit-lead variant chr16_3678516 ===")
rows=fetch({"molecular_trait_id":genes["TRAP1"],"size":"1000"})
hit=[r for r in rows if EDIT_LEAD in str(r.get("variant","")) or str(r.get("position"))=="3678516"]
if hit:
    for r in hit[:3]:
        print(f"  TRAP1 @ {r.get('variant')} pos {r.get('position')}: eQTL p={r.get('pvalue'):.2e} beta={r.get('beta')}")
else:
    near=sorted([(abs((r.get('position') or 0)-3678516), r) for r in rows if r.get('position')])[:3]
    print(f"  edit-lead chr16_3678516 not in returned TRAP1 cis-set; nearest TRAP1 assoc:")
    for d,r in near: print(f"    pos {r.get('position')} (|d|={d}) p={r.get('pvalue'):.2e} {r.get('variant')}")
