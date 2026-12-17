#!/usr/bin/env python
"""
14_coding_screen.py — coding-variant confound screen over the strict-specific shortlist.
For each candidate's lead cis-edQTL variant, take LD proxies (r2>=0.8, 1000G EUR, from plink)
and VEP them (Ensembl REST). A candidate is CODING-CONFOUNDED if a proxy is a protein-altering
variant (missense/stop/frameshift/inframe/start-lost) — the disease coloc could act via protein,
not editing. Otherwise the editing-specific signal survives the coding screen.
"""
import os, glob, json, time, urllib.request, pandas as pd, warnings
warnings.simplefilter("ignore")
ROOT=os.path.join(os.path.dirname(__file__),".."); OUT=os.path.join(ROOT,"results"); LD=os.path.join(OUT,"stageB","ld")
short=pd.read_csv(os.path.join(OUT,"stageB","strict_specific_shortlist.tsv"),sep="\t")

# lead -> proxies (rsid, r2)
def proxies(lead):
    f=os.path.join(LD,f"{lead}.ld")
    if not os.path.exists(f): return {}
    d=pd.read_csv(f,delim_whitespace=True)
    d=d[d["SNP_B"].astype(str).str.startswith("rs")]
    return dict(zip(d["SNP_B"],d["R2"]))
lead_prox={r:proxies(r) for r in short["rsid"].dropna().unique()}
allids=sorted({p for pm in lead_prox.values() for p in pm} | set(short["rsid"].dropna()))
print("proxies to VEP:",len(allids))

# VEP via Ensembl REST (batch)
CODING={"missense_variant","stop_gained","stop_lost","start_lost","frameshift_variant",
        "inframe_insertion","inframe_deletion","protein_altering_variant","coding_sequence_variant"}
def vep(ids):
    out={}
    for i in range(0,len(ids),180):
        chunk=ids[i:i+180]
        req=urllib.request.Request("https://rest.ensembl.org/vep/human/id",
            data=json.dumps({"ids":chunk}).encode(),
            headers={"Content-Type":"application/json","Accept":"application/json"})
        try:
            js=json.load(urllib.request.urlopen(req,timeout=60))
        except Exception as e:
            print("VEP err",e); time.sleep(2); continue
        for rec in js:
            rid=rec.get("id"); msc=rec.get("most_severe_consequence","")
            genes=set()
            for tc in rec.get("transcript_consequences",[]):
                if set(tc.get("consequence_terms",[]))&CODING:
                    genes.add(tc.get("gene_symbol","?"))
            out[rid]={"most_severe":msc,"coding":len(genes)>0,"coding_genes":sorted(genes)}
        time.sleep(0.4)
    return out
ann=vep(allids)

rows=[]
for _,r in short.iterrows():
    lead=r["rsid"]; pm=lead_prox.get(lead,{})
    # include the lead itself
    cand_ids={lead:1.0, **pm}
    coding_hits=[(pid,round(cand_ids[pid],2),ann.get(pid,{}).get("coding_genes",[]),ann.get(pid,{}).get("most_severe",""))
                 for pid in cand_ids if ann.get(pid,{}).get("coding")]
    in_host=[c for c in coding_hits if r["gene"] in c[2]]
    rows.append({"outcome":r["outcome"],"gene":r["gene"],"tissue":r["tissue"],"tier":r["tier"],
        "PP.H4":r["PP.H4"],"lead":lead,"n_proxies":len(pm),
        "coding_confounded_anyGene": len(coding_hits)>0,
        "coding_confounded_hostGene": len(in_host)>0,
        "coding_proxies": "; ".join(f"{c[0]}(r2={c[1]},{'/'.join(c[2])},{c[3]})" for c in coding_hits[:5])})
res=pd.DataFrame(rows)
res.to_csv(os.path.join(OUT,"stageB","coding_screen.tsv"),sep="\t",index=False)
pd.set_option("display.width",200,"display.max_colwidth",60)
print("\n=== coding-variant screen over strict-specific shortlist ===")
print(res[["outcome","gene","tier","PP.H4","n_proxies","coding_confounded_hostGene","coding_confounded_anyGene","coding_proxies"]].to_string(index=False))
clean=res[~res["coding_confounded_anyGene"]]
print(f"\nSURVIVES coding screen (no protein-altering proxy in ANY gene): {len(clean)}/{len(res)}")
print("  clean candidates:", ", ".join(f"{r.gene}({r.outcome})" for r in clean.itertuples()))
print("WROTE results/stageB/coding_screen.tsv")
