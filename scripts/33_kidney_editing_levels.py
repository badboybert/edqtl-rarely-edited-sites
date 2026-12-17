#!/usr/bin/env python
"""Exact editing levels for the 4 core sites across ALL GTEx tissues, from the phenotype matrices
(*.20cov.60samps.txt.gz inside phenotype_matrices.tar). Answers: what is each core site's editing
level in Kidney-Cortex vs the tissue where it is quantified? Builds the tissue-of-action table.
NOTE: matrix only contains sites with >=20 reads in >=60 samples/tissue -> a site ABSENT in a
tissue = below GTEx's quantification threshold there (not necessarily zero editing).
"""
import tarfile, gzip, io, sys, statistics
TAR="data/edqtl/phenotype_matrices.tar"
# core edsite coords; phenotype matrix uses a +/-1 convention offset (strand-dependent) -> match within +/-1
CORE={"CELA2B":("chr1",15490612),"ALDOA":("chr16",30068553),"DNASE1":("chr16",3678761),"RABGEF1":("chr7",66740097)}
# map each candidate phenotype ID (pos, pos-1, pos+1) -> gene
IDMAP={}
for g,(c,p) in CORE.items():
    for off in (0,-1,1): IDMAP[f"{c}_{p+off}"]=g
res={g:{} for g in CORE}   # gene -> {tissue: (mean,n,matched_id)}
scale_probe=[]
with tarfile.open(TAR) as tar:
    members=[m for m in tar.getmembers() if m.name.endswith(".txt.gz")]
    print(f"[{len(members)} tissue phenotype files]",flush=True)
    for m in members:
        tiss=m.name.split("/")[-1].split(".")[0]
        f=tar.extractfile(m)
        with gzip.open(f,"rt") as fh:
            header=fh.readline()  # site + sample IDs
            for ln in fh:
                sid=ln.split("\t",1)[0]
                g=IDMAP.get(sid)
                if g:
                    vals=[]
                    for x in ln.rstrip("\n").split("\t")[1:]:
                        try:
                            v=float(x)
                            if v==v: vals.append(v)  # drop NaN
                        except: pass
                    if vals:
                        # keep the closest-to-exact match if two candidate ids appear in one tissue
                        if tiss not in res[g] or sid.endswith(str(CORE[g][1])):
                            res[g][tiss]=(statistics.mean(vals),len(vals),sid)
                        if len(scale_probe)<200: scale_probe+= vals[:5]
    # value-scale detection: raw ratio in [0,1] vs normalized ~N(0,1)
    mn,mx=min(scale_probe),max(scale_probe)
    print(f"VALUE SCALE probe: min={mn:.3f} max={mx:.3f} -> {'RAW editing ratio [0,1] (=% editable)' if 0<=mn and mx<=1.5 else 'likely INVERSE-NORMALIZED (not a raw %) -- report as relative level'}",flush=True)

print("\n=== core sites: editing level per tissue (Kidney-Cortex flagged; editing ratio 0-1) ===")
for g,(c,p) in CORE.items():
    d=res[g]
    kc=d.get("Kidney-Cortex")
    top=sorted(d.items(),key=lambda x:-x[1][0])[:3]
    print(f"\n{g} (edsite {c}_{p}): quantified in {len(d)}/49 tissues")
    print(f"   Kidney-Cortex: {'mean=%.4f (n=%d, id=%s)'%kc if kc else 'ABSENT (site below >=20 reads in >=60 kidney samples -> not quantifiable in kidney)'}")
    print(f"   top tissues by editing: "+", ".join(f"{t}={v[0]:.4f}(n={v[1]})" for t,v in top))
import csv
with open("results/stageB/kidney_editing_levels.tsv","w",newline="") as o:
    w=csv.writer(o,delimiter="\t"); w.writerow(["gene","edsite_pos","tissue","mean_editing","n_samples","matched_id","is_kidney"])
    for g,(c,p) in CORE.items():
        for t,(mnv,n,mid) in sorted(res[g].items(),key=lambda x:-x[1][0]):
            w.writerow([g,f"{c}_{p}",t,round(mnv,4),n,mid,t=="Kidney-Cortex"])
print("\nWROTE results/stageB/kidney_editing_levels.tsv")
