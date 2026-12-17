#!/usr/bin/env python
"""Integrity audit of ALL 49 extracted per-tissue edsite files against the authoritative
phenotype matrices (freshly downloaded). An edQTL edsite is derived FROM the phenotype input,
so edsite site-count must be <= phenotype site-count and overlap (+/-1) must be high.
SUSPECT = edsite_count > phenotype_count OR overlap < 90% (mislabeled/corrupt file)."""
import tarfile, gzip, os, json
TAR="data/edqtl/phenotype_matrices.tar"; EDDIR="data/edqtl/extracted"
def edset(path):
    S=set()
    with gzip.open(path,"rt") as fh:
        next(fh)
        for ln in fh: S.add(ln.split("\t",1)[0])
    return S
def near(s,S):
    c,p=s.rsplit("_",1); p=int(p); return any(f"{c}_{p+o}" in S for o in (0,-1,1))
rows=[]
with tarfile.open(TAR) as t:
    for m in t.getmembers():
        if not m.name.endswith(".txt.gz"): continue
        tis=m.name.split("/")[-1].split(".")[0]
        # phenotype set
        ph=set()
        with gzip.open(t.extractfile(m),"rt") as fh:
            nsamp=len(fh.readline().rstrip("\n").split("\t"))-1
            for ln in fh: ph.add(ln.split("\t",1)[0])
        edp=os.path.join(EDDIR,f"{tis}.edsite.txt.gz")
        if not os.path.exists(edp): rows.append((tis,len(ph),nsamp,None,None,"NO_EDSITE")); continue
        ed=edset(edp)
        samp=list(ed)[:2000]; ov=sum(near(s,ph) for s in samp)/max(1,len(samp))
        flag="OK" if (len(ed)<=len(ph)*1.02 and ov>=0.90) else "SUSPECT"
        rows.append((tis,len(ph),nsamp,len(ed),round(ov,2),flag))
rows.sort(key=lambda r:(r[-1]!="SUSPECT", r[0]))
print(f"{'tissue':30s} {'pheno_sites':>11s} {'n_samp':>6s} {'edsite':>7s} {'overlap':>7s}  flag")
susp=[]
for tis,nph,ns,ned,ov,fl in rows:
    print(f"{tis:30s} {nph:>11d} {ns:>6d} {str(ned):>7s} {str(ov):>7s}  {fl}")
    if fl=="SUSPECT": susp.append(tis)
print(f"\nSUSPECT tissues ({len(susp)}): {susp}")
json.dump({"suspect":susp,"rows":[list(r) for r in rows]}, open("results/edsite_integrity.json","w"), indent=1)
print("WROTE results/edsite_integrity.json")
