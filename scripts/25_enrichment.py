# Item 1: matched-null enrichment of edQTL leads for kidney-GWAS association.
# Reviewer-critical "beyond generic QTL-density" test.
#  - Statistic: mean GWAS chi2 = (Effect/StdErr)^2 at edQTL lead variants.
#  - Null: MAF-matched random GWAS SNPs (1000 permutations) -> fold + empirical p.
#  - QTL-density control: split edQTL leads into editing-SPECIFIC (variant is NOT a
#    sig eQTL/sQTL for ANY gene in ANY of 9 tissues) vs SHARED; test the editing-specific
#    subset stays enriched above genome  => editing carries kidney signal beyond eQTLs.
import gzip, glob, os, numpy as np, pandas as pd
np.random.seed(42)  # deterministic (Math.random unavailable-style reproducibility)
ED = "results/edqtl_instruments_best_per_site.tsv"
GWAS = {"eGFR": "../../../CKM papers/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz",
        "BUN":  "data/gwas/BUN_EA_Wuttke2019.txt.gz"}
EQTL = glob.glob("data/eqtl_sqtl/GTEx_Analysis_v8_eQTL/*.gz")
SQTL = glob.glob("data/eqtl_sqtl/GTEx_Analysis_v8_sQTL/*.gz")

# --- edQTL leads (unique variant) ---
ed = pd.read_csv(ED, sep="\t", usecols=["rsid","variant_id","maf"]).drop_duplicates("variant_id")
ed = ed[ed.rsid.str.startswith("rs")]
targets = set(ed.variant_id)
print(f"edQTL lead variants (unique): {len(targets)}", flush=True)

# --- membership: which edQTL-lead variant_ids are a sig eQTL/sQTL for ANY gene/tissue ---
shared = set()
for f in EQTL + SQTL:
    with gzip.open(f, "rt") as fh:
        next(fh)
        for line in fh:
            v = line.split("\t", 1)[0]
            if v in targets:
                shared.add(v)
    print(f"  scanned {os.path.basename(f)}  shared so far={len(shared)}", flush=True)
ed["shared"] = ed.variant_id.isin(shared)
print(f"edQTL leads: shared(eQTL/sQTL)={ed.shared.sum()}  editing-specific={(~ed.shared).sum()}", flush=True)

def enrich(name, path):
    g = pd.read_csv(path, sep=r"\s+", usecols=["RSID","Freq1","Effect","StdErr"],
                    dtype={"RSID":str}, engine="c")
    g = g[(g.StdErr>0) & g.Effect.notna() & g.Freq1.notna()]
    g["chi2"] = (g.Effect / g.StdErr)**2
    g["maf"]  = np.minimum(g.Freq1, 1-g.Freq1)
    g["mbin"] = pd.cut(g.maf, bins=np.arange(0,0.51,0.05), labels=False, include_lowest=True)
    pool = {b: sub.chi2.values for b, sub in g.groupby("mbin")}
    gmap = g.set_index("RSID")[["chi2","mbin"]]
    def run(sub, label):
        j = sub.merge(gmap, left_on="rsid", right_index=True, how="inner")
        if len(j) < 30:
            print(f"  [{name}/{label}] n={len(j)} too few"); return
        obs = j.chi2.mean()
        # MAF-matched null (vectorized): per bin draw (1000 x count_b) from that bin's pool,
        # sum across variants, accumulate; null mean = total / n.
        bins = j.mbin.values.astype(int)
        n = len(j); NP = 1000
        tot = np.zeros(NP)
        vals, cnts = np.unique(bins, return_counts=True)
        for b, c in zip(vals, cnts):
            p_b = pool.get(b)
            if p_b is None or len(p_b)==0:  # empty bin -> resample from all
                p_b = np.concatenate([v for v in pool.values()])
            tot += np.random.choice(p_b, size=(NP, c)).sum(axis=1)
        null = tot / n
        p = (np.sum(null >= obs) + 1) / (NP + 1)
        fold = obs / null.mean()
        fsig = (j.chi2 > 23.9).mean()  # ~ P<1e-6
        print(f"  [{name}/{label:16s}] n={len(j):5d} meanchi2_obs={obs:6.3f} null={null.mean():5.3f} "
              f"fold={fold:4.2f} emp_p={p:.4f} frac(P<1e-6)={fsig:.3f}", flush=True)
        return dict(gwas=name,set=label,n=len(j),obs=round(obs,3),null=round(null.mean(),3),
                    fold=round(fold,2),emp_p=p,frac_sig=round(fsig,3))
    out=[]
    out.append(run(ed, "edQTL_all"))
    out.append(run(ed[~ed.shared], "edQTL_specific"))
    out.append(run(ed[ed.shared], "edQTL_shared"))
    return [o for o in out if o]

res=[]
for nm,pth in GWAS.items():
    print(f"\n=== {nm} ===", flush=True)
    res += enrich(nm, pth)
pd.DataFrame(res).to_csv("results/stageB/enrichment.tsv", sep="\t", index=False)
print("\nWROTE results/stageB/enrichment.tsv", flush=True)
