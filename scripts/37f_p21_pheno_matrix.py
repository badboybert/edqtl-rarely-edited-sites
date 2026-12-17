#!/usr/bin/env python
"""
37f_p21_pheno_matrix.py — corrected comparison of the public allpairs site set with GTEx's published
edQTL phenotype matrices (*.20cov.60samps.txt.gz in GTEx_Analysis_v8_edQTL_phenotype_matrices.tar).

Why: an earlier 37b revision matched matrix site IDs to .edsite IDs by exact string. Independent
verification (results/phase2/p21/verify_sonnet/pheno_check*_output.txt) showed the matrix IDs are
offset by one base from the .edsite/allpairs IDs. Here the offset is DERIVED per tissue (the shift in
-2..+2 that maximises overlap with the .edsite), asserted to be unambiguous, and then applied.

Also strips the invalid exact-string fields that earlier 37b revisions wrote ("pheno60" in
<T>_integrity.json; column in_pheno_20cov60samps in <T>_hitsite_status.tsv and
<T>_edsite_coverage.tsv.gz), logging every file it rewrites.
Output: results/phase2/p21/p21_pheno_matrix.tsv
"""
import os, json, gzip, tarfile, csv

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
P21 = os.path.join(ROOT, "results", "phase2", "p21")
TAR = os.path.join(ROOT, "data", "edqtl",
                   "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")
T11 = ["Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Coronary",
       "Artery-Tibial", "Heart-Atrial-Appendage", "Heart-Left-Ventricle", "Kidney-Cortex", "Liver",
       "Pancreas", "Whole-Blood"]
BAD = "in_pheno_20cov60samps"

def strip_tsv(fp, opener):
    with opener(fp, "rt", newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    if BAD not in rows[0]:
        return False
    i = rows[0].index(BAD)
    tmp = fp + ".tmp"
    with opener(tmp, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        for r in rows:
            w.writerow(r[:i] + r[i + 1:])
    os.replace(tmp, fp)
    return True

out = []
for t in T11:
    jf = os.path.join(P21, f"{t}_integrity.json")
    assert os.path.exists(jf), f"scan missing: {t}"
    j = json.load(open(jf))
    if "pheno60" in j:
        del j["pheno60"]
        json.dump(j, open(jf + ".tmp", "w"), indent=1); os.replace(jf + ".tmp", jf)
        print(f"stripped pheno60 from {t}_integrity.json")
    if strip_tsv(os.path.join(P21, f"{t}_hitsite_status.tsv"), open):
        print(f"stripped {BAD} from {t}_hitsite_status.tsv")
    if strip_tsv(os.path.join(P21, f"{t}_edsite_coverage.tsv.gz"), gzip.open):
        print(f"stripped {BAD} from {t}_edsite_coverage.tsv.gz")

    ed, allp = set(), set()
    with gzip.open(os.path.join(P21, f"{t}_edsite_coverage.tsv.gz"), "rt") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            ed.add(d["editing_site"])
            if d["in_allpairs"] == "1":
                allp.add(d["editing_site"])
    assert len(allp) == j["sites_in_allpairs"], "allpairs set from coverage file != scan count"
    hits = {}
    with open(os.path.join(P21, f"{t}_hitsite_status.tsv")) as f:
        for d in csv.DictReader(f, delimiter="\t"):
            hits[d["editing_site"]] = d["allpairs_status"] == "present"
    raw = []
    with tarfile.open(TAR) as tf:
        with gzip.open(tf.extractfile(f"{t}.20cov.60samps.txt.gz"), "rt") as f:
            nsamp = len(f.readline().rstrip("\n").split("\t")) - 1
            for l in f:
                c, p = l.split("\t", 1)[0].rsplit("_", 1)
                raw.append((c, int(p)))
    ov = {k: len(ed & {f"{c}_{p + k}" for c, p in raw}) for k in (-2, -1, 0, 1, 2)}
    best = max(ov, key=ov.get)
    second = sorted(ov.values())[-2]
    assert best == 1 and ov[best] >= 3 * second, f"{t}: offset not unambiguous {ov}"
    ph = {f"{c}_{p + best}" for c, p in raw}
    assert len(ph) == len(raw), "duplicate matrix IDs after shift"
    out.append(dict(
        tissue=t, matrix_samples=nsamp, matrix_sites=len(ph), derived_offset=best,
        overlap_by_offset=";".join(f"{k}:{v}" for k, v in sorted(ov.items())),
        edsite_sites=len(ed), edsite_in_matrix=len(ed & ph), edsite_not_in_matrix=len(ed - ph),
        matrix_not_in_edsite=len(ph - ed),
        allpairs_sites=len(allp), allpairs_in_matrix=len(allp & ph), allpairs_not_in_matrix=len(allp - ph),
        matrix_sites_in_allpairs_frac=f"{len(allp & ph) / len(ph):.3f}",
        hits_present_in_matrix=sum(1 for s, p in hits.items() if p and s in ph),
        hits_present=sum(1 for p in hits.values() if p),
        hits_missing_in_matrix=sum(1 for s, p in hits.items() if not p and s in ph),
        hits_missing=sum(1 for p in hits.values() if not p)))
    print(out[-1])
with open(os.path.join(P21, "p21_pheno_matrix.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(out)
print("WROTE results/phase2/p21/p21_pheno_matrix.tsv")
