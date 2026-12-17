#!/usr/bin/env python
"""P2.6 step 12 (fix round 1): STRAND CENSUS of every GTEx v8 edQTL-tested editing site in the DNASE1/TRAP1 locus.

Question: if the chr16_3678761 cluster were edited inside a DNASE1(+) x TRAP1(-) sense-antisense duplex (cisNAT),
ADAR could edit adenosines on BOTH strands of the duplex. With unstranded GTEx RNA-seq the strand of an A-to-I site is
still fixed by the reference base: ref A => plus-strand RNA edited (DNASE1 orientation); ref T => minus-strand RNA
edited (TRAP1 orientation); ref C/G => not A-to-I compatible (coordinate problem).
Region: chr16:3,600,001-3,730,000 (GRCh38; contains every DNASE1 and TRAP1 transcript).
Inputs
  * every data/edqtl/extracted/<Tissue>.edsite.txt.gz (49 tissues): sites tested; qval per tissue
  * reference sequence of the region: UCSC hg38 API and Ensembl REST (both fetched; must agree at every site)
  * UCSC hg38 rmsk for the region (repeat element containing each site)
  * results/phase2/p26_dnase1/geometry_gene_transcripts.tsv (script 04): all DNASE1/TRAP1 transcripts per source
Zones (per annotation source): a site is "DNASE1 only" / "TRAP1 only" / "both" / "neither" by which genes have a
transcript whose span covers it; "both" is also recomputed without ENST00000575479 (the one 5'-incomplete DNASE1
transcript that reaches the TRAP1 intron).
Cached API responses: data/phase2_downloads/p26_rest_strand_census/ (MANIFEST.tsv: url, bytes, Content-Length, sha256).
Outputs (results/phase2/p26_dnase1/): strand_census_sites.tsv (one row per site), strand_census_summary.tsv
Run: python -I scripts/42_p26_dnase1_12_strand_census.py
"""
import gzip, hashlib, json, os, time, urllib.request
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
EX = os.path.join(ROOT, "data", "edqtl", "extracted")
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p26_rest_strand_census")
os.makedirs(CACHE, exist_ok=True)
LO, HI, SITE = 3600001, 3730000, 3678761
MINOR_TX = "ENST00000575479"


def get(url, name):
    path = os.path.join(CACHE, name + ".json")
    man = os.path.join(CACHE, "MANIFEST.tsv")
    if os.path.exists(path):
        data = open(path, "rb").read()
        rec = pd.read_csv(man, sep="\t", dtype=str).set_index("name").loc[name]
        assert hashlib.sha256(data).hexdigest() == rec["sha256"], f"cache sha256 mismatch {name}"
        return json.loads(data)
    for i in range(5):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=300) as r:
                data = r.read(); clen = r.headers.get("Content-Length")
            if clen is not None and int(clen) != len(data):
                raise IOError(f"short read {len(data)}/{clen}")
            obj = json.loads(data)
            open(path, "wb").write(data)
            new = not os.path.exists(man)
            with open(man, "a") as fh:
                if new:
                    fh.write("name\turl\tbytes\tcontent_length\tsha256\tfetched_utc\n")
                fh.write(f"{name}\t{url}\t{len(data)}\t{clen}\t{hashlib.sha256(data).hexdigest()}\t{time.strftime('%FT%TZ', time.gmtime())}\n")
            return obj
        except Exception as e:  # noqa
            print("retry", url, e); time.sleep(5 * (i + 1))
    raise RuntimeError(url)


# ---------------- sites tested in any GTEx tissue ----------------
tested = {}
files = sorted(f for f in os.listdir(EX) if f.endswith(".edsite.txt.gz"))
assert len(files) == 49, len(files)
for f in files:
    t = f.replace(".edsite.txt.gz", "")
    with gzip.open(os.path.join(EX, f), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        iq = hdr.index("qval")
        for ln in fh:
            if not ln.startswith("chr16_"):
                continue
            x = ln.rstrip("\n").split("\t")
            pos = int(x[0].split("_")[1])
            if LO <= pos <= HI:
                d = tested.setdefault(pos, dict(n_tissues_tested=0, n_tissues_q05=0, tissues_q05=[], tissues_tested=[]))
                d["n_tissues_tested"] += 1; d["tissues_tested"].append(t)
                if float(x[iq]) < 0.05:
                    d["n_tissues_q05"] += 1; d["tissues_q05"].append(t)
print(f"edsite files read: {len(files)}; distinct sites in region: {len(tested)}")

# ---------------- reference bases (two sources) ----------------
u = get(f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr16;start={LO - 1};end={HI}",
        f"ucsc_seq_{LO}_{HI}")["dna"].upper()
e = get(f"https://rest.ensembl.org/sequence/region/human/16:{LO}..{HI}:1?content-type=application/json",
        f"ensembl_seq_{LO}_{HI}")["seq"].upper()
assert len(u) == len(e) == HI - LO + 1, (len(u), len(e))
rm = get(f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom=chr16;start={LO - 1};end={HI}",
         f"ucsc_rmsk_{LO}_{HI}")
reps = [(x["genoStart"] + 1, x["genoEnd"], x["repName"], x["repClass"], x["strand"]) for x in rm.get("rmsk", [])]
assert reps, "no rmsk rows"

# ---------------- annotation ----------------
GT = pd.read_csv(os.path.join(O, "geometry_gene_transcripts.tsv"), sep="\t")
SRC = {"ens": [s for s in GT["source"].unique() if s.startswith("Ensembl")][0], "v26": "GENCODE v26 comprehensive",
       "refseq": "RefSeq curated (UCSC hg38 ncbiRefSeqCurated)"}


def spans(src, drop_minor=False):
    g = GT[GT["source"] == src]
    if drop_minor:
        g = g[~g["transcript_id"].str.startswith(MINOR_TX)]
    return {nm: list(zip(h["tx_start"], h["tx_end"], h["exons"])) for nm, h in g.groupby("gene")}


def zone(pos, sp):
    inD = any(a <= pos <= b for a, b, _ in sp.get("DNASE1", []))
    inT = any(a <= pos <= b for a, b, _ in sp.get("TRAP1", []))
    return {(True, True): "both", (True, False): "DNASE1 only", (False, True): "TRAP1 only", (False, False): "neither"}[(inD, inT)]


def exonic(pos, sp, nm):
    return any(int(a) <= pos <= int(b) for _, _, ex in sp.get(nm, []) for a, b in (iv.split("-") for iv in ex.split(";")))


SP = {k: spans(v) for k, v in SRC.items()}
SP["ens_noMinor"] = spans(SRC["ens"], drop_minor=True)
SP["v26_noMinor"] = spans(SRC["v26"], drop_minor=True)
rows = []
for pos in sorted(tested):
    bu, be = u[pos - LO], e[pos - LO]
    strand = {"A": "+", "T": "-"}.get(bu, "not A/T")
    hit = [r for r in reps if r[0] <= pos <= r[1]]
    d = tested[pos]
    rows.append(dict(editing_site=f"chr16_{pos}", pos=pos, dist_to_target=pos - SITE, ref_ucsc=bu, ref_ensembl=be,
                     ref_agree=bu == be, edited_strand=strand,
                     edited_orientation={"+": "DNASE1-sense (plus)", "-": "TRAP1-sense (minus)"}.get(strand, "n/a"),
                     zone_ensembl=zone(pos, SP["ens"]), zone_ensembl_without_ENST00000575479=zone(pos, SP["ens_noMinor"]),
                     zone_gencode_v26=zone(pos, SP["v26"]), zone_gencode_v26_without_ENST00000575479=zone(pos, SP["v26_noMinor"]),
                     zone_refseq=zone(pos, SP["refseq"]),
                     exonic_DNASE1_any_tx_ensembl=exonic(pos, SP["ens"], "DNASE1"), exonic_TRAP1_any_tx_ensembl=exonic(pos, SP["ens"], "TRAP1"),
                     repeat_ucsc=";".join(f"{r[2]}({r[4]})" for r in hit) or "none",
                     n_tissues_tested=d["n_tissues_tested"], n_tissues_q05=d["n_tissues_q05"],
                     tissues_q05=",".join(d["tissues_q05"]), tissues_tested=",".join(d["tissues_tested"])))
S = pd.DataFrame(rows)
assert S["ref_agree"].all(), S[~S["ref_agree"]]
assert not S.duplicated("editing_site").any()
S.to_csv(os.path.join(O, "strand_census_sites.tsv"), sep="\t", index=False)

summ = []
for zc in ("zone_ensembl", "zone_ensembl_without_ENST00000575479", "zone_gencode_v26", "zone_gencode_v26_without_ENST00000575479", "zone_refseq"):
    for z, g in S.groupby(zc):
        summ.append(dict(annotation=zc, zone=z, n_sites=len(g), n_plus_A=int((g["edited_strand"] == "+").sum()),
                         n_minus_T=int((g["edited_strand"] == "-").sum()), n_not_AT=int((g["edited_strand"] == "not A/T").sum()),
                         n_sites_q05_any_tissue=int((g["n_tissues_q05"] > 0).sum()),
                         n_plus_q05=int(((g["edited_strand"] == "+") & (g["n_tissues_q05"] > 0)).sum()),
                         n_minus_q05=int(((g["edited_strand"] == "-") & (g["n_tissues_q05"] > 0)).sum()),
                         pos_min=int(g["pos"].min()), pos_max=int(g["pos"].max())))
# the target TRAP1 intron (3677659-3679718: between TRAP1 exons ending 3677658 and starting 3679719, Ensembl/MANE)
win = S[(S["pos"] > 3677658) & (S["pos"] < 3679719)]
summ.append(dict(annotation="target TRAP1 intron (3677659-3679718)", zone="intron", n_sites=len(win),
                 n_plus_A=int((win["edited_strand"] == "+").sum()), n_minus_T=int((win["edited_strand"] == "-").sum()),
                 n_not_AT=int((win["edited_strand"] == "not A/T").sum()), n_sites_q05_any_tissue=int((win["n_tissues_q05"] > 0).sum()),
                 n_plus_q05=int(((win["edited_strand"] == "+") & (win["n_tissues_q05"] > 0)).sum()),
                 n_minus_q05=int(((win["edited_strand"] == "-") & (win["n_tissues_q05"] > 0)).sum()),
                 pos_min=int(win["pos"].min()) if len(win) else None, pos_max=int(win["pos"].max()) if len(win) else None))
for zz in ("AluSc8(-)", "MIRc(-)", "AluJr(+)", "AluSx3(+)"):
    g = win[win["repeat_ucsc"].str.contains(zz, regex=False)]
    summ.append(dict(annotation="target TRAP1 intron, by repeat element (UCSC rmsk)", zone=zz, n_sites=len(g),
                     n_plus_A=int((g["edited_strand"] == "+").sum()), n_minus_T=int((g["edited_strand"] == "-").sum()),
                     n_not_AT=int((g["edited_strand"] == "not A/T").sum()), n_sites_q05_any_tissue=int((g["n_tissues_q05"] > 0).sum()),
                     pos_min=int(g["pos"].min()) if len(g) else None, pos_max=int(g["pos"].max()) if len(g) else None))
U = pd.DataFrame(summ)
U.to_csv(os.path.join(O, "strand_census_summary.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
print(U.to_string(index=False))
print(win[["editing_site", "edited_strand", "repeat_ucsc", "zone_ensembl", "n_tissues_tested", "n_tissues_q05"]].to_string(index=False))
