# Author: Bertrand Chin-Ming Tan
# One streaming pass per input per tissue; keeps only rows for the unit sites / host genes. Checkpointed:
# an output that already exists (written via .tmp + rename, with a .done line count) is skipped on re-run.
# Usage: python -X utf8 extract.py <Tissue>   |   python -X utf8 extract.py lookup
import gzip, sys, time, os
from common import ROOT, EQ, EXT, TISSUES, units
EXT.mkdir(exist_ok=True)
LOG = open(EXT / f"extract_{sys.argv[1]}.log", "a", encoding="utf-8")


def say(*a):
    s = time.strftime("%F %T ") + " ".join(str(x) for x in a)
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def stream(src, dst, keyfun, keep, every=10_000_000):
    if dst.exists() and (dst.parent / (dst.name + ".done")).exists():
        say("SKIP (done)", dst.name); return
    tmp = dst.parent / (dst.name + ".tmp")
    n = k = 0
    with gzip.open(src, "rb") as f, open(tmp, "wb") as o:
        o.write(f.readline())
        for line in f:
            n += 1
            if keyfun(line) in keep:
                o.write(line); k += 1
            if n % every == 0:
                say(dst.name, f"read {n:,} kept {k:,}")
    os.replace(tmp, dst)
    (dst.parent / (dst.name + ".done")).write_text(f"{n}\t{k}\n")
    say("DONE", dst.name, f"read {n:,} kept {k:,}")


U = units()
if sys.argv[1] == "lookup":
    # GTEx v8 WGS lookup rows at every (chr, pos) carried by an extracted edQTL row (pos = site + tss_distance)
    need = set()
    for t in TISSUES:
        with open(EXT / f"{t}.edqtl.tsv", "rb") as f:
            f.readline()
            for line in f:
                p = line.split(b"\t", 3)
                c, s = p[0].split(b"_")
                need.add(c + b"\t" + str(int(s) + int(p[2])).encode())
    say("positions needed", len(need))

    def key(line):
        p = line.split(b"\t", 3)
        return p[1] + b"\t" + p[2]
    stream(ROOT / "data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz",
           EXT / "lookup.tsv", key, need)
else:
    t = sys.argv[1]
    qtd, gt, _ = TISSUES[t]
    sites = {u["site"].encode() for u in U if u["tissue"] == t}
    genes = {u["ensg"].encode() for u in U}          # union over the three tissues (for the cross-tissue identity check)
    say(t, "sites", len(sites), "genes(union)", len(genes))
    stream(ROOT / f"data/gtex_allpairs/{t}/{t}.nominal.allpairs.txt.gz", EXT / f"{t}.edqtl.tsv", lambda l: l[:l.find(b"\t")], sites)
    stream(EQ / f"{qtd}.all.tsv.gz", EXT / f"{t}.eqtl.tsv", lambda l: l[:15], genes)
    stream(ROOT / f"data/eqtl_sqtl/GTEx_Analysis_v8_eQTL/{gt}.v8.signif_variant_gene_pairs.txt.gz", EXT / f"{t}.signif.tsv",
           lambda l: l.split(b"\t", 2)[1][:15], genes, every=5_000_000)
