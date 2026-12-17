#!/usr/bin/env python
"""P2.6 step 13 (fix round 2): documentary evidence on GTEx RNA-seq strandedness (task item 5).

Fetches (public, read-only) into a NEW download directory data/phase2_downloads/p26_strandedness_docs/ with
MANIFEST.tsv (url, bytes, Content-Length or "not sent", sha256, UTC time):
  * GTEx Consortium 2017 Nature (PMC5776756) full text, Europe PMC REST fullTextXML
  * Li et al. 2022 Nature (PMC9790998) full text, NCBI efetch (db=pmc)
  * GTEx v8 Science 2020 (PMC7737656) full text, NCBI efetch (methods are in the supplement; checked for completeness)
  * broadinstitute/gtex-pipeline rnaseq/src/run_RSEM.py and run_rnaseqc.py (pipeline defaults)
and writes every sentence that mentions strand specificity to results/phase2/p26_dnase1/strandedness_evidence.tsv
(source, url, n_sentences_matched, sentence). A source with zero matches is still written (match = "none found"),
so an absence is visible rather than silent. Each document must parse and exceed a minimum size (a blind-reader guard).
Run: python -I scripts/42_p26_dnase1_13_strandedness_docs.py
"""
import hashlib, os, re, time, urllib.request
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p26_strandedness_docs")
os.makedirs(CACHE, exist_ok=True)
DOCS = [
    ("GTEx Consortium 2017 Nature (PMC5776756)", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5776756/fullTextXML", "gtex2017_PMC5776756.xml", 100000),
    ("Li et al. 2022 Nature (PMC9790998)", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9790998&rettype=xml", "li2022_PMC9790998.xml", 100000),
    ("GTEx Consortium 2020 Science v8 (PMC7737656)", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=7737656&rettype=xml", "gtexv8_PMC7737656.xml", 100000),
    ("gtex-pipeline run_RSEM.py", "https://raw.githubusercontent.com/broadinstitute/gtex-pipeline/master/rnaseq/src/run_RSEM.py", "run_RSEM.py.txt", 1000),
    ("gtex-pipeline run_rnaseqc.py", "https://raw.githubusercontent.com/broadinstitute/gtex-pipeline/master/rnaseq/src/run_rnaseqc.py", "run_rnaseqc.py.txt", 500),
]
PAT = re.compile(r"[^.]{0,300}(strand[- ]specific|non-strand|unstranded|non-stranded|not strand|is_stranded|--stranded)[^.\n]{0,300}[.\n]", re.I)


def get(url, fname, min_bytes):
    path, man = os.path.join(CACHE, fname), os.path.join(CACHE, "MANIFEST.tsv")
    if os.path.exists(path):
        data = open(path, "rb").read()
        rec = pd.read_csv(man, sep="\t", dtype=str).set_index("file").loc[fname]
        assert hashlib.sha256(data).hexdigest() == rec["sha256"], f"cache sha256 mismatch {fname}"
        return data
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=180) as r:
                data = r.read(); clen = r.headers.get("Content-Length")
            if clen is not None and int(clen) != len(data):
                raise IOError(f"short read {len(data)}/{clen}")
            if len(data) < min_bytes:
                raise IOError(f"implausibly small ({len(data)} bytes < {min_bytes}): {data[:200]!r}")
            open(path, "wb").write(data)
            new = not os.path.exists(man)
            with open(man, "a") as fh:
                if new:
                    fh.write("file\turl\tbytes\tcontent_length\tsha256\tfetched_utc\n")
                fh.write(f"{fname}\t{url}\t{len(data)}\t{clen or 'not sent'}\t{hashlib.sha256(data).hexdigest()}\t"
                         f"{time.strftime('%FT%TZ', time.gmtime())}\n")
            return data
        except Exception as e:  # noqa
            print("retry", url, e); time.sleep(5 * (i + 1))
    raise RuntimeError(url)


rows = []
for label, url, fname, mb in DOCS:
    raw = get(url, fname, mb).decode("utf-8", "replace")
    txt = raw
    if fname.endswith(".xml"):
        txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", raw))
        assert "abstract" in raw.lower(), f"{label}: no abstract element - not a full-text article"
    hits = [m.group(0).strip() for m in PAT.finditer(txt)]
    if not hits:
        rows.append(dict(source=label, url=url, n_sentences_matched=0, sentence="none found"))
    for h in hits:
        rows.append(dict(source=label, url=url, n_sentences_matched=len(hits), sentence=h[:400]))
    print(f"{label}: {len(raw)} chars; {len(hits)} matching sentences")
pd.DataFrame(rows).to_csv(os.path.join(OUT, "strandedness_evidence.tsv"), sep="\t", index=False)
for r in rows:
    print(" -", r["source"], "|", r["sentence"][:220])
