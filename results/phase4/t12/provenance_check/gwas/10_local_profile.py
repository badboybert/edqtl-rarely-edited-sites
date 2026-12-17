# Author: Bertrand Chin-Ming Tan
# Provenance check (author's order, data availability item 2): profile of each stored GWAS summary-statistics file.
# Size, MD5, header, first five data rows, number of data rows, range of the sample-size column where there is one. No analysis.
# Resumable: one JSON per file; a finished file is skipped. Run: python -X utf8 -I -u 10_local_profile.py
import os, gzip, json, hashlib, time
HERE = os.path.dirname(os.path.abspath(__file__))
OUTC = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes"); WLO = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/weight-loss.omics/data/eqtl")
FILES = {"eGFR": OUTC + "/eGFR_GCST008059.txt.gz", "CKD": OUTC + "/CKD_GCST008065.txt.gz", "HF": OUTC + "/HF_GCST90728695.tsv.gz", "Stroke": OUTC + "/Stroke_GCST90104539.h.tsv.gz", "NAFLD": OUTC + "/NAFLD_GCST90091033.h.tsv.gz", "AF": WLO + "/AF.h.tsv.gz"}
for k, p in FILES.items():
    out = os.path.join(HERE, "local_%s.json" % k)
    if os.path.exists(out): print(k, "done already", flush=True); continue
    t0 = time.time(); h = hashlib.md5(); n = 0
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b); n += len(b)
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n"); sep = "\t" if "\t" in hdr else None; cols = hdr.split(sep); first = []; rows = 0; nmin = nmax = None
        ncol = next((i for i, c in enumerate(cols) if c.lower() in ("n", "n_total", "n_total_sum", "totalsamplesize", "n_studies_total")), None)
        for ln in f:
            rows += 1
            if rows <= 5: first.append(ln.rstrip("\n"))
            if ncol is not None:
                try:
                    v = float(ln.split(sep)[ncol]); nmin = v if nmin is None or v < nmin else nmin; nmax = v if nmax is None or v > nmax else nmax
                except (ValueError, IndexError): pass
            if rows % 5_000_000 == 0: print(k, "rows", rows, flush=True)
    json.dump(dict(outcome=k, path=p, bytes=n, md5=h.hexdigest(), header=cols, separator="tab" if sep else "whitespace", first_rows=first, data_rows=rows, n_column=cols[ncol] if ncol is not None else None, n_min=nmin, n_max=nmax, seconds=round(time.time() - t0, 1)),
              open(out, "w", encoding="utf-8"), indent=1); print(k, "bytes", n, "rows", rows, "sec", round(time.time() - t0, 1), flush=True)
print("DONE", flush=True)
