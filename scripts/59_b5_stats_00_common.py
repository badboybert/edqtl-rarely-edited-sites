"""59_b5_stats_00_common.py - shared helpers for the 4B5 stats scripts (59_b5_stats_NN_*).

Author: Bertrand Chin-Ming Tan. Phase 4, stage 4B5 (items 1, 2, 3, 5, 13).
Nothing here reads a summary file for a number: it provides paths, an own BH / Simes implementation (cross-checked against
statsmodels by the callers), an append-only claims writer and a findings writer.  Every invariant is an assert (raise, never warn).
"""
import pathlib, time, csv, sys
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "phase4" / "b5" / "stats"
OUT.mkdir(parents=True, exist_ok=True)
LOGS = ROOT / "logs"; LOGS.mkdir(exist_ok=True)
OUTCOMES = ["eGFR", "AF", "HF", "Stroke", "CKD", "NAFLD"]
sys.stdout.reconfigure(encoding="utf-8")


def rel(p):
    return pathlib.Path(p).resolve().relative_to(ROOT).as_posix()


class Run:
    """per-script logger (flushed lines to console + logs/) and claims collector"""
    def __init__(self, tag, subdir, stem=""):
        self.tag = tag
        self.stem = stem
        self.dir = OUT / subdir; self.dir.mkdir(parents=True, exist_ok=True)
        self.logf = open(LOGS / f"59_b5_stats_{tag}.log", "a", encoding="utf-8")
        self.claims = []
        self.lines = []

    def say(self, *a):
        m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
        print(m, flush=True); self.logf.write(m + "\n"); self.logf.flush()

    def claim(self, cid, text, value, source, locator):
        assert cid not in {c[0] for c in self.claims}, f"duplicate claim id {cid}"
        self.claims.append((cid, text, str(value), source, locator))

    def check(self, name, ok, detail=""):
        """invariant: raises on failure, logs on success"""
        self.say(("CHECK PASS  " if ok else "CHECK FAIL  ") + name + (f"  [{detail}]" if detail else ""))
        self.lines.append(("PASS" if ok else "FAIL", name, detail))
        if not ok:
            raise AssertionError(f"{name} [{detail}]")

    def write_claims(self):
        with open(self.dir / f"claims{self.stem}.tsv", "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["claim_id", "claim", "value", "source_file", "locator"])
            for c in self.claims:
                assert all("\t" not in x and "\n" not in x for x in c), c
                w.writerow(c)
        self.say(f"WROTE {rel(self.dir / f'claims{self.stem}.tsv')} ({len(self.claims)} claims)")

    def write_findings(self, text):
        (self.dir / f"FINDINGS{self.stem}.txt").write_text(text, encoding="utf-8")
        chk = "\n".join(f"  {s}  {n}  [{d}]" for s, n, d in self.lines)
        with open(self.dir / f"FINDINGS{self.stem}.txt", "a", encoding="utf-8") as fh:
            fh.write("\n\nINVARIANT CHECKS (each is an assert in the script; a failure raises)\n" + chk + "\n")
        self.say(f"WROTE {rel(self.dir / f'FINDINGS{self.stem}.txt')}")


def bh(p):
    """Benjamini-Hochberg adjusted p (own implementation: monotone from the top)"""
    p = np.asarray(p, dtype=float)
    assert np.isfinite(p).all() and ((p >= 0) & (p <= 1)).all(), "BH input must be finite p in [0,1]"
    n = len(p)
    o = np.argsort(p, kind="mergesort")
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1.0)
    return out


def bh_by(df, pcol, by):
    """BH within groups of df[by]; returns a Series aligned to df.index"""
    out = pd.Series(np.nan, index=df.index)
    for _, g in df.groupby(by, sort=False):
        out.loc[g.index] = bh(g[pcol].values)
    assert out.notna().all()
    return out


def simes(p):
    """Simes combined p of a set of p-values: min_i m * p_(i) / i"""
    p = np.sort(np.asarray(p, dtype=float)); m = len(p)
    assert m >= 1 and np.isfinite(p).all()
    return float(min(1.0, np.min(p * m / np.arange(1, m + 1))))


def load_screen():
    d = pd.read_csv(ROOT / "results/mr_screen_all.tsv", sep="\t")
    assert len(d) == 82882, len(d)
    assert set(d.outcome) == set(OUTCOMES)
    d["palin"] = d["palin"].astype(str).eq("True")
    d["record_key"] = d.editing_site + "|" + d.tissue + "|" + d.outcome
    assert d.record_key.is_unique, "mr_screen_all.tsv: record_key not unique"
    assert d[["mr_p", "mr_beta", "mr_se", "F"]].notna().all().all() and ((d.mr_p >= 0) & (d.mr_p <= 1)).all()
    return d


def load_hosts():
    hv = pd.read_csv(ROOT / "results/phase2/p48_rederive/site_host_v3_allsites.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert hv.editing_site.is_unique and len(hv) == 16590
    return hv
