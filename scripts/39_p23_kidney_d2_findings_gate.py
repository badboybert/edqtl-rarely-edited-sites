#!/usr/bin/env python
"""P2.3 step d2 (v2, fix round 1) - gates for results/phase2/p23_kidney/FINDINGS.md.

Gate C (numbers vs source, CELL-KEYED): every row of the '## Claims' table is  | ID | claim | value | source |
  source is one of
    <file> :: row <col>=<val> [& <col>=<val> ...] :: col <name> [+ <name> ...]   (TSV; exactly ONE row must match)
    <file> :: json <key>[.<key>|.<index> ...]                                    (JSON value at that path)
    <file> :: line <N>                                                           (one text line, e.g. a .ok marker)
  <file> is relative to results/phase2/p23_kidney/ or to the project root. A source of the old form
  '<file> : any' or '<file> : line N' is REJECTED (verifier: a whole-file haystack lets a wrong row's number pass).
  Every number in the value cell must equal a number in the selected cell(s) at the displayed precision
  (d decimals: |x-v| <= 0.5*10^-d; m-digit scientific mantissa: |x-v| <= 0.5*10^(e-m); integers exact).
  Pipes inside cells are written '\\|' in markdown and un-escaped before matching.
Gate B (cross-file identity): the table under '## Status per locus' equals locus_status.md byte-for-byte (stripped).
Gate A (known-bad strings, outside '## Fix log'): the superseded framing 'passenger'.
Gate D (label vocabulary): locus_status.tsv label columns start with an allowed three-state label.
--self-test: four mutations, each must trip the gate it names, on the claim ID it names (exact ID match):
  M1 value mutation; M2 row re-pointed to a different row of the same file; M3 source rewritten to ': any';
  M4 one character of the embedded status table changed (Gate B).
Run: python -I scripts/39_p23_kidney_d2_findings_gate.py [--self-test]            (reads FINDINGS.md)
     python -I scripts/39_p23_kidney_d2_findings_gate.py - [--self-test] < findings.txt   (findings text on stdin)
"""
import re, sys, os, json, csv

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
NUM = re.compile(r"(?<![\w.\-])-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w.])")
SPLIT = re.compile(r"(?<!\\)\|")
_TSV = {}


def tol(tok):
    t = tok.lower()
    if "e" in t:
        mant, ex = t.split("e")
        m = len(mant.split(".")[1]) if "." in mant else 0
        return 0.5 * 10 ** (int(ex) - m) * (1 + 1e-9)
    if "." in t: return 0.5 * 10 ** (-len(t.split(".")[1])) + 1e-12
    return 0.5


def path_of(f):
    for p in (f"{OUT}/{f}", f"{ROOT}/{f}"):
        if os.path.exists(p): return p
    return None


def tsv(p):
    if p not in _TSV:
        with open(p, encoding="utf-8", newline="") as fh:
            _TSV[p] = list(csv.DictReader(fh, delimiter="\t"))
    return _TSV[p]


def resolve(src):
    """-> (text, error). text = the selected cell(s) / JSON value / line."""
    parts = [x.strip() for x in src.split("::")]
    if len(parts) < 2: return None, "source must be '<file> :: row ... :: col ...' / ':: json ...' / ':: line N' (old ': any' form rejected)"
    p = path_of(parts[0])
    if p is None: return None, f"missing file {parts[0]}"
    kind = parts[1]
    if kind.startswith("row "):
        if len(parts) != 3 or not parts[2].startswith("col "): return None, "row selector needs ':: col <name>'"
        conds = [c.strip() for c in kind[4:].split("&")]
        kv = []
        for c in conds:
            k, _, v = c.partition("=")
            kv.append((k.strip(), v.strip()))
        rows = tsv(p)
        if rows and any(k not in rows[0] for k, _ in kv): return None, f"unknown key column in {kind}"
        hit = [r for r in rows if all(r[k] == v for k, v in kv)]
        if len(hit) != 1: return None, f"{len(hit)} rows match {kind} (need exactly 1)"
        cols = [c.strip() for c in parts[2][4:].split("+")]
        if any(c not in hit[0] for c in cols): return None, f"unknown column(s) {cols}"
        return " ".join(hit[0][c] for c in cols), None
    if kind.startswith("json "):
        x = json.load(open(p, encoding="utf-8"))
        for k in kind[5:].strip().split("."):
            if isinstance(x, list): x = x[int(k)]
            elif k in x: x = x[k]
            else: return None, f"json key {k} missing"
        return json.dumps(x) if not isinstance(x, str) else x, None
    m = re.match(r"line (\d+)$", kind)
    if m:
        txt = open(p, encoding="utf-8", errors="replace").read().splitlines()
        n = int(m.group(1))
        if n > len(txt): return None, f"line {n} > {len(txt)}"
        return txt[n - 1], None
    return None, f"unknown selector '{kind}'"


def cells(line):
    return [c.strip().replace("\\|", "|") for c in SPLIT.split(line.strip().strip("|"))]


def claim_lines(s):
    sec = s.split("## Claims", 1)[1].split("\n## ", 1)[0]
    return [l for l in sec.splitlines() if re.match(r"\|\s*C\d+\s*\|", l)], len([l for l in sec.splitlines() if l.startswith("| C")])


def gate(s):
    rows, n_c = claim_lines(s)
    fails, n_tokens = [], 0
    if len(rows) != n_c: fails.append(("ALL", f"{n_c} claim-like lines but {len(rows)} parsed"))
    ids = [cells(l)[0] for l in rows]
    if len(set(ids)) != len(ids): fails.append(("ALL", "duplicate claim IDs"))
    for l in rows:
        c = cells(l)
        if len(c) != 4: fails.append((c[0], f"{len(c)} cells (need 4)")); continue
        cid, val, src = c[0], c[2], c[3]
        hay, err = resolve(src)
        if err: fails.append((cid, err)); continue
        nums = [float(x) for x in NUM.findall(hay.replace(",", " "))]
        toks = NUM.findall(val.replace(",", ""))
        if not toks: fails.append((cid, "no number in value cell")); continue
        for t in toks:
            n_tokens += 1
            if not any(abs(x - float(t)) <= tol(t) for x in nums):
                fails.append((cid, f"value {t} not in [{src}] -> '{hay[:120]}'"))
    ident = None
    if "## Status per locus" in s:
        tab = s.split("## Status per locus", 1)[1]
        tab = "\n".join(l for l in tab.split("\n## ", 1)[0].splitlines() if l.startswith("|")) + "\n"
        ref = open(f"{OUT}/locus_status.md", encoding="utf-8").read()
        ident = tab.strip() == ref.strip()
    body = s.split("## Fix log", 1)[0] + ("\n## " + s.split("## Fix log", 1)[1].split("\n## ", 1)[1] if "## Fix log" in s and "\n## " in s.split("## Fix log", 1)[1] else "")
    bad = [w for w in ("passenger",) if w in body.lower()]
    return rows, n_tokens, fails, ident, bad


def gate_d():
    T = tsv(f"{OUT}/locus_status.tsv")
    allowed = {"susztak_lookup": ("positive", "screened-negative"),
               "competing_kidney_expression_mechanism": ("positive candidate", "screened-negative", "unresolved", "not screened"),
               "kidney_editing_GTEx_matrix": ("detected", "not detected at available coverage", "not assessed"),
               "kidney_editing_REDIportal": ("detected", "not detected at available coverage", "not assessed")}
    bad = [(r["record_key"], c, r[c][:40]) for r in T for c, a in allowed.items() if not r[c].startswith(a)]
    return len(T), bad


def report(s, label):
    rows, nt, fails, ident, bad = gate(s)
    nT, badD = gate_d()
    print(f"[{label}] Gate C: {len(rows)} claim rows, {nt} numeric tokens checked, {len(fails)} failures")
    for f in fails: print("   FAIL", *f)
    print(f"[{label}] Gate B: status table identical to locus_status.md: {ident}")
    print(f"[{label}] Gate A: known-bad strings outside Fix log: {bad or 'none'}")
    print(f"[{label}] Gate D: {nT} status rows; label-vocabulary violations: {badD or 'none'}")
    return fails, ident, bad, badD


if __name__ == "__main__":
    # The findings text may be streamed on stdin ('-'): subagents in this harness may not write report .md
    # files, so the findings are returned as text and gated here without a file on disk.
    F = f"{OUT}/FINDINGS.md"
    if "-" in sys.argv:
        S, label = sys.stdin.buffer.read().decode("utf-8"), "findings text (stdin)"
    else:
        S, label = open(F, encoding="utf-8").read(), "FINDINGS.md"
    fails, ident, bad, badD = report(S, label)
    ok = not fails and ident is True and not bad and not badD
    if "--self-test" in sys.argv:
        rows, _ = claim_lines(S)
        results = []
        # M1: value mutation of the first claim whose value token is unique in its line
        for l in rows:
            c = cells(l); toks = NUM.findall(c[2])
            if toks and S.count(l) == 1 and c[2].count(toks[0]) == 1:
                cid = c[0]; new_val = c[2].replace(toks[0], repr(float(toks[0]) * 7 + 13), 1)
                S1 = S.replace(l, l.replace(c[2], new_val, 1), 1)
                f1 = gate(S1)[2]
                results.append(("M1 value", cid, any(f[0] == cid for f in f1), len([f for f in f1 if f[0] != cid]) - len([f for f in fails if f[0] != cid])))
                break
        # M2: re-point a row selector to another row of the same file (claim must FAIL on its own ID)
        done2 = False
        for l in rows:
            c = cells(l)
            m = re.match(r"(.+?)::\s*row\s+(\w+)=([^&:]+?)\s*(&.*?)?::\s*col\s+(.+)$", c[3])
            if not m: continue
            p = path_of(m.group(1).strip()); key = m.group(2); v = m.group(3).strip()
            for alt in sorted({r[key] for r in tsv(p)} - {v}):
                src2 = c[3].replace(f"{key}={v}", f"{key}={alt}", 1)
                hay, err = resolve(src2)
                if err: continue
                nums = [float(x) for x in NUM.findall(hay.replace(",", " "))]
                if all(any(abs(x - float(t)) <= tol(t) for x in nums) for t in NUM.findall(c[2].replace(",", ""))): continue
                esc = lambda z: z.replace("|", "\\|")
                assert S.count(esc(c[3])) == 1, "M2 target not unique"
                S2 = S.replace(esc(c[3]), esc(src2), 1)
                f2 = gate(S2)[2]
                results.append(("M2 re-pointed row", c[0], any(f[0] == c[0] for f in f2), f"{key}={v} -> {alt}"))
                done2 = True; break
            if done2: break
        # M3: whole-file haystack form must be rejected
        l = rows[-1]; c = cells(l)
        esc = lambda z: z.replace("|", "\\|")
        assert S.count(esc(c[3])) == 1, "M3 target not unique"
        S3 = S.replace(esc(c[3]), c[3].split("::")[0].strip() + " : any", 1)
        f3 = gate(S3)[2]
        results.append(("M3 ': any' source", c[0], any(f[0] == c[0] for f in f3), ""))
        # M4: one character of the embedded status table
        tab0 = S.split("## Status per locus", 1)[1]
        i = tab0.index("| chr") + 3
        S4 = S.replace("## Status per locus" + tab0, "## Status per locus" + tab0[:i] + ("X" if tab0[i] != "X" else "Y") + tab0[i + 1:], 1)
        results.append(("M4 status table char", "GateB", gate(S4)[3] is False, ""))
        for r in results: print("self-test", r)
        assert len(results) == 4, "a mutation could not be constructed"
        assert all(r[2] for r in results), "SELF-TEST FAILED: a mutation did not trip its named gate/claim"
        print("self-test PASS (4/4 mutations tripped the named gate on the named claim)")
    sys.exit(0 if ok else 1)
