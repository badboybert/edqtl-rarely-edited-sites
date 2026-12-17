#!/usr/bin/env python
"""P2.3 step d3 (fix round 2) - embed results/phase2/p23_kidney/locus_status.md VERBATIM into the FINDINGS text.

The status table is single-sourced: d1 writes locus_status.md; this step replaces every table line ('|'-prefixed)
of the '## Status per locus' section of the findings text with the current locus_status.md (or fills the
'<<STATUS_TABLE>>' marker line on first embedding), leaving the section's prose untouched. Idempotent. Refuses
if the section is missing or appears more than once; asserts identity after embedding.
Modes:
    python -I scripts/39_p23_kidney_d3_embed_status.py            # in place on results/phase2/p23_kidney/FINDINGS.md
    python -I scripts/39_p23_kidney_d3_embed_status.py - < src > out   # stdin -> stdout (subagents in this harness
                                                                       # may not write report files; the gated
                                                                       # text is returned to the orchestrator)
Then gate:  python -I scripts/39_p23_kidney_d2_findings_gate.py [-] --self-test
"""
import sys

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
F = f"{OUT}/FINDINGS.md"
H = "## Status per locus"
STDIO = "-" in sys.argv[1:]

s = sys.stdin.buffer.read().decode("utf-8") if STDIO else open(F, encoding="utf-8").read()
s = s.replace("\r\n", "\n")
if s.count(H) != 1:
    sys.exit(f"REFUSE: '{H}' occurs {s.count(H)} times (need exactly 1)")
table = open(f"{OUT}/locus_status.md", encoding="utf-8").read().strip("\n").splitlines()
head, rest = s.split(H, 1)
if "\n## " in rest:
    sec, tail = rest.split("\n## ", 1)
    tail = "\n## " + tail
else:
    sec, tail = rest, ""
before, after, seen = [], [], False
for l in sec.split("\n"):
    if l.startswith("|") and not seen and "<<STATUS_TABLE>>" not in sec:
        seen = True
    if l.startswith("|"):
        continue
    if l.strip() == "<<STATUS_TABLE>>":
        seen = True
        continue
    (after if seen else before).append(l)
if not seen:
    sys.exit("REFUSE: no existing table and no <<STATUS_TABLE>> marker in the status section")
new_sec = "\n".join(before).rstrip("\n") + "\n\n" + "\n".join(table) + "\n"
if "".join(after).strip():
    new_sec += "\n" + "\n".join(after).strip("\n") + "\n"
out = head + H + new_sec + tail
emb = "\n".join(l for l in out.split(H, 1)[1].split("\n## ", 1)[0].splitlines() if l.startswith("|"))
assert emb.strip() == "\n".join(table).strip(), "embedded table differs from locus_status.md"
if STDIO:
    sys.stdout.buffer.write(out.encode("utf-8"))
else:
    open(F, "w", encoding="utf-8", newline="\n").write(out)
print(f"embedded {len(table)} table lines from locus_status.md (identity asserted)", file=sys.stderr)
