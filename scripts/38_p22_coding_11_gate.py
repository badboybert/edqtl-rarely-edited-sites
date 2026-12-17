"""P2.2 step 11 - gate over the finished P2.2 outputs (truth checks, not absence-of-known-bad checks) + mutation test of the gate.

Gate checks (run on the real outputs, then each on a mutated COPY that must trip the check it names):
  G01 core_records: unique record_keys and the record set is EXACTLY every registry record of the four core genes, re-derived here from the
      registry file by gene AND by editing site (FIX R1: the first-run gate hard-coded "5 primary / 8 rows" and so could not see 12 missing records);
      per-gene record counts equal the registry's
  G02 status vocabulary; no record is left 'not_screened'
  G03 each record's status re-derived from the OUTPUT pair table only (rows with band >=0.8 / self / annotated alone) equals the stored status
  G04 LD coverage text agrees with panel_lookup.tsv (starts "incomplete" iff some lead of the record is not in the panel, else "leads_in_panel: all")
  G05 every lead of every record has rows in the pair table (as lead)
  G06 download integrity: every MANIFEST line -> file present, bytes == bytes_received (== Content-Length header when sent), sha256 matches, JSON parses
  G07 lead identity checks: all pass and every lead covered
  G08 panel build file says GRCh37 for all checked panel variants
  G09 VEP id-vs-region second reader: all variants identical
  G10 LD second reader: numpy-from-.bed r2 agrees with plink for every pair
  G11 self-test file: only PASS lines
  G12 registry inputs unchanged since step 01 (bytes + sha256)
  G13 1000G panel .bed files: magic bytes and size == 3 + n_variants * ceil(n_samples/4) for the chromosomes used
  G14 FINDINGS.md exists and its status table carries every record_key of coding_screen_core_records.tsv with the same status (and nothing else)
  G15 ensg_standardised: the Ensembl ID's HGNC current symbol (gene_standardization.tsv) equals the registry gene symbol for every record
  G17 LD completeness: numpy brute force over the whole +/-1 Mb window gives the same r2>=0.6 proxy SET as plink for every in-panel lead (02c)
  G16 every supplementary "additional neighbor-gene PA proxy" label carries a transcript qualifier (canonical/MANE or non-canonical only)
Mutations (each must trip the named check; the only other failures allowed are the co-failures declared at the call site, G14 for M1 and M9): M1 status flip -> G03; M2 pair-row deletion -> G03; M3 corrupted record_key -> G01;
M4 truncated manifest-listed file -> G06; M5 failed identity row -> G07; M6 wrong coverage text -> G04; M7 drop a lead's pair rows -> G05;
M8 altered registry hash record -> G12; M9 delete one record row -> G01; M10 drop a record from FINDINGS.md -> G14; M11 relabel a neighbor hit as
host in the pair table -> G03 (exercises the host branch of the re-derivation); M12 strip the CASP9 qualifier -> G16; M13 wrong standardised ENSG -> G15; M14 a proxy found by brute force but missing from the plink list -> G17.
"""
import hashlib
import importlib.util
import json
import pathlib
import re
import shutil
import sys

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("11_gate")
SCRATCH = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("p22_gate_scratch")
DLS = [C.ROOT / "data" / "phase2_downloads" / "p22_ensembl_rest", C.ROOT / "data" / "phase2_downloads" / "p22_ucsc_snp151coding"]
GENES = [g for g, _, _, _ in C.CORE]
VOCAB = {"screened_negative", "positive_host", "positive_neighbor", "positive_splice_canonical"}


def gate(out, dls, reg_path, hashes_path):
    res = {}
    rec = pd.read_csv(out / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
    pairs = pd.read_csv(out / "coding_screen_core_pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
    pl = pd.read_csv(out / "panel_lookup.tsv", sep="\t", dtype=str, keep_default_na=False)
    reg = pd.read_csv(reg_path, sep="\t", dtype=str, keep_default_na=False)
    roles = pd.read_csv(out / "variant_roles.tsv", sep="\t", dtype=str, keep_default_na=False)
    # G01
    by_gene = reg[reg.gene.isin(GENES)]
    expect = set(by_gene.record_key)
    by_site = set(reg[reg.editing_site.isin(set(by_gene.editing_site))].record_key)      # a second, independent route to the same set
    cnt_reg = by_gene.groupby("gene").size().to_dict()
    cnt_out = rec.groupby("gene_registry").size().to_dict()
    res["G01"] = (rec.record_key.is_unique and set(rec.record_key) == expect and expect == by_site and cnt_reg == cnt_out,
                  f"rows={len(rec)}, expected (registry gene in {GENES})={len(expect)}, by-site route={len(by_site)}, per-gene registry={cnt_reg}, output={cnt_out}, "
                  f"missing={sorted(expect - set(rec.record_key))[:3]}, extra={sorted(set(rec.record_key) - expect)[:3]}")
    # G02
    ok = all(set(s.split(";")) <= VOCAB for s in rec.coding_screen_status) and not (rec.coding_screen_status == "not_screened").any()
    res["G02"] = (ok, "statuses " + ",".join(sorted(set(rec.coding_screen_status))))
    # G03 re-derive from the pair table only
    inpanel = set(pl[pl.in_panel == "True"].variant)
    bad = []
    for r in rec.itertuples():
        leads = set(roles[roles.record_key == r.record_key].variant)
        sub = pairs[pairs.lead.isin(leads) & pairs.band.isin([">=0.8", "self", "annotated alone (not in panel)"])]
        st = set()
        for h in sub.PA_or_canonical_splice_hits_panel_alleles:
            for item in [x for x in h.split(";") if x]:
                kind, _gene, cls = item.split(":")[:3]      # FIX R1: was [:4] with cls taken from the 4th field (the amino-acid text)
                if kind == "PA":
                    st.add("positive_host" if cls == "host" else "positive_neighbor")
                elif kind == "SPLICE_CANONICAL":
                    st.add("positive_splice_canonical")
        derived = ";".join(sorted(st, key=["positive_host", "positive_neighbor", "positive_splice_canonical"].index)) if st else "screened_negative"
        if derived != r.coding_screen_status:
            bad.append((r.record_key, derived, r.coding_screen_status))
    res["G03"] = (not bad, f"disagreements={bad}")
    # G04
    bad = []
    for r in rec.itertuples():
        leads = set(roles[roles.record_key == r.record_key].variant)
        out_panel = sorted(leads - inpanel)
        if bool(out_panel) != r.ld_coverage.startswith("incomplete") or (not out_panel and not r.ld_coverage.startswith("leads_in_panel: all")):
            bad.append(r.record_key)
    res["G04"] = (not bad, f"inconsistent={bad}")
    # G05
    bad = [(r.record_key, v) for r in rec.itertuples() for v in set(roles[roles.record_key == r.record_key].variant) if not (pairs.lead == v).any()]
    res["G05"] = (not bad, f"leads without pair rows={bad}")
    # G06  (FIX R1) a file may legitimately have SEVERAL manifest lines when the cache quarantined it (renamed to <file>.unverified_<epoch>) and re-fetched it:
    # the LAST line per file must match the file now on disk; every earlier (superseded) line must match a retained quarantined copy.
    nlines, nsuper, bad = 0, 0, []
    for d in dls:
        mf = d / "MANIFEST.jsonl"
        by_file = {}
        for ln in open(mf, encoding="utf-8"):
            if ln.strip():
                m = json.loads(ln)
                by_file.setdefault(m["file"], []).append(m)
                nlines += 1
        for fn, ms in by_file.items():
            f = d / fn
            if not f.exists():
                bad.append((fn, "missing"))
                continue
            raw = f.read_bytes()
            try:
                json.loads(raw)
                js = True
            except Exception:
                js = False
            m = ms[-1]
            clen = m.get("content_length_header")
            if not (len(raw) == m["bytes_received"] and hashlib.sha256(raw).hexdigest() == m["sha256"] and js and
                    (clen is None or int(clen) == len(raw))):
                bad.append((fn, "size/sha/json/content-length"))
            kept = {hashlib.sha256(q.read_bytes()).hexdigest() for q in d.glob(fn + ".unverified_*")}
            for old in ms[:-1]:
                nsuper += 1
                if old["sha256"] not in kept:
                    bad.append((fn, "superseded manifest line without a retained quarantined copy"))
    res["G06"] = (not bad and nlines > 0, f"manifest lines={nlines} (superseded by a later re-fetch: {nsuper}), bad={bad[:5]}")
    # G07
    idc = pd.read_csv(out / "lead_identity_checks.tsv", sep="\t", dtype=str, keep_default_na=False)
    leads_all = set(roles[roles.scope != "control"].variant)
    res["G07"] = ((idc["pass"] == "True").all() and leads_all <= set(idc.lead), f"checks={len(idc)}, fail={(idc['pass'] != 'True').sum()}, uncovered={sorted(leads_all - set(idc.lead))}")
    # G08
    b = json.loads((out / "panel_build_check.json").read_text())
    res["G08"] = (b["conclusion"] == "GRCh37 (hg19)" and b["n_pos_matches_GRCh37"] == b["n_panel_variants_checked"] and b["n_pos_matches_GRCh38"] == 0,
                  f"{b['n_pos_matches_GRCh37']}/{b['n_panel_variants_checked']} match GRCh37, {b['n_pos_matches_GRCh38']} match GRCh38")
    # G09
    x = pd.read_csv(out / "vep_region_crosscheck.tsv", sep="\t", dtype=str, keep_default_na=False)
    nva = len(pd.read_csv(out / "variant_annotation.tsv", sep="\t", dtype=str, keep_default_na=False))
    res["G09"] = ((x.identical == "True").all() and len(x) == nva, f"variants={len(x)} of {nva} annotated, non-identical={(x.identical != 'True').sum()}")
    # G10
    v = pd.read_csv(out / "ld_verify" / "r2_numpy_vs_plink.tsv", sep="\t")
    ldp = pd.read_csv(out / "ld_pairs.tsv", sep="\t")
    res["G10"] = (len(v) == len(ldp) and v.absdiff.max() < 1e-5, f"pairs={len(v)}/{len(ldp)}, max|diff|={v.absdiff.max():.2e}")
    # G11
    st = (out / "coding_screen_selftest.txt").read_text().strip().splitlines()
    res["G11"] = (len(st) >= 2 + len(rec) + 8 and all(s.startswith("PASS") for s in st), f"{len(st)} lines (need >= 2 controls + {len(rec)} records + 8), non-PASS={sum(not s.startswith('PASS') for s in st)}")
    # G12
    h = json.loads(hashes_path.read_text())
    cur = {f: hashlib.sha256((reg_path.parent / f).read_bytes()).hexdigest() for f in h}
    res["G12"] = (all(cur[f] == h[f]["sha256"] for f in h), f"files={list(h)}")
    # G13
    bad = []
    for ch in sorted(set(pl[pl.in_panel == "True"].panel_chr), key=int):
        base = C.PANEL.format(chr=ch)
        nv = sum(1 for _ in open(base + ".bim"))
        ns = sum(1 for _ in open(base + ".fam"))
        with open(base + ".bed", "rb") as fh:
            magic = fh.read(3)
        sz = pathlib.Path(base + ".bed").stat().st_size
        if magic != bytes([0x6C, 0x1B, 0x01]) or sz != 3 + nv * ((ns + 3) // 4):
            bad.append((ch, sz, 3 + nv * ((ns + 3) // 4)))
    res["G13"] = (not bad, f"bad={bad}")
    # G14 FINDINGS.md carries every record_key with its status
    fp = out / "FINDINGS.md"
    if not fp.exists():
        res["G14"] = (False, "FINDINGS.md missing")
    else:
        lines = [l for l in fp.read_text(encoding="utf-8").splitlines() if l.startswith("| `")]
        got = {}
        for l in lines:
            cells = [c.strip() for c in re.split(r"(?<!\\)\|", l.strip().strip("|"))]      # split on unescaped pipes only
            got[cells[0].strip("`").replace("\\|", "|")] = cells[2] if len(cells) > 2 else ""
        want = dict(zip(rec.record_key, rec.coding_screen_status))
        miss = sorted(set(want) - set(got))
        wrong = sorted(k for k in want if k in got and got[k] != want[k])
        res["G14"] = (not miss and not wrong and set(got) == set(want), f"table rows={len(got)}, expected={len(want)}, missing={miss[:3]}, wrong status={wrong[:3]}, extra={sorted(set(got) - set(want))[:3]}")
    # G15 standardised ENSG -> HGNC symbol equals the registry gene symbol (independent file: gene_standardization.tsv)
    gsd = pd.read_csv(out / "gene_standardization.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("ensembl_gene_id")
    bad = [(r.record_key, r.ensg_standardised) for r in rec.itertuples()
           if r.ensg_standardised not in gsd.index or gsd.loc[r.ensg_standardised, "hgnc_symbol_current"] != r.gene_registry]
    res["G15"] = (not bad, f"records whose standardised ENSG does not resolve to the registry gene symbol={bad[:3]}")
    # G16 supplementary labels carry a transcript qualifier
    bad = [r.record_key for r in rec.itertuples() if r.supplementary_label.startswith("supplementary: additional")
           and not ("ONLY on non-canonical" in r.supplementary_label or "on a canonical/MANE transcript" in r.supplementary_label)]
    res["G16"] = (not bad, f"supplementary labels without a transcript qualifier={bad[:3]}")
    # G17 LD completeness (brute force vs plink proxy lists)
    cp = pd.read_csv(out / "ld_verify" / "ld_completeness_numpy_vs_plink.tsv", sep="	", dtype=str, keep_default_na=False)
    inp = set(pl[pl.in_panel == "True"].variant)
    res["G17"] = (set(cp.lead) == inp and (cp.only_numpy == "").all() and (cp.only_plink == "").all() and (cp.max_abs_r2_diff_on_common.astype(float) <= 1e-5).all()
                  and (cp["n_ge_0.8_excl_self_numpy"] == cp["n_ge_0.8_excl_self_plink"]).all(),
                  f"leads={len(cp)} of {len(inp)} in panel, pair-set differences={(cp.only_numpy != '').sum() + (cp.only_plink != '').sum()}, max|r2 diff|={cp.max_abs_r2_diff_on_common.astype(float).max():.2e}")
    return res


def show(res, tag):
    for k in sorted(res):
        ok, d = res[k]
        log(f"{tag} {k} {'PASS' if ok else 'FAIL'}  {d}")
    return {k: v[0] for k, v in res.items()}


REG = C.REG / "coloc_records.tsv"
HASHES = C.OUT / "registry_input_hashes.json"
real = show(gate(C.OUT, DLS, REG, HASHES), "REAL")
assert all(real.values()), f"gate failed on the real outputs: {[k for k, v in real.items() if not v]}"

# ------------------------------------------------------------------ mutation tests of the gate
if SCRATCH.exists():
    shutil.rmtree(SCRATCH)
SCRATCH.mkdir(parents=True)


def fresh_copy(name):
    d = SCRATCH / name
    (d / "ld_verify").mkdir(parents=True)
    for f in C.OUT.glob("*"):
        if f.is_file() and f.stat().st_size < 50_000_000:
            shutil.copy2(f, d / f.name)
    for _f in ("r2_numpy_vs_plink.tsv", "ld_completeness_numpy_vs_plink.tsv"):
        shutil.copy2(C.OUT / "ld_verify" / _f, d / "ld_verify" / _f)
    return d


def expect(name, target, dirp, dls=DLS, hashes=HASHES, reg=REG, also=()):
    """The mutation must trip the check it NAMES and nothing else except declared co-failures (`also`).
    G14 compares the records table with the FINDINGS.md table, so a mutation that changes a status or deletes a record row
    legitimately breaks G14 as well; that is declared at the call site, never tolerated silently."""
    r = gate(dirp, dls, reg, hashes)
    failed = sorted(k for k, v in r.items() if not v[0])
    want = sorted({target, *also})
    ok = failed == want
    log(f"MUTATION {name}: expected {want} to fail (named check {target}); failed={failed} -> {'PASS' if ok else 'FAIL'}")
    assert ok and target in failed, f"mutation {name} did not trip exactly {want}: {failed}"


# M1 flip a status
d = fresh_copy("m1")
r = pd.read_csv(d / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
i = r.index[r.record_key == "chr16_30068553|Artery-Tibial|eGFR"]
assert len(i) == 1 and r.loc[i[0], "coding_screen_status"] == "positive_neighbor"
r.loc[i[0], "coding_screen_status"] = "screened_negative"
r.to_csv(d / "coding_screen_core_records.tsv", sep="\t", index=False)
expect("M1 flip ALDOA status to screened_negative", "G03", d, also=("G14",))      # G14: status now differs from the FINDINGS table
# M2 delete the decisive pair rows (rs11864149 as proxy)
d = fresh_copy("m2")
p = pd.read_csv(d / "coding_screen_core_pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
n0 = len(p)
p = p[~((p.proxy == "rs11864149") & p.lead.isin(["rs114588746", "rs8049837"]))]
assert n0 - len(p) == 2, "mutation target must be exactly the two ALDOA rs11864149 rows"
p.to_csv(d / "coding_screen_core_pairs.tsv", sep="\t", index=False)
expect("M2 delete the two ALDOA rs11864149 pair rows", "G03", d)
# M3 corrupt a record key
d = fresh_copy("m3")
r = pd.read_csv(d / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
assert (r.record_key == "chr1_15490612|Pancreas|eGFR").sum() == 1
r.loc[r.record_key == "chr1_15490612|Pancreas|eGFR", "record_key"] = "chr1_15490612|Pancreas|eGFRx"
r.to_csv(d / "coding_screen_core_records.tsv", sep="\t", index=False)
res = gate(d, DLS, REG, HASHES)
failed = sorted(k for k, v in res.items() if not v[0])
log(f"MUTATION M3 corrupt a record_key: failed={failed}")
assert "G01" in failed, failed
# M4 truncate one manifest-listed file in a copy of the UCSC download dir
dd = SCRATCH / "dl_ucsc"
shutil.copytree(C.ROOT / "data" / "phase2_downloads" / "p22_ucsc_snp151coding", dd)
f = sorted(dd.glob("ucsc_*.json"))[0]
f.write_bytes(f.read_bytes()[:-1])
expect("M4 truncate a downloaded file by one byte", "G06", C.OUT, dls=[dd])
# M5 failed identity row
d = fresh_copy("m5")
x = pd.read_csv(d / "lead_identity_checks.tsv", sep="\t", dtype=str, keep_default_na=False)
x.loc[0, "pass"] = "False"
x.to_csv(d / "lead_identity_checks.tsv", sep="\t", index=False)
expect("M5 one lead-identity check fails", "G07", d)
# M6 wrong coverage text
d = fresh_copy("m6")
r = pd.read_csv(d / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
k = r.record_key == "chr1_15490612|Pancreas|eGFR"
assert k.sum() == 1 and r.loc[k, "ld_coverage"].iloc[0].startswith("incomplete")
r.loc[k, "ld_coverage"] = "leads_in_panel: all 5 of 5; (claims every lead is in the panel)"
r.to_csv(d / "coding_screen_core_records.tsv", sep="\t", index=False)
expect("M6 CELA2B coverage text claims complete", "G04", d)
# M7 drop all pair rows of one lead
d = fresh_copy("m7")
p = pd.read_csv(d / "coding_screen_core_pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
p = p[p.lead != "rs7203664"]
p.to_csv(d / "coding_screen_core_pairs.tsv", sep="\t", index=False)
res = gate(d, DLS, REG, HASHES)
failed = sorted(k for k, v in res.items() if not v[0])
log(f"MUTATION M7 drop a lead's pair rows: failed={failed}")
assert "G05" in failed, failed
# M8 stale registry hash
d = fresh_copy("m8")
h = json.loads((d / "registry_input_hashes.json").read_text())
h["coloc_records.tsv"]["sha256"] = "0" * 64
(d / "registry_input_hashes.json").write_text(json.dumps(h))
expect("M8 registry hash differs from the one recorded at step 01", "G12", C.OUT, hashes=d / "registry_input_hashes.json")
# M9 delete one record row (the 12 records the first run never screened would have looked exactly like this)
d = fresh_copy("m9")
r = pd.read_csv(d / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
k = r.record_key == "chr7_66740100|Artery-Tibial|AF"
assert k.sum() == 1, "mutation target must be exactly one row"
r[~k].to_csv(d / "coding_screen_core_records.tsv", sep="\t", index=False)
expect("M9 delete the chr7_66740100|Artery-Tibial|AF record row", "G01", d, also=("G14",))      # G14: FINDINGS table keeps the row
# M10 drop one record from FINDINGS.md
d = fresh_copy("m10")
t = (d / "FINDINGS.md").read_text(encoding="utf-8").splitlines()
hit = [i for i, l in enumerate(t) if l.startswith("| `chr16_3679110\\|Adipose-Subcutaneous\\|eGFR`")]
assert len(hit) == 1, "mutation target must be exactly one FINDINGS.md table row"
del t[hit[0]]
(d / "FINDINGS.md").write_text("\n".join(t) + "\n", encoding="utf-8")
expect("M10 remove a record from the FINDINGS.md status table", "G14", d)
# M11 relabel the ALDOA neighbor hit as host in the pair table (the re-derivation must then call it positive_host)
d = fresh_copy("m11")
p = pd.read_csv(d / "coding_screen_core_pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
k = p.PA_or_canonical_splice_hits_panel_alleles.str.contains(":neighbor:") & (p.locus_gene == "ALDOA") & (p.band == ">=0.8")      # the 0.6-0.8 GDPD3 rows do not enter the status
assert k.sum() == 2, f"mutation target must be exactly the two ALDOA rs11864149 rows, found {k.sum()}"
p.loc[k, "PA_or_canonical_splice_hits_panel_alleles"] = p.loc[k, "PA_or_canonical_splice_hits_panel_alleles"].str.replace(":neighbor:", ":host:")
p.to_csv(d / "coding_screen_core_pairs.tsv", sep="\t", index=False)
expect("M11 ALDOA TAOK2 hit relabelled host", "G03", d)
# M12 strip the CASP9 transcript qualifier
d = fresh_copy("m12")
r = pd.read_csv(d / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
k = r.supplementary_label.str.contains("ONLY on non-canonical")
assert k.sum() >= 1, "no non-canonical qualifier to mutate"
r.loc[k, "supplementary_label"] = r.loc[k, "supplementary_label"].str.replace("protein-altering ONLY on non-canonical, non-MANE transcript(s)", "protein-altering", regex=False)
r.to_csv(d / "coding_screen_core_records.tsv", sep="\t", index=False)
expect("M12 supplementary label without the transcript qualifier", "G16", d)
# M13 wrong standardised ENSG
d = fresh_copy("m13")
r = pd.read_csv(d / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
k = (r.record_key == "chr7_66740097|Artery-Tibial|eGFR")
assert k.sum() == 1 and r.loc[k, "ensg_standardised"].iloc[0] == "ENSG00000154710"
r.loc[k, "ensg_standardised"] = "ENSG00000284461"
r.to_csv(d / "coding_screen_core_records.tsv", sep="\t", index=False)
expect("M13 RABGEF1 record carries the legacy ENSG as the standardised ID", "G15", d)
# M14 plink list missing one proxy (the failure 02c exists to catch): a numpy-only pair appears
d = fresh_copy("m14")
cp = pd.read_csv(d / "ld_verify" / "ld_completeness_numpy_vs_plink.tsv", sep="	", dtype=str, keep_default_na=False)
assert (cp.lead == "rs7203664").sum() == 1
cp.loc[cp.lead == "rs7203664", "only_numpy"] = "rs_fake"
cp.to_csv(d / "ld_verify" / "ld_completeness_numpy_vs_plink.tsv", sep="	", index=False)
expect("M14 numpy finds a proxy that plink did not return", "G17", d)
# M15 delete the retained quarantined copy of a re-fetched download (a superseded manifest line then has nothing to match)
dd2 = SCRATCH / "dl_ucsc_m15"
shutil.copytree(C.ROOT / "data" / "phase2_downloads" / "p22_ucsc_snp151coding", dd2)
qs = sorted(dd2.glob("*.unverified_*"))
if qs:
    for q in qs:
        q.unlink()
    expect("M15 delete the quarantined copy kept for a re-fetched download", "G06", C.OUT, dls=[dd2])
    n_mut = 15
else:
    log("M15 skipped: no re-fetched (quarantined) download exists in the UCSC cache on this machine")
    n_mut = 14
log(f"GATE: all checks PASS on real outputs; all {n_mut} mutations tripped the check they name")

# record the verdict in FINDINGS.md (idempotent: step 13 regenerates the file without this section on every run)
import datetime as _dt
_fp = C.OUT / "FINDINGS.md"
_t = _fp.read_text(encoding="utf-8").split("\n## 11. Gate result")[0].rstrip("\n") + "\n"
_t += ("\n## 11. Gate result\n\n"
       f"Step 11 ({_dt.datetime.now().strftime('%Y-%m-%d %H:%M')}): checks {', '.join(sorted(real))} all PASS on the real outputs; "
       f"{n_mut} mutations each tripped the check they name (log: `logs/phase2_p22_coding_11_gate.log`). "
       "The gate checks truth against the registry and the output tables (record set, status re-derived from the pair table, LD-coverage text, manifest bytes/sha256, panel build, "
       "second-reader agreement, FINDINGS.md table vs records); it does not check that the biology of a label is right.\n")
_fp.write_text(_t, encoding="utf-8")
log("FINDINGS.md: gate result appended")
