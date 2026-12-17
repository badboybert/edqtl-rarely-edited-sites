#!/usr/bin/env python
"""47_s12v3_build.py -- Phase 2b S1C: regenerate supplementary table S12 (editing levels of the four
core sites across GTEx tissues) by EXACT coordinate.

Run:  python -I scripts/47_s12v3_build.py            (resumable: per-tissue checkpoints in ckpt/)
      python -I scripts/47_s12v3_build.py --assemble-only

What it does (all numbers come from code in this file; nothing is typed in):
  A. Integrity of the local phenotype tar (size + MD5 vs the GCS object metadata kept by P2.1).
  B. Per tissue (49 matrices): stream the matrix once; (i) DERIVE the id offset from the data
     (matrix id + k in that tissue's .edsite id set, k = -3..+3) and from REDIportal hg38 positions
     (chr1 region); (ii) keep the raw rows within +/-5 bp of each core site; (iii) matrix integrity
     (dup ids, tab counts, min non-NA per row).
  C. Assert one global offset, then look up each core site's row by EXACT id (edsite pos - offset),
     one-to-one per (site, tissue); three-state status; .edsite / signif-pair membership.
  D. Write kidney_editing_levels_v3.tsv (superset of old S12 columns), s12_diff.tsv, offset tables,
     a cross-check against P2.3's core_sites_all_tissues_exact.tsv, claims.tsv.
Write scope: results/phase2/p47_s12v3/ and logs/phase2b_S1C_*.log only.

FIX ROUND 1 (verifier s12 r1): added status_edqtl_conflict / status_low_level flags + status_detail text, per-chromosome
offset table (offset_by_chr.tsv), multi-rule status sensitivity (status_rule_sensitivity*.tsv), column_legend.tsv,
renamed matrix_id_offset_applied -> edsite_pos_minus_matrix_id, reworded the genome-anchor claims (S1C_03/04) with their scope.
Pre-fix outputs are kept in results/phase2/p47_s12v3/archive_pre_fix_r1/.
"""
import sys, os, gzip, tarfile, json, csv, hashlib, base64, time, statistics, collections, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/phase2/p47_s12v3"
CK = OUT / "ckpt"
LOGF = ROOT / "logs/phase2b_S1C_build.log"
TAR = ROOT / "data/edqtl/phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar"
EDX = ROOT / "data/edqtl/extracted"
GCS = ROOT / "results/phase2/p21/verify_sonnet/gcs_phenotype_tar.json"
OLD = ROOT / "results/stageB/kidney_editing_levels.tsv"
RED_WIN = ROOT / "results/phase2/p23_kidney/rediportal_core_windows.tsv"
RED_HEAD = ROOT / "results/phase2/p23_kidney/rediportal_head_region.tsv.gz"
CTX = ROOT / "results/phase2/p23_kidney/core_site_sequence_context.tsv"
P23 = ROOT / "results/phase2/p23_kidney/core_sites_all_tissues_exact.tsv"
P23_REFBASE = ROOT / "results/phase2/p23_kidney/coordinate_refbase_audit.tsv"
KID23 = ROOT / "results/phase2/p23_kidney/kidney_editing_exact.tsv"

# the four core sites (task statement). `gene` is the legacy registry label kept for joins to old S12.
CORE = [("CELA2B", "chr1", 15490612), ("ALDOA", "chr16", 30068553),
        ("DNASE1", "chr16", 3678761), ("RABGEF1", "chr7", 66740097)]
CORE_ID = {g: f"{c}_{p}" for g, c, p in CORE}
KS = list(range(-3, 4))
NEAR_BP = 5
KIDNEY = "Kidney-Cortex"
DET_MIN_RATIO = 0.01     # a sample "shows editing" if ratio >= 0.01 (matrix is 3 dp)
DET_MIN_PCT = 10         # detected if >= 10% of quantified samples show editing (convention inherited from P2.3; not a validated threshold)
LOCUS_NOTE = {
    "CELA2B": "",
    "ALDOA": "",
    "DNASE1": "registry label; edited A is on the TRAP1 strand (PHASE2_DECISION_POINT.md; REDIportal gene field below)",
    "RABGEF1": "registry label; host per PHASE2_DECISION_POINT.md is the antisense lncRNA RP11-792A8.4 (REDIportal gene field below; not re-derived here)",
}
STATUS_DET = "detected"
STATUS_ND = "not detected at available coverage"
STATUS_NA = "not assessed"
CONFLICT_MARK = "edQTL-supported"          # appears in status_detail iff status_edqtl_conflict
LOWLEVEL_MARK = "low-level (median 0)"     # appears in status_detail iff status_low_level
CORE_CHROMS = sorted({c for _, c, _ in CORE})
REDI_SEMANTICS = ("undocumented semantics: flag = the Kidney - Cortex character of REDIportal's sBody 0/1 string (bit order taken from the "
                  "atlas search-page JS array and checked against sTissue in P2.3, results/phase2/p23_kidney/rediportal_provenance.json); "
                  "sBody/PlotsBody meaning is not documented on the download page; not a read-level detection call and not a GTEx call")


def log(msg):
    line = f"[{datetime.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}"
    print(line, flush=True)
    LOGF.parent.mkdir(parents=True, exist_ok=True)
    with open(LOGF, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(p, cols, rows):
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([("" if r.get(c) is None else r.get(c)) for c in cols])


def dsum(xs):
    xs = list(xs)
    if not xs:
        return "n=0"
    return (f"n={len(xs)}, min={min(xs):.4g}, median={statistics.median(xs):.4g}, max={max(xs):.4g}")


def dsum_signed(xs):
    xs = list(xs)
    if not xs:
        return "n=0"
    return (dsum(xs) + f"; sign split: {sum(1 for x in xs if x > 0)} positive, "
            f"{sum(1 for x in xs if x < 0)} negative, {sum(1 for x in xs if x == 0)} zero")


# ---------------------------------------------------------------------------------------------
# A. integrity of the tar
# ---------------------------------------------------------------------------------------------
def tar_integrity():
    ck = CK / "tar_integrity.json"
    if ck.exists():
        return json.load(open(ck))
    g = json.load(open(GCS))
    gcs_md5_hex = base64.b64decode(g["md5Hash"]).hex()
    size = TAR.stat().st_size
    m = md5(TAR)
    d = {"tar": str(TAR.relative_to(ROOT)).replace("\\", "/"), "local_bytes": size, "gcs_size": int(g["size"]),
         "local_md5": m, "gcs_md5_hex": gcs_md5_hex, "gcs_object": g["name"], "gcs_generation": g["generation"],
         "size_match": size == int(g["size"]), "md5_match": m == gcs_md5_hex,
         "note": "GCS metadata json was fetched by P2.1 (results/phase2/p21/verify_sonnet/gcs_phenotype_tar.json); not re-fetched here"}
    assert d["size_match"] and d["md5_match"], d
    json.dump(d, open(ck, "w"), indent=1)
    return d


# ---------------------------------------------------------------------------------------------
# B. per-tissue pass
# ---------------------------------------------------------------------------------------------
def load_edsite(tissue):
    p = EDX / f"{tissue}.edsite.txt.gz"
    ids = set()
    n = bad = 0
    core = {}
    cid = {v: k for k, v in CORE_ID.items()}
    with gzip.open(p, "rt", encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for ln in f:
            a = ln.rstrip("\n").split("\t")
            gid = a[ix["gene_id"]]
            c = a[ix["gene_chr"]]
            s = int(a[ix["gene_start"]])
            e = int(a[ix["gene_end"]])
            if gid != f"{c}_{s}" or s != e:
                bad += 1
            ids.add((c, s))
            n += 1
            if gid in cid:
                core[gid] = {k: a[ix[k]] for k in ("gene_start", "gene_end", "num_var", "variant_id", "rs_id_dbSNP151_GRCh38p7",
                                                   "maf", "pval_nominal", "pval_beta", "qval", "slope", "slope_se")}
    assert len(ids) == n, f"{tissue}: duplicate edsite ids"
    return ids, n, bad, core


def load_signif(tissue):
    p = EDX / f"{tissue}.signif_variant_site_pairs.txt.gz"
    sites = collections.Counter()
    with gzip.open(p, "rt", encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        gi = hdr.index("gene_id")
        for ln in f:
            sites[ln.split("\t")[gi]] += 1
    return len(sites), {CORE_ID[g]: sites.get(CORE_ID[g], 0) for g in CORE_ID}


def load_red_chr1():
    """REDIportal hg38 head-region positions on chr1 (genome-anchored 1-based Position). Last line dropped (chunk may be cut)."""
    pos = set()
    chroms = collections.Counter()
    with gzip.open(RED_HEAD, "rt", encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ci, pi, ri = hdr.index("chrom"), hdr.index("pos"), hdr.index("ref")
        rows = f.read().split("\n")
    rows = [r for r in rows if r][:-1]
    refs = collections.Counter()
    for r in rows:
        a = r.split("\t")
        chroms[a[ci]] += 1
        if a[ci] == "chr1":
            pos.add(int(a[pi]))
            refs[a[ri]] += 1
    return pos, chroms, refs


def process_tissue(tar, m, tissue, red_chr1, red_limit):
    t0 = time.time()
    E, n_ed, ed_bad, ed_core = load_edsite(tissue)
    sig_sites, sig_core = load_signif(tissue)
    Ec = {}
    for c, p in E:
        Ec.setdefault(c, set()).add(p)
    near = {}
    for g, c, p in CORE:
        for mp in range(p - NEAR_BP, p + NEAR_BP + 1):
            near[(c, mp)] = g
    counts = {k: 0 for k in KS}
    pc = {}                                   # per chromosome: [n matrix ids, count at k=-3..+3]
    red_cnt = {-1: 0, 0: 0, 1: 0}
    n_chr1 = 0
    seen = set()
    dup = bad_tabs = n_rows = 0
    min_nn = 10 ** 9
    core_rows = {}
    with tar.extractfile(m) as raw, gzip.GzipFile(fileobj=raw) as fh:
        hdr = fh.readline().rstrip(b"\r\n").split(b"\t")
        assert hdr[0] == b"site", hdr[:2]
        ns = len(hdr) - 1
        for ln in fh:
            n_rows += 1
            i = ln.index(b"\t")
            sid = ln[:i].decode("ascii")
            if sid in seen:
                dup += 1
            seen.add(sid)
            chrom, _, ps = sid.rpartition("_")
            pos = int(ps)
            if ln.count(b"\t") != ns:
                bad_tabs += 1
            nn = ns - ln.count(b"\tNA")
            if nn < min_nn:
                min_nn = nn
            ec = Ec.get(chrom)
            pcc = pc.get(chrom)
            if pcc is None:
                pcc = pc[chrom] = [0] * (1 + len(KS))
            pcc[0] += 1
            if ec is not None:
                for j, k in enumerate(KS):
                    if pos + k in ec:
                        counts[k] += 1
                        pcc[1 + j] += 1
            if chrom == "chr1" and pos < red_limit:
                n_chr1 += 1
                for k in (-1, 0, 1):
                    if pos + k in red_chr1:
                        red_cnt[k] += 1
            g = near.get((chrom, pos))
            if g:
                toks = ln.rstrip(b"\r\n").split(b"\t")[1:]
                vals = []
                for t in toks:
                    vals.append(None if t == b"NA" else float(t))  # float() raises on any unexpected token
                core_rows[f"{g}|{pos}"] = vals
    res = {"tissue": tissue, "n_samples": ns, "n_matrix_rows": n_rows, "n_dup_ids": dup, "n_bad_tab_rows": bad_tabs,
           "min_non_na_per_row": min_nn, "offset_counts": {str(k): v for k, v in counts.items()},
           "n_edsite": n_ed, "n_edsite_idmismatch": ed_bad, "ed_core": ed_core,
           "n_signif_sites": sig_sites, "sig_core": sig_core,
           "n_chr1_in_red_region": n_chr1, "red_counts": {str(k): v for k, v in red_cnt.items()},
           "per_chr": {c: {"n_matrix": v[0], "c": {str(k): v[1 + j] for j, k in enumerate(KS)}} for c, v in pc.items()},
           "n_edsite_by_chr": {c: len(v) for c, v in Ec.items()},
           "core_rows": core_rows, "seconds": round(time.time() - t0, 1)}
    return res


def stage_b():
    CK.mkdir(parents=True, exist_ok=True)
    red_chr1, chroms, refs = load_red_chr1()
    red_limit = max(red_chr1)
    log(f"REDIportal head region: {sum(chroms.values())} records, chroms={dict(chroms)}; chr1 positions={len(red_chr1)}, "
        f"limit(max chr1 pos)={red_limit}; ref bases chr1={dict(refs)}")
    with tarfile.open(TAR) as tar:
        members = sorted([mm for mm in tar.getmembers() if mm.name.endswith(".txt.gz")], key=lambda x: x.name)
        tissues = [mm.name.split("/")[-1].split(".")[0] for mm in members]
        assert len(set(tissues)) == len(tissues)
        ed_t = sorted(p.name.split(".")[0] for p in EDX.glob("*.edsite.txt.gz"))
        sg_t = sorted(p.name.split(".")[0] for p in EDX.glob("*.signif_variant_site_pairs.txt.gz"))
        assert sorted(tissues) == ed_t == sg_t, (len(tissues), len(ed_t), len(sg_t))
        log(f"{len(members)} tissue matrices; tissue sets identical across matrix/.edsite/.signif")
        done = 0
        for j, (mm, t) in enumerate(zip(members, tissues), 1):
            ckf = CK / f"tissue_{t}.json"
            if ckf.exists() and "per_chr" in json.load(open(ckf)):      # checkpoint schema v2 (fix round 1) carries per-chromosome counts
                done += 1
                log(f"[{j}/{len(members)}] {t}: checkpoint exists, skipped")
                continue
            res = process_tissue(tar, mm, t, red_chr1, red_limit)
            tmp = ckf.with_suffix(".tmp")
            json.dump(res, open(tmp, "w"))
            os.replace(tmp, ckf)
            log(f"[{j}/{len(members)}] {t}: rows={res['n_matrix_rows']} samples={res['n_samples']} dups={res['n_dup_ids']} "
                f"badtab={res['n_bad_tab_rows']} minNonNA={res['min_non_na_per_row']} offsets={res['offset_counts']} "
                f"({res['seconds']}s)")
    return tissues


# ---------------------------------------------------------------------------------------------
# C. offset derivation + assembly
# ---------------------------------------------------------------------------------------------
def load_results(tissues):
    return {t: json.load(open(CK / f"tissue_{t}.json")) for t in tissues}


def derive_offset(R):
    rows = []
    bests = set()
    for t in sorted(R):
        r = R[t]
        c = {int(k): v for k, v in r["offset_counts"].items()}
        n = r["n_matrix_rows"]
        order = sorted(c, key=lambda k: -c[k])
        best, second = order[0], order[1]
        fb, fs, f0 = c[best] / n, c[second] / n, c[0] / n
        # matrix ids and edsite ids are each unique within a tissue, so counts[k] cannot exceed min(n_matrix, n_edsite)
        # (Whole-Blood: 32,785 edsite < 70,020 matrix ids -> fraction of MATRIX ids is capped at 0.468); gate on the smaller set
        fsm = c[best] / min(n, r["n_edsite"])
        rc = {int(k): v for k, v in r["red_counts"].items()}
        nr = r["n_chr1_in_red_region"]
        rows.append({"tissue": t, "n_matrix_ids": n, "n_edsite_ids": r["n_edsite"],
                     **{f"n_matrix_id_plus_{k:+d}_in_edsite": c[k] for k in KS},
                     "best_offset": best, "frac_at_best": round(fb, 4), "second_best_offset": second,
                     "frac_at_second": round(fs, 4), "frac_at_0": round(f0, 4),
                     "frac_of_smaller_id_set_at_best": round(fsm, 4),
                     "best_over_second": round(fb / fs, 2) if fs else "",
                     "n_chr1_ids_in_REDIportal_region": nr,
                     "frac_chr1_id_minus1_in_REDIportal": round(rc[-1] / nr, 4) if nr else "",
                     "frac_chr1_id_plus0_in_REDIportal": round(rc[0] / nr, 4) if nr else "",
                     "frac_chr1_id_plus1_in_REDIportal": round(rc[1] / nr, 4) if nr else "",
                     "edsite_id_equals_gene_chr_start_end": r["n_edsite_idmismatch"] == 0,
                     "matrix_dup_ids": r["n_dup_ids"], "rows_with_wrong_tab_count": r["n_bad_tab_rows"],
                     "min_non_NA_per_row": r["min_non_na_per_row"]})
        # per-tissue gates (assert the TRUTH, not absence of known sins)
        assert fsm >= 0.5 and (fs == 0 or fb / fs >= 3), f"{t}: offset not decisive ({fsm:.3f} of smaller set; best/second {fb:.3f}/{fs:.3f})"
        assert nr == 0 or (rc[1] / nr >= 0.9 and rc[1] > 2 * max(rc[0], rc[-1])), f"{t}: REDIportal offset evidence not decisive"
        assert r["n_dup_ids"] == 0 and r["n_bad_tab_rows"] == 0 and r["n_edsite_idmismatch"] == 0, t
        bests.add(best)
    assert len(bests) == 1, f"offset not unique across tissues: {bests}"
    off = bests.pop()
    return off, rows


def chrom_key(c):
    s = c[3:]
    return (0, int(s), "") if s.isdigit() else (1, 0, s)


def derive_offset_by_chr(R, off):
    """Per-chromosome check of the ONE global offset, pooled over tissues (fix round 1: the offset had been derived pooled over
    chromosomes). A chromosome is testable if matrix ids and .edsite ids overlap at some k; testable chromosomes must show `off`
    decisively. Untestable chromosomes are listed with the reason, not asserted."""
    chroms = sorted({c for r in R.values() for c in r["per_chr"]} | {c for r in R.values() for c in r["n_edsite_by_chr"]}, key=chrom_key)
    rows = []
    for c in chroms:
        n_m = sum(r["per_chr"].get(c, {}).get("n_matrix", 0) for r in R.values())
        n_e = sum(r["n_edsite_by_chr"].get(c, 0) for r in R.values())
        cnt = {k: sum(r["per_chr"].get(c, {}).get("c", {}).get(str(k), 0) for r in R.values()) for k in KS}
        n_t_mat = n_t_test = n_t_best = 0
        for r in R.values():
            pcr = r["per_chr"].get(c)
            if not pcr:
                continue
            n_t_mat += 1
            ck = {int(k): v for k, v in pcr["c"].items()}
            if max(ck.values()) > 0:
                n_t_test += 1
                n_t_best += (max(ck, key=lambda k: ck[k]) == off)
        order = sorted(cnt, key=lambda k: -cnt[k])
        best, second = order[0], order[1]
        smaller = min(n_m, n_e)
        if max(cnt.values()) == 0:
            verdict = ("untestable: no .edsite ids on this chromosome in any tissue" if n_e == 0
                       else "untestable: zero overlap of matrix and .edsite ids at every k")
            best_s = ""
        else:
            decisive = (best == off and cnt[best] / smaller >= 0.5 and (cnt[second] == 0 or cnt[best] / cnt[second] >= 3))
            verdict = f"{off:+d} supported (decisive)" if decisive else "NOT DECISIVE"
            best_s = best
            assert decisive, f"{c}: offset not decisive by chromosome (best {best:+d}, counts {cnt}, matrix ids {n_m}, .edsite ids {n_e})"
        rows.append({"chrom": c, "n_tissues_with_matrix_rows": n_t_mat, "n_tissues_testable": n_t_test, "n_tissues_best_offset_equals_applied": n_t_best,
                     "n_matrix_ids_sum_over_tissues": n_m, "n_edsite_ids_sum_over_tissues": n_e,
                     **{f"n_matrix_id_plus_{k:+d}_in_edsite_sum": cnt[k] for k in KS},
                     "best_offset_pooled": best_s,
                     "frac_matrix_ids_at_best": (round(cnt[best] / n_m, 4) if n_m and best_s != "" else ""),
                     "frac_matrix_ids_at_0": (round(cnt[0] / n_m, 4) if n_m and best_s != "" else ""),
                     "best_over_second": (round(cnt[best] / cnt[second], 2) if best_s != "" and cnt[second] else ""),
                     "verdict": verdict})
    byc = {r["chrom"]: r for r in rows}
    for c in CORE_CHROMS:
        assert c in byc and byc[c]["verdict"].startswith(f"{off:+d} supported"), f"core-site chromosome {c} not supported by chromosome: {byc.get(c)}"
    return rows


def load_context():
    ctx = {}
    for r in read_tsv(CTX):
        seq = r["ref_minus12_to_plus12"]
        assert len(seq) == 25 and seq[12] == r["base_at_site"], r
        assert r["ensembl_equals_ucsc"] == "True", r
        ctx[r["gene"]] = {"site": r["site"], "seq": seq}
    return ctx


def load_redi_windows():
    w = {}
    for r in read_tsv(RED_WIN):
        key = (r["core_gene"], int(r["offset_from_edsite"]))
        assert key not in w, key
        assert int(r["pos"]) == int(r["edsite_id"].rpartition("_")[2]) + key[1], r
        w[key] = r
    return w


def core_site_checks(off, ctx, win, R):
    """Genome-base evidence for the offset at the four core sites (no tissue data involved)."""
    rows = []
    for g, c, p in CORE:
        seq = ctx[g]["seq"]
        assert ctx[g]["site"] == CORE_ID[g]
        b = lambda d: seq[12 + d]
        rec0 = win.get((g, 0))
        assert rec0 is not None, f"{g}: no REDIportal record at the exact edsite position"
        assert rec0["ref"] == b(0), (g, rec0["ref"], b(0))
        strand_from_ref = "+" if b(0) == "A" else ("-" if b(0) == "T" else "?")
        assert strand_from_ref == rec0["strand"], (g, strand_from_ref, rec0["strand"])
        mid = p - off
        n_present = {d: sum(1 for t in R if f"{g}|{p + d}" in R[t]["core_rows"]) for d in (-2, -1, 0, 1, 2)}
        rows.append({"gene": g, "edsite_pos": CORE_ID[g], "genome_base_at_edsite_pos_(Ensembl=UCSC,P2.3)": b(0),
                     "REDIportal_ref_at_edsite_pos": rec0["ref"], "REDIportal_strand_at_edsite_pos": rec0["strand"],
                     "REDIportal_gene_at_edsite_pos": rec0["gene"],
                     "base_if_matrix_id_read_as_1based_(pos-1)": b(-1), "base_at_matrix_id_plus1_(pos)": b(0),
                     "edited_base_is_A_or_T_at_matrix_id_plus1": b(0) in "AT",
                     "edited_base_is_A_or_T_at_matrix_id_plus0": b(-1) in "AT",
                     "lookup_matrix_id": f"{c}_{mid}",
                     **{f"n_tissues_with_matrix_id_equal_edsite_pos{d:+d}": n_present[d] for d in (-2, -1, 0, 1, 2)}})
    return rows


def tissue_status(vals):
    q = [v for v in vals if v is not None]
    nq = len(q)
    if nq == 0:
        return STATUS_NA, q
    n_ge = sum(1 for v in q if round(v, 3) >= DET_MIN_RATIO)
    return (STATUS_DET if n_ge * 100 >= nq * DET_MIN_PCT else STATUS_ND), q


def assemble(R, applied_offset, derived_offset, ctx, win):
    """Exact-coordinate rows. `applied_offset` is asserted equal to the data-derived one (mutation hook for the self-test)."""
    assert applied_offset == derived_offset, f"applied offset {applied_offset} != derived {derived_offset}"
    rows = []
    for g, c, p in CORE:
        mpos = p - applied_offset
        rec0 = win[(g, 0)]
        for t in sorted(R):
            r = R[t]
            key = f"{g}|{mpos}"
            vals = r["core_rows"].get(key)   # dict key is unique by construction; dup ids per tissue asserted == 0
            if vals is not None:
                assert len(vals) == r["n_samples"], (g, t)
            status, q = tissue_status(vals) if vals is not None else (STATUS_NA, [])
            row_present = vals is not None
            if row_present and not q:
                status_detail = "matrix row present but all NA"
            else:
                status_detail = {STATUS_DET: f"editing ratio >= {DET_MIN_RATIO} in >= {DET_MIN_PCT}% of quantified samples",
                                 STATUS_ND: f"matrix row present; editing ratio >= {DET_MIN_RATIO} in < {DET_MIN_PCT}% of quantified samples",
                                 STATUS_NA: "no matrix row for the exact id (absence from this coverage-filtered matrix is NOT evidence of no editing)"}[status]
            nq = len(q)
            n_gt0 = sum(1 for v in q if v > 0)
            n_ge = sum(1 for v in q if round(v, 3) >= DET_MIN_RATIO)
            ed = r["ed_core"].get(CORE_ID[g])
            nsig = r["sig_core"][CORE_ID[g]]
            conflict = (status == STATUS_ND and nsig > 0)
            low_level = (status == STATUS_DET and statistics.median(q) == 0)
            if conflict:
                status_detail += (f"; NOTE {CONFLICT_MARK}: GTEx reports {nsig} significant edQTL pair(s) at this site in this tissue "
                                  f"(.edsite q={ed['qval'] if ed else 'NA'}), i.e. genotype-dependent editing; 'not detected' here only means "
                                  f"fewer than {DET_MIN_PCT}% of samples reach {DET_MIN_RATIO} -- it does NOT mean no editing")
            if low_level:
                status_detail += (f"; NOTE {LOWLEVEL_MARK}: the median editing ratio is 0, so at most half of the quantified samples are above 0 "
                                  f"and the {DET_MIN_RATIO} threshold is reached in {n_ge}/{nq}")
            pm3 = sorted(int(k.split("|")[1]) for k in r["core_rows"] if k.startswith(g + "|") and abs(int(k.split("|")[1]) - mpos) <= 3)
            rows.append({
                "gene": g, "edsite_pos": CORE_ID[g], "tissue": t,
                "mean_editing": (round(statistics.mean(q), 4) if nq else ""),
                "n_samples": nq,
                "matched_id": (f"{c}_{mpos}" if row_present else ""),
                "is_kidney": t == KIDNEY,
                "row_key": f"{CORE_ID[g]}|{t}",
                "registry_label_note": LOCUS_NOTE[g],
                "lookup_matrix_id": f"{c}_{mpos}", "edsite_pos_minus_matrix_id": applied_offset,
                "ref_base_GRCh38": rec0["ref"], "edited_strand": rec0["strand"],
                "tissue_status": status, "status_detail": status_detail,
                "status_edqtl_conflict": conflict, "status_low_level": low_level,
                "status_source": f"GTEx v8 edQTL phenotype matrix {t}.20cov.60samps (tar MD5-identical to GTEx object)",
                "n_samples_in_matrix": r["n_samples"],
                "n_quantified": nq, "n_ratio_gt0": (n_gt0 if row_present else ""),
                "n_ratio_ge_0_01": (n_ge if row_present else ""),
                "frac_quantified_ge_0_01": (round(n_ge / nq, 4) if nq else ""),
                "mean_editing_full": (statistics.mean(q) if nq else ""),
                "median_editing": (statistics.median(q) if nq else ""),
                "min_editing": (min(q) if nq else ""), "max_editing": (max(q) if nq else ""),
                "any_sample_gt0": (n_gt0 > 0 if row_present else ""),
                "matrix_ids_present_within_3bp_of_lookup": ";".join(f"{c}_{x}" for x in pm3),
                "in_tissue_edsite_tested": ed is not None,
                "tissue_edsite_num_var": (ed["num_var"] if ed else ""), "tissue_edsite_qval": (ed["qval"] if ed else ""),
                "in_tissue_signif_pairs": nsig > 0,
                "n_signif_pairs_at_site": nsig,
            })
    return rows


def add_kidney_and_redi(rows, win):
    """Site-level columns replicated on every row of the site (kidney status, .edsite membership, REDIportal flag)."""
    kid = {r["gene"]: r for r in rows if r["tissue"] == KIDNEY}
    assert len(kid) == len(CORE)
    for r in rows:
        g = r["gene"]
        k = kid[g]
        w0 = win[(g, 0)]
        nonexact = sorted(off for (gg, off), v in win.items() if gg == g and off != 0 and abs(off) <= 2 and v["kidney_cortex_flag"] == "1")
        r.update({
            "kidney_cortex_status": k["tissue_status"],
            "kidney_cortex_edsite_tested": k["in_tissue_edsite_tested"],
            "kidney_cortex_signif_pairs": k["in_tissue_signif_pairs"],
            "rediportal_record_at_exact_site": True,
            "rediportal_gene_at_exact_site": w0["gene"],
            "rediportal_kidney_cortex_flag": w0["kidney_cortex_flag"],
            "rediportal_kidney_cortex_PlotsBody_raw": w0["kidney_cortex_PlotsBody_raw"],
            "rediportal_flag_semantics": REDI_SEMANTICS,
            "rediportal_nonexact_neighbors_pm2_with_kidney_cortex_flag1_offsets": ";".join(f"{o:+d}" for o in nonexact),
        })
    return rows


OUT_COLS = ["gene", "edsite_pos", "tissue", "mean_editing", "n_samples", "matched_id", "is_kidney",   # = old S12 columns
            "row_key", "registry_label_note", "lookup_matrix_id", "edsite_pos_minus_matrix_id", "ref_base_GRCh38", "edited_strand",
            "tissue_status", "status_detail", "status_edqtl_conflict", "status_low_level", "status_source", "n_samples_in_matrix", "n_quantified", "n_ratio_gt0",
            "n_ratio_ge_0_01", "frac_quantified_ge_0_01", "mean_editing_full", "median_editing", "min_editing", "max_editing",
            "any_sample_gt0", "matrix_ids_present_within_3bp_of_lookup",
            "in_tissue_edsite_tested", "tissue_edsite_num_var", "tissue_edsite_qval", "in_tissue_signif_pairs", "n_signif_pairs_at_site",
            "kidney_cortex_status", "kidney_cortex_edsite_tested", "kidney_cortex_signif_pairs",
            "rediportal_record_at_exact_site", "rediportal_gene_at_exact_site", "rediportal_kidney_cortex_flag",
            "rediportal_kidney_cortex_PlotsBody_raw", "rediportal_flag_semantics",
            "rediportal_nonexact_neighbors_pm2_with_kidney_cortex_flag1_offsets"]


def _tf(x):
    return x is True or x == "True"


def check_status_flags(rows):
    """Assert the TRUTH of the status qualifiers from the fields they derive from (works on in-memory rows and on rows read back from the TSV)."""
    n_conf = n_low = 0
    for r in rows:
        st = r["tissue_status"]
        exp_conf = (st == STATUS_ND and _tf(r["in_tissue_signif_pairs"]))
        med = r["median_editing"]
        exp_low = (st == STATUS_DET and med != "" and float(med) == 0)
        assert _tf(r["status_edqtl_conflict"]) == exp_conf, f"status_edqtl_conflict mismatch at {r['row_key']}"
        assert _tf(r["status_low_level"]) == exp_low, f"status_low_level mismatch at {r['row_key']}"
        assert (CONFLICT_MARK in r["status_detail"]) == exp_conf, f"status_detail conflict note mismatch at {r['row_key']}"
        assert (LOWLEVEL_MARK in r["status_detail"]) == exp_low, f"status_detail low-level note mismatch at {r['row_key']}"
        n_conf += exp_conf
        n_low += exp_low
    return n_conf, n_low


COL_LEGEND = {
    "gene": "Legacy registry label of the core site (kept for joins to the old S12). DNASE1 and RABGEF1 are registry labels only; see registry_label_note.",
    "edsite_pos": "GTEx .edsite site id chr_pos (GRCh38, 1-based). The exact adenosine (or, on the minus strand, thymidine on the reference) that was quantified.",
    "tissue": "GTEx v8 tissue; one of the 49 tissues that have an edQTL level matrix.",
    "mean_editing": "Mean editing ratio over the quantified samples at the exact site, rounded to 4 dp (old S12 column). Blank when not assessed.",
    "n_samples": "Number of samples with a quantified (non-NA) ratio at the exact site (old S12 column; equals n_quantified, NOT n_samples_in_matrix). 0 when not assessed.",
    "matched_id": "Phenotype-matrix row id that was measured (equals lookup_matrix_id; old S12 column). Blank when the matrix has no row for the exact id (not assessed).",
    "is_kidney": "True only for Kidney-Cortex (old S12 column).",
    "row_key": "edsite_pos|tissue; unique per row.",
    "registry_label_note": "Note on the registry label of the site (strand / host-gene caveats from PHASE2_DECISION_POINT.md).",
    "lookup_matrix_id": "Matrix row id looked up = chromosome_(edsite position minus edsite_pos_minus_matrix_id). Matrix ids are 0-based (matrix id + 1 = .edsite id). Present on every row, including rows with no matrix row.",
    "edsite_pos_minus_matrix_id": "The data-derived coordinate offset as an integer: .edsite position minus matrix id (= 1 in all 49 tissues; see offset_derivation.tsv, offset_by_chr.tsv). It is subtracted from the .edsite position to get lookup_matrix_id; it is not a shift added to the position.",
    "ref_base_GRCh38": "Reference base at edsite_pos (REDIportal Ref column; equals the Ensembl and UCSC GRCh38 base, P2.3).",
    "edited_strand": "Strand of the edited A: + when the reference base is A, - when it is T.",
    "tissue_status": "Three-state label. detected: ratio >= 0.01 in >= 10% of quantified samples. not detected at available coverage: a matrix row exists but the rule is not met. not assessed: no matrix row for the exact id (the matrix is coverage-filtered, so absence is not evidence of no editing). The 10% convention is inherited from P2.3 and is not a validated threshold; see status_rule_sensitivity*.tsv.",
    "status_detail": "Plain-language statement of the rule outcome, plus a NOTE when status_edqtl_conflict or status_low_level is True.",
    "status_edqtl_conflict": "True when tissue_status is 'not detected at available coverage' but GTEx reports a significant edQTL for this site in this tissue (in_tissue_signif_pairs). Genotype-dependent editing then exists here, so the label means only that the sample-fraction rule is not met, not that editing is absent.",
    "status_low_level": "True when tissue_status is 'detected' but the median editing ratio is 0, i.e. at most half of the quantified samples are above 0 and the 0.01 threshold is reached in a minority of them.",
    "status_source": "Source matrix for the row (GTEx v8 edQTL phenotype matrix for the tissue; the local tar is MD5-identical to GTEx's object).",
    "n_samples_in_matrix": "Number of sample columns in the tissue's matrix.",
    "n_quantified": "Non-NA samples at the exact row (0 when there is no row).",
    "n_ratio_gt0": "Quantified samples with ratio > 0 (blank when no row).",
    "n_ratio_ge_0_01": "Quantified samples with ratio >= 0.01 (matrix values have 3 dp; blank when no row).",
    "frac_quantified_ge_0_01": "n_ratio_ge_0_01 / n_quantified.",
    "mean_editing_full": "Unrounded mean over quantified samples.",
    "median_editing": "Median over quantified samples.",
    "min_editing": "Minimum over quantified samples.",
    "max_editing": "Maximum over quantified samples.",
    "any_sample_gt0": "True if any quantified sample has ratio > 0 (blank when no row).",
    "matrix_ids_present_within_3bp_of_lookup": "Other matrix ids in this tissue within 3 bp of the lookup id (neighbouring positions; listed for transparency, never used for values).",
    "in_tissue_edsite_tested": "True if the site has a row in the tissue's .edsite file (the site was tested for edQTLs). Tested does not imply edited or detected.",
    "tissue_edsite_num_var": "num_var column of the tissue's .edsite row (blank if not tested).",
    "tissue_edsite_qval": "qval column of the tissue's .edsite row (blank if not tested).",
    "in_tissue_signif_pairs": "True if the site has at least one significant variant-site pair in the tissue's signif_variant_site_pairs file.",
    "n_signif_pairs_at_site": "Number of significant variant-site pairs at the site in the tissue.",
    "kidney_cortex_status": "tissue_status of the same site in Kidney-Cortex (site-level value, repeated on every row of the site).",
    "kidney_cortex_edsite_tested": "in_tissue_edsite_tested for Kidney-Cortex (repeated on every row of the site).",
    "kidney_cortex_signif_pairs": "in_tissue_signif_pairs for Kidney-Cortex (repeated on every row of the site).",
    "rediportal_record_at_exact_site": "True: REDIportal has a record at the exact .edsite position (asserted at build).",
    "rediportal_gene_at_exact_site": "REDIportal gene field at the exact position.",
    "rediportal_kidney_cortex_flag": "REDIportal Kidney - Cortex flag at the exact position (undocumented semantics; see rediportal_flag_semantics). Not a read-level detection call and not a GTEx call.",
    "rediportal_kidney_cortex_PlotsBody_raw": "Raw PlotsBody string for the Kidney - Cortex entry as parsed in P2.3.",
    "rediportal_flag_semantics": "Statement of what the REDIportal flag is and is not.",
    "rediportal_nonexact_neighbors_pm2_with_kidney_cortex_flag1_offsets": "Offsets (within +/-2 bp, excluding 0) of neighbouring REDIportal records whose Kidney - Cortex flag is 1; empty if none.",
}


def check_legend():
    miss = [c for c in OUT_COLS if c not in COL_LEGEND]
    extra = [c for c in COL_LEGEND if c not in OUT_COLS]
    assert not miss and not extra, f"column legend does not match OUT_COLS: missing {miss}, extra {extra}"


RULE_NAMES = ["main_ge0.01_in_ge10pct", "any_sample_gt0", "median_gt0", "ge0.01_in_ge5pct", "ge0.01_in_ge20pct"]


def rule_calls(r):
    nq, ge, gt0, med = int(r["n_quantified"]), int(r["n_ratio_ge_0_01"]), int(r["n_ratio_gt0"]), float(r["median_editing"])
    return {RULE_NAMES[0]: ge * 100 >= nq * DET_MIN_PCT, RULE_NAMES[1]: gt0 > 0, RULE_NAMES[2]: med > 0,
            RULE_NAMES[3]: ge * 100 >= nq * 5, RULE_NAMES[4]: ge * 100 >= nq * 20}


def sensitivity_tables(rows_f):
    """Detected / not detected under alternative rules, over ASSESSED rows only. The main-rule column is reconciled with tissue_status."""
    per = []
    for r in rows_f:
        if r["tissue_status"] == STATUS_NA:
            continue
        calls = rule_calls(r)
        assert calls[RULE_NAMES[0]] == (r["tissue_status"] == STATUS_DET), f"main rule reconciliation failed at {r['row_key']}"
        per.append({"gene": r["gene"], "edsite_pos": r["edsite_pos"], "tissue": r["tissue"], "n_quantified": r["n_quantified"],
                    "n_ratio_gt0": r["n_ratio_gt0"], "n_ratio_ge_0_01": r["n_ratio_ge_0_01"], "median_editing": r["median_editing"],
                    "max_editing": r["max_editing"], "status_main_rule": r["tissue_status"],
                    **{f"detected_{n}": calls[n] for n in RULE_NAMES}})
    agg = []
    for g, _, _ in CORE:
        gr = [p for p in per if p["gene"] == g]
        agg.append({"gene": g, "n_assessed_tissues": len(gr),
                    **{f"n_detected_{n}": sum(1 for p in gr if p[f"detected_{n}"]) for n in RULE_NAMES},
                    "n_detected_main_with_median_0": sum(1 for p in gr if p[f"detected_{RULE_NAMES[0]}"] and float(p["median_editing"]) == 0)})
    txt = "; ".join(f"{a['gene']}: {a['n_assessed_tissues']} assessed tissues, detected under main/any>0/median>0/>=5%/>=20% = "
                    + "/".join(str(a[f"n_detected_{n}"]) for n in RULE_NAMES) + f" (main-rule detected with median 0: {a['n_detected_main_with_median_0']})"
                    for a in agg)
    return per, agg, txt


def sort_rows(rows):
    gi = {g: i for i, (g, _, _) in enumerate(CORE)}
    return sorted(rows, key=lambda r: (gi[r["gene"]], r["tissue_status"] == STATUS_NA,
                                       -(r["mean_editing_full"] if r["mean_editing_full"] != "" else 0), r["tissue"]))


# ---------------------------------------------------------------------------------------------
# D. diff vs old S12, cross-check vs P2.3
# ---------------------------------------------------------------------------------------------
def diff_old(new_rows, off, win):
    old = read_tsv(OLD)
    okey = {}
    for r in old:
        k = (r["gene"], r["edsite_pos"], r["tissue"])
        assert k not in okey, f"old S12 duplicate key {k}"
        okey[k] = r
    nkey = {}
    for r in new_rows:
        k = (r["gene"], r["edsite_pos"], r["tissue"])
        assert k not in nkey, f"new duplicate key {k}"
        nkey[k] = r
    assert set(okey) <= set(nkey), "old S12 has rows outside the 4 x 49 grid"
    out = []
    for k in sorted(nkey, key=lambda k: ([g for g, _, _ in CORE].index(k[0]), k[2])):
        n = nkey[k]
        o = okey.get(k)
        P = int(n["edsite_pos"].rpartition("_")[2])
        row = {"row_key": n["row_key"], "gene": k[0], "edsite_pos": k[1], "tissue": k[2],
               "in_old_S12": o is not None, "in_new_v3": True, "new_status": n["tissue_status"],
               "new_lookup_matrix_id": n["lookup_matrix_id"], "new_mean_editing": n["mean_editing"], "new_n_samples": n["n_samples"]}
        if o is not None:
            om = int(o["matched_id"].rpartition("_")[2])
            same = (om + off == P)
            w = win.get((k[0], om + off - P))
            row.update({"old_matched_id": o["matched_id"], "old_matched_id_plus_offset_as_edsite_pos": f"{o['matched_id'].rpartition('_')[0]}_{om + off}",
                        "old_row_is_same_adenosine": same,
                        "old_matched_site_REDIportal_ref_strand": (f"{w['ref']}>{w['ed']} {w['strand']}" if w else ""),
                        "old_mean_editing": o["mean_editing"], "old_n_samples": o["n_samples"]})
            if n["tissue_status"] == STATUS_NA:
                cls = "INCONSISTENT" if same else "old row measured a different adenosine; exact site not assessed in this tissue"
                delta = ""
            else:
                delta = round(float(n["mean_editing"]) - float(o["mean_editing"]), 4)
                if same:
                    cls = "unchanged" if (delta == 0 and int(o["n_samples"]) == int(n["n_samples"])) else "same adenosine, value differs"
                else:
                    cls = "replaced: old row measured a different adenosine"
            row["delta_mean_new_minus_old"] = delta
            row["change_class"] = cls
        else:
            row.update({"old_matched_id": "", "old_matched_id_plus_offset_as_edsite_pos": "", "old_row_is_same_adenosine": "",
                        "old_matched_site_REDIportal_ref_strand": "", "old_mean_editing": "", "old_n_samples": "",
                        "delta_mean_new_minus_old": ""})
            row["change_class"] = ("new row: exact site quantified, absent from old S12" if n["tissue_status"] != STATUS_NA
                                   else "no old row; not assessed (absence unchanged)")
        out.append(row)
    return out, len(old)


DIFF_COLS = ["row_key", "gene", "edsite_pos", "tissue", "in_old_S12", "in_new_v3", "old_matched_id",
             "old_matched_id_plus_offset_as_edsite_pos", "old_row_is_same_adenosine", "old_matched_site_REDIportal_ref_strand",
             "old_mean_editing", "old_n_samples", "new_lookup_matrix_id", "new_status", "new_mean_editing", "new_n_samples",
             "delta_mean_new_minus_old", "change_class"]


def crosscheck_p23(new_rows):
    p23 = read_tsv(P23)
    pk = {}
    for r in p23:
        k = (r["gene"], r["edsite_id"], r["tissue"])
        assert k not in pk, f"P2.3 duplicate key {k}"
        pk[k] = r
    nk = {(r["gene"], r["edsite_pos"], r["tissue"]): r for r in new_rows}
    assert len(nk) == len(new_rows)
    only_new = set(nk) - set(pk)
    only_p23 = set(pk) - set(nk)
    prefix = {STATUS_DET: "detected", STATUS_ND: "not detected at available coverage", STATUS_NA: "not assessed"}

    def num(x):
        return None if x in ("", None) else float(x)

    diffs = []
    n_cmp = 0
    for k in sorted(set(nk) & set(pk)):
        n, p = nk[k], pk[k]
        n_cmp += 1
        chk = []
        if not p["matrix_status"].startswith(prefix[n["tissue_status"]]):
            chk.append(("status", n["tissue_status"], p["matrix_status"][:40]))
        if p["resolved_matrix_id"] != n["lookup_matrix_id"]:
            chk.append(("lookup_id", n["lookup_matrix_id"], p["resolved_matrix_id"]))
        if int(p["n_samples_in_matrix"]) != int(n["n_samples_in_matrix"]):
            chk.append(("n_samples_in_matrix", n["n_samples_in_matrix"], p["n_samples_in_matrix"]))
        if int(p["n_quantified"]) != int(n["n_quantified"]):
            chk.append(("n_quantified", n["n_quantified"], p["n_quantified"]))
        for a, b in (("n_ratio_gt0", "n_ratio_gt0"), ("n_ratio_ge_0_01", "n_ratio_ge_0_01")):
            if num(p[a]) != num(n[b]):
                chk.append((a, n[b], p[a]))
        for a, b, tol in (("mean", "mean_editing_full", 6e-6), ("median", "median_editing", 6e-6), ("max", "max_editing", 6e-6)):
            x, y = num(p[a]), num(n[b])
            if (x is None) != (y is None) or (x is not None and abs(x - y) > tol):
                chk.append((a, n[b], p[a]))
        if (p["in_edsite"] == "True") != n["in_tissue_edsite_tested"]:
            chk.append(("in_edsite", n["in_tissue_edsite_tested"], p["in_edsite"]))
        if (p["in_signif_pairs"] == "True") != n["in_tissue_signif_pairs"]:
            chk.append(("in_signif_pairs", n["in_tissue_signif_pairs"], p["in_signif_pairs"]))
        for c, mine, theirs in chk:
            diffs.append({"source_file": "core_sites_all_tissues_exact.tsv", "gene": k[0], "edsite_pos": k[1], "tissue": k[2],
                          "field": c, "v3": mine, "p23": theirs})
    # second P2.3 file: site-level Kidney-Cortex table (carries the REDIportal flag fields)
    ke = read_tsv(KID23)
    assert len(ke) == len(CORE) and len({r["gene"] for r in ke}) == len(CORE)
    n_cmp_k = 0
    for p in ke:
        k = (p["gene"], p["edsite_id"], KIDNEY)
        n = nk[k]
        n_cmp_k += 1
        chk = []
        pairs = [("resolved_matrix_id", "lookup_matrix_id"), ("n_kidney_samples_in_matrix", "n_samples_in_matrix"),
                 ("n_quantified", "n_quantified"), ("n_ratio_gt0", "n_ratio_gt0"), ("n_ratio_ge_0_01", "n_ratio_ge_0_01"),
                 ("kidney_edsite_num_var", "tissue_edsite_num_var"), ("kidney_edsite_qval", "tissue_edsite_qval"),
                 ("ref_base_GRCh38", "ref_base_GRCh38"), ("edited_strand_from_ref", "edited_strand"),
                 ("rediportal_gene", "rediportal_gene_at_exact_site"), ("rediportal_kidney_cortex_flag", "rediportal_kidney_cortex_flag"),
                 ("rediportal_kidney_cortex_PlotsBody_raw", "rediportal_kidney_cortex_PlotsBody_raw")]
        for a, b in pairs:
            if str(p[a]) != str(n[b]):
                chk.append((a, n[b], p[a]))
        for a, b in (("mean_ratio", "mean_editing_full"), ("median_ratio", "median_editing"), ("max_ratio", "max_editing")):
            x, y = num(p[a]), num(n[b])
            if (x is None) != (y is None) or (x is not None and abs(x - y) > 6e-6):
                chk.append((a, n[b], p[a]))
        if not p["kidney_status"].startswith(prefix[n["tissue_status"]]):
            chk.append(("kidney_status", n["tissue_status"], p["kidney_status"][:40]))
        if (p["kidney_edsite_tested"] == "True") != n["in_tissue_edsite_tested"]:
            chk.append(("kidney_edsite_tested", n["in_tissue_edsite_tested"], p["kidney_edsite_tested"]))
        if (p["kidney_signif_pairs"] not in ("", "False", "0")) != n["in_tissue_signif_pairs"]:
            chk.append(("kidney_signif_pairs", n["in_tissue_signif_pairs"], p["kidney_signif_pairs"]))
        for c, mine, theirs in chk:
            diffs.append({"source_file": "kidney_editing_exact.tsv", "gene": k[0], "edsite_pos": k[1], "tissue": k[2],
                          "field": c, "v3": mine, "p23": theirs})
    return {"n_p23": len(pk), "n_v3": len(nk), "n_compared": n_cmp, "n_compared_kidney_file": n_cmp_k,
            "only_in_v3": len(only_new), "only_in_p23": len(only_p23), "diffs": diffs}


def p23_refbase_summary():
    """Read P2.3's genome-base audit (chr1 REDIportal head region; Ensembl GRCh38 sequence). Returns {(id_set, d): (n_A_or_T, n)}."""
    out = {}
    for r in read_tsv(P23_REFBASE):
        if r["id_set"] in ("edsite_union_49_tissues", "matrix_union_49_tissues"):
            n = int(r["n"])
            at = int(r["n_ref_A"]) + int(r["n_ref_T"])
            assert abs(at / n - float(r["frac_A_or_T"])) < 5e-5, r
            out[(r["id_set"], int(r["offset_added_to_id"]))] = (at, n)
    assert len(out) == 6, out
    # P2.3 claim C78 and its mirror: A/T in every case at the correct position, far from all A/T at the wrong ones
    assert out[("edsite_union_49_tissues", 0)][0] == out[("edsite_union_49_tissues", 0)][1]
    assert out[("matrix_union_49_tissues", 1)][0] == out[("matrix_union_49_tissues", 1)][1]
    return out


# ---------------------------------------------------------------------------------------------
# claims
# ---------------------------------------------------------------------------------------------
def build_claims(integ, off, off_rows, chk_rows, rows, diff_rows, n_old, xc, ctx_n, R, sens, chr_rows, rb, red_limit):
    C = []

    def add(cid, claim, value, src, loc):
        C.append({"claim_id": cid, "claim": claim, "value": value, "source_file": src, "source_row_or_column": loc})
    nt = len(R)
    add("S1C_01", "Phenotype tar is byte-identical to GTEx's object (size and MD5 vs GCS metadata)",
        f"local bytes={integ['local_bytes']} (GCS {integ['gcs_size']}); MD5 {integ['local_md5']} == GCS {integ['gcs_md5_hex']}",
        "results/phase2/p47_s12v3/integrity.json", "tar_integrity")
    bf = [float(r["frac_at_best"]) for r in off_rows]
    f0 = [float(r["frac_at_0"]) for r in off_rows]
    add("S1C_02", "Data-derived id offset: matrix id + k is in the tissue's .edsite id set; best k per tissue",
        f"best k = {off:+d} in {sum(1 for r in off_rows if int(r['best_offset']) == off)}/{nt} tissues; fraction of matrix ids at best k: {dsum(bf)}; "
        f"fraction of the smaller id set at best k: {dsum([float(r['frac_of_smaller_id_set_at_best']) for r in off_rows])}; "
        f"fraction at k=0: {dsum(f0)}; best/second ratio: {dsum([float(r['best_over_second']) for r in off_rows])}",
        "results/phase2/p47_s12v3/offset_derivation.tsv", "best_offset, frac_at_best, frac_at_0, best_over_second")
    r1 = [float(r["frac_chr1_id_plus1_in_REDIportal"]) for r in off_rows]
    r0 = [float(r["frac_chr1_id_plus0_in_REDIportal"]) for r in off_rows]
    rm = [float(r["frac_chr1_id_minus1_in_REDIportal"]) for r in off_rows]
    n1 = [int(r["n_chr1_ids_in_REDIportal_region"]) for r in off_rows]
    add("S1C_03", f"Genome-anchored check, chr1 REDIportal head region only (chr1 positions <= {red_limit}): fraction of the tissue's chr1 matrix ids in that region whose id+k is a REDIportal hg38 position",
        f"chr1 matrix ids in region per tissue: {dsum(n1)}; k=+1: {dsum(r1)}; k=0: {dsum(r0)}; k=-1: {dsum(rm)}. Scope: chr1 head region only; "
        f"the other chromosomes are covered by the .edsite overlap by chromosome (S1C_03b), not by REDIportal",
        "results/phase2/p47_s12v3/offset_derivation.tsv", "n_chr1_ids_in_REDIportal_region, frac_chr1_id_plus1/plus0/minus1_in_REDIportal")
    tst = [r for r in chr_rows if r["verdict"].startswith(f"{off:+d} supported")]
    unt = [r for r in chr_rows if r["verdict"].startswith("untestable")]
    sb = sum(int(r["n_tissues_best_offset_equals_applied"]) for r in tst)
    stt = sum(int(r["n_tissues_testable"]) for r in tst)
    worst = min(tst, key=lambda r: int(r["n_tissues_best_offset_equals_applied"]) / int(r["n_tissues_testable"]))
    add("S1C_03b", "Offset by chromosome: matrix id + k in the .edsite id set, pooled over the 49 tissues, per chromosome (testable = some overlap at some k)",
        f"{len(chr_rows)} chromosomes seen; {len(tst)} testable, all with best k = {off:+d} and decisive ({', '.join(r['chrom'] for r in tst)}); "
        f"fraction of matrix ids at k={off:+d} over testable chromosomes: {dsum([float(r['frac_matrix_ids_at_best']) for r in tst])}; "
        f"at k=0: {dsum([float(r['frac_matrix_ids_at_0']) for r in tst])}; best/second: {dsum([float(r['best_over_second']) for r in tst if r['best_over_second'] != ''])}; "
        f"chromosome x tissue pairs with best k = {off:+d}: {sb}/{stt} (lowest per-chromosome share {worst['chrom']} "
        f"{worst['n_tissues_best_offset_equals_applied']}/{worst['n_tissues_testable']}); core-site chromosomes {', '.join(CORE_CHROMS)} are testable and {off:+d}. "
        f"UNTESTABLE: " + ("; ".join(f"{r['chrom']} ({r['n_matrix_ids_sum_over_tissues']} matrix ids, {r['n_edsite_ids_sum_over_tissues']} .edsite ids: {r['verdict']})" for r in unt) or "none"),
        "results/phase2/p47_s12v3/offset_by_chr.tsv", "verdict, frac_matrix_ids_at_best, frac_matrix_ids_at_0, best_over_second, n_tissues_testable, n_tissues_best_offset_equals_applied")
    ok1 = sum(1 for r in chk_rows if r["edited_base_is_A_or_T_at_matrix_id_plus1"] == "True")
    ok0 = sum(1 for r in chk_rows if r["edited_base_is_A_or_T_at_matrix_id_plus0"] == "True")
    add("S1C_04", "Consistency check at the four core sites only: genome base is A/T at (matrix id + 1) but not at the matrix id read as a 1-based position (4 sites = low power; not the genome anchor, see S1C_04b)",
        f"A/T at matrix id+1: {ok1}/4; A/T at matrix id as 1-based pos: {ok0}/4; bases at pos-1 = "
        + ",".join(r["base_if_matrix_id_read_as_1based_(pos-1)"] for r in chk_rows) + "; bases at pos = "
        + ",".join(r["genome_base_at_edsite_pos_(Ensembl=UCSC,P2.3)"] for r in chk_rows),
        "results/phase2/p47_s12v3/offset_core_site_checks.tsv", "base_if_matrix_id_read_as_1based_(pos-1), base_at_matrix_id_plus1_(pos)")
    fr = lambda s, d: f"{rb[(s, d)][0]}/{rb[(s, d)][1]} ({rb[(s, d)][0] / rb[(s, d)][1]:.4f})"
    add("S1C_04b", "Genome-base anchor of the offset (P2.3 audit, read here from its output file; chr1 REDIportal head region only; Ensembl GRCh38 sequence): fraction of ids whose genome base at id+d is A or T",
        f".edsite ids (union over 49 tissues): d=-1 {fr('edsite_union_49_tissues', -1)}; d=0 {fr('edsite_union_49_tissues', 0)}; d=+1 {fr('edsite_union_49_tissues', 1)}. "
        f"matrix ids (union): d=-1 {fr('matrix_union_49_tissues', -1)}; d=0 {fr('matrix_union_49_tissues', 0)}; d=+1 {fr('matrix_union_49_tissues', 1)}. "
        f"Scope: chr1 head region only; this audit was produced by P2.3, not regenerated here",
        "results/phase2/p23_kidney/coordinate_refbase_audit.tsv", "id_set, offset_added_to_id, n_ref_A + n_ref_T over n")
    add("S1C_05", "Matrix integrity over all tissues: no duplicate ids, consistent tab counts, minimum non-NA samples per row",
        f"dup ids total={sum(int(r['matrix_dup_ids']) for r in off_rows)}; rows with wrong tab count={sum(int(r['rows_with_wrong_tab_count']) for r in off_rows)}; "
        f"min non-NA per row across tissues: {dsum([int(r['min_non_NA_per_row']) for r in off_rows])} (non-NA counted as tokens not equal to 'NA'; core rows parsed strictly)",
        "results/phase2/p47_s12v3/offset_derivation.tsv", "matrix_dup_ids, rows_with_wrong_tab_count, min_non_NA_per_row")
    st = collections.Counter(r["tissue_status"] for r in rows)
    add("S1C_06", "v3 table size, three-state status counts (4 sites x tissues) and status qualifiers",
        f"{len(rows)} rows = 4 sites x {nt} tissues; " + "; ".join(f"{k}: {v}" for k, v in sorted(st.items()))
        + f"; status_edqtl_conflict=True: {sum(1 for r in rows if r['status_edqtl_conflict'] == 'True')}; status_low_level=True: {sum(1 for r in rows if r['status_low_level'] == 'True')}",
        "results/phase2/p47_s12v3/kidney_editing_levels_v3.tsv", "tissue_status, status_edqtl_conflict, status_low_level")
    nd = [r for r in rows if r["tissue_status"] == STATUS_ND]
    cf = [r for r in rows if r["status_edqtl_conflict"] == "True"]
    add("S1C_15", "'Not detected at available coverage' rows that carry a significant edQTL at the same site and tissue (status_edqtl_conflict): the label there means only that the sample-fraction rule is not met",
        f"{len(cf)} of {len(nd)} 'not detected' rows; {sum(1 for r in nd if r['in_tissue_edsite_tested'] == 'True')} of {len(nd)} 'not detected' rows are .edsite-tested at all (tested does not imply edited); "
        + "; ".join(f"{r['gene']} {r['tissue']}: n_quantified={r['n_quantified']}, n>=0.01={r['n_ratio_ge_0_01']}, mean={float(r['mean_editing_full']):.4g}, max={r['max_editing']}, "
                    f"n_signif_pairs={r['n_signif_pairs_at_site']}, .edsite qval={r['tissue_edsite_qval']}" for r in cf)
        + "; Kidney-Cortex rows affected: " + str(sum(1 for r in cf if r["tissue"] == KIDNEY)),
        "results/phase2/p47_s12v3/kidney_editing_levels_v3.tsv", "status_edqtl_conflict==True: n_quantified, n_ratio_ge_0_01, mean_editing_full, n_signif_pairs_at_site, tissue_edsite_qval")
    ll = [r for r in rows if r["status_low_level"] == "True"]
    det = [r for r in rows if r["tissue_status"] == STATUS_DET]
    add("S1C_16", "'Detected' rows whose median editing ratio is 0 (status_low_level): detection rests on at most half of the quantified samples",
        f"{len(ll)} of {len(det)} detected rows; by gene: " + ", ".join(f"{g}: {sum(1 for r in ll if r['gene'] == g)}/{sum(1 for r in det if r['gene'] == g)}" for g, _, _ in CORE)
        + f"; mean_editing_full over the flagged rows: {dsum([float(r['mean_editing_full']) for r in ll])}",
        "results/phase2/p47_s12v3/kidney_editing_levels_v3.tsv", "status_low_level==True: mean_editing_full; tissue_status==detected")
    for g, _, _ in CORE:
        gr = [r for r in rows if r["gene"] == g]
        c = collections.Counter(r["tissue_status"] for r in gr)
        asm = [r for r in gr if r["tissue_status"] != STATUS_NA]
        add(f"S1C_07_{g}", f"{g} ({CORE_ID[g]}): tissues by status and distribution of mean editing over assessed tissues",
            f"detected={c[STATUS_DET]}, not detected at available coverage={c[STATUS_ND]}, not assessed={c[STATUS_NA]}; "
            f"mean_editing over {len(asm)} assessed tissues: {dsum([float(r['mean_editing_full']) for r in asm])}; "
            f"n_quantified over assessed tissues: {dsum([int(r['n_quantified']) for r in asm])}",
            "results/phase2/p47_s12v3/kidney_editing_levels_v3.tsv", f"gene=={g}: tissue_status, mean_editing_full, n_quantified")
    for g, _, _ in CORE:
        k = [r for r in rows if r["gene"] == g and r["tissue"] == KIDNEY][0]
        add(f"S1C_08_{g}", f"{g} in Kidney-Cortex (exact coordinate)",
            f"status={k['tissue_status']}; lookup id {k['lookup_matrix_id']}; n_samples_in_matrix={k['n_samples_in_matrix']}; n_quantified={k['n_quantified']}; "
            f"n>0={k['n_ratio_gt0']}; n>=0.01={k['n_ratio_ge_0_01']}; mean={k['mean_editing_full']}; median={k['median_editing']}; "
            f"min={k['min_editing']}; max={k['max_editing']}; Kidney-Cortex .edsite tested={k['in_tissue_edsite_tested']} "
            f"(num_var={k['tissue_edsite_num_var']}, qval={k['tissue_edsite_qval']}); Kidney-Cortex signif pairs={k['in_tissue_signif_pairs']}; "
            f"REDIportal exact-site kidney-cortex flag={k['rediportal_kidney_cortex_flag']} (PlotsBody raw {k['rediportal_kidney_cortex_PlotsBody_raw']}; "
            f"flag semantics undocumented, see column rediportal_flag_semantics); non-exact neighbors within 2 bp with flag 1: "
            f"{k['rediportal_nonexact_neighbors_pm2_with_kidney_cortex_flag1_offsets'] or 'none'}",
            "results/phase2/p47_s12v3/kidney_editing_levels_v3.tsv", f"gene=={g}, tissue=={KIDNEY}")
    cc = collections.Counter(r["change_class"] for r in diff_rows)
    add("S1C_09", "Old S12 rows vs exact coordinate: counts per change class",
        f"old S12 rows={n_old}; " + "; ".join(f"{k}: {v}" for k, v in sorted(cc.items())),
        "results/phase2/p47_s12v3/s12_diff.tsv", "change_class")
    for g, _, _ in CORE:
        gd = [r for r in diff_rows if r["gene"] == g and r["in_old_S12"] == "True"]
        gc = collections.Counter(r["change_class"] for r in gd)
        add(f"S1C_10_{g}", f"{g}: old S12 rows by change class", f"old rows={len(gd)}; " + "; ".join(f"{k}: {v}" for k, v in sorted(gc.items())),
            "results/phase2/p47_s12v3/s12_diff.tsv", f"gene=={g}: change_class")
    dd = [float(r["delta_mean_new_minus_old"]) for r in diff_rows if r["change_class"].startswith("replaced")]
    add("S1C_11", "Mean-editing change (new minus old) over old rows that measured a different adenosine and were replaced",
        dsum_signed(dd), "results/phase2/p47_s12v3/s12_diff.tsv", "delta_mean_new_minus_old where change_class starts 'replaced'")
    for g in ("CELA2B", "RABGEF1"):
        gr = [r for r in diff_rows if r["gene"] == g and r["change_class"].startswith("replaced")]
        wsites = sorted({r["old_matched_id_plus_offset_as_edsite_pos"] + " " + r["old_matched_site_REDIportal_ref_strand"] for r in gr})
        add(f"S1C_11_{g}", f"{g}: rows where the old S12 measured a different adenosine -- old vs exact mean editing and the old site's identity",
            f"n rows={len(gr)}; old mean: {dsum([float(r['old_mean_editing']) for r in gr])}; exact mean: {dsum([float(r['new_mean_editing']) for r in gr])}; "
            f"delta (exact - old): {dsum_signed([float(r['delta_mean_new_minus_old']) for r in gr])}; old matched site(s) as .edsite coordinate with REDIportal ref>ed strand: {'; '.join(wsites)}",
            "results/phase2/p47_s12v3/s12_diff.tsv", f"gene=={g}, change_class starts 'replaced': old_mean_editing, new_mean_editing, delta_mean_new_minus_old, old_matched_site_REDIportal_ref_strand")
    uu = [r for r in diff_rows if r["change_class"] == "unchanged"]
    add("S1C_12", "Old rows that already measured the exact adenosine reproduce exactly (mean to 4 dp and n)",
        f"{len(uu)} rows unchanged; 'same adenosine, value differs' = {cc.get('same adenosine, value differs', 0)}; INCONSISTENT = {cc.get('INCONSISTENT', 0)}",
        "results/phase2/p47_s12v3/s12_diff.tsv", "change_class")
    add("S1C_13", "Cross-check against P2.3 core_sites_all_tissues_exact.tsv (status, lookup id, n_quantified, n>0, n>=0.01, mean, median, max, edsite/signif membership) and kidney_editing_exact.tsv (adds REDIportal flag, ref base, strand)",
        f"rows P2.3={xc['n_p23']}, v3={xc['n_v3']}, compared={xc['n_compared']} (+{xc['n_compared_kidney_file']} Kidney-Cortex rows vs kidney_editing_exact.tsv), only-in-v3={xc['only_in_v3']}, only-in-P2.3={xc['only_in_p23']}, "
        f"field-level differences={len(xc['diffs'])}",
        "results/phase2/p47_s12v3/crosscheck_vs_p23.tsv", "field/v3/p23 (header-only if no differences)")
    add("S1C_14", "Sensitivity of the 'detected' label to the detection rule (main: ratio >= 0.01 in >= 10% of quantified samples; alternatives: any sample > 0; median > 0; >= 0.01 in >= 5%; >= 0.01 in >= 20%), assessed tissues only",
        sens, "results/phase2/p47_s12v3/status_rule_sensitivity_by_gene.tsv", "n_detected_<rule> columns (per-row calls in status_rule_sensitivity.tsv)")
    return C


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    CK.mkdir(parents=True, exist_ok=True)
    log("=== 47_s12v3_build start ===")
    integ = tar_integrity()
    log(f"tar integrity: size_match={integ['size_match']} md5_match={integ['md5_match']}")
    with open(OUT / "integrity.json", "w", newline="\n") as fj:      # newline="\n": Windows text mode would otherwise write CRLF
        json.dump({"tar": integ, "script_sha256": sha256(Path(__file__)), "run": str(datetime.datetime.now())}, fj, indent=1)
    if "--assemble-only" in sys.argv:
        tissues = sorted(p.stem.replace("tissue_", "") for p in CK.glob("tissue_*.json"))
    else:
        tissues = stage_b()
    assert len(tissues) == 49, len(tissues)
    R = load_results(tissues)
    off, off_rows = derive_offset(R)
    log(f"DERIVED OFFSET (matrix id + k = .edsite id) = {off:+d} in all {len(R)} tissues")
    assert off == 1, "derived offset differs from the +1 reported by P2.1/P2.3: investigate before proceeding"
    chr_rows = derive_offset_by_chr(R, off)
    log("offset by chromosome: " + "; ".join(f"{r['chrom']}:{r['verdict'].split(' ')[0]}" for r in chr_rows))
    rb = p23_refbase_summary()
    red_limit = max(load_red_chr1()[0])
    ctx = load_context()
    win = load_redi_windows()
    chk_rows = core_site_checks(off, ctx, win, R)
    # the core-site genome-base gate: asserts the TRUTH (exact-site base is A/T on all four; matrix-id-as-1-based is not)
    assert all(r["edited_base_is_A_or_T_at_matrix_id_plus1"] for r in chk_rows)
    assert not all(r["edited_base_is_A_or_T_at_matrix_id_plus0"] for r in chk_rows)
    rows = assemble(R, off, off, ctx, win)
    rows = add_kidney_and_redi(rows, win)
    rows = sort_rows(rows)
    assert len(rows) == 4 * len(R) and len({r["row_key"] for r in rows}) == len(rows), "not one-to-one"
    n_conf, n_low = check_status_flags(rows)
    check_legend()
    log(f"status qualifiers: edqtl_conflict={n_conf}, low_level={n_low}")
    write_tsv(OUT / "offset_derivation.tsv", list(off_rows[0].keys()), off_rows)
    write_tsv(OUT / "offset_by_chr.tsv", list(chr_rows[0].keys()), chr_rows)
    write_tsv(OUT / "column_legend.tsv", ["position", "column", "definition"],
              [{"position": i + 1, "column": c, "definition": COL_LEGEND[c]} for i, c in enumerate(OUT_COLS)])
    write_tsv(OUT / "offset_core_site_checks.tsv", list(chk_rows[0].keys()), chk_rows)
    write_tsv(OUT / "kidney_editing_levels_v3.tsv", OUT_COLS, rows)
    diff_rows, n_old = diff_old(rows, off, win)
    write_tsv(OUT / "s12_diff.tsv", DIFF_COLS, diff_rows)
    xc = crosscheck_p23(rows)
    write_tsv(OUT / "crosscheck_vs_p23.tsv", ["source_file", "gene", "edsite_pos", "tissue", "field", "v3", "p23"], xc["diffs"])
    # claims are computed from the files as written (file -> reader), not from in-memory objects
    rows_f = read_tsv(OUT / "kidney_editing_levels_v3.tsv")
    diff_f = read_tsv(OUT / "s12_diff.tsv")
    off_f = read_tsv(OUT / "offset_derivation.tsv")
    chr_f = read_tsv(OUT / "offset_by_chr.tsv")
    assert list(rows_f[0].keys()) == OUT_COLS, "shipped v3 header != OUT_COLS"
    assert [r["column"] for r in read_tsv(OUT / "column_legend.tsv")] == OUT_COLS, "shipped legend order != shipped header"
    assert check_status_flags(rows_f) == (n_conf, n_low), "status qualifiers differ after read-back"
    chk_f = read_tsv(OUT / "offset_core_site_checks.tsv")
    assert len(rows_f) == len(rows) and len(diff_f) == len(diff_rows) and len(off_f) == len(off_rows) and len(chk_f) == len(chk_rows)
    dsumm = collections.Counter((r["gene"], r["change_class"]) for r in diff_f if r["in_old_S12"] == "True")
    assert sum(dsumm.values()) == n_old, (sum(dsumm.values()), n_old)   # every old row is accounted for
    write_tsv(OUT / "s12_diff_summary.tsv", ["gene", "change_class", "n_old_rows"],
              [{"gene": g, "change_class": c, "n_old_rows": n} for (g, c), n in sorted(dsumm.items())])
    # sensitivity of the rule (all assessed rows, five rules; main-rule column reconciled with tissue_status)
    sens_rows, sens_agg, sens = sensitivity_tables(rows_f)
    assert len(sens_rows) == sum(1 for r in rows_f if r["tissue_status"] != STATUS_NA)
    write_tsv(OUT / "status_rule_sensitivity.tsv", list(sens_rows[0].keys()), sens_rows)
    write_tsv(OUT / "status_rule_sensitivity_by_gene.tsv", list(sens_agg[0].keys()), sens_agg)
    claims = build_claims(integ, off, off_f, chk_f, rows_f, diff_f, n_old, xc, len(ctx), R, sens, chr_f, rb, red_limit)
    write_tsv(OUT / "claims.tsv", ["claim_id", "claim", "value", "source_file", "source_row_or_column"], claims)
    # manifest
    man = [{"file": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)} for p in sorted(OUT.glob("*.tsv")) + [OUT / "integrity.json"]]
    write_tsv(OUT / "manifest.tsv", ["file", "bytes", "sha256"], man)
    for c in claims:
        log(f"CLAIM {c['claim_id']}: {c['value']}")
    log(f"cross-check vs P2.3: compared={xc['n_compared']} differences={len(xc['diffs'])}")
    log("=== done ===")


if __name__ == "__main__":
    main()
