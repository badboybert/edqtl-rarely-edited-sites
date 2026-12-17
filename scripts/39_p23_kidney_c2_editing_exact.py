#!/usr/bin/env python
"""P2.3(c) - kidney editing support for the 4 core sites by EXACT coordinate (replaces the +/-1 bp match
of scripts/33_kidney_editing_levels.py = table S12). v2 (post-crash rewrite of the v1 draft).

(1) Coordinate convention of the phenotype-matrix site IDs, established empirically (not assumed):
    (A) every tissue: overlap of matrix IDs with that tissue's .edsite IDs under offsets -2..+2;
    (B) GRCh38 reference sequence (Ensembl REST, chr1:80,001-32,880,000, cross-checked against the UCSC
        API at the core sites) - reference base at REDIportal positions (is REDIportal 1-based?), at
        .edsite IDs and at matrix IDs under offsets -1/0/+1 (an A-to-I site must be A on + or T on -);
    (C) REDIportal v3 hg38 (script c1 head region, chr1:87,158-32,848,317): overlap of .edsite / matrix IDs
        with REDIportal positions under offsets -1..+1, split by REDIportal strand.
(2) Core-site status per tissue at the resolved coordinate: detected / not detected at available coverage /
    not assessed, with source and thresholds.
(3) Kidney-Cortex .edsite (tested) and signif-pairs membership, and Kidney-Cortex allpairs rows, by exact ID.
(4) Read-count sources: inventory of what is on disk (ratios only) - stated in kidney_editing_exact.tsv.
Outputs (results/phase2/p23_kidney/): coordinate_offset_audit.tsv, coordinate_refbase_audit.tsv,
  coordinate_rediportal_audit.tsv, core_site_sequence_context.tsv, core_sites_all_tissues_exact.tsv,
  kidney_editing_exact.tsv, c2_summary.json
Run: python -I scripts/39_p23_kidney_c2_editing_exact.py   (sequence download cached + verified)
"""
import tarfile, gzip, json, statistics, time, urllib.request, os, collections, re

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
ED = f"{ROOT}/data/edqtl"
TAR = f"{ED}/phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar"
OUT = f"{ROOT}/results/phase2/p23_kidney"
SEQD = f"{ROOT}/data/phase2_downloads/p23_kidney_ensembl_seq"
LOG = f"{ROOT}/logs/phase2_p23_kidney_c2_editing_exact.log"
# FIX ROUND 1 (verifier 'coloc_stats' minor): 'detected' needs a threshold - a single nonzero sample is not enough
# (the adjacent adenosine of RABGEF1 has 4/72 samples > 0, mean 0.0007). Pre-stated rule:
DET_MIN_RATIO, DET_MIN_FRAC = 0.01, 0.10
CORE = {"CELA2B": ("chr1", 15490612), "ALDOA": ("chr16", 30068553),
        "DNASE1": ("chr16", 3678761), "RABGEF1": ("chr7", 66740097)}
os.makedirs(SEQD, exist_ok=True)
COMP = str.maketrans("ACGTN", "TGCAN")


def log(*a):
    s = time.strftime("[%H:%M:%S] ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as f: f.write(s + "\n")


def sp(sid):
    c, p = sid.rsplit("_", 1); return c, int(p)


def get(url, accept="text/plain"):
    last = None
    for k in range(6):
        try:
            req = urllib.request.Request(url, headers={"Accept": accept})
            with urllib.request.urlopen(req, timeout=300) as r: return r.read().decode()
        except Exception as e:
            last = e; time.sleep(5 * (k + 1))
    raise RuntimeError(f"GET failed {url}: {last}")


# ---------- GRCh38 sequence (Ensembl REST, 1-based inclusive), cached + verified ----------
def ens_region(chrom, start, end):
    p = f"{SEQD}/{chrom}_{start}_{end}.txt"
    if os.path.exists(p):
        s = open(p).read()
        if len(s) == end - start + 1 and re.fullmatch(r"[ACGTN]+", s): return s
    s = get(f"https://rest.ensembl.org/sequence/region/human/{chrom.replace('chr', '')}:{start}..{end}:1?coord_system_version=GRCh38").strip().upper()
    assert len(s) == end - start + 1 and re.fullmatch(r"[ACGTN]+", s), (chrom, start, end, len(s))
    open(p + ".tmp", "w").write(s); os.replace(p + ".tmp", p)
    return s


SEQ0 = 80001
seq = "".join(ens_region("chr1", a, a + 8_200_000 - 1) for a in range(SEQ0, 32_880_000, 8_200_000))
SEQ1 = SEQ0 + len(seq) - 1
def base(chrom, pos):  # 1-based GRCh38
    assert chrom == "chr1" and SEQ0 <= pos <= SEQ1
    return seq[pos - SEQ0]
log(f"GRCh38 chr1:{SEQ0}-{SEQ1} from Ensembl REST ({len(seq)} bp, verified length/alphabet)")

# core-site context from Ensembl AND UCSC (independent second reader; UCSC start is 0-based)
ctx_rows, ctx = [], {}
for g, (c, p) in CORE.items():
    e = ens_region(c, p - 12, p + 12)
    u = json.loads(get(f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={c};start={p - 13};end={p + 12}",
                       accept="application/json"))["dna"].upper()
    assert e == u, (g, e, u)
    ctx[g] = e
    ctx_rows.append(dict(gene=g, site=f"{c}_{p}", ref_minus12_to_plus12=e, base_at_site=e[12],
                         base_at_site_minus1=e[11], base_at_site_plus1=e[13], ensembl_equals_ucsc=True,
                         A_to_I_strand_at_site={"A": "+", "T": "-"}.get(e[12], "NOT A/T")))
with open(f"{OUT}/core_site_sequence_context.tsv", "w") as o:
    o.write("\t".join(ctx_rows[0]) + "\n")
    for r in ctx_rows: o.write("\t".join(str(v) for v in r.values()) + "\n")
log("core-site reference bases (Ensembl == UCSC):", {g: ctx[g][12] for g in ctx})

# ---------- read matrices (site sets + rows near core sites) ----------
near = {}
for g, (c, p) in CORE.items():
    for d in range(-3, 4): near[f"{c}_{p + d}"] = (g, d)
M, rows_near, nsamp, minq = {}, collections.defaultdict(dict), {}, {}
with tarfile.open(TAR) as tar:
    for m in tar.getmembers():
        if not m.name.endswith(".20cov.60samps.txt.gz"): continue
        t = m.name.split("/")[-1].split(".")[0]
        with gzip.open(tar.extractfile(m), "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t"); nsamp[t] = len(hdr) - 1
            ids, mq = [], 10 ** 9
            for ln in fh:
                sid = ln.split("\t", 1)[0]; ids.append(sid)
                if t == "Kidney-Cortex":
                    v = ln.rstrip("\n").split("\t")[1:]
                    mq = min(mq, sum(1 for x in v if x not in ("NA", "nan", "NaN", "")))
                if sid in near:
                    v = ln.rstrip("\n").split("\t")[1:]
                    assert len(v) == nsamp[t]
                    rows_near[t][sid] = v
        M[t] = ids
        if t == "Kidney-Cortex": minq[t] = mq
log(f"matrices: {len(M)} tissues; kidney samples={nsamp.get('Kidney-Cortex')}; kidney min non-NA per row={minq.get('Kidney-Cortex')}")
assert minq["Kidney-Cortex"] >= 60
E, EROW = {}, {}
for t in M:
    with gzip.open(f"{ED}/extracted/{t}.edsite.txt.gz", "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        s = set()
        for ln in fh:
            x = ln.rstrip("\n").split("\t"); s.add(x[0])
            if x[0] in near: EROW[(t, x[0])] = dict(zip(h, x))
    E[t] = s
SIG = collections.defaultdict(set)
for t in M:
    with gzip.open(f"{ED}/extracted/{t}.signif_variant_site_pairs.txt.gz", "rt") as fh:
        fh.readline()
        for ln in fh:
            x = ln.split("\t", 2)
            if x[1] in near: SIG[t].add(x[1])

# ---------- (A) offset audit: matrix ID + d in .edsite ----------
tot = collections.Counter(); best_by_tissue = {}
with open(f"{OUT}/coordinate_offset_audit.tsv", "w") as o:
    o.write("tissue\tn_matrix_ids\tn_edsite_ids\tn_matrix_dups\tov_m-2\tov_m-1\tov_m+0\tov_m+1\tov_m+2\tbest_offset\tfrac_matrix_matched_at_best\tfrac_matrix_matched_at_0\n")
    for t in sorted(M):
        ids = M[t]; dups = len(ids) - len(set(ids)); ov = {}
        for d in (-2, -1, 0, 1, 2):
            ov[d] = sum(1 for sid in ids if f"{sp(sid)[0]}_{sp(sid)[1] + d}" in E[t]); tot[d] += ov[d]
        b = max(ov, key=ov.get); best_by_tissue[t] = b
        o.write(f"{t}\t{len(ids)}\t{len(E[t])}\t{dups}\t" + "\t".join(str(ov[d]) for d in (-2, -1, 0, 1, 2)) +
                f"\t{b:+d}\t{ov[b] / len(ids):.4f}\t{ov[0] / len(ids):.4f}\n")
log("offset audit: best offset per tissue:", dict(collections.Counter(best_by_tissue.values())), "pooled overlaps:", dict(tot))
# README_FILE_SEMANTICS.md says the kidney matrix "is missing 61 of the 131 significant kidney edQTL sites": recount
ksig = set()
with gzip.open(f"{ED}/extracted/Kidney-Cortex.signif_variant_site_pairs.txt.gz", "rt") as fh:
    fh.readline()
    for ln in fh: ksig.add(ln.split("\t", 2)[1])
kM = set(M["Kidney-Cortex"])
KSIG = dict(n_signif_sites=len(ksig), in_matrix_exact_string=sum(s in kM for s in ksig),
            in_matrix_at_resolved_offset=sum(f"{sp(s)[0]}_{sp(s)[1] - 1}" in kM for s in ksig))
log("kidney significant edQTL sites in the kidney level matrix:", KSIG)

# ---------- (B)+(C) reference base and REDIportal in the chr1 head region ----------
R = {}
with gzip.open(f"{OUT}/rediportal_head_region.tsv.gz", "rt") as fh:
    fh.readline()
    for ln in fh:
        c, p, ref, ed, strand = ln.split("\t")[:5]; R[int(p)] = (ref, strand)
lo, hi = min(R), max(R)
assert SEQ0 <= lo - 2 and hi + 2 <= SEQ1
# (B0) is REDIportal Position 1-based? compare its Ref with the genome under offsets
rb = collections.Counter()
for p, (ref, strand) in R.items():
    for d in (-1, 0, 1): rb[d] += base("chr1", p + d) == ref
uE = {sp(s)[1] for t in E for s in E[t] if sp(s)[0] == "chr1" and lo <= sp(s)[1] <= hi}
uM = {sp(s)[1] for t in M for s in M[t] if sp(s)[0] == "chr1" and lo <= sp(s)[1] <= hi}
with open(f"{OUT}/coordinate_refbase_audit.tsv", "w") as o:
    o.write("id_set\tn\toffset_added_to_id\tn_ref_A\tn_ref_T\tn_ref_C\tn_ref_G\tfrac_A_or_T\n")
    for name, S in (("REDIportal_v3_positions(Ref column check)", None), ("edsite_union_49_tissues", uE), ("matrix_union_49_tissues", uM)):
        if S is None:
            for d in (-1, 0, 1):
                o.write(f"REDIportal_v3: Ref column == genome base at Position{d:+d}\t{len(R)}\t{d:+d}\t\t\t\t\t{rb[d] / len(R):.4f}\n")
            continue
        for d in (-1, 0, 1):
            cnt = collections.Counter(base("chr1", p + d) for p in S)
            o.write(f"{name}\t{len(S)}\t{d:+d}\t{cnt['A']}\t{cnt['T']}\t{cnt['C']}\t{cnt['G']}\t{(cnt['A'] + cnt['T']) / len(S):.4f}\n")
log(f"REDIportal Ref==genome at Position-1/0/+1: {rb[-1]}/{rb[0]}/{rb[1]} of {len(R)}")

with open(f"{OUT}/coordinate_rediportal_audit.tsv", "w") as o:
    o.write("id_set\tn_ids_chr1_region\toffset_added_to_id\tn_in_REDIportal\tfrac\tREDI_strand_plus\tREDI_strand_minus\n")
    aud = {}
    for name, S in (("edsite_union_49", uE), ("matrix_union_49", uM)):
        for d in (-1, 0, 1):
            hit = [R[p + d] for p in S if p + d in R]
            aud[(name, d)] = len(hit) / max(1, len(S))
            o.write(f"{name}\t{len(S)}\t{d:+d}\t{len(hit)}\t{aud[(name, d)]:.4f}\t{sum(h[1] == '+' for h in hit)}\t{sum(h[1] == '-' for h in hit)}\n")
    # strand-split: genome-strand of each ID's adenosine under each convention
    for name, S in (("edsite_union_49", uE), ("matrix_union_49", uM)):
        for d in (-1, 0, 1):
            for strand in ("+", "-"):
                want = "A" if strand == "+" else "T"
                Ss = [p for p in S if base("chr1", p + d) == want]
                n = sum(1 for p in Ss if p + d in R)
                o.write(f"{name}|genome_base_{want}_at_id{d:+d}\t{len(Ss)}\t{d:+d}\t{n}\t{n / max(1, len(Ss)):.4f}\t\t\n")
log(f"REDIportal audit over chr1:{lo}-{hi}: edsite ids={len(uE)} matrix ids={len(uM)}")

ed_off = max((-1, 0, 1), key=lambda d: aud[("edsite_union_49", d)])
mx_off = max((-1, 0, 1), key=lambda d: aud[("matrix_union_49", d)])
CONV = mx_off - ed_off   # matrix_id + mx_off = REDIportal = edsite_id + ed_off  =>  matrix_id = edsite_id + ed_off - mx_off
assert ed_off == 0, "edsite IDs not 1-based by the REDIportal check - stop and inspect"
log(f"RESOLVED: edsite id {ed_off:+d} = REDIportal 1-based; matrix id {mx_off:+d} = REDIportal 1-based; "
    f"=> matrix_id = edsite_id {-mx_off:+d}")

# ---------- (2)(3) core sites, every tissue, exact resolved coordinate ----------
def stats(vals):
    v = [float(x) for x in vals if x not in ("NA", "nan", "NaN", "")]
    if not v: return dict(n_quant=0)
    return dict(n_quant=len(v), n_gt0=sum(x > 0 for x in v), n_ge001=sum(x >= DET_MIN_RATIO for x in v), mean=statistics.mean(v), median=statistics.median(v),
                min=min(v), max=max(v))
S12 = {}
with open(f"{ROOT}/results/stageB/kidney_editing_levels.tsv") as fh:   # table S12 (script 33, +/-1 bp match)
    h = fh.readline().rstrip("\n").split("\t")
    for ln in fh:
        x = dict(zip(h, ln.rstrip("\n").split("\t"))); S12[(x["gene"], x["tissue"])] = x
ap_rows = {}
for t in ("Kidney-Cortex", "Pancreas", "Artery-Tibial", "Adipose-Subcutaneous"):
    cnt = collections.Counter()
    with open(f"{OUT}/extract/allpairs_{t}_coresites.tsv") as fh:
        fh.readline()
        for ln in fh: cnt[ln.split("\t", 1)[0]] += 1
    ap_rows[t] = cnt
rows = []
for g, (c, p) in CORE.items():
    exact = f"{c}_{p - mx_off}"
    for t in sorted(M):
        st = stats(rows_near[t][exact]) if exact in rows_near[t] else dict(n_quant=0)
        present = sorted(k for k in rows_near[t] if near[k][0] == g)
        s12 = S12.get((g, t))
        s33 = s12["matched_id"] if s12 else ""
        if exact in rows_near[t]:
            status = ("detected" if st["n_ge001"] >= DET_MIN_FRAC * st["n_quant"] else
                      "not detected at available coverage (ratio >= 0.01 in < 10% of quantified samples)")
        else:
            status = "not assessed in matrix (site not among matrix rows: <60 samples with >=20 reads, or not a candidate)"
        rows.append(dict(gene=g, edsite_id=f"{c}_{p}", resolved_matrix_id=exact, tissue=t, n_samples_in_matrix=nsamp[t],
                         matrix_status=status, n_quantified=st.get("n_quant", 0), n_ratio_gt0=st.get("n_gt0", ""), n_ratio_ge_0_01=st.get("n_ge001", ""),
                         mean=round(st["mean"], 5) if "mean" in st else "", median=round(st["median"], 5) if "median" in st else "",
                         max=st.get("max", ""), in_edsite=f"{c}_{p}" in E[t], in_signif_pairs=f"{c}_{p}" in SIG[t],
                         raw_matrix_ids_present_pm3=";".join(f"{k}({near[k][1]:+d})" for k in present),
                         S12_matched_id=s33, S12_mean=s12["mean_editing"] if s12 else "", S12_n=s12["n_samples"] if s12 else "",
                         S12_row_is_same_adenosine=(s33 == exact) if s33 else "",
                         S12_matched_id_as_1based=(f"{c}_{sp(s33)[1] + 1}" if s33 else ""),
                         S12_matched_1based_ref_base=(ctx[g][12 + sp(s33)[1] + 1 - p] if s33 else ""),
                         S12_matched_row_n_quant_ge001_mean=(("{}|{}|{:.5f}".format(st12["n_quant"], st12["n_ge001"], st12["mean"]))
                                                             if s33 and s33 in rows_near[t] and (st12 := stats(rows_near[t][s33])).get("n_quant") else "")))
cols = list(rows[0].keys())
with open(f"{OUT}/core_sites_all_tissues_exact.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[k]) for k in cols) + "\n")

red = {}
for l in open(f"{OUT}/rediportal_core_windows.tsv", encoding="utf-8").read().splitlines()[1:]:
    x = l.split("\t"); red[(x[0], int(x[4]))] = x
rh = open(f"{OUT}/rediportal_core_windows.tsv", encoding="utf-8").readline().rstrip("\n").split("\t")
RC = {c: k for k, c in enumerate(rh)}
kh = ["gene", "edsite_id", "build_and_base", "ref_base_GRCh38", "edited_strand_from_ref", "resolved_matrix_id",
      "kidney_status", "status_source", "detection_rule", "n_kidney_samples_in_matrix", "n_quantified", "n_ratio_gt0", "n_ratio_ge_0_01",
      "mean_ratio", "median_ratio", "max_ratio", "kidney_edsite_tested", "kidney_edsite_num_var", "kidney_edsite_qval",
      "kidney_signif_pairs", "kidney_allpairs_rows", "rediportal_record_at_site", "rediportal_strand", "rediportal_gene",
      "rediportal_kidney_cortex_flag", "rediportal_kidney_cortex_PlotsBody_raw", "read_counts_available",
      "S12_kidney_row_matched_id", "S12_kidney_row_mean", "S12_row_is_same_adenosine", "S12_matched_id_as_1based",
      "S12_matched_1based_ref_base", "S12_matched_row_nquant|nge0.01|mean", "S12_matched_row_status_under_rule"]
with open(f"{OUT}/kidney_editing_exact.tsv", "w") as o:
    o.write("\t".join(kh) + "\n")
    for g, (c, p) in CORE.items():
        r = [x for x in rows if x["gene"] == g and x["tissue"] == "Kidney-Cortex"][0]
        b = ctx[g][12]
        er = EROW.get(("Kidney-Cortex", f"{c}_{p}"), {})
        rr = red.get((g, 0))
        st = r["matrix_status"]
        if st.startswith("not assessed"):
            st = ("not assessed (absent from the Kidney-Cortex level matrix; "
                  + ("site IS in the Kidney-Cortex .edsite = tested for edQTL)" if r["in_edsite"] else "site not in Kidney-Cortex .edsite either)"))
        o.write("\t".join(str(v) for v in [
            g, f"{c}_{p}", "GRCh38, 1-based (.edsite README; confirmed vs REDIportal/genome)", b,
            {"A": "+", "T": "-"}.get(b, "NOT A/T"), r["resolved_matrix_id"], st,
            "GTEx v8 edQTL phenotype matrix Kidney-Cortex.20cov.60samps (73 samples)",
            "matrix rows = sites with >=20 reads in >=60 samples (file name; min non-NA per row = 60 verified); "
            f"detected = editing ratio >= {DET_MIN_RATIO} in >= {DET_MIN_FRAC:.0%} of quantified samples (fix round 1; was: >=1 sample > 0); "
            "not detected at available coverage = matrix row present but below that; not assessed = no matrix row (absence "
            "from this coverage-filtered matrix is NOT evidence of no editing). Values rounded to 3 dp in the matrix",
            r["n_samples_in_matrix"], r["n_quantified"], r["n_ratio_gt0"], r["n_ratio_ge_0_01"], r["mean"], r["median"], r["max"],
            r["in_edsite"], er.get("num_var", ""), er.get("qval", ""), r["in_signif_pairs"],
            ap_rows["Kidney-Cortex"].get(f"{c}_{p}", 0),
            "yes" if rr else "no record at this position", rr[RC["strand"]] if rr else "", rr[RC["gene"]] if rr else "",
            rr[RC["kidney_cortex_flag"]] if rr else "", rr[RC["kidney_cortex_PlotsBody_raw"]] if rr else "",
            "none: on disk only editing RATIOS (phenotype matrices, 3 dp) and QTL statistics; REDIportal TABLE1 gives "
            "per-body-site flags and 6-number summaries, no read counts; per-sample reads require GTEx BAMs (dbGaP)",
            r["S12_matched_id"] or "no S12 kidney row", r["S12_mean"], r["S12_row_is_same_adenosine"],
            r["S12_matched_id_as_1based"], r["S12_matched_1based_ref_base"], r["S12_matched_row_n_quant_ge001_mean"],
            ("" if not r["S12_matched_row_n_quant_ge001_mean"] else
             ("detected" if int(r["S12_matched_row_n_quant_ge001_mean"].split("|")[1]) >= DET_MIN_FRAC * int(r["S12_matched_row_n_quant_ge001_mean"].split("|")[0])
              else "not detected at available coverage (ratio >= 0.01 in < 10% of quantified samples)"))]) + "\n")
json.dump(dict(convention=f"matrix_id = edsite_id {-mx_off:+d} (edsite IDs are 1-based GRCh38)",
               edsite_offset_to_REDIportal=ed_off, matrix_offset_to_REDIportal=mx_off,
               rediportal_ref_matches_genome_at_offset={str(d): rb[d] for d in (-1, 0, 1)}, rediportal_n=len(R),
               best_offset_by_tissue=best_by_tissue, rediportal_region=f"chr1:{lo}-{hi}", genome_region=f"chr1:{SEQ0}-{SEQ1}",
               kidney_matrix_samples=nsamp.get("Kidney-Cortex"), kidney_signif_sites_in_matrix=KSIG,
               kidney_matrix_ids_in_kidney_edsite={"exact_string": int(best_by_tissue and sum(1 for s in kM if s in E["Kidney-Cortex"])),
                                                   "matrix_id_plus1": int(sum(1 for s in kM if f"{sp(s)[0]}_{sp(s)[1] + 1}" in E["Kidney-Cortex"])),
                                                   "n_matrix": len(kM), "n_edsite": len(E["Kidney-Cortex"])}),
          open(f"{OUT}/c2_summary.json", "w"), indent=1)
log("WROTE kidney_editing_exact.tsv, core_sites_all_tissues_exact.tsv")
