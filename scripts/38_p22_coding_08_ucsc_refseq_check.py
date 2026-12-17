"""P2.2 step 8 - independent annotation check: UCSC snp151CodingDbSnp (hg19; dbSNP 151 + RefSeq transcripts).

The primary annotation is Ensembl VEP (GENCODE/Ensembl transcripts, GRCh38).  This step re-annotates every panel variant
(leads + proxies, r2 >= 0.6) from a different annotation stack: RefSeq-based coding consequences stored by UCSC for dbSNP 151.
Join: dbSNP name (Ensembl primary name of the panel rsID) AND position (chromStart + 1 == panel GRCh37 position), asserted.
Allele logic: UCSC alleles/peptides are in TRANSCRIPT orientation, the panel alleles are forward-strand, so the panel allele pair is
matched directly or after complementing; a variant is RefSeq-protein-altering if the two panel alleles encode different peptides
in any RefSeq transcript (if both orientations fit, either may count: conservative).
Downloads: UCSC API getData/track tiles -> data/phase2_downloads/p22_ucsc_snp151coding/ (bytes, sha256 in MANIFEST.jsonl).
Writes results/phase2/p22_coding/ucsc_refseq_crosscheck.tsv and logs the 2x2 concordance with VEP.
"""
import importlib.util
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
C.DL = C.ROOT / "data" / "phase2_downloads" / "p22_ucsc_snp151coding"      # own download directory
C.MANIFEST = C.DL / "MANIFEST.jsonl"
log = C.Logger("08_ucsc_refseq_check")

va = pd.read_csv(C.OUT / "variant_annotation.tsv", sep="\t", dtype=str, keep_default_na=False)
pairs = pd.read_csv(C.OUT / "ld_pairs.tsv", sep="\t", dtype={"chr": str})
inl = va[(va.in_panel == "True") & (va.kind != "anchor")].copy()
inl["bp"] = inl.panel_bp_b37.astype(int)
assert set(inl.variant) == set(pairs.proxy) | set(pairs.lead)

# ---------------------------------------------------------------- tiles over the panel positions actually screened
TILE = 250_000
tiles = []
for ch, g in inl.groupby("panel_chr"):
    pos = sorted(g.bp)
    start = prev = pos[0]
    cl = []
    for p in pos[1:]:
        if p - prev > 400_000:
            cl.append((start, prev))
            start = p
        prev = p
    cl.append((start, prev))
    for a, b in cl:
        x = a - 1
        while x <= b:
            tiles.append((ch, x, min(x + TILE, b + 1)))
            x += TILE
log(f"{len(inl)} panel variants -> {len(tiles)} UCSC tiles of <= {TILE} bp")

rows = []
for i, (ch, a, b) in enumerate(tiles, 1):
    d = C.rest(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=snp151CodingDbSnp;chrom=chr{ch};start={a};end={b}", tag="ucsc", log=log)
    got = d.get("snp151CodingDbSnp", [])
    assert d.get("itemsReturned", 0) == len(got)
    rows += got
    note = ""
    if len(got) == 0:
        # an empty tile is only believed if the RefSeq gene track is empty there too (the API omits the count key when empty)
        gd = C.rest(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=ncbiRefSeqSelect;chrom=chr{ch};start={a};end={b}", tag="ucsc_genes", log=log)
        ng = len(gd.get("ncbiRefSeqSelect", []))
        assert ng == 0, f"empty coding tile but {ng} RefSeq genes in chr{ch}:{a}-{b}"
        note = " (empty; ncbiRefSeqSelect also has 0 genes here)"
    log(f"tile {i}/{len(tiles)} chr{ch}:{a}-{b}: {len(got)} rows (dataTime {d['dataTime']}){note}")
U = pd.DataFrame(rows).drop_duplicates()
log(f"UCSC coding rows total (dedup) = {len(U)}; distinct rsIDs = {U.name.nunique()}")

COMPL = {"A": "T", "T": "A", "C": "G", "G": "C"}
U["pos1"] = U.chromStart.astype(int) + 1
byname = {k: g for k, g in U.groupby("name")}
out = []
for r in inl.itertuples():
    g = byname.get(r.ens_primary_name)
    if g is not None:
        g = g[g.pos1 == int(r.bp)]                       # position must agree (join on name AND position)
    pa_alleles = {r.panel_a1, r.panel_a2}
    pa_c = {COMPL[x] for x in pa_alleles}
    called, detail, listed = False, [], False
    if g is not None and len(g):
        listed = True
        for t in g.itertuples():
            al = [x for x in t.alleles.split(",") if x]
            pe = [x for x in t.peptides.split(",") if x]
            assert len(al) == len(pe), (r.variant, t.alleles, t.peptides)
            m = dict(zip(al, pe))
            for tag, s in (("direct", pa_alleles), ("complement", pa_c)):
                if s <= set(al):
                    pp = [m[x] for x in sorted(s)]
                    if len(set(pp)) > 1:
                        called = True
                        detail.append(f"{t.transcript}:{'/'.join(pp)}({tag})")
    out.append({"variant": r.variant, "ens_primary_name": r.ens_primary_name, "panel_pos_b37": r.bp, "listed_in_ucsc_coding_track": listed,
                "ucsc_refseq_protein_altering_for_panel_alleles": called, "ucsc_detail": ";".join(sorted(set(detail)))[:400],
                "vep_PA_panel_alleles": r.PA_genes != "", "vep_PA_amino_acids": r.PA_amino_acids})
X = pd.DataFrame(out)
X.to_csv(C.OUT / "ucsc_refseq_crosscheck.tsv", sep="\t", index=False)
ct = pd.crosstab(X.vep_PA_panel_alleles, X.ucsc_refseq_protein_altering_for_panel_alleles)
log("concordance (rows = VEP protein-altering for panel alleles; cols = UCSC/RefSeq protein-altering for panel alleles):\n" + ct.to_string())
disc = X[X.vep_PA_panel_alleles != X.ucsc_refseq_protein_altering_for_panel_alleles]
log(f"discordant variants: {len(disc)}")
for r in disc.itertuples():
    log(f"  DISCORDANT {r.variant} (primary {r.ens_primary_name}) VEP_PA={r.vep_PA_panel_alleles} [{r.vep_PA_amino_acids}] UCSC_PA={r.ucsc_refseq_protein_altering_for_panel_alleles} [{r.ucsc_detail}]")
log("done")
