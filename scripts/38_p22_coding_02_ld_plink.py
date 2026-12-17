"""P2.2 step 2 - LD proxies from the 1000G EUR Phase3 plink panel (489 samples), plink 1.9.

For every lead in variants_unique.tsv: look the rsID up in the panel .bim (all chromosomes searched, so a mis-assigned
chromosome cannot hide a variant), then run plink --r2 --ld-snp-list with a +/-1 Mb window and r2 >= 0.6.
Writes (results/phase2/p22_coding/): panel_lookup.tsv, ld_pairs.tsv (lead, proxy, r2, positions; r2 >= 0.6 + self row),
ld/chr<N>.ld raw plink output + .log copies. Resumable: a chromosome whose raw .ld exists is not re-run.
Panel build is NOT assumed here; step 04 determines it.
"""
import importlib.util
import pathlib
import subprocess

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("02_ld_plink")
LDDIR = C.OUT / "ld"
LDDIR.mkdir(parents=True, exist_ok=True)

u = pd.read_csv(C.OUT / "variants_unique.tsv", sep="\t", dtype=str, keep_default_na=False)
leads = sorted(u.variant)
log(f"{len(leads)} lead variants")

# --- panel lookup by rsID (scan every chromosome's .bim)
look = {}
for chrom in list(range(1, 23)):
    bim = pathlib.Path(C.PANEL.format(chr=chrom) + ".bim")
    b = pd.read_csv(bim, sep="\t", header=None, names=["chr", "id", "cm", "bp", "a1", "a2"], dtype={"chr": str, "id": str})
    hit = b[b.id.isin(leads)]
    for _, r in hit.iterrows():
        look.setdefault(r.id, []).append((str(r.chr), int(r.bp), r.a1, r.a2))
rows = []
for v in leads:
    h = look.get(v, [])
    assert len(h) <= 1, f"{v} appears {len(h)}x in the panel"
    if h:
        rows.append({"variant": v, "in_panel": True, "panel_chr": h[0][0], "panel_bp": h[0][1], "panel_a1": h[0][2], "panel_a2": h[0][3]})
    else:
        rows.append({"variant": v, "in_panel": False, "panel_chr": "", "panel_bp": "", "panel_a1": "", "panel_a2": ""})
pl = pd.DataFrame(rows)
pl.to_csv(C.OUT / "panel_lookup.tsv", sep="\t", index=False)
log(f"in panel by rsID: {int(pl.in_panel.sum())}/{len(pl)}; absent: {list(pl[~pl.in_panel].variant)}")

# --- plink per chromosome
for chrom, grp in pl[pl.in_panel].groupby("panel_chr"):
    out = LDDIR / f"chr{chrom}"
    ldf = pathlib.Path(str(out) + ".ld")
    lst = LDDIR / f"chr{chrom}.leads.txt"
    want = "\n".join(grp.variant) + "\n"
    # FIX R1: the cache is valid only if the .ld was produced from EXACTLY this lead list (a chromosome that gains a new lead
    # must be re-run; the first-run cache keyed on file existence alone would have silently dropped the new leads)
    if ldf.exists() and ldf.stat().st_size > 0 and lst.exists() and lst.read_text() == want:
        log(f"chr{chrom}: cached ({ldf.name}) for the identical lead list, skip")
        continue
    if ldf.exists():
        log(f"chr{chrom}: cached .ld was built from a different lead list -> re-run")
        ldf.unlink()
    lst.write_text(want)
    cmd = [str(C.PLINK), "--bfile", C.PANEL.format(chr=chrom), "--r2", "--ld-snp-list", str(lst),
           "--ld-window-kb", "1000", "--ld-window", "99999", "--ld-window-r2", "0.6", "--out", str(out)]
    log(f"chr{chrom}: plink on {len(grp)} leads: {list(grp.variant)}")
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0 or not ldf.exists():
        log(p.stdout[-1500:])
        log(p.stderr[-1500:])
        raise SystemExit(f"plink failed on chr{chrom}")
    for ln in p.stdout.splitlines():
        if any(k in ln for k in ("variants loaded", "people", "Warning", "Error", "Total genotyping", "written")):
            log("   " + ln)

# --- assemble pairs (+ self rows)
frames = []
for chrom, grp in pl[pl.in_panel].groupby("panel_chr"):
    f = LDDIR / f"chr{chrom}.ld"
    d = pd.read_csv(f, sep=r"\s+", dtype={"CHR_A": str, "CHR_B": str})
    frames.append(d)
ld = pd.concat(frames, ignore_index=True)
ld = ld.rename(columns={"SNP_A": "lead", "SNP_B": "proxy", "R2": "r2", "BP_A": "lead_bp", "BP_B": "proxy_bp", "CHR_B": "chr"})
assert (ld.CHR_A == ld.chr).all()
ld = ld[["lead", "proxy", "r2", "chr", "lead_bp", "proxy_bp"]]
# plink already emits the self row (r2 = 1) for each lead; assert rather than add
selfs = set(ld[ld.lead == ld.proxy].lead)
assert selfs == set(pl[pl.in_panel].variant), "every in-panel lead must have exactly its own self row"
assert not ld.duplicated(["lead", "proxy"]).any(), "duplicate lead-proxy pairs"
assert (ld.r2 >= 0.6 - 1e-9).all()
assert ((ld.proxy_bp.astype(int) - ld.lead_bp.astype(int)).abs() <= 1_000_000).all()
ld.sort_values(["lead", "r2"], ascending=[True, False]).to_csv(C.OUT / "ld_pairs.tsv", sep="\t", index=False)
for v in leads:
    x = ld[ld.lead == v]
    if len(x) == 0:
        log(f"  {v}: not in panel -> no LD computed")
        continue
    n08 = int(((x.r2 >= 0.8) & (x.proxy != v)).sum())
    n06 = int(((x.r2 >= 0.6) & (x.r2 < 0.8)).sum())
    log(f"  {v}: proxies r2>=0.8 n={n08}; 0.6<=r2<0.8 n={n06}")
log("done")
