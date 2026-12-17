#!/usr/bin/env python
"""
40_p24_bridges_h_findings.py  (P2.4: assemble FINDINGS.md from the output files; every number is read from a file
written by scripts 40_p24_bridges_a2/c2/d/e/f/g, never typed). Run: python -I scripts/40_p24_bridges_h_findings.py
"""
import os, json, time
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P = os.path.join(ROOT, "results", "phase2", "p24_bridges")
rel = lambda f: "results/phase2/p24_bridges/" + f
rd = lambda f: pd.read_csv(os.path.join(P, f), sep="\t")
g3 = lambda x: "NA" if x is None or (isinstance(x, float) and np.isnan(x)) else (f"{x:.3g}" if isinstance(x, (float, np.floating)) else str(x))

reg_bytes = os.path.getsize(os.path.join(ROOT, "registry", "coloc_records.tsv"))
SB = rd("source_bridge.tsv"); CF = rd("calib_factors.tsv"); LD = rd("source_bridge_lead_ld.tsv"); BC = rd("build_check.tsv")
PC = rd("positive_control_coloc.tsv"); BUN = rd("bun_coloc.tsv"); CAL = rd("calib_sensitivity.tsv")
SD = pd.read_csv(os.path.join(P, "susie_diagnostics.tsv"), sep="\t", dtype={"cs_sizes": str, "cs_purity_min_abs_corr": str,
                 "cs_lead_snps": str, "cs_lead_pips": str}).astype({"niter": "Int64", "n_cs": "Int64"})
SS = rd("susie_status.tsv"); SC = rd("susie_coloc.tsv"); SPC = rd("susie_positive_control_cached.tsv")
NC = pd.read_csv(os.path.join(P, "susie", "CELA2B_cached_nonconvergence.tsv"), sep="\t",
                 dtype={"cs_sizes": str}).astype({"niter": "Int64", "n_cs": "Int64", "max_iter": "Int64"})
GP = rd("gwas_precision_check.tsv").set_index("gwas")
zC = pd.read_csv(os.path.join(P, "susie_inputs", "CELA2B_z.tsv"), sep="\t").set_index("variant_id")
ver = {u: json.load(open(os.path.join(P, "extract_v2", f"verify_{u}.json"))) for u in
       ("Pancreas", "Artery-Tibial", "Adipose-Subcutaneous", "lookup", "other")}
GENE = {"chr1_15490612": "CELA2B", "chr16_30068553": "ALDOA", "chr16_3678761": "DNASE1", "chr7_66740097": "RABGEF1"}
# ---- fix round 1 outputs (scripts j, k, l, n and the extended d, f) ----
_vm = rd("source_bridge_mrrep_variants.tsv")
SBM = rd("source_bridge_mrrep.tsv").set_index("gene"); SBML = rd("source_bridge_mrrep_ld.tsv"); SBMPC = rd("source_bridge_mrrep_positive_control.tsv")
BAE = rd("bun_at_egfr_lead.tsv").set_index("gene")
FU = rd("susie_fullset_fits.tsv"); ATS = rd("susie_attrition_summary.tsv").set_index("gene")
CALA = CAL[CAL.method == "coloc.abf"]; CALS = CAL[CAL.method.astype(str).str.startswith("SuSiE")]
vmr = {u: json.load(open(os.path.join(P, "extract_mrrep", f"verify_{u}.json"))) for u in ("Pancreas", "Artery-Tibial", "Adipose-Subcutaneous", "official")}
ful = {g: json.load(open(os.path.join(P, "susie_inputs_full", f"{g}_full_log.json"))) for g in ("CELA2B", "ALDOA", "DNASE1", "RABGEF1")}
GORDER = ("CELA2B", "ALDOA", "DNASE1", "RABGEF1")
fs = lambda v: (f"{v:.0f}" if isinstance(v, (int, float)) and v == v else str(v))
mld = lambda g, ra, rb: SBML[(SBML.gene == g) & (SBML.role_a == ra) & (SBML.role_b == rb)].iloc[0]
L = []
w = L.append

w("# P2.4 - core signal bridges for the four kidney-core loci: FINDINGS")
w("")
w(f"*Generated {time.strftime('%Y-%m-%d %H:%M')} by `scripts/40_p24_bridges_h_findings.py` from the output files named on each line. "
  f"registry/coloc_records.tsv read at {reg_bytes} bytes. Supersedes nothing in registry/ (read-only).*")
w("")
w("Labels: three-state = **positive / screened-negative / not-screened** (lookups: detected / not detected at available coverage / not assessed). "
  "Fix round 1 adds two qualifiers the verifiers asked for: **screened-negative - uninformative** (the screen ran but one trait has no detectable "
  "signal in the window, so the result says nothing about sharing) and **dependent (tags)** (shared at p12=1e-5 but the call changes with the "
  "prior, the method, the SNP set, the edQTL calibration, or rests on a sub-genome-wide outcome signal). "
  "SuSiE statuses: **flagged** (selected for multi-signal analysis), **attempted** (susie_rss returned a fit for both traits), "
  "**converged** (both fits converged within max_iter=1000 on the 3-trait common SNP set; the *convergence scope* adds whether each trait also "
  "converges on its own full SNP set), **CS-level result** (replaces 'resolved'): 'CS-level shared (not fine-mapped)' if coloc.susie PP.H4>=0.8 "
  "for some credible-set pair at p12=1e-5, 'CS-level distinct' if PP.H3>=0.8, 'not resolved' otherwise, 'no credible set in <trait>' when a fit "
  "has 0 CS. 'CS-level shared' means the two credible sets are not distinguishable; it does not identify a causal nucleotide.")
w("")
# ---------------------------------------------------------------- summary (values from the same files as Section 1)
_u = SB.drop_duplicates(["editing_site", "tissue"]).set_index("gene")
_bp = BUN[BUN.input.str.startswith("primary") & (BUN.analysis == "edQTL_vs_BUN")].drop_duplicates("unit_key")
_bp = _bp.assign(gene=_bp.unit_key.str.split("|").str[0].map(GENE)).set_index("gene")
_sc6 = SC[(SC.pair == "edQTL_vs_eGFR")].pivot_table(index="gene", columns="p12", values="PP.H4.abf")
w("## Summary")
_ca = CALA[CALA.versus != "BUN"]
_cam = _ca[_ca.c_choice == "median"]
_mat = _ca.drop_duplicates(["record_key", "versus"])
_ss = SS.set_index(["gene", "trait_pair"])
_cd = CALS[CALS.record_key.str.startswith("chr16_3678761|") & (CALS.versus == "eGFR")]
_cdn = _cd[_cd.c_choice == "median"].iloc[0]
_cdr6 = f"{g3(_cd.H4_1e6_calibrated.min())}-{g3(_cd.H4_1e6_calibrated.max())}"
_fc = FU[(FU.gene == "CELA2B") & (FU.trait == "eGFR")].iloc[0]
_fu = FU.set_index(["gene", "trait"])
# assertions behind the worded claims of the Summary (fail loudly if the data change)
assert SB.coloc_site_instrument_equals_official_lead.all() and (SB.official_lead_in_allpairs == "yes").all()
assert SBM.mr_rep_instrument_equals_official_lead.all() and (SBM.official_lead_in_allpairs == "yes").all()
assert list(SBM.index[SBM.mr_rep_is_coloc_site]) == ["ALDOA"]
assert set(_u.index[~_u.official_lead_eq_allpairs_allcis_lead.astype(bool)]) == {"CELA2B"}
assert (SD.converged == True).all() and int(_fc.n_cs) == 2 and set(_fc.cs_sizes.split(";")) == {"1"} and not bool(_fc.converged)
assert set(SD[SD.n_cs == 0].gene + "|" + SD[SD.n_cs == 0].trait) == {"ALDOA|BUN", "DNASE1|BUN", "RABGEF1|BUN"}
assert not (SS[SS.trait_pair == "edQTL_vs_eGFR"].state == "positive").any()
assert (SS[SS.trait_pair == "edQTL_vs_eGFR"].cs_level_result == "CS-level shared (not fine-mapped)").all()
_bpn = BUN[(BUN.analysis == "edQTL_vs_BUN") & BUN.input.str.startswith("primary")]
assert set(_bpn[_bpn.H4_1e5 >= 0.8].record_key) == {"chr1_15490612|Pancreas|eGFR"} and (_bpn[_bpn.H4_1e5 >= 0.8].H4_1e6 < 0.8).all()
assert BAE.concordant_kidney_direction.all()
w("- **(a) Source bridge.** At each COLOC site the per-(site, tissue) best instrument equals the official .edsite lead, and that lead is present in "
  "allpairs at all 4. This is NOT the registry's gene-level MR representative for 3 of 4 genes: the registry MR representative is a different "
  "editing site and variant for " + ", ".join(f"{g} ({SBM.loc[g].mr_rep_site} / {SBM.loc[g].mr_rep_instrument_rsid})" for g in GORDER if not SBM.loc[g].mr_rep_is_coloc_site) +
  "; only ALDOA coincides. The same bridge was therefore run at the MR-representative sites (`source_bridge_mrrep.tsv`): the MR instrument equals the "
  "official lead there and is present in allpairs at all 4; its r^2 (1000G EUR) with the coloc-site official lead is " +
  ", ".join(f"{g} {g3(mld(g, 'mr_rep_instrument', 'coloc_site_official_lead').r2)}" for g in GORDER) +
  ". For CELA2B the MR instrument and the coloc signal are therefore different signals (r^2 with the eGFR lead "
  f"{g3(mld('CELA2B', 'mr_rep_instrument', 'eGFR_lead').r2)}), so MR and coloc do not bridge at CELA2B. "
  "Allpairs and official statistics come from different model runs at every site examined: median z ratio allpairs/official at the coloc sites " +
  ", ".join(f"{gn} {g3(_u.loc[gn].calib_c_median)} (range {g3(_u.loc[gn].zratio_min)}-{g3(_u.loc[gn].zratio_max)})" for gn in GORDER) +
  "; at the MR-representative sites " + ", ".join(f"{g} {g3(SBM.loc[g].c_median_zratio)}" for g in GORDER) + ". "
  f"At CELA2B the official lead is {_u.loc['CELA2B'].official_lead_rsid}, not the allpairs lead {_u.loc['CELA2B'].allpairs_allcis_lead}. "
  "CALIBRATION SENSITIVITY (coloc.abf, record outcome; c swept over the observed z-ratio range): PP.H4 at p12=1e-5 / 1e-6 primary -> calibrated range " +
  "; ".join(f"{GENE[r.record_key.split('|')[0]]}/{r.versus} {g3(r.H4_1e5_primary)} -> {r.H4_1e5_range_over_c} / {g3(r.H4_1e6_primary)} -> {r.H4_1e6_range_over_c}"
            f"{' [MATERIAL]' if r.material_for_coloc else ''}" for r in _mat.itertuples()) +
  ". Material (a status-changing shift) for " + ", ".join(f"{GENE[r.record_key.split('|')[0]]}/{r.versus}" for r in _mat[_mat.material_for_coloc].itertuples()) + ".")
w("- **(b) BUN.** The positive control reproduces all 5 registry records. edQTL-BUN coloc PP.H4 at p12=1e-5 (1e-6): " +
  ", ".join(f"{gn} {g3(_bp.loc[gn].H4_1e5)} ({g3(_bp.loc[gn].H4_1e6)})" for gn in GORDER) +
  ". A shared BUN signal is supported only at CELA2B, and only at p12=1e-5. At ALDOA, DNASE1 and RABGEF1 the coloc is uninformative: no BUN signal is "
  "detectable in the window (H1-dominated), so it neither supports nor refutes sharing. Separately, the single-variant concordance test at the eGFR "
  "lead (the Findings_Ledger 'BUN-validated' test) is direction-concordant at all 4, one-sided P " +
  ", ".join(f"{g} {g3(BAE.loc[g].BUN_p_one_sided_concordant)}" for g in GORDER) +
  " (`bun_at_egfr_lead.tsv`). The two analyses answer different questions: concordance asks whether the eGFR-lowering allele raises BUN; coloc asks "
  "whether BUN has a signal sharing the edQTL's causal variant.")
w("- **(c) SuSiE.** All 12 locus x trait fits converged on the 3-trait common SNP set, but convergence is set-dependent for CELA2B eGFR: on its own full "
  f"SNP set ({int(_fu.loc[('CELA2B', 'eGFR')].n_snp)} SNPs) it does NOT converge ({int(_fu.loc[('CELA2B', 'eGFR')].niter)} iterations, two single-SNP sets). "
  "The 3 BUN fits at ALDOA, DNASE1 and RABGEF1 have no signal (0 CS) and their 'convergence' is trivial. coloc.susie edQTL-eGFR PP.H4 at p12=1e-5 / 1e-6: " +
  ", ".join(f"{gn} {g3(_sc6.loc[gn, 1e-5])} / {g3(_sc6.loc[gn, 1e-6])}" for gn in GORDER) +
  ". All four are 'CS-level shared (not fine-mapped)' at 1e-5, and none is unconditionally positive: " +
  "; ".join(f"{gn} {_ss.loc[(gn, 'edQTL_vs_eGFR')].state}" for gn in GORDER) +
  ". ALDOA rests on a sub-genome-wide eGFR signal and coloc.abf on the same SNPs gives PP.H4 "
  f"{g3(_ss.loc[('ALDOA', 'edQTL_vs_eGFR')].abf_same_set_H4_1e5)}. Calibrating the edQTL z in SuSiE (c swept over the observed range) changes the DNASE1 "
  f"edQTL credible set from {fs(_cdn.susie_edQTL_cs_sizes_primary)} to {fs(_cdn.susie_edQTL_cs_sizes)} variant(s) (CS lead PIP {g3(_cdn.susie_edQTL_cs_lead_pip_primary)} -> "
  f"{g3(_cdn.susie_edQTL_cs_lead_pip)}) and its PP.H4 at 1e-6 from {g3(_cdn.H4_1e6_primary)} to {_cdr6} (Section 1(a')). No BUN credible set exists outside "
  "CELA2B. The original CELA2B eGFR non-convergence is "
  "triggered by low-N / BUN-absent SNPs; the mechanism is not isolated (Surprise 7).")
w("")
# ---------------------------------------------------------------- Fix log
RC = rd("fix_round1_regression_check.tsv")
_fA = SS[(SS.gene == "ALDOA") & (SS.trait_pair == "edQTL_vs_eGFR")].iloc[0]
_dA = SD[(SD.gene == "ALDOA") & (SD.trait == "eGFR")].iloc[0]
w("## Fix log (round 1, after independent verification by lenses bridge_bun and susie_status)")
w("Every defect was re-checked against the primary data before any change. No verifier claim was disputed. Pre-fix outputs are preserved unmodified in "
  "`results/phase2/p24_bridges/_pre_fix_round1/`; re-running c2, d and f changed no pre-fix value: " +
  f"{int(RC.unchanged.sum())}/{len(RC)} pre-fix tables unchanged on every pre-fix value column (renamed/relabelled columns mapped; deliberate wording "
  f"changes listed) -> `{rel('fix_round1_regression_check.tsv')}`.")
w("1. **[major, bridge_bun] 'MR instrument = official lead at all 4 sites' covered only the coloc site.** Confirmed: registry mr_rep_site differs from the "
  "coloc site for CELA2B, DNASE1, RABGEF1. Changed: c2 columns renamed `coloc_site_instrument_*` and registry `mr_rep_*` columns added; new script j "
  "re-streams allpairs for the MR-rep sites (MD5 = a2's live-GCS value, gzip CRC, rows identical to the stageB cache where present) and new script k runs "
  "the same bridge there (positive control: k reproduces c2 at the coloc sites). Result: Summary (a), Section 1 (a2), Surprises 13-14 "
  f"(`{rel('source_bridge_mrrep.tsv')}`, `{rel('source_bridge_mrrep_ld.tsv')}`).")
w("2. **[major, bridge_bun] SuSiE 'converged' / 'resolved-shared' overstated.** Confirmed: CELA2B eGFR on its own full SNP set "
  f"({int(_fc.n_snp)} SNPs) does not converge ({int(_fc.niter)} iterations). Changed: new script l builds per-trait full-set inputs (positive control: their "
  "intersection equals script e's common set with identical z); f fits each full set and reports `convergence_scope`; 'resolved' is replaced by "
  "`cs_level_result` ('CS-level shared (not fine-mapped)') plus `qualifiers` and `state`, with p12=1e-6 shown beside 1e-5 "
  f"(`{rel('susie_status.tsv')}`, `{rel('susie_fullset_fits.tsv')}`).")
w("3. **[major, susie_status] Calibration not applied to SuSiE.** Confirmed. Changed: f refits the edQTL on z/c for c = min/median/max and reruns "
  "coloc.susie; rows appended to calib_sensitivity.tsv under the same CALIBRATION SENSITIVITY label (method = SuSiE...). DNASE1 PP.H4 at 1e-6 "
  f"{g3(_cdn.H4_1e6_primary)} -> {_cdr6}; edQTL CS {fs(_cdn.susie_edQTL_cs_sizes_primary)} -> {fs(_cdn.susie_edQTL_cs_sizes)} variant(s) (Surprise 16). "
  "The 'only DNASE1 stays >= 0.8 at 1e-6' and 'no CS identifies a single nucleotide' statements are now qualified as allpairs-scale results.")
w("4. **[major, susie_status] ALDOA labelled 'positive: resolved-shared'.** Confirmed: eGFR window lead P "
  f"{g3(2 * __import__('scipy.stats', fromlist=['norm']).norm.sf(_dA.lead_absz))} (|z| {g3(_dA.lead_absz)}); eGFR CS lbf {_dA.cs_lbf}; n_cs at L=1 = {_dA.n_cs_L1}; "
  f"coloc.abf on the identical {int(_fA.abf_same_set_nsnps)} SNPs PP.H4 {g3(_fA.abf_same_set_H4_1e5)} (H1 {g3(_fA.abf_same_set_H1_1e5)}) vs coloc.susie "
  f"{g3(_fA.coloc_susie_max_PP_H4_1e5)}. Changed: ALDOA edQTL-eGFR state = '{_fA.state}'.")
w("5. **[minor] Summary quoted calibration at one prior.** Changed: both priors and the H4 range over the observed c range are in Summary (a).")
w("6. **[minor] Calibration estimator: no interval, lax trigger.** Changed: c gets a variant bootstrap interval (stated as anti-conservative) and the "
  "observed ratio range, which d now sweeps; the label is direction + whether the range excludes 1; a 'material' flag tied to the coloc change replaces "
  "the |c-1|>0.02 trigger as the reported label (trigger kept for the record). Not done: an LD-block-aware interval.")
w("7. **[minor] 'screened-negative' conflated powered and uninformative negatives; BUN concordance not reconciled.** Changed: label "
  "'screened-negative - uninformative (no BUN signal detectable in window)'; new script n reports BUN at the eGFR lead (allele-aligned) beside the coloc "
  f"posterior (`{rel('bun_at_egfr_lead.tsv')}`); Surprises 6 and 15.")
w("8. **[minor] Kriging result rule-dependent; non-PSD LD unreported.** Changed: |z_std_diff|>3 counts, planted-flip power per trait, 'uninformative' "
  "gate where max|z|<3, LD rank / min eigenvalue, and capture of susieR's non-PSD message (Caveats). The |z_std_diff|>3 counts here (s re-estimated per "
  "fit) differ from the verifier's counts; both are reported as rule-dependent, neither is used as a gate.")
w("9. **[minor] z correlations range-restricted.** Changed: the official |z| range is printed beside each r, and the 'not a pure scalar' statement now "
  "rests on the within-site ratio range (Caveats).")
w("10. **[minor] Three-state collapse in the SuSiE column.** Changed: `state` = positive only without qualifiers; 'dependent (tags)' otherwise.")
w("11. **[minor] Variant attrition not reported.** Changed: `susie_attrition.tsv` / `susie_attrition_summary.tsv` (script l); RABGEF1 truncated eGFR peak "
  "is a qualifier in the status.")
w("12. **[minor] Null BUN fits counted as 'converged'; kriging power.** Changed: `fit_label` 'no signal (0 CS; max effect lbf, max V)'; `kriging_gate`.")
w("13. **[minor] Surprise 7 mechanism overstated.** Changed: reworded to 'trigger identified, mechanism not isolated'; the full-set result added. Not done: "
  "a direct z-versus-LD consistency test.")
w("14. **[minor] PIP labels / messages / LD rank.** Changed: 'CS lead PIP' vs 'global max PIP' (+ whether it lies in a CS), messages captured, LD rank.")
w("15. **[minor] BUN N attribution.** Changed: 'trans-ancestry total' withdrawn; the abstract (PMID 31152163, re-read) gives n = 416,178 with no "
  "ancestry qualifier (Surprise 4, Section 1(b)).")
w("")
# ---------------------------------------------------------------- 0
w("## 0. Crash recovery and input integrity")
w("A previous run of P2.4 was killed at ~18:53 on 2026-10-14. It had written scripts a/b/c, regional extracts (`extract/`, 18:47-18:50) and "
  "3 of 4 `allpairs_identity_*` files (18:52); script c died before writing any result table. All of it was treated as unverified: "
  "every input was re-derived from source by `40_p24_bridges_a2_reverify.py` into `extract_v2/`, and c was superseded by "
  "`40_p24_bridges_c2_source_bridge.py` (scripts a/b/c are left unmodified; their outputs are moved to `_crashed_run_2026-10-14/`).")
w("")
w("| input | check | result | file |")
w("|---|---|---|---|")
for t in ("Pancreas", "Artery-Tibial", "Adipose-Subcutaneous"):
    v = ver[t]
    pcs = "; ".join(f"{GENE[s]} {d['status']}" for s, d in v["positive_control_vs_stageB_cache"].items() if d["cache_rows"])
    w(f"| GTEx allpairs {t} | local bytes vs live GCS size; MD5 recomputed vs live GCS md5Hash; gzip CRC every member | "
      f"{v['local_bytes']} = {v['live_gcs']['size']}; MD5 {v['md5_b64_recomputed']} = {v['live_gcs']['md5Hash']}; {v['gzip_members']} member(s) OK; "
      f"coloc-input positive control: {pcs}; extract {v['vs_crashed_run']['status']} | `{rel('extract_v2/verify_' + t + '.json')}` |")
v = ver["lookup"]
w(f"| GTEx v8 lookup table (shared download `data/phase2_downloads/gtex_v8_lookup/`) | same as above | {v['local_bytes']} = {v['live_gcs']['size']}; "
  f"MD5 {v['md5_b64_recomputed']} = {v['live_gcs']['md5Hash']}; {v['lines_including_header']} lines | `{rel('extract_v2/verify_lookup.json')}` |")
vo = ver["other"]
for k, nm in (("gwas_eGFR", "CKDGen eGFR EA (GCST008059)"), ("gwas_BUN", "Wuttke 2019 BUN EA")):
    g = vo[k]
    w(f"| {nm} | local bytes vs server Content-Length (live HEAD); full gzip read | {g['local_bytes']} = {g['server_content_length']}; "
      f"{g['rows_scanned']} rows read; genome-wide max n_total_sum {g['max_n_total_sum_genomewide']} | `{rel('extract_v2/verify_other.json')}` |")
w(f"| crashed-run extracts (official, GWAS regional, .bim) | sha256 vs re-derivation | " +
  "; ".join(f"{d['file']}: {d['status']}" for d in vo["vs_crashed_run"]) + f" | `{rel('extract_v2/verify_other.json')}` |")
for t in ("Pancreas", "Artery-Tibial", "Adipose-Subcutaneous"):
    v = vmr[t]
    pcs = "; ".join(f"{s_} {d['status']} ({d['allpairs_rows']} rows)" for s_, d in v["positive_control_vs_stageB_cache"].items())
    w(f"| FIX ROUND 1: GTEx allpairs {t}, re-streamed for the MR-representative site(s) {', '.join(v['sites'])} | local bytes and MD5 recomputed vs the "
      f"live-GCS values a2 recorded; gzip CRC every member | {v['local_bytes']} = {v['streamed_bytes']}; MD5 {v['md5_b64_recomputed']} matches; "
      f"{v['gzip_members']} member(s) OK; vs stageB coloc-input cache: {pcs} | `{rel('extract_mrrep/verify_' + t + '.json')}` |")
w(f"| FIX ROUND 1: official .edsite / .signif rows for the MR-representative sites | read from data/edqtl/extracted ({vmr['official']['tissues_scanned']} tissues) | "
  f"{vmr['official']['edsite_rows']} .edsite rows, {vmr['official']['signif_rows']} signif rows | `{rel('extract_mrrep/verify_official.json')}` |")
w("")
# ---------------------------------------------------------------- 1
w("## 1. Claims (claim -> value -> file, row/column)")
w("### Genome builds and joins")
for _, r in BC.iterrows():
    w(f"- Build of {r.file}: {r.verdict} -> position = GRCh37 for {r.pos_equals_GRCh37}/{r.rsids_compared} rsIDs, = GRCh38 for "
      f"{r.pos_equals_GRCh38}; allele set matches GTEx lookup for {r.allele_set_matches_lookup} -> `{rel('build_check.tsv')}` (row file={r.file})")
w(f"- Registry records for the 4 core editing sites (exact editing_site match) -> {len(SB)}: " + ", ".join(f"`{k}`" for k in SB.record_key) +
  f" -> `{rel('source_bridge.tsv')}` col record_key")
for _, r in SB.drop_duplicates(["editing_site", "tissue"]).iterrows():
    w(f"- Official signif <-> allpairs join, {r.gene} {r.tissue} (key: site + tss_distance + lookup rsID/position/alleles; one-to-one ASSERTED): "
      f"{r.official_signif_rows} official rows, {r.shared_signif_variants} matched, {r.official_signif_absent_from_allpairs} absent from allpairs; "
      f"[{r.join_status_counts}] -> `{rel('source_bridge.tsv')}` cols official_signif_rows/shared_signif_variants/join_status_counts")
w(f"- Allpairs rows whose rsID is not placed at the implied GRCh38 position by the lookup: all are indels where the lookup carries a different "
  f"dbSNP151 rsID at that position (diagnostic in col identity_diag) -> `{rel('identity/allpairs_identity_<GENE>_<tissue>.tsv')}`")
w("### (a) Source bridge: allpairs (coloc input) vs official call set (MR instrument source)")
for _, r in SB.drop_duplicates(["editing_site", "tissue"]).iterrows():
    rk = r.record_key; f = rel("source_bridge.tsv")
    w(f"- {r.gene} {r.tissue}: per-(site, tissue) best instrument AT THE COLOC SITE == official .edsite lead -> {r.coloc_site_instrument_equals_official_lead} "
      f"({r.official_lead_rsid} = {r.official_lead_variant}, F={g3(r.coloc_site_instrument_F)}); registry gene-level MR representative = "
      f"{r.registry_mr_rep_site} / {r.registry_mr_rep_rsid} ({'same site' if r.mr_rep_is_coloc_site else 'a DIFFERENT site; bridged in (a2) below'}) -> "
      f"`{f}` (row {rk}; cols coloc_site_instrument_equals_official_lead, registry_mr_rep_site, mr_rep_is_coloc_site)")
    w(f"- {r.gene}: official lead present in allpairs -> {'detected' if r.official_lead_in_allpairs == 'yes' else 'not detected'}; official P={g3(r.official_lead_p)} "
      f"slope={g3(r.official_lead_slope)} SE={g3(r.official_lead_se)} vs allpairs P={g3(r.official_lead_allpairs_p)} slope={g3(r.official_lead_allpairs_slope)} "
      f"SE={g3(r.official_lead_allpairs_se)} (MAF {g3(r.official_lead_maf)} vs {g3(r.official_lead_allpairs_maf)}) -> `{f}` (row {rk}; cols official_lead_*)")
    w(f"- {r.gene}: same lead variant in both sources -> {r.official_lead_eq_allpairs_allcis_lead} (allpairs all-cis lead {r.allpairs_allcis_lead}, "
      f"P={g3(r.allpairs_allcis_lead_p)}, ties={r.allpairs_allcis_lead_ties}; coloc-input lead {r.allpairs_coloc_input_lead}) -> `{f}` (row {rk}; "
      f"cols official_lead_eq_allpairs_allcis_lead, allpairs_allcis_lead)")
    w(f"- {r.gene}: z correlation allpairs vs official over shared significant variants (official |z| range {r.abs_z_official_range}: range-restricted, "
      f"so r is not comparable across sites) -> Pearson {g3(r.z_pearson)}, Spearman {g3(r.z_spearman)}; "
      f"slope sign agreement {r.slope_sign_agree}/{r.slope_sign_agree + r.slope_sign_disagree} -> `{f}` (row {rk}; cols z_pearson, z_spearman, abs_z_official_range)")
    w(f"- {r.gene}: ratios allpairs/official -> slope [{r.slope_ratio_ap_over_off}]; SE [{r.se_ratio_ap_over_off}]; P [{r.p_ratio_ap_over_off}]; "
      f"z [{r.z_ratio_ap_over_off}]; |dMAF| [{r.abs_maf_diff}]; implied-N ratio [{r.impliedN_ratio_ap_over_off}] -> `{f}` (row {rk}; cols *_ratio_ap_over_off)")
    w(f"- {r.gene}: registry leads reproduced (ed_lead_cis, ed_lead_merged, out_lead, nSNP) -> {r.ed_lead_cis_reproduces}, {r.ed_lead_merged_reproduces}, "
      f"{r.out_lead_reproduces}, {r.nSNP_reproduces} -> `{f}` (row {rk})")
import glob as _glob
_V2 = pd.concat([rd("source_bridge_variants.tsv"), rd("source_bridge_mrrep_variants.tsv")], ignore_index=True)
_abs = _V2[_V2.p_ap.isna()]; _pres = _V2[_V2.p_ap.notna()]
_apf = sorted(_glob.glob(os.path.join(P, "extract_v2", "allpairs_core_*.tsv")) + _glob.glob(os.path.join(P, "extract_mrrep", "allpairs_mrrep_*.tsv")))
_apm = pd.concat([pd.read_csv(f_, sep="\t", usecols=["gene_id", "maf"]).assign(src=os.path.basename(f_)) for f_ in _apf])
_apmin = _apm.groupby(["src", "gene_id"]).maf.min()
w(f"- **Allpairs is restricted to MAF >= 0.05**: official significant variants absent from allpairs: {len(_abs)}, of which with official MAF >= 0.05: "
  f"{int((_abs.maf_off >= 0.05).sum())} (max {g3(_abs.maf_off.max())}); matched variants with official MAF < 0.05: {int((_pres.maf_off < 0.05).sum())}; "
  f"minimum allpairs MAF over {len(_apmin)} site x extract units = {g3(_apmin.min())} (rows with MAF < 0.05: {int((_apm.maf < 0.05).sum())}) -> "
  "`" + rel("source_bridge_variants.tsv") + "`, `" + rel("source_bridge_mrrep_variants.tsv") + "` (cols maf_off, p_ap), `extract_v2/allpairs_core_*.tsv`, `extract_mrrep/allpairs_mrrep_*.tsv`")
w("### (a2) FIX ROUND 1: source bridge at the registry's gene-level MR representative")
w(f"- POSITIVE CONTROL: the bridge functions of script k reproduce c2 at the 4 coloc sites -> {bool(SBMPC.reproduces.all())} "
  f"({int(SBMPC.fields_compared.iloc[0])} fields + the per-variant table per site) -> `{rel('source_bridge_mrrep_positive_control.tsv')}`")
for g in GORDER:
    r = SBM.loc[g]; f = rel("source_bridge_mrrep.tsv")
    w(f"- {g}: MR representative {r.mr_rep_site} {r.mr_rep_tissue} ({'= coloc site' if r.mr_rep_is_coloc_site else 'coloc site ' + r.coloc_site}); "
      f"instrument {r.mr_rep_instrument_rsid} (F={g3(r.mr_rep_instrument_F)}, q={g3(r.mr_rep_instrument_qval)}; registry mr_gene_fdr {g3(r.registry_mr_gene_fdr)}) "
      f"== official .edsite lead -> {r.mr_rep_instrument_equals_official_lead}; == registry mr_rep_rsid -> {r.mr_rep_instrument_equals_registry_rsid}; "
      f"official lead in allpairs -> {'detected' if r.official_lead_in_allpairs == 'yes' else 'not detected'} (official P={g3(r.official_lead_p)} vs allpairs "
      f"P={g3(r.official_lead_allpairs_p)}); same lead -> {r.official_lead_eq_allpairs_allcis_lead} (allpairs lead {r.allpairs_allcis_lead}, r^2 with the "
      f"instrument {g3(mld(g, 'mr_rep_instrument', 'mr_rep_allpairs_lead').r2)}); join {r.shared_signif_variants}/{r.official_signif_rows} official signif "
      f"rows matched ({r.official_signif_absent_from_allpairs} absent; their max official MAF "
      f"{g3(_vm[(_vm.gene == g) & _vm.p_ap.isna()].maf_off.max()) if r.official_signif_absent_from_allpairs else 'NA'}); z ratio [{r.z_ratio_ap_over_off}]; SE ratio [{r.se_ratio_ap_over_off}]; "
      f"z Pearson {g3(r.z_pearson)} (official |z| {r.abs_z_official_range}); registry coloc records at this site: {r.registry_records_at_mr_rep_site} "
      f"(registry mr_rep_coloc_H4 {g3(r.registry_mr_rep_coloc_H4)}) -> `{f}` (row gene={g})")
    _x = mld(g, 'mr_rep_instrument', 'coloc_site_allpairs_lead').r2
    w(f"  - {g} LD (1000G EUR) of the MR instrument {r.mr_rep_instrument_rsid} with: coloc-site official lead "
      f"{g3(mld(g, 'mr_rep_instrument', 'coloc_site_official_lead').r2)}, coloc-site allpairs lead "
      + (g3(_x) if _x == _x else "not computable (lead not in panel)")
      + f", eGFR lead {g3(mld(g, 'mr_rep_instrument', 'eGFR_lead').r2)}, BUN lead {g3(mld(g, 'mr_rep_instrument', 'BUN_lead').r2)} -> "
      f"`{rel('source_bridge_mrrep_ld.tsv')}` (rows gene={g}, role_a=mr_rep_instrument)")
w("- Lead-variant LD (1000G EUR, plink --r, genotype r^2; GRCh37 position + allele set checked against the panel for every lead):")
for rk, d in LD.groupby("record_key", sort=False):
    sel = d[(d.role_a == "official_lead") & d.role_b.isin(["allpairs_allcis_lead", "outcome_lead", "eGFR_lead", "BUN_lead"])]
    parts = [f"{r.role_b} {r.snp_b}: " + (g3(r.r2) if r.r2 == r.r2 else r.status) for r in sel.itertuples()]
    eb = d[(d.role_a == "eGFR_lead") & (d.role_b == "BUN_lead")].iloc[0]
    w(f"  - `{rk}`: official lead {sel.snp_a.iloc[0]} vs " + "; ".join(parts) + f"; eGFR lead vs BUN lead r^2 {g3(eb.r2)} -> "
      f"`{rel('source_bridge_lead_ld.tsv')}` (rows record_key={rk}; col r2)")
w("- BUN lead here = max |z| BUN SNP in the record's +-1 Mb cis window (35-style merge); eGFR lead likewise -> "
  f"`{rel('source_bridge.tsv')}` cols bun_lead, bun_lead_absz, egfr_lead, egfr_lead_absz: " +
  "; ".join(f"{r.gene} BUN {r.bun_lead} |z|={g3(r.bun_lead_absz)}, eGFR {r.egfr_lead} |z|={g3(r.egfr_lead_absz)}" for _, r in SB.drop_duplicates(['editing_site', 'tissue']).iterrows()))
w("### (a') CALIBRATION SENSITIVITY (does not replace the primary analysis)")
w(f"- Estimator: c = median over shared significant variants of z_allpairs/z_official; SE_allpairs' = SE_allpairs x c for every cis variant of the site; "
  f"slopes and MAF unchanged. With coloc's estimated sdY this is exactly a z/c rescale. Assumptions (not tested): one z scale factor per site common to "
  f"all cis variants; c estimated from official-SIGNIFICANT (selected) variants, which sit in one LD block. Because the per-variant ratio varies within a "
  f"site, c is swept over the observed range [min, median, max]; the variant-level bootstrap interval is reported but is anti-conservative (variants in LD). "
  f"The original trigger |c-1|>0.02 fired at all 4 sites and is kept only for the record; the reported label is the direction and whether the ratio range "
  f"excludes 1, and 'material' is decided by the coloc change (rule in col materiality_rule) -> `{rel('calib_factors.tsv')}`, `{rel('calib_sensitivity.tsv')}`")
for _, r in CF.iterrows():
    w(f"- {r.gene} {r.tissue}: c={g3(r.c_median_zratio)} (least squares {g3(r.c_ls)}; bootstrap 95% {g3(r.c_boot95_lo)}-{g3(r.c_boot95_hi)}; z ratio {r.zratio}); "
      f"{r.disagreement_label}; old trigger met -> {r.systematic_disagreement} -> `{rel('calib_factors.tsv')}` (row {r.editing_site})")
for (rk_, vs_), d in CALA.groupby(["record_key", "versus"], sort=False):
    pm = d[d.c_choice == "median"].iloc[0]
    w(f"- coloc.abf `{rk_}` vs {vs_}: H4 p12=1e-5 {g3(pm.H4_1e5_primary)} -> {g3(pm.H4_1e5_calibrated)} at median c (range over c {pm.H4_1e5_range_over_c}; "
      f"H3 {g3(pm.H3_1e5_primary)} -> {g3(pm.H3_1e5_calibrated)}); H4 p12=1e-6 {g3(pm.H4_1e6_primary)} -> {g3(pm.H4_1e6_calibrated)} (range {pm.H4_1e6_range_over_c}; "
      f"H3 {g3(pm.H3_1e6_primary)} -> {g3(pm.H3_1e6_calibrated)}); material -> {pm.material_for_coloc} -> `{rel('calib_sensitivity.tsv')}` "
      f"(rows record_key={rk_}, versus={vs_}, method=coloc.abf)")
for (rk_, vs_), d in CALS.groupby(["record_key", "versus"], sort=False):
    pm = d[d.c_choice == "median"].iloc[0]
    w(f"- SuSiE + coloc.susie `{rk_}` edQTL vs {vs_} (edQTL z / c): edQTL CS sizes {fs(pm.susie_edQTL_cs_sizes_primary)} -> "
      + ", ".join(f"{fs(x.susie_edQTL_cs_sizes)} (c {x.c_choice} {g3(x.c_value)})" for x in d.itertuples()) +
      f"; CS lead PIP {g3(pm.susie_edQTL_cs_lead_pip_primary)} -> " + ", ".join(g3(x.susie_edQTL_cs_lead_pip) for x in d.itertuples()) +
      f"; global max PIP -> " + ", ".join(f"{g3(x.susie_edQTL_global_max_pip)} ({x.susie_edQTL_global_max_pip_snp})" for x in d.itertuples()) +
      f"; CS lbf {pm.susie_edQTL_cs_lbf_primary} -> " + ", ".join(str(x.susie_edQTL_cs_lbf) for x in d.itertuples()) +
      f"; coloc.susie PP.H4 1e-5 {g3(pm.H4_1e5_primary)} -> {g3(d.H4_1e5_calibrated.min())}-{g3(d.H4_1e5_calibrated.max())}; "
      f"1e-6 {g3(pm.H4_1e6_primary)} -> {g3(d.H4_1e6_calibrated.min())}-{g3(d.H4_1e6_calibrated.max())} -> `{rel('calib_sensitivity.tsv')}` "
      f"(rows record_key={rk_}, versus={vs_}, method=SuSiE...)")
w("### (b) BUN colocalization")
w(f"- BUN source: Wuttke et al., Nat Genet 2019;51(6):957-972, PMID 31152163, doi 10.1038/s41588-019-0407-x; quantitative trait; file = European-ancestry "
  f"meta-analysis (`BUN_overall_EA_YL_20171108_METAL1_nstud24`), N used = genome-wide max n_total_sum = {vo['gwas_BUN']['max_n_total_sum_genomewide']} "
  f"(the PMID 31152163 abstract reports n = 416,178 for BUN with no ancestry qualifier; that figure does not describe this EA file) -> "
  f"`{rel('extract_v2/verify_other.json')}` key gwas_BUN.max_n_total_sum_genomewide")
w(f"- eGFR N in scripts/35 (567,460) equals the eGFR file's genome-wide max n_total_sum {vo['gwas_eGFR']['max_n_total_sum_genomewide']} -> "
  f"`{rel('extract_v2/verify_other.json')}` key gwas_eGFR.max_n_total_sum_genomewide")
w(f"- POSITIVE CONTROL: re-implementation of scripts/35 reproduces the registry for all {len(PC)} records -> {bool(PC.reproduces.all())}; "
  f"nSNP identical; max |dH| over H0-H4 at both priors = {g3(PC.max_abs_diff_H.max())} (registry stores 6 significant digits) -> "
  f"`{rel('positive_control_coloc.tsv')}` cols reproduces, max_abs_diff_H")
for _, r in BUN.iterrows():
    w(f"- `{r.record_key}` {r.analysis} [{r.input}]: nSNP={r.nSNP}; p12=1e-5 H0..H4 = {g3(r.H0_1e5)}, {g3(r.H1_1e5)}, {g3(r.H2_1e5)}, {g3(r.H3_1e5)}, "
      f"{g3(r.H4_1e5)}; p12=1e-6 H0..H4 = {g3(r.H0_1e6)}, {g3(r.H1_1e6)}, {g3(r.H2_1e6)}, {g3(r.H3_1e6)}, {g3(r.H4_1e6)}; lead1 {r.lead1}, lead2 {r.lead2} "
      f"(|z|={g3(r.lead2_absz)}); top SNP {r.top_snp_H4} -> `{rel('bun_coloc.tsv')}` (row record_key={r.record_key}, analysis={r.analysis}, input={r.input})")
for g in GORDER:
    r = BAE.loc[g]
    w(f"- FIX ROUND 1: BUN at the eGFR lead ({g} {r.egfr_lead}; = registry 'BUN test variant' -> {r.lead_equals_registry_test_variant}), allele-aligned on "
      f"RSID + Pos_b37 + allele set to the eGFR effect allele {r.effect_allele_eGFR}: eGFR z {g3(r.eGFR_z)}; BUN z {g3(r.BUN_z_from_P)} (from P; beta/SE "
      f"{g3(r.BUN_z_beta_over_se)}), two-sided P {g3(r.BUN_p_two_sided)}, concordant (eGFR-lowering allele raises BUN) -> {r.concordant_kidney_direction}, "
      f"one-sided P {g3(r.BUN_p_one_sided_concordant)}; equals results/stageB/BUN_dumbbell_sourcedata.tsv -> {r.dumbbell_matches}; beside it the edQTL-BUN "
      f"coloc H1/H4 at 1e-5 = {g3(r.edQTL_BUN_coloc_H1_1e5)}/{g3(r.edQTL_BUN_coloc_H4_1e5)} (BUN window lead {r.BUN_window_lead}, |z| {g3(r.BUN_window_lead_absz)}) "
      f"-> `{rel('bun_at_egfr_lead.tsv')}` (row gene={g})")
w(f"- Printed precision: BUN Effect/StdErr median {GP.loc['BUN'].effect_sigdigits_median:g}/{GP.loc['BUN'].se_sigdigits_median:g} significant digits; "
  f"|beta/SE| differs from the P-derived |z| by >5% for a fraction {GP.loc['BUN'].share_off_by_more_than_5pct:.3f} of {int(GP.loc['BUN'].n_compared)} "
  f"regional BUN SNPs (eGFR: {GP.loc['eGFR'].share_off_by_more_than_5pct:.3f} of {int(GP.loc['eGFR'].n_compared)}); the P-value-input rows above are the "
  f"sensitivity -> `{rel('gwas_precision_check.tsv')}`")
w("### (c) SuSiE diagnostics (L=10, max_iter=1000, out-of-sample 1000G EUR LD, n=489)")
for _, r in SD.iterrows():
    w(f"- {r.gene} {r.trait} (common set): n_snp={r.n_snp}, n={r.n}; {r.fit_status}; converged={r.converged}, iterations={int(r.niter)}, final ELBO={g3(r.elbo_final)}; "
      + (f"credible sets={int(r.n_cs)} (sizes {r.cs_sizes}; purity min|r| {r.cs_purity_min_abs_corr}; CS lead {r.cs_lead_snps} CS lead PIP {r.cs_lead_pips}; "
         f"CS lbf {r.cs_lbf}); " if r.n_cs > 0 else f"{r.fit_label}; ") +
      f"global max PIP {g3(r.global_max_pip)} at {r.global_max_pip_snp} (inside a CS -> {r.global_max_pip_in_a_cs}); n_cs at L=1 -> {r.n_cs_L1}; "
      f"estimate_s_rss s={g3(r.s_est_null_mle)}; kriging flagged: vignette rule (logLR>2 & |z|>2) = {r.kriging_flagged}, |z_std_diff|>3 = "
      f"{r.kriging_flagged_zstd3} (of which |z|>2: {r.kriging_zstd3_with_absz_gt2}; max logLR {g3(r.kriging_max_logLR)}); vignette-rule power {r.kriging_gate}; "
      f"LD rank {r.ld_rank} of p={r.ld_p}, min eigenvalue {g3(r.ld_min_eig)}, non-PSD warning printed -> {r.non_psd_warning} "
      f"-> `{rel('susie_diagnostics.tsv')}` (row gene={r.gene}, trait={r.trait})")
for _, r in FU.iterrows():
    w(f"- FIX ROUND 1 full-set fit {r.gene} {r.trait}: n_snp={r.n_snp} ({r.n_not_in_common_set} not in the common set); converged={r.converged}, "
      f"iterations={int(r.niter)}; credible sets={int(r.n_cs)}" + (f" (sizes {r.cs_sizes}; CS lead {r.cs_lead_snps} PIP {r.cs_lead_pips}); "
      f"common-set CS lead {r.common_set_cs_lead} inside a full-set CS -> {r.common_set_cs_lead_in_a_full_set_cs}" if r.n_cs > 0 else "") +
      f"; s={g3(r.s_est_null_mle)} -> `{rel('susie_fullset_fits.tsv')}` (row gene={r.gene}, trait={r.trait})")
for _, r in SS.iterrows():
    w(f"- coloc.abf on the identical SuSiE SNP set, {r.gene} {r.trait_pair}: nsnps {r.abf_same_set_nsnps}; PP.H4 1e-5 {g3(r.abf_same_set_H4_1e5)} (H1 "
      f"{g3(r.abf_same_set_H1_1e5)}, H3 {g3(r.abf_same_set_H3_1e5)}); PP.H4 1e-6 {g3(r.abf_same_set_H4_1e6)} -> `{rel('susie_status.tsv')}` "
      f"(row gene={r.gene}, trait_pair={r.trait_pair}; cols abf_same_set_*)")
for g in GORDER:
    a_ = ATS.loc[g]
    w(f"- Variant attrition, {g}: {a_.n_abs_z_gt4} allpairs variants with |z|>4 in the +-200 kb window, {a_.n_included} in the SuSiE input; excluded: "
      f"{a_.excluded_by_reason if isinstance(a_.excluded_by_reason, str) else 'none'}; allpairs window lead {a_.allpairs_window_lead}: {a_.allpairs_window_lead_status}; +-1 Mb eGFR lead "
      f"{ful[g]['cis_window_eGFR_lead']['rsid']} inside the SuSiE window -> {ful[g]['cis_window_eGFR_lead']['inside_susie_window']} -> "
      f"`{rel('susie_attrition.tsv')}`, `{rel('susie_attrition_summary.tsv')}` (row gene={g}), `{rel('susie_inputs_full/' + g + '_full_log.json')}`")
for _, r in SC.iterrows():
    if isinstance(r.note, str) and r.note:
        w(f"- coloc.susie {r.gene} {r.pair} p12={r.p12}: {r.note} -> `{rel('susie_coloc.tsv')}`"); continue
    w(f"- coloc.susie {r.gene} {r.pair} p12={r.p12:g}: {r.hit1} ~ {r.hit2}: PP.H3={g3(r['PP.H3.abf'])}, PP.H4={g3(r['PP.H4.abf'])} (nsnps {r.nsnps}) -> "
      f"`{rel('susie_coloc.tsv')}` (row gene={r.gene}, pair={r.pair}, p12={r.p12:g})")
for gname in ("CELA2B", "ALDOA", "DNASE1", "RABGEF1"):
    c = pd.read_csv(os.path.join(P, "susie", f"{gname}_credible_sets.tsv"), sep="\t")
    sets = {t: set(d.variant) for t, d in c.groupby("trait")}
    tops = "; ".join(f"{t} top {d.sort_values('pip').iloc[-1].variant} (PIP {g3(d.pip.max())})" for t, d in c.groupby("trait"))
    w(f"- {gname} credible-set overlap edQTL&eGFR = {len(sets.get('edQTL', set()) & sets.get('eGFR', set()))} variants, edQTL&BUN = "
      f"{len(sets.get('edQTL', set()) & sets.get('BUN', set()))}; {tops} -> `{rel('susie/' + gname + '_credible_sets.tsv')}`")
for _, r in SPC.iterrows():
    w(f"- POSITIVE CONTROL (cached results/stageB/susie inputs, scripts/21 settings max_iter=200): {r.gene}: edQTL {r.edQTL_fit}; eGFR {r.eGFR_fit}; "
      f"coloc.susie {r.coloc_susie if isinstance(r.coloc_susie, str) else 'not run'}; abf fallback H4 {g3(r.abf_fallback_H4)} -> `{rel('susie_positive_control_cached.tsv')}`")
for _, r in NC.iterrows():
    w(f"- CELA2B cached-input non-convergence diagnosis: {r.analysis}" + ("" if pd.isna(r.max_iter) else
      f" (n_snp {r.n_snp}, max_iter {int(r.max_iter)}): converged={r.converged}, iterations={int(r.niter)}, credible sets={int(r.n_cs)}"
      + (f", members (top PIP) {r.cs_members}" if isinstance(r.cs_members, str) and r.cs_members else "")) +
      (f"; {r.note}" if isinstance(r.note, str) and r.note else "") + f" -> `{rel('susie/CELA2B_cached_nonconvergence.tsv')}`")
w("")
# ---------------------------------------------------------------- 2
w("## 2. Status per locus (keyed by exact record_key)")
w("Columns: (A) coloc-site official lead (= per-(site, tissue) best instrument) in allpairs; (A2) registry gene-level MR representative: site, "
  "bridge result and r^2 with the coloc-site lead; (B) allpairs-vs-official disagreement (direction, range) and whether calibration is material for this "
  "record's coloc; (C) edQTL-BUN coloc.abf; (D) eGFR-BUN coloc.abf; (C2) BUN at the eGFR lead (single-variant concordance, not coloc); "
  "(E) SuSiE edQTL-vs-record-outcome; (F) SuSiE edQTL-BUN. coloc labels: positive = PP.H4>=0.8 at p12=1e-5 (prior-dependent if <0.8 at 1e-6); "
  "screened-negative (distinct) = PP.H3>=0.8; screened-negative - uninformative = the BUN (or other) trait has no detectable signal in the window "
  "(H0/H1/H2-dominated). Posteriors are shown at p12=1e-5 / 1e-6.")
w("")
w("| record_key | (A) | (A2) MR representative | (B) | (C) edQTL-BUN | (D) eGFR-BUN | (C2) BUN at eGFR lead | (E) SuSiE edQTL-outcome | (F) SuSiE edQTL-BUN |")
w("|---|---|---|---|---|---|---|---|---|")
for _, r in SB.iterrows():
    rk = r.record_key; gn = r.gene
    A = "detected" if r.official_lead_in_allpairs == "yes" else "not detected at available coverage"
    A += "; same lead" if r.official_lead_eq_allpairs_allcis_lead else f"; different lead (allpairs {r.allpairs_allcis_lead})"
    m = SBM.loc[gn]
    A2 = (f"{'same as coloc site' if m.mr_rep_is_coloc_site else 'DIFFERENT site ' + m.mr_rep_site} ({m.mr_rep_instrument_rsid}); instrument == official lead "
          f"{m.mr_rep_instrument_equals_official_lead}; {'detected' if m.official_lead_in_allpairs == 'yes' else 'not detected'} in allpairs; c {g3(m.c_median_zratio)}; "
          f"r^2 with coloc-site lead {g3(mld(gn, 'mr_rep_instrument', 'coloc_site_official_lead').r2)}")
    ca = CALA[(CALA.record_key == rk) & (CALA.versus == r.outcome)].iloc[0]
    B = (f"{r.disagreement_label}; calibration {'MATERIAL' if ca.material_for_coloc else 'not material'} for this coloc "
         f"(H4 {g3(ca.H4_1e5_primary)} -> {ca.H4_1e5_range_over_c} / {g3(ca.H4_1e6_primary)} -> {ca.H4_1e6_range_over_c})")

    def lab(an, t1):
        b = BUN[(BUN.record_key == rk) & (BUN.analysis == an) & BUN.input.str.startswith("primary")].iloc[0]
        hs = [b.H0_1e5, b.H1_1e5, b.H2_1e5, b.H3_1e5, b.H4_1e5]
        dom = ["H0", "H1", "H2", "H3", "H4"][int(np.argmax(hs))]
        if b.H4_1e5 >= 0.8:
            st = "positive" + (" at p12=1e-5 only (prior-dependent)" if b.H4_1e6 < 0.8 else "")
        elif b.H3_1e5 >= 0.8:
            st = "screened-negative (distinct signals)"
        elif dom in ("H0", "H1"):
            st = "screened-negative - uninformative (no BUN signal detectable in window)"
        elif dom == "H2":
            st = f"screened-negative - uninformative (no {t1} signal in window)"
        else:
            st = "screened-negative (inconclusive)"
        return f"{st}: H4 {g3(b.H4_1e5)}/{g3(b.H4_1e6)}, H3 {g3(b.H3_1e5)}/{g3(b.H3_1e6)}; dominant {dom} ({g3(max(hs))})"
    ba = BAE.loc[gn]
    C2 = (f"{ba.egfr_lead}: BUN z {g3(ba.BUN_z_from_P)}, {'concordant' if ba.concordant_kidney_direction else 'DISCORDANT'}, one-sided P "
          f"{g3(ba.BUN_p_one_sided_concordant)} (two-sided {g3(ba.BUN_p_two_sided)})")

    def susie_lab(pair):
        s_ = SS[(SS.gene == gn) & (SS.trait_pair == pair)].iloc[0]
        core = f"{s_.state}: {s_.cs_level_result}"
        if s_.cs_level_result.startswith("CS-level"):
            core += f" (coloc.susie PP.H4 {g3(s_.coloc_susie_max_PP_H4_1e5)}/{g3(s_.coloc_susie_max_PP_H4_1e6)}; coloc.abf same SNPs {g3(s_.abf_same_set_H4_1e5)}/{g3(s_.abf_same_set_H4_1e6)})"
        core += f"; flagged; attempted={s_.attempted}; {s_.convergence_scope}"
        if isinstance(s_.qualifiers, str) and s_.qualifiers:
            core += f"; qualifiers: {s_.qualifiers}"
        if s_.n_cs_b == 0 or s_.n_cs_a == 0:
            core += f"; {s_.fit_label_b if s_.n_cs_b == 0 else s_.fit_label_a}"
        return core
    E = susie_lab("edQTL_vs_eGFR") if r.outcome == "eGFR" else "not-screened (SuSiE run for eGFR and BUN only)"
    F = susie_lab("edQTL_vs_BUN")
    w(f"| `{rk.replace('|', '\\|')}` | {A} | {A2} | {B} | {lab('edQTL_vs_BUN', 'edQTL')} | {lab('eGFR_vs_BUN', 'eGFR')} | {C2} | {E} | {F} |")
w("")
w("Why each locus is in the SuSiE analysis: all four were selected by the P2.4 brief as the registry's kidney-core loci (`registry/core_bridges.tsv`). "
  "In the original pipeline, `results/stageB/gene_level_all.tsv` needs_susie (gene x eGFR) = " +
  ", ".join(f"{r.gene} {r.original_needs_susie_flag_gene_eGFR}" for _, r in SS[SS.trait_pair == 'edQTL_vs_eGFR'].iterrows()) +
  "; scripts/21 ran SuSiE for " + ", ".join(SS[(SS.trait_pair == 'edQTL_vs_eGFR') & SS.original_susie_run_scripts21].gene) +
  f" only -> `{rel('susie_status.tsv')}` cols original_needs_susie_flag_gene_eGFR, original_susie_run_scripts21")
w("")
# ---------------------------------------------------------------- 3 Surprises
XL = rd("extra_ld.tsv")
xl = lambda a, b: g3(XL[(XL.snp_a == a) & (XL.snp_b == b)].r2.iloc[0])
sbu = SB.drop_duplicates(["editing_site", "tissue"]).set_index("gene")
V = rd("source_bridge_variants.tsv")
absent = V[V.allpairs_variant_id.isna()]
bunp = BUN[BUN.input.str.startswith("primary")]
b_ = lambda rk, an, col: bunp[(bunp.record_key == rk) & (bunp.analysis == an)][col].iloc[0]
rkC, rkA, rkD, rkR = "chr1_15490612|Pancreas|eGFR", "chr16_30068553|Artery-Tibial|eGFR", "chr16_3678761|Adipose-Subcutaneous|eGFR", "chr7_66740097|Artery-Tibial|eGFR"
ldv = lambda rk, ra, rb: g3(LD[(LD.record_key == rk) & (LD.role_a == ra) & (LD.role_b == rb)].r2.iloc[0])
ncv = NC[NC.analysis == "cached input as scripts/21 (z aligned to .bim A1)"]
nc_other = NC[~NC.analysis.str.startswith("cached input as scripts/21") & NC.max_iter.notna()]
nc_mem = NC[NC.analysis.str.contains("CS members recorded")].iloc[0]
sdC = SD[(SD.gene == "CELA2B") & (SD.trait == "eGFR")].iloc[0]
egd = pd.read_csv(os.path.join(P, "susie", "CELA2B_cached_snpdiff.tsv"), sep="\t")
c = sbu.loc["CELA2B"]
w("## 3. Surprises (contradictions of the brief, the registry or the Phase 1 register)")
w(f"1. **CELA2B: GTEx's official lead is NOT rs143510625.** The official .edsite lead and MR instrument for `{rkC}` is {c.official_lead_rsid} "
  f"({c.official_lead_variant}, official P={g3(c.official_lead_p)}), which IS in the 1000G EUR panel and is in r^2 {ldv(rkC, 'official_lead', 'eGFR_lead')} "
  f"with the eGFR lead and {ldv(rkC, 'official_lead', 'BUN_lead')} with the BUN lead. rs143510625 is the lead of the public allpairs file "
  f"(P={g3(c.allpairs_allcis_lead_p)}). Phase1_Correction_Register C04 ('GTEx's true lead rs143510625 is not in the LD panel') and registry/core_bridges.tsv "
  f"('edQTL lead (all cis)' = rs143510625, r^2 'not computable') conflate the two sources; registry/coloc_records.tsv col edqtl_lead_gtex "
  f"(chr1_15581747_C_T_b38) is correct. -> `{rel('source_bridge.tsv')}`, `{rel('source_bridge_lead_ld.tsv')}`")
w("2. **The coloc input (allpairs) and the MR instruments (official call set) come from different model runs** (brief's [HYPOTHESIS] supported). "
  "At exactly joined variant-site pairs, MAF and implied N are identical (same donors/genotypes), but SEs differ by a near-constant per-site factor "
  "and slopes by a variable one, so z differs: median z ratio allpairs/official " +
  ", ".join(f"{gn} {g3(sbu.loc[gn].calib_c_median)}" for gn in ("CELA2B", "ALDOA", "DNASE1", "RABGEF1")) +
  f". Largest: DNASE1 official lead P={g3(sbu.loc['DNASE1'].official_lead_p)} vs allpairs P={g3(sbu.loc['DNASE1'].official_lead_allpairs_p)}. "
  f"Consistent with a different phenotype transformation and/or covariate set (which one is not established). The allpairs GCS objects were "
  f"created 2023-02-08 (generation stamp in extract_v2/verify_<T>.json). MR (official) and coloc (allpairs) therefore did not test the same edQTL model. "
  f"-> `{rel('source_bridge.tsv')}`, `{rel('calib_factors.tsv')}`")
w(f"3. **The public allpairs file is restricted to MAF >= 0.05; the official call set is not.** At ALDOA {len(absent)} official signif variants have no "
  f"allpairs row ({', '.join(f'{r.official_variant} MAF={g3(r.maf_off)} P={g3(r.p_off)}' for r in absent.itertuples())}); the strongest, rs116878064, is in r^2 "
  f"{xl('rs116878064', 'rs114588746')} with the ALDOA lead, so the tested signal is unchanged. At the MR-representative sites the same filter removes "
  + ", ".join(f"{g} {int(SBM.loc[g].official_signif_absent_from_allpairs)}/{int(SBM.loc[g].official_signif_rows)}" for g in GORDER) +
  f" official signif variants (max official MAF among them {g3(_vm[_vm.p_ap.isna()].maf_off.max())}). Absent variants with MAF >= 0.05: "
  f"{int((_abs.maf_off >= 0.05).sum())}; allpairs rows with MAF < 0.05: {int((_apm.maf < 0.05).sum())} (fix round 1; this explains the ALDOA gap the "
  f"round-0 FINDINGS left unexplained). -> `{rel('source_bridge_variants.tsv')}`, "
  f"`{rel('source_bridge_mrrep_variants.tsv')}` (rows with empty p_ap; col maf_off), `{rel('extra_ld.tsv')}`")
w(f"4. **BUN sample size:** the EA file's maximum N is {vo['gwas_BUN']['max_n_total_sum_genomewide']}; Findings_Ledger.md lists 'n=416k'. The Wuttke 2019 "
  "abstract (PMID 31152163) reports n = 416,178 for BUN without an ancestry qualifier; that figure does not describe the EA file used here (fix round 1: "
  "the round-0 wording 'trans-ancestry total' was not supported by the abstract and is withdrawn). -> `" + rel("extract_v2/verify_other.json") + "`")
w(f"5. **BUN Effect/StdErr are printed to a median {GP.loc['BUN'].effect_sigdigits_median:g} significant digits in the source file** (eGFR: "
  f"{GP.loc['eGFR'].effect_sigdigits_median:g}/{GP.loc['eGFR'].se_sigdigits_median:g}); z from beta/SE is therefore coarse "
  f"(`{rel('gwas_precision_check.tsv')}`). The P-value-input "
  f"coloc sensitivity changes edQTL-BUN H4 by at most {g3((BUN[BUN.input.str.startswith('sens')].set_index('record_key').H4_1e5 - bunp[bunp.analysis=='edQTL_vs_BUN'].set_index('record_key').H4_1e5).abs().max())} "
  f"(p12=1e-5). -> `{rel('bun_coloc.tsv')}`")
w("6. **BUN does not bridge to the edQTL signal at ALDOA, DNASE1 or RABGEF1.** The regional BUN lead is a different variant from the registry's 'BUN test "
  f"variant' (= eGFR lead) and is nearly independent of the edQTL lead (r^2 ALDOA {ldv(rkA, 'official_lead', 'BUN_lead')}, DNASE1 {ldv(rkD, 'official_lead', 'BUN_lead')}, "
  f"RABGEF1 {ldv(rkR, 'official_lead', 'BUN_lead')}); edQTL-BUN coloc is H1-dominated (H1 ALDOA {g3(b_(rkA, 'edQTL_vs_BUN', 'H1_1e5'))}, DNASE1 "
  f"{g3(b_(rkD, 'edQTL_vs_BUN', 'H1_1e5'))}, RABGEF1 {g3(b_(rkR, 'edQTL_vs_BUN', 'H1_1e5'))}) and SuSiE finds no BUN credible set at these three. This is "
  f"absence of a detectable BUN signal in the window (H3 <= {g3(max(b_(rk, 'edQTL_vs_BUN', 'H3_1e5') for rk in (rkA, rkD, rkR)))}), not evidence of distinct signals. "
  f"Only CELA2B has a BUN signal shared with the edQTL (H4 {g3(b_(rkC, 'edQTL_vs_BUN', 'H4_1e5'))} at 1e-5, {g3(b_(rkC, 'edQTL_vs_BUN', 'H4_1e6'))} at 1e-6) and "
  f"with eGFR (H4 {g3(b_(rkC, 'eGFR_vs_BUN', 'H4_1e5'))}). Fix round 1: these three are now labelled 'screened-negative - uninformative'. The single-variant "
  f"concordance test at the eGFR lead is a different question and is nominally positive at ALDOA (one-sided P {g3(BAE.loc['ALDOA'].BUN_p_one_sided_concordant)}) and "
  f"RABGEF1 (one-sided P {g3(BAE.loc['RABGEF1'].BUN_p_one_sided_concordant)}), not at DNASE1 ({g3(BAE.loc['DNASE1'].BUN_p_one_sided_concordant)}); so the "
  f"Findings_Ledger 'ALDOA BUN-validated' rests on a concordance P of {g3(BAE.loc['ALDOA'].BUN_p_two_sided)} (two-sided) at a sub-genome-wide eGFR lead, while "
  f"coloc finds no BUN signal sharing the edQTL variant. -> `{rel('bun_coloc.tsv')}`, `{rel('source_bridge_lead_ld.tsv')}`, `{rel('bun_at_egfr_lead.tsv')}`")
_fc = FU[(FU.gene == "CELA2B") & (FU.trait == "eGFR")].iloc[0]
w(f"7. **The CELA2B eGFR SuSiE non-convergence is triggered by low-N / BUN-absent SNPs; the mechanism is not isolated** (fix round 1 rewording). It is not "
  f"specific to the cached input: on the P2.4-rule FULL eGFR SNP set ({int(_fc.n_snp)} SNPs, script l) the fit also does not converge ({int(_fc.niter)} "
  f"iterations, credible sets {_fc.cs_lead_snps}), so the converged P2.4 eGFR fit exists only because the 3-trait common-SNP filter removes those SNPs "
  f"(`{rel('susie_fullset_fits.tsv')}`). On the cached input it does not converge at "
  + ", ".join(f"max_iter {int(r.max_iter)} (converged={r.converged})" for r in ncv.itertuples()) +
  f"; estimate_s_rss s={NC.note.iloc[0].split(';')[0].replace('s_est=', '')} (vs {g3(sdC.s_est_null_mle)} on the P2.4 input), no kriging flags and no A1 swaps. "
  f"eGFR z are identical at all shared SNPs; the cached input carries {len(egd)} extra SNPs (palindromic with panel freq 0.4-0.6: "
  f"{int(egd.palindromic_ambiguous.sum())}; absent from BUN: {int((~egd.in_BUN).sum())}; max |z| {g3(egd.z.abs().max())}). Refits removing each class: "
  + "; ".join(f"{r.analysis.replace('cached input ', '')}: converged={r.converged} ({int(r.niter)} iterations, n_snp {r.n_snp})" for r in nc_other.itertuples()) +
  f". The P2.4 input (same +-200 kb window) converges in {int(sdC.niter)} iterations. Mechanism: the SNPs absent from BUN are SNPs typed in fewer "
  f"CKDGen cohorts (eGFR n_total_sum among the {int((~egd.in_BUN).sum())}: min {g3(float(egd[~egd.in_BUN].eGFR_n_total_sum.min()))}, median "
  f"{g3(float(egd[~egd.in_BUN].eGFR_n_total_sum.median()))}, max {g3(float(egd[~egd.in_BUN].eGFR_n_total_sum.max()))}, vs N=567,460 assumed by susie_rss); "
  f"the non-converged fit carries two single-SNP credible sets ({nc_mem.cs_members}): rs6429747 eGFR z={g3(float(zC.loc['rs6429747', 'z_eGFR']))} "
  f"(in the P2.4 set; z aligned to panel A1) and " +
  "; ".join(f"{r.snp} z={g3(r.z)} with eGFR n_total_sum {int(r.eGFR_n_total_sum)} (cached-only, absent from BUN)"
            for r in egd[egd.snp.isin([s.strip() for s in nc_mem.cs_members.split('/')])].itertuples()) +
  ". Removing the BUN-absent SNPs restores convergence, and those SNPs have lower per-SNP N; but per-SNP N heterogeneity was not shown to be the "
  "mechanism (no direct z-versus-LD consistency test was run here; the independent verifier reports that rescaling z to a common N, n = median or "
  "400,000, or lambda = 0.05 did not restore convergence - not re-run by the producer). "
  f"-> `{rel('susie/CELA2B_cached_nonconvergence.tsv')}`, `{rel('susie/CELA2B_cached_snpdiff.tsv')}` (cols in_BUN, eGFR_n_total_sum)")
o = SS[SS.trait_pair == "edQTL_vs_eGFR"]
w("8. **The original SuSiE selection ran the two loci its own flag did not select.** needs_susie (scripts/20) = False for "
  + ", ".join(o[~o.original_needs_susie_flag_gene_eGFR].gene) + " and True for " + ", ".join(o[o.original_needs_susie_flag_gene_eGFR].gene) +
  "; scripts/21 ran SuSiE only for " + ", ".join(o[o.original_susie_run_scripts21].gene) + f" (the 'BUN-validated core'). -> `{rel('susie_status.tsv')}`")
w(f"9. **ALDOA's eGFR signal in the cis window is sub-genome-wide** (lead {sbu.loc['ALDOA'].egfr_lead}, |z|={g3(sbu.loc['ALDOA'].egfr_lead_absz)}); eGFR-vs-BUN "
  f"coloc is H0-dominated (H0 {g3(b_(rkA, 'eGFR_vs_BUN', 'H0_1e5'))}). -> `{rel('source_bridge.tsv')}`, `{rel('bun_coloc.tsv')}`")
w(f"10. **DNASE1: credible sets overlap but the top-PIP variants differ** (edQTL rs4786429 vs eGFR rs1635404, r^2 {xl('rs4786429', 'rs1635404')}); coloc.susie "
  f"still returns PP.H4 {g3(SS[(SS.gene=='DNASE1') & (SS.trait_pair=='edQTL_vs_eGFR')].coloc_susie_max_PP_H4_1e5.iloc[0])} at 1e-5. With out-of-sample LD, "
  f"r^2 {xl('rs4786429', 'rs1635404')} variants cannot be separated reliably; 'shared' here means 'not distinguishable', not 'same nucleotide'. "
  f"-> `{rel('susie/DNASE1_credible_sets.tsv')}`, `{rel('extra_ld.tsv')}`")
w(f"11. **RABGEF1's registry eGFR lead (rs35072105) lies 595 kb from the site**, outside the +-200 kb SuSiE window; the in-window eGFR lead rs801193 is in "
  f"r^2 {xl('rs801193', 'rs35072105')} with it (same eGFR signal) and r^2 {xl('rs801193', 'rs10950045')} with the edQTL lead. -> `{rel('extra_ld.tsv')}`, "
  f"`{rel('identity/allpairs_identity_RABGEF1_Artery-Tibial.tsv')}` (tss_distance)")
w("12. Minor: the .edsite header names the minor-allele count `ma_count`, not `minor_allele_count` as in GTEx_Analysis_v8_edQTL.README.txt; "
  "allpairs indels sometimes carry a different rsID from the GTEx lookup at the same position (identity left unresolved, none is a lead).")
w(f"13. **The registry's gene-level MR representative is not the coloc site for CELA2B, DNASE1 and RABGEF1, and at CELA2B it is a different signal.** "
  f"r^2 (1000G EUR) between the MR instrument and the coloc-site official lead: " +
  ", ".join(f"{g} {SBM.loc[g].mr_rep_instrument_rsid}~{SBM.loc[g].coloc_site_instrument_rsid} {g3(mld(g, 'mr_rep_instrument', 'coloc_site_official_lead').r2)}" for g in GORDER) +
  f". The CELA2B MR instrument (F {g3(SBM.loc['CELA2B'].mr_rep_instrument_F)}; registry mr_gene_fdr {g3(SBM.loc['CELA2B'].registry_mr_gene_fdr)}) is nearly independent "
  f"of the CELA2B coloc/eGFR/BUN signal (r^2 with the eGFR lead {g3(mld('CELA2B', 'mr_rep_instrument', 'eGFR_lead').r2)}), and its site never entered coloc. "
  f"The round-0 claim 'the MR instrument equals the official lead at all 4 sites' referred to the coloc-site instrument only. -> `{rel('source_bridge_mrrep.tsv')}`, "
  f"`{rel('source_bridge_mrrep_ld.tsv')}`")
w("14. **The allpairs/official z ratio is site-specific, not a tissue constant:** within the same gene and tissue, coloc site vs MR-representative site: " +
  ", ".join(f"{g} {g3(_u.loc[g].calib_c_median)} vs {g3(SBM.loc[g].c_median_zratio)}" for g in GORDER if not SBM.loc[g].mr_rep_is_coloc_site) +
  f" (RABGEF1 changes direction). Per-variant ratios also span wide ranges within a site (MR-rep sites: " +
  ", ".join(f"{g} {g3(SBM.loc[g].zratio_min)}-{g3(SBM.loc[g].zratio_max)}" for g in GORDER) + "). A single per-site scalar is therefore a coarse "
  f"approximation. -> `{rel('calib_factors.tsv')}`, `{rel('source_bridge_mrrep.tsv')}`")
w(f"15. **Findings_Ledger section 14 reports RABGEF1 BUN P = 0.47; the raw Wuttke file gives {g3(BAE.loc['RABGEF1'].BUN_p_two_sided)} (two-sided) at "
  f"{BAE.loc['RABGEF1'].egfr_lead}**, equal to results/stageB/BUN_dumbbell_sourcedata.tsv ({g3(BAE.loc['RABGEF1'].dumbbell_BUN_p)}); the Ledger value is not "
  f"reproduced by any file read here. -> `{rel('bun_at_egfr_lead.tsv')}` (row gene=RABGEF1)")
_cr = CALS[CALS.record_key.str.startswith("chr7_66740097|") & (CALS.versus == "eGFR")]
_cc = CALS[CALS.record_key.str.startswith("chr1_15490612|") & (CALS.versus == "eGFR")]
w(f"16. **SuSiE credible sets are calibration-dependent:** on the edQTL z/c scale the DNASE1 edQTL credible set goes from "
  f"{fs(_cdn.susie_edQTL_cs_sizes_primary)} variants to {', '.join(fs(x) for x in _cd.susie_edQTL_cs_sizes)} (c min/median/max) and the RABGEF1 one from "
  f"{fs(_cr.susie_edQTL_cs_sizes_primary.iloc[0])} to {', '.join(fs(x) for x in _cr.susie_edQTL_cs_sizes)}; at CELA2B the global max PIP moves to "
  + ", ".join(f"{g3(x.susie_edQTL_global_max_pip)} ({x.susie_edQTL_global_max_pip_snp}, c {x.c_choice})" for x in _cc.itertuples()) +
  f" while the CS lead stays {_cc.susie_edQTL_cs_lead.iloc[0]}; credible-set size and PIPs are therefore not "
  f"properties of the edQTL signal alone but of which GTEx model run supplies the z. -> `{rel('calib_sensitivity.tsv')}` (method=SuSiE...)")
w("")
# ---------------------------------------------------------------- 4 Caveats
w("## 4. Caveats / not done")
w("- **Out-of-sample LD.** All LD (lead r^2, SuSiE, coloc.susie) is from 1000G EUR Phase 3 (n=489), not from GTEx donors (n=305-584 per tissue, "
  "mostly but not only European ancestry) or the CKDGen cohorts (meta-analysis with variable per-SNP N). The LD matrices are rank-deficient (rank " +
  ", ".join(f"{r.gene} {r.ld_rank}/{r.ld_p}" for _, r in SD.drop_duplicates('gene').iterrows()) + ") with small negative eigenvalues (min " +
  f"{g3(SD.ld_min_eig.min())}); susieR's estimate_s_rss/kriging_rss emit 'R is not positive semidefinite' (captured: non_psd_warning True in "
  f"{int(SD.non_psd_warning.sum())}/12 fits). Diagnostics: s <= {g3(SD.s_est_null_mle.max())}; kriging flags under the susieR vignette rule (logLR>2 & |z|>2) = "
  f"{int(SD.kriging_flagged.sum())} across 12 fits, but under |z_std_diff|>3 = {int(SD.kriging_flagged_zstd3.sum())} (of which |z|>2: "
  f"{int(SD.kriging_zstd3_with_absz_gt2.sum())}), so 'no flags' depends on the rule. The vignette rule cannot fire where max|z|<3 ("
  + ", ".join(f"{r.gene} {r.trait}" for _, r in SD[SD.kriging_gate.str.startswith('uninformative')].iterrows()) + ") and caught planted flips "
  + ", ".join(f"{r.gene} {r.trait} {r.kriging_power_planted_flips}" for _, r in SD[~SD.kriging_power_planted_flips.eq('5/5')].iterrows()) +
  " (5/5 elsewhere). Kriging tests allele flips only; it was 0 on the non-converging cached CELA2B input too. Credible sets (sizes " +
  ", ".join(sorted({x for x in SD.cs_sizes.dropna()}, key=int)) + ") are reference-LD dependent and, on the allpairs scale, none identifies a single "
  f"causal nucleotide; on the calibrated edQTL scale the DNASE1 edQTL credible set is {fs(_cdn.susie_edQTL_cs_sizes)} variant ({_cdn.susie_edQTL_cs_lead}, "
  f"PIP {g3(_cdn.susie_edQTL_cs_lead_pip)}) while the DNASE1 eGFR credible set still has "
  f"{SD[(SD.gene == 'DNASE1') & (SD.trait == 'eGFR')].cs_sizes.iloc[0]} (lead {SD[(SD.gene == 'DNASE1') & (SD.trait == 'eGFR')].cs_lead_snps.iloc[0]}), so a "
  "shared nucleotide is still not established; "
  "'CS lead PIP' is the max PIP inside a CS; fits where the global max PIP lies outside every CS: " +
  ", ".join(f"{r.gene} {r.trait} (global {g3(r.global_max_pip)} at {r.global_max_pip_snp} vs CS lead {r.cs_lead_pips})" for _, r in
            SD[(SD.n_cs > 0) & (~SD.global_max_pip_in_a_cs.astype(bool))].iterrows()) + " (Section 1(c)).")
w("- **Prior dependence.** The CS-level result is defined at p12=1e-5. coloc.susie edQTL-eGFR PP.H4 at p12=1e-6: " +
  ", ".join(f"{r.gene} {g3(r['PP.H4.abf'])}" for _, r in SC[(SC.pair == 'edQTL_vs_eGFR') & (SC.p12 == 1e-6)].iterrows()) +
  f"; only DNASE1 stays >= 0.8, and on the calibrated edQTL scale DNASE1 is {_cdr6} at 1e-6. Same pattern for coloc.abf (see Section 2).")
w("- **Calibration sensitivity** assumes one z scale factor per site. The evidence that a scalar is not enough is the within-site spread of the per-variant "
  "z ratio (" + ", ".join(f"{gn} {g3(sbu.loc[gn].zratio_min)}-{g3(sbu.loc[gn].zratio_max)}" for gn in GORDER) + "), not the z correlations, which are "
  "computed on range-restricted official-significant variants and are not comparable across sites. c is estimated from significant variants only (n = " +
  ", ".join(f"{gn} {int(sbu.loc[gn].shared_signif_variants)}" for gn in GORDER) + "), a selected subset in one LD block; the bootstrap interval is "
  "anti-conservative; no LD-block-aware interval was computed. Applied to coloc.abf (c swept min/median/max) and, in fix round 1, to SuSiE + coloc.susie.")
w("- **Variant attrition before SuSiE** (allpairs |z|>4 variants in the window that are not in the SuSiE input): " +
  "; ".join(f"{g} {int(ATS.loc[g].n_abs_z_gt4) - int(ATS.loc[g].n_included)}/{int(ATS.loc[g].n_abs_z_gt4)}" for g in GORDER) +
  " (reasons in `" + rel("susie_attrition.tsv") + "`); the CELA2B allpairs lead rs143510625 is not in the panel. Credible sets and PIPs are over the "
  "retained SNPs only. The RABGEF1 SuSiE window truncates the eGFR peak (the +-1 Mb eGFR lead lies outside it).")
w("- **Sample overlap.** eGFR (CKDGen) and BUN (Wuttke 2019) share cohorts; coloc.abf assumes independent datasets, so eGFR-vs-BUN posteriors may be "
  "miscalibrated. edQTL (GTEx) vs GWAS has no known overlap.")
w("- **Windows differ by analysis:** coloc.abf uses the registry's +-1 Mb cis window (rsID join, as scripts/35); SuSiE uses +-200 kb (rule of the cached "
  "inputs) with position+allele-checked joins. SuSiE for the RABGEF1 AF record was not run (not-screened).")
w("- **rsID joins in the coloc of record** are by rsID only (no allele/build check), as in scripts/35; reproduced, not changed. Allele/build checks are applied "
  "in the source bridge, lead LD and SuSiE inputs.")
w("- **Not established:** why the allpairs and official runs differ (phenotype normalization vs covariates); GTEx documentation for the all_associations "
  "release was not consulted. MR estimates were not re-derived on the allpairs model. No conditional (COJO) analysis, no in-sample LD. The CKD file "
  "(GCST008065) was not used or build-checked here. Multiple-testing for the BUN checks: this run reports posteriors for all 5 records (4 site x tissue units), "
  "no selection among them.")
w("- **Verification.** Round 0 was audited by two independent verifier agents (lenses bridge_bun and susie_status; different stacks: grep/awk/R/"
  "data.table, plink dosage correlation): every number they re-derived reproduced; their defects were scope and label issues (fix log above). Fix round 1 "
  "adds positive controls for each new script (k reproduces c2 at the coloc sites; l's full sets intersect to e's common set with identical z; j's "
  "re-streamed rows equal the stageB cache) and a regression check that no pre-fix value changed (`" + rel("fix_round1_regression_check.tsv") + "`). "
  "The fix-round-1 additions have NOT yet been audited by an independent agent.")
w("")
# ---------------------------------------------------------------- 5 Re-run
w("## 5. How to re-run (from edQTL_CKM/; each step is checkpointed or idempotent)")
w("```")
w("python -I scripts/40_p24_bridges_a2_reverify.py tissue Pancreas            # also: tissue Artery-Tibial | tissue Adipose-Subcutaneous | lookup | other")
w("python -I scripts/40_p24_bridges_j_mrrep_extract.py official               # fix 1: official rows at MR-rep sites; also: tissue Pancreas | Artery-Tibial | Adipose-Subcutaneous")
w("python -I scripts/40_p24_bridges_c2_source_bridge.py                       # (a) source bridge, builds, lead LD, calibration factors")
w("python -I scripts/40_p24_bridges_k_mrrep_bridge.py                         # fix 1: (a2) bridge at the MR-representative sites (+ positive control vs c2)")
w("\"C:/Program Files/R/R-4.4.1/bin/Rscript.exe\" scripts/40_p24_bridges_d_coloc.R      # positive control, (b) BUN coloc, calibration sensitivity")
w("python -I scripts/40_p24_bridges_n_bun_concordance.py                      # fix 1: BUN at the eGFR lead (after d)")
w("python -I scripts/40_p24_bridges_e_susie_inputs.py                          # (c) SuSiE inputs (+-200 kb); skips loci with a build_log.json")
w("python -I scripts/40_p24_bridges_l_susie_fullsets.py                        # fix 1: per-trait full-set inputs + attrition (+ positive control vs e)")
w("\"C:/Program Files/R/R-4.4.1/bin/Rscript.exe\" scripts/40_p24_bridges_f_susie.R      # (c) SuSiE diagnostics, coloc.susie, cached-input positive control")
w("\"C:/Program Files/R/R-4.4.1/bin/Rscript.exe\" scripts/40_p24_bridges_g_cela2b_nonconv.R  # CELA2B cached-input diagnosis (appends to .partial)")
w("python -I scripts/40_p24_bridges_i_extra_ld.py                              # supplementary LD pairs")
w("python -I scripts/40_p24_bridges_o_regression_check.py                      # fix 1: pre-fix values unchanged (vs _pre_fix_round1/)")
w("python -I scripts/40_p24_bridges_h_findings.py                              # this file")
w("```")
w("Logs: `logs/phase2_p24_bridges_{a2_*,c2,d,e,f,g,j_*,k,l}.log`. Scripts 40_p24_bridges_a/b/c are the crashed run's (unmodified, superseded). "
  "Pre-fix outputs are kept unmodified in `results/phase2/p24_bridges/_pre_fix_round1/`.")
open(os.path.join(P, "FINDINGS.md"), "w", encoding="utf-8", newline="\n").write("\n".join(L) + "\n")
print("\n".join(L))
