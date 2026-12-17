"""
48_rederive_hostlabel.py -- the ONE implementation of the S2 gene label (J2) and aggregation unit (J3) for a host-v3
site row (results/phase2/p48_rederive/site_host_v3_allsites.tsv, whose host columns equal p45 at the MR-hit sites).
Called only by scripts/48_rederive_03_host_v3_allsites.py, which writes gene_label_S2 / gene_unit for every tested site;
scripts/08 and 29 read those columns, so the rule exists once.

  host_status_v3 == 'host'                  -> label = host symbol ; unit = versionless host gene_id
  host_status_v3 == 'intergenic'            -> label = 'intergenic (nearest gene: X)' ; unit = 'intergenic:<nearest gene_id>'
  host_status_v3 == 'none on edited strand' -> unit = 'unannotated:<ids of ALL gene records spanning the site, either strand, '+'-joined>';
                                               label = 'no edited-strand host (overlapping: X;Y)' from the SAME spanning records,
                                               so every site of a unit carries one label (sites of one unit can be edited on
                                               opposite strands, so a per-site 'antisense to' label would differ within a unit)
  anything else (non-A/T reference)         -> label = 'not assessed (non-A/T reference base)' ; unit = 'notassessed:<site>'
AMENDMENT A1 (2026-10-15, after the first S2 run, before any result was reported): (i) a host or nearest-gene symbol
carried by >=2 GENCODE v26 gene records gets its gene_id appended ('RABGEF1 [ENSG00000284461]') -- the first run showed
two units labelled 'RABGEF1' in the all-sites gene-level MR; (ii) the no-host unit is keyed by all spanning gene records
(was: opposite-strand ids, else the site itself) -- the first run made 83 readthrough-only sites into per-site units,
defeating de-pseudoreplication; (iii) the no-host label is built from the unit's spanning records ('overlapping: X;Y'), because a
per-site 'antisense to' label varied within one unit (script 29's assertion). Host and intergenic units, and every host
assignment, are unchanged by A1.
A nearest or opposite-strand gene is never written as a host.  Self-test: python -I scripts/48_rederive_hostlabel.py
"""


def _sym(sym, gid, dup):
    return f"{sym} [{gid}]" if sym in dup else sym


def label_and_unit(r, dup=frozenset()):
    hs = r["host_status_v3"]; s = r["editing_site"]
    if hs == "host":
        gid = r["host_v3_gene_id_versionless"]
        assert gid.startswith("ENSG") and r["host_v3"] not in ("", "NA"), (s, gid)
        return _sym(r["host_v3"], gid, dup), gid, "host"
    if hs == "intergenic":
        assert r["nearest_gene_id"].startswith("ENSG"), s
        return f"intergenic (nearest gene: {_sym(r['nearest_gene'], r['nearest_gene_id'], dup)})", "intergenic:" + r["nearest_gene_id"], "intergenic"
    if hs == "none on edited strand":
        sp_ids, sp_names = r["span_gene_ids"], r["span_gene_names"]
        assert sp_ids not in ("", "NA"), f"{s}: a 'none' site must be spanned by >=1 gene record"
        return f"no edited-strand host (overlapping: {sp_names.replace('+', ';')})", "unannotated:" + sp_ids, "none on edited strand"
    return "not assessed (non-A/T reference base)", "notassessed:" + s, "not assessed"


if __name__ == "__main__":
    t = [dict(editing_site="chr1_1", host_status_v3="host", host_v3="TRAP1", host_v3_gene_id_versionless="ENSG00000126602"),
         dict(editing_site="chr1_2", host_status_v3="intergenic", nearest_gene="RUFY3", nearest_gene_id="ENSG00000018189"),
         dict(editing_site="chr1_3", host_status_v3="none on edited strand", opposite_strand_genes="DMGDH(protein_coding;basic=Y;RT=N;n_span_tx=3)",
              opposite_strand_gene_ids="ENSG00000132837", span_gene_ids="ENSG00000132837", span_gene_names="DMGDH"),
         dict(editing_site="chr1_4", host_status_v3="none on edited strand", opposite_strand_genes="NA", opposite_strand_gene_ids="NA",
              span_gene_ids="ENSG00000111111", span_gene_names="AB-CD"),
         dict(editing_site="chr1_5", host_status_v3="none on edited strand",
              opposite_strand_genes="BHMT2(protein_coding;basic=Y;RT=N;n_span_tx=2);RP11-1.2(antisense;basic=N;RT=N;n_span_tx=1)",
              opposite_strand_gene_ids="ENSG00000132840;ENSG00000999999", span_gene_ids="ENSG00000132840+ENSG00000999999", span_gene_names="BHMT2+RP11-1.2"),
         dict(editing_site="chr7_6", host_status_v3="host", host_v3="RABGEF1", host_v3_gene_id_versionless="ENSG00000284461")]
    exp = [("TRAP1", "ENSG00000126602", "host"), ("intergenic (nearest gene: RUFY3)", "intergenic:ENSG00000018189", "intergenic"),
           ("no edited-strand host (overlapping: DMGDH)", "unannotated:ENSG00000132837", "none on edited strand"),
           ("no edited-strand host (overlapping: AB-CD)", "unannotated:ENSG00000111111", "none on edited strand"),
           ("no edited-strand host (overlapping: BHMT2;RP11-1.2)", "unannotated:ENSG00000132840+ENSG00000999999", "none on edited strand"),
           ("RABGEF1 [ENSG00000284461]", "ENSG00000284461", "host")]
    for a, b in zip(t, exp): assert label_and_unit(a, frozenset({"RABGEF1"})) == b, (label_and_unit(a, frozenset({"RABGEF1"})), b)
    print("self-test PASS (6 cases)")
