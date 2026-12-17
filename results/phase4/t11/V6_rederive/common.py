# Author: Bertrand Chin-Ming Tan
import csv, pathlib
ROOT = pathlib.Path(__import__("os").environ.get("EDQTL_ROOT", "."))
EQ = pathlib.Path((__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/eqtl"))
OUT = ROOT / "results/phase4/t11/V6_rederive"
EXT = OUT / "ext"
TISSUES = {"Whole-Blood": ("QTD000356", "Whole_Blood", 670), "Pancreas": ("QTD000296", "Pancreas", 305), "Artery-Aorta": ("QTD000131", "Artery_Aorta", 387)}
# edQTL N per tissue: constants of the project's colocalization scripts (42_p26_dnase1_07_pairwise_coloc.R, Ned)


def units():
    """registry tests in the three tissues with an edited-strand host gene, joined to the lookup (rung 1) call."""
    reg = {r["record_key"]: r for r in csv.DictReader(open(ROOT / "registry/coloc_records.tsv", encoding="utf-8"), delimiter="\t")}
    lad = {r["record_key"]: r for r in csv.DictReader(open(ROOT / "results/phase4/reframe/definition_ladder_records.tsv", encoding="utf-8"), delimiter="\t")}
    assert len(reg) == 883 and set(reg) == set(lad)
    tests = []
    for k, r in reg.items():
        if r["tissue"] not in TISSUES or r["host_status"] != "host":
            continue
        l = lad[k]
        assert r["gene_id"].startswith("ENSG") and len(r["gene_id"]) == 15, r["gene_id"]
        assert l["host"] == "True" and l["host_v3_gene_id_versionless"] == r["gene_id"] and l["index_ok"] == "True"
        assert l["linked_r1"] in ("True", "False")
        tests.append(dict(record_key=k, tissue=r["tissue"], site=r["editing_site"], ensg=r["gene_id"], gene=r["gene_v2"] or r["gene"],
                          supported=r["tier_1e5"] in ("Strong", "Moderate"), tier=r["tier_1e5"],
                          lookup="editing-specific" if l["linked_r1"] == "False" else "not editing-specific",
                          calib_c=r["calib_c"], lead=r["edqtl_lead_official"]))
    return tests
