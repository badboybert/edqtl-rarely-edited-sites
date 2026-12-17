"""
48_rederive_antisense.py -- the ONE implementation of the antisense-partner geometry used by the cisNAT/antisense screen
(scripts/18_q1q2.py Q1, interpretation J5 + amendment A2 in results/phase2/p48_rederive/interpretations_S2.txt) and by the
old->new comparison of the screen (scripts/48_rederive_15_antisense_classes.py). Loaded by file path (importlib), so it
works under `python -I`.

J5 rule (unchanged): a partner is a QTL target gene (not the host) on the strand OPPOSITE the edited strand whose gene body
lies within WINDOW = 5 kb of the anchor (the host gene body if the site has an edited-strand host, else the editing site).
A2 (round 2, after verifier r1): the rule admits partners that do not overlap anything, so every partner now carries its
geometry class and the screen is no longer labelled 'antisense-overlap':
   rank 0 'spans site'          partner gene body contains the editing site
   rank 1 'overlaps host body'  partner body overlaps the host gene body but does not contain the site (host records only)
   rank 2 '<d> bp from site' / '<d> bp from host body'   no overlap; d = gap to the anchor, 1..5000 bp
Coordinates: GENCODE v26 gene records, 1-based closed intervals (GTF start/end), GRCh38.
Self-test: python -I scripts/48_rederive_antisense.py
"""
WINDOW = 5000
RECORD_CLASS = {0: "partner spans editing site", 1: "partner overlaps host body, not the site", 2: "partner within 5 kb, no overlap"}
NEG_CLASS = "no antisense partner within 5 kb"


def gap(a0, a1, b0, b1):
    """bp between closed intervals [a0,a1] and [b0,b1]; 0 if they overlap"""
    if b1 < a0:
        return a0 - b1
    if b0 > a1:
        return b0 - a1
    return 0


def partner_class(p_start, p_end, site_pos, anchor, has_host):
    """-> (rank, short label, gap to anchor) for a candidate partner body, or None if it lies outside the 5 kb window.
    Identical window test to v2 / J5: not (p_end < anchor0 - 5000 or p_start > anchor1 + 5000)."""
    d = gap(anchor[0], anchor[1], p_start, p_end)
    if d > WINDOW:
        return None
    if p_start <= site_pos <= p_end:
        return 0, "spans site", 0
    if has_host and d == 0:
        return 1, "overlaps host body", 0
    return 2, f"{d} bp from {'host body' if has_host else 'site'}", d


def record_class(ranks):
    return RECORD_CLASS[min(ranks)] if ranks else NEG_CLASS


if __name__ == "__main__":
    # site 100; host body 50-200
    T = [((90, 110, 100, (50, 200), True), (0, "spans site", 0)),
         ((150, 300, 100, (50, 200), True), (1, "overlaps host body", 0)),
         ((201 + 299, 900, 100, (50, 200), True), (2, "300 bp from host body", 300)),
         ((5201, 6000, 100, (50, 200), True), None),
         ((5200, 6000, 100, (50, 200), True), (2, "5000 bp from host body", 5000)),
         ((1397, 2000, 100, (100, 100), False), (2, "1297 bp from site", 1297)),
         ((1, 99, 100, (100, 100), False), (2, "1 bp from site", 1)),
         ((1, 100, 100, (100, 100), False), (0, "spans site", 0))]
    for args, exp in T:
        got = partner_class(*args)
        assert got == exp, (args, got, exp)
    # window boundary identical to the v2 expression
    for ps in range(4990, 5012):
        a = (50, 200); pe = ps + 10
        assert (partner_class(ps, pe, 100, a, True) is not None) == (not (pe < a[0] - 5000 or ps > a[1] + 5000))
    assert record_class([2, 1]) == RECORD_CLASS[1] and record_class([]) == NEG_CLASS
    print(f"self-test PASS ({len(T)} geometry cases + 22 window-boundary cases)")
