"""Author: Bertrand Chin-Ming Tan. The ONE number formatter of the Phase 4 displays (R9, decision D16; register n5).

D16: a printed number is the DECIMAL value of its source rounded half-up: the source text itself when the number was read as text (a GWAS
or QTL file cell such as '6.355E-07'), else repr() of the float (the shortest string that reads back to that double). Binary-float rounding
(f"{float('6.355E-07'):.3g}" -> '6.35e-07', because the double is 6.35499...e-07) is the defect class: half-up of the decimal gives '6.36e-07'.
fmt(x, spec) reproduces Python's format() output for the specs used by the builders ('.Nf', '.Ne', '.Ng'; an optional ',' for thousands in 'f')
in every respect except the rounding of exact decimal ties, so a non-tie value prints byte-identically to before.
round_set(v, n, sci) is the comparison form the gates use (FACTS agree/near, and NUMSRC through FACTS): the set holding the half-up rounding.
Self-test: python -X utf8 -I scripts/phase4_numfmt.py --self-test (ties, carries, zero, negatives, exponent padding, 'g' switch points, and
200,000 random non-tie values compared with Python's own format)."""
import decimal
import re
import sys

_CTX = decimal.Context(prec=60, rounding=decimal.ROUND_HALF_UP)
_SPEC = re.compile(r"^(,)?\.(\d+)([efg])$")


def dec(x):
    """the decimal value a printed number is rounded from: the source text, or repr() of a float"""
    if isinstance(x, decimal.Decimal):
        return x
    if isinstance(x, bool):
        raise TypeError("a bool is not a number")
    if isinstance(x, int):
        return decimal.Decimal(x)
    if isinstance(x, float):
        return decimal.Decimal(repr(float(x)))      # float(): numpy 2 spells repr(np.float64) 'np.float64(...)'
    if hasattr(x, "dtype") and getattr(x.dtype, "kind", "") in "fiu":   # other numpy scalars
        return dec(x.item())
    s = str(x).strip().replace("−", "-")
    return decimal.Decimal(s)


def _sig_round(d, p):
    """d rounded half-up to p significant digits (exact), and its exponent"""
    if d == 0:
        return d, 0
    e = d.adjusted()
    r = d.quantize(decimal.Decimal(1).scaleb(e - p + 1), rounding=decimal.ROUND_HALF_UP, context=_CTX)
    if r.adjusted() != e:                       # 9.995 -> 10.0: one digit more; re-quantize at the new exponent (exact, no second rounding)
        e = r.adjusted()
        r = r.quantize(decimal.Decimal(1).scaleb(e - p + 1), rounding=decimal.ROUND_HALF_UP, context=_CTX)
    return r, e


def _fixed(d, n, comma=False):
    r = d.quantize(decimal.Decimal(1).scaleb(-n), rounding=decimal.ROUND_HALF_UP, context=_CTX)
    s = format(r, ",f" if comma else "f")
    return s


def _exp(d, p_dec):
    """'%.{p_dec}e' with half-up"""
    neg = d.is_signed()
    r, e = _sig_round(abs(d), p_dec + 1)
    if r == 0:
        e = 0
    m = r.scaleb(-e, context=_CTX).quantize(decimal.Decimal(1).scaleb(-p_dec), context=_CTX)
    return f"{'-' if neg else ''}{format(m, 'f')}e{'-' if e < 0 else '+'}{abs(e):02d}"


def fmt(x, spec):
    """format x like format(float(x), spec) but rounding the DECIMAL value half-up (D16)"""
    m = _SPEC.match(spec)
    assert m, f"unsupported format spec {spec!r}"
    comma, n, kind = m.group(1), int(m.group(2)), m.group(3)
    d = dec(x)
    if not d.is_finite():
        return format(float(d), spec)
    if kind == "f":
        return _fixed(d, n, bool(comma))
    assert not comma, spec
    if kind == "e":
        return _exp(d, n)
    p = max(n, 1)                                 # 'g'
    if d == 0:
        return "-0" if d.is_signed() else "0"
    neg = d.is_signed()
    r, e = _sig_round(abs(d), p)
    if -4 <= e < p:
        s = format(r.quantize(decimal.Decimal(1).scaleb(-(p - 1 - e)), context=_CTX), "f")
        if "." in s:
            s = s.rstrip("0").rstrip(".")
    else:
        s = _exp(r, p - 1)
        mant, ex = s.split("e")
        if "." in mant:
            mant = mant.rstrip("0").rstrip(".")
        s = f"{mant}e{ex}"
    return ("-" if neg else "") + s


def round_set(v, n, sci):
    """the comparison form of the gates (FACTS _round): {float of v rounded half-up} to n significant digits (sci) or n decimals"""
    q = dec(v)
    if sci:
        if q == 0:
            return {0.0}
        r, _ = _sig_round(q, n)
        return {float(r)}
    return {float(q.quantize(decimal.Decimal(1).scaleb(-n), rounding=decimal.ROUND_HALF_UP, context=_CTX))}


def self_test():
    import random
    cases = [  # (value, spec, expected): the register example, ties at every spec, carries, zero, negatives, exponent padding, the 'g' switch
        ("6.355E-07", ".3g", "6.36e-07"), (6.355e-07, ".3g", "6.36e-07"), ("9.745E-08", ".3g", "9.75e-08"), ("1.025E-20", ".3g", "1.03e-20"),
        ("1.645E-09", ".3g", "1.65e-09"), (0.125, ".2f", "0.13"), (2.675, ".2f", "2.68"), (0.0005, ".3f", "0.001"), (-0.125, ".2f", "-0.13"),
        (9.995, ".2f", "10.00"), (9.9995, ".3g", "10"), (0.00099995, ".3g", "0.001"), ("9.995E-05", ".3g", "0.0001"), (0.0, ".3g", "0"),
        (0.0, ".3f", "0.000"), (123456.5, ".6g", "123457"), (1234567.0, ".3g", "1.23e+06"), (2.5e-05, ".1e", "2.5e-05"), (2.25e-05, ".1e", "2.3e-05"),
        (1.0, ".3g", "1"), (100.0, ".3g", "100"), (1000.0, ".3g", "1e+03"), (0.0001, ".3g", "0.0001"), (0.00001234, ".3g", "1.23e-05"),
        (1234.5, ",.0f", "1,235"), (12345.678, ",.2f", "12,345.68"), ("3.45", ".1f", "3.5"), (-2.5e-300, ".1e", "-2.5e-300"), (1e-320, ".2e", "1.00e-320"),
    ]
    bad = [(v, s, e, fmt(v, s)) for v, s, e in cases if fmt(v, s) != e]
    rng = random.Random(20261121)
    n_rand = 0
    for _ in range(200_000):
        x = rng.uniform(-1, 1) * 10 ** rng.uniform(-12, 8)
        for spec in (".3g", ".4g", ".2f", ".3f", ".1e", ".2e", ".6g", ",.1f"):
            d = dec(x)
            m = _SPEC.match(spec)
            k, n = m.group(3), int(m.group(2))
            # a decimal tie at this precision is the one place the outputs may differ; skip it (the cases above test ties)
            if k == "f":
                t = d.scaleb(n) % 1
            else:
                p = n + 1 if k == "e" else max(n, 1)
                t = d.scaleb(p - 1 - d.adjusted()) % 1 if d != 0 else decimal.Decimal(0)
            if abs(abs(t) - decimal.Decimal("0.5")) < decimal.Decimal("1e-30"):
                continue
            n_rand += 1
            if fmt(x, spec) != format(x, spec):
                bad.append((x, spec, format(x, spec), fmt(x, spec)))
                break
    import numpy as np
    bad += [("numpy", s_, e_, fmt(v_, s_)) for v_, s_, e_ in ((np.float64(6.355e-07), ".3g", "6.36e-07"), (np.float32(0.5), ".0f", "1"), (np.int64(1234), ",.0f", "1,234"))
            if fmt(v_, s_) != e_]
    rs = [(v, n, s, round_set(v, n, s)) for v, n, s in ((6.355e-07, 3, True), (0.125, 2, False))]
    ok_rs = rs[0][3] == {6.36e-07} and rs[1][3] == {0.13}
    print(f"phase4_numfmt self-test: {len(cases)} fixed cases, {n_rand:,} random non-tie values against Python format(); round_set {ok_rs}; "
          f"failures {len(bad)} {bad[:3]}")
    return not bad and ok_rs


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        sys.exit(0 if self_test() else 1)
    print(__doc__)
