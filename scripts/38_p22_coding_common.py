"""Shared helpers for the P2.2 coding / neighbor-gene screen (scripts 38_p22_coding_*.py).

Not run directly. Each step script loads this file by path (importlib) so that it also works
under `python -I` (isolated mode does not put the script directory on sys.path).
"""
import datetime as _dt
import hashlib
import json
import pathlib
import sys
import time
import urllib.error
import urllib.request

ROOT = pathlib.Path(__import__("os").environ.get("EDQTL_ROOT", "."))
OUT = ROOT / "results" / "phase2" / "p22_coding"
DL = ROOT / "data" / "phase2_downloads" / "p22_ensembl_rest"
LOGDIR = ROOT / "logs"
REG = ROOT / "registry"
EDSITE = ROOT / "data" / "edqtl" / "extracted"
PLINK = pathlib.Path((__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe"))
PANEL = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}")
GWAS_DIR = pathlib.Path((__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes"))
BUN_FILE = ROOT / "data" / "gwas" / "BUN_EA_Wuttke2019.txt.gz"

REST38 = "https://rest.ensembl.org"
REST37 = "https://grch37.rest.ensembl.org"

# Protein-altering = the set used by the earlier screen (scripts/14_coding_screen.py), kept for comparability.
PA_TERMS = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
            "inframe_insertion", "inframe_deletion", "protein_altering_variant", "coding_sequence_variant"}
SPLICE_CANON = {"splice_donor_variant", "splice_acceptor_variant"}
SPLICE_NEAR = {"splice_region_variant", "splice_donor_5th_base_variant", "splice_donor_region_variant",
               "splice_polypyrimidine_tract_variant"}

CORE = [  # gene, editing site, headline tissue, headline outcome
    ("CELA2B", "chr1_15490612", "Pancreas", "eGFR"),
    ("ALDOA", "chr16_30068553", "Artery-Tibial", "eGFR"),
    ("DNASE1", "chr16_3678761", "Adipose-Subcutaneous", "eGFR"),
    ("RABGEF1", "chr7_66740097", "Artery-Tibial", "eGFR"),
]

_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def comp(a):
    return "".join(_COMP.get(x, "N") for x in a)


def now():
    return _dt.datetime.now().strftime("%H:%M:%S")


class Logger:
    def __init__(self, name):
        LOGDIR.mkdir(parents=True, exist_ok=True)
        self.path = LOGDIR / f"phase2_p22_coding_{name}.log"
        self.fh = open(self.path, "a", encoding="utf-8")

    def __call__(self, msg):
        line = f"[{now()}] {msg}"
        print(line, flush=True)
        self.fh.write(line + "\n")
        self.fh.flush()


# ----------------------------------------------------------------------------- Ensembl REST (cached)
MANIFEST = DL / "MANIFEST.jsonl"


def _manifest_index():
    idx = {}
    if MANIFEST.exists():
        for ln in open(MANIFEST, encoding="utf-8"):
            ln = ln.strip()
            if ln:
                m = json.loads(ln)
                idx[m["file"]] = m
    return idx


def _key(method, url, body):
    h = hashlib.sha1()
    h.update(method.encode())
    h.update(url.encode())
    if body is not None:
        h.update(json.dumps(body, sort_keys=True).encode())
    return h.hexdigest()[:16]


def rest(url, body=None, tag="x", retries=6, log=print):
    """GET (body None) or POST JSON. Raw response cached under DL/<tag>_<key>.json and recorded in MANIFEST.jsonl
    (url, method, HTTP status, Content-Length header, received bytes, sha256). A cached response is reused only
    if its bytes still match the manifest. Retries on 429 / 5xx / empty / non-JSON bodies. Returns parsed JSON."""
    DL.mkdir(parents=True, exist_ok=True)
    method = "GET" if body is None else "POST"
    k = _key(method, url, body)
    f = DL / f"{tag}_{k}.json"
    if f.exists():
        raw = f.read_bytes()
        mf = _manifest_index().get(f.name)
        if mf is not None and mf["bytes_received"] == len(raw) and mf["sha256"] == hashlib.sha256(raw).hexdigest():
            try:
                return json.loads(raw)
            except ValueError:      # JSONDecodeError only; a MemoryError / OSError must crash loudly, not silently trigger a re-download (FIX R1)
                pass
        # cached file is not in the manifest or does not match it (e.g. written during a crash): quarantine it, then re-fetch to the same name
        f.rename(f.with_name(f.name + f".unverified_{int(time.time())}"))
    last = None
    for attempt in range(retries):
        try:
            data = None if body is None else json.dumps(body).encode()
            req = urllib.request.Request(url, data=data, headers={"Accept": "application/json",
                                                                  "Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                raw = r.read()
                status = r.status
                clen = r.headers.get("Content-Length")
            if clen is not None and int(clen) != len(raw):
                raise IOError(f"short read: Content-Length {clen} vs received {len(raw)}")
            parsed = json.loads(raw)  # raises if not JSON
            f.write_bytes(raw)
            with open(MANIFEST, "a", encoding="utf-8") as m:
                m.write(json.dumps({"file": f.name, "method": method, "url": url, "status": status,
                                    "content_length_header": clen, "bytes_received": len(raw),
                                    "sha256": hashlib.sha256(raw).hexdigest(),
                                    "fetched": _dt.datetime.now().isoformat(timespec="seconds"),
                                    "n_ids": (len(body.get("ids", [])) if isinstance(body, dict) else None)}) + "\n")
            time.sleep(0.15)
            return parsed
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            body_txt = ""
            try:
                body_txt = e.read().decode()[:300]
            except Exception:
                pass
            if e.code in (400, 404):  # deterministic: do not retry
                raise RuntimeError(f"{last} {url} {body_txt}")
            ra = e.headers.get("Retry-After")
            time.sleep(float(ra) if ra else 2 * (attempt + 1))
        except Exception as e:  # network, empty, non-JSON, short read
            last = repr(e)
            time.sleep(2 * (attempt + 1))
        log(f"  retry {attempt + 1}/{retries} {url[:80]} ({last})")
    raise RuntimeError(f"failed after {retries} tries: {url} ({last})")


def chunks(lst, n):
    for i in range(0, len(lst), n):
        yield lst[i:i + n]


# ----------------------------------------------------------------------------- batched Ensembl helpers
VEP_PARAMS = {"canonical": 1, "mane": 1, "hgvs": 1, "protein": 1, "numbers": 1, "variant_class": 1,
              "appris": 1, "tsl": 1, "uniprot": 1, "vcf_string": 1}
CHUNK = 150


def _post_split(url, ids, extra, tag, log, kind="dict"):
    """POST ids in a batch; if the server rejects the batch, bisect so one bad id cannot hide the rest.
    kind = 'dict' (variation / lookup: id -> record) or 'list' (VEP: list of records).
    Returns (container, failed_ids)."""
    body = {"ids": ids}
    body.update(extra)
    try:
        return rest(url, body, tag=tag, log=log), []
    except RuntimeError as e:
        if len(ids) == 1:
            log(f"  id rejected by server: {ids[0]} ({str(e)[:120]})")
            return ([] if kind == "list" else {}), ids
        h = len(ids) // 2
        a, fa = _post_split(url, ids[:h], extra, tag, log, kind)
        b, fb = _post_split(url, ids[h:], extra, tag, log, kind)
        if kind == "list":
            return list(a) + list(b), fa + fb
        out = {}
        out.update(a)
        out.update(b)
        return out, fa + fb


def ensembl_variation(ids, server, log=print):
    """POST /variation/human -> {requested_id: record}. Returns (dict, failed_ids)."""
    ids = sorted(set(ids))
    out, failed = {}, []
    for ch in chunks(ids, CHUNK):
        d, f = _post_split(f"{server}/variation/human", ch, {}, "variation" + ("37" if "grch37" in server else "38"), log)
        out.update(d or {})
        failed += f
    return out, failed


def ensembl_vep(ids, log=print):
    """POST /vep/human/id (GRCh38). Returns ({input_id: [records]}, failed_ids)."""
    ids = sorted(set(ids))
    out, failed = {}, []
    for ch in chunks(ids, CHUNK):
        d, f = _post_split(f"{REST38}/vep/human/id", ch, VEP_PARAMS, "vep", log, "list")
        for rec in (d or []):
            out.setdefault(rec["input"], []).append(rec)
        failed += f
    return out, failed
