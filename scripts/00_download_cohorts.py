#!/usr/bin/env python
"""Step 00 - fetch the PredictioR/ORCESTRA ICB compendium.

The cohort list is taken from the ORCESTRA API (the route the manuscript
names) and pinned to config/orcestra_manifest.json. Each
MultiAssayExperiment .rds is downloaded from its Zenodo DOI; size and md5
are checked against Zenodo's own record and written to
results/cohort_download_provenance.csv.
"""
from __future__ import annotations
import csv, hashlib, json, sys, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
MANIFEST = ROOT / "config" / "orcestra_manifest.json"
API = "https://www.orcestra.ca/api/clinical_icb/available"


def get_json(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as f:
                return json.load(f)
        except Exception:  # noqa: BLE001
            if i == tries - 1:
                raise
            time.sleep(5 * (i + 1))


def build_manifest():
    if MANIFEST.exists():
        return json.loads(MANIFEST.read_text())
    raw = get_json(API)
    man = [{"name": r["name"], "doi": r["doi"], "download_url": r["downloadLink"],
            "datatypes": ";".join(d["name"] for d in r.get("availableDatatypes", [])),
            "orcestra_date_created": r.get("dateCreated")}
           for r in sorted(raw, key=lambda r: r["name"])]
    MANIFEST.write_text(json.dumps(man, indent=2) + "\n")
    return man


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url, dest, want_size, tries=5):
    """Download to a .part file and promote it only if the byte count is right.

    A dropped connection can end the read loop without raising, leaving a
    truncated file; the size check turns that into a retry instead of a
    silently short .rds.
    """
    tmp = dest.with_suffix(".part")
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as out:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    out.write(b)
            if tmp.stat().st_size != want_size:
                raise IOError(f"short read: {tmp.stat().st_size} of {want_size} bytes")
            tmp.replace(dest)
            return
        except Exception:  # noqa: BLE001
            if i == tries - 1:
                raise
            time.sleep(10 * (i + 1))


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    man = build_manifest()
    rows, failures = [], 0
    for m in man:
        rec_id = m["doi"].rsplit(".", 1)[-1]
        fname = m["name"] + ".rds"
        dest = RAW / fname
        try:
            rec = get_json(f"https://zenodo.org/api/records/{rec_id}")
            zf = next(f for f in rec["files"] if f["key"] == fname)
            want_md5, want_size = zf["checksum"].split(":")[-1], zf["size"]
            if not (dest.exists() and dest.stat().st_size == want_size and md5(dest) == want_md5):
                fetch(zf["links"]["self"], dest, want_size)
            got = md5(dest)
            ok = got == want_md5 and dest.stat().st_size == want_size
            failures += (not ok)
            rows.append(dict(cohort=m["name"], doi=m["doi"], file=fname, bytes=dest.stat().st_size,
                             md5=got, zenodo_md5=want_md5, verified=ok,
                             zenodo_published=rec.get("metadata", {}).get("publication_date", "")))
            print(f"{'ok ' if ok else 'BAD'} {m['name']:<18} {dest.stat().st_size/1e6:8.1f} MB", flush=True)
        except Exception as e:  # noqa: BLE001
            failures += 1
            rows.append(dict(cohort=m["name"], doi=m["doi"], file=fname, bytes=0, md5="",
                             zenodo_md5="", verified=False, zenodo_published=""))
            print(f"FAIL {m['name']}: {type(e).__name__}: {str(e)[:150]}", flush=True)
    out = ROOT / "results" / "cohort_download_provenance.csv"
    out.parent.mkdir(exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"{len(rows) - failures}/{len(rows)} cohorts verified")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
