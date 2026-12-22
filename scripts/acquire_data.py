#!/usr/bin/env python3
"""Acquire or verify only the selected, SHA-256-pinned BrainVision triplets."""
import argparse
import csv
import hashlib
import os
from pathlib import Path, PurePosixPath
import re
import sys
import tempfile
from urllib.parse import quote
from urllib.request import urlopen

BASE_URL = "https://s3.amazonaws.com/openneuro.org/ds005620/"
ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data/source_manifest.csv"
CHUNK = 1024 * 1024

def read_manifest(path):
    with Path(path).open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    seen = set()
    for row in rows:
        row["size_bytes"] = int(row["size_bytes"])
        rel = PurePosixPath(row["path"])
        if (rel.is_absolute() or ".." in rel.parts or len(rel.parts) != 3
                or rel.parts[:2] != (f"sub-{row['subject']}", "eeg")
                or rel.suffix not in {".eeg", ".vhdr", ".vmrk"}
                or not re.fullmatch(r"[0-9a-f]{64}", row["sha256"])
                or row["size_bytes"] <= 0 or row["path"] in seen):
            raise ValueError(f"Invalid manifest entry: {row['path']}")
        seen.add(row["path"])
    return rows

def verify(path, entry):
    path = Path(path)
    if not path.is_file():
        return False, "missing"
    if path.stat().st_size != entry["size_bytes"]:
        return False, "incorrect byte size"
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(CHUNK), b""):
            digest.update(chunk)
    return (True, "verified") if digest.hexdigest() == entry["sha256"] else (False, "SHA-256 mismatch")

def acquire(root, entry, opener=urlopen):
    dest = Path(root) / entry["path"]
    ok, detail = verify(dest, entry)
    if ok:
        return detail
    if dest.exists() or dest.is_symlink():
        raise ValueError(f"{dest}: {detail}; move it aside before retrying")
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        # Use temporary file on same filesystem; never publish partial or unverified bytes.
        with tempfile.NamedTemporaryFile(dir=dest.parent, prefix=dest.name+".", suffix=".part", delete=False) as f:
            tmp = Path(f.name)
            digest = hashlib.sha256()
            n = 0
            with opener(BASE_URL + quote(entry["path"], safe="/"), timeout=120) as response:
                for chunk in iter(lambda: response.read(CHUNK), b""):
                    n += len(chunk)
                    if n > entry["size_bytes"]:
                        raise ValueError(f"{dest}: response exceeds snapshot byte size")
                    digest.update(chunk)
                    f.write(chunk)
            if n != entry["size_bytes"] or digest.hexdigest() != entry["sha256"]:
                raise ValueError(f"{dest}: download does not match pinned snapshot")
        # Link fails rather than overwriting if another process created the destination.
        os.link(tmp, dest)
        return "downloaded and verified"
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=ROOT/"data/raw")
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--subjects", nargs="+", default=["1010"])
    ap.add_argument("--all", action="store_true", help="Select all ten study subjects (about 8.51 GB)")
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args(argv)
    rows = read_manifest(args.manifest)
    known = {r["subject"] for r in rows}
    if not args.all and not set(args.subjects) <= known:
        ap.error("Unknown subject. Choose from " + ", ".join(sorted(known)))
    selected = [r for r in rows if args.all or r["subject"] in args.subjects]
    print(f"{len(selected)} files; {sum(r['size_bytes'] for r in selected)/1e9:.3f} GB maximum download", flush=True)
    failed = 0
    for r in selected:
        try:
            if args.verify_only:
                ok, detail = verify(args.root/r["path"], r)
                failed += not ok
            else:
                detail = acquire(args.root, r)
            print(f"{r['path']}: {detail}", flush=True)
        except (OSError, ValueError) as exc:
            print(f"{r['path']}: ERROR: {exc}", file=sys.stderr, flush=True)
            failed += 1
    return int(bool(failed))

if __name__ == "__main__":
    sys.exit(main())
