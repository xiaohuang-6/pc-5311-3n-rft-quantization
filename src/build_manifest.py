#!/usr/bin/env python3
"""Build and verify SHA-256 manifest.json for the PC-5311 repository."""
import argparse
import hashlib
import json
import os
import sys

if not __debug__:
    print("ERROR: python3 -O is forbidden for verification", file=sys.stderr)
    raise SystemExit(1)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST_PATH = os.path.join(ROOT, "manifest.json")
EXCLUDE = {"manifest.json", "check_output.txt", "src/rft_3n_solver"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files():
    items = []
    for root, dirs, files in os.walk(ROOT):
        dirs[:] = sorted(d for d in dirs if d not in {".git", "__pycache__"})
        for f in sorted(files):
            if f.endswith((".pyc", ".pyo")):
                continue
            full = os.path.join(root, f)
            rel = os.path.relpath(full, ROOT).replace(os.sep, "/")
            if rel in EXCLUDE or rel == ".gitignore":
                continue
            items.append(rel)
    return sorted(items)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()

    if args.build:
        rels = collect_files()
        entries = {}
        for rel in rels:
            full = os.path.join(ROOT, rel)
            entries[rel] = {
                "sha256": sha256_file(full),
                "bytes": os.path.getsize(full),
            }
        doc = {
            "problem_id": "PC-005311",
            "algorithm": "SHA-256",
            "file_count": len(entries),
            "files": entries,
        }
        with open(MANIFEST_PATH, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, indent=2, sort_keys=True)
            fh.write("\n")
        print(f"MANIFEST_BUILT files={len(entries)}")
        return

    if args.verify:
        if not os.path.exists(MANIFEST_PATH):
            raise SystemExit("ERROR: manifest.json missing")
        doc = json.load(open(MANIFEST_PATH, "r", encoding="utf-8"))
        expected = doc["files"]
        actual = set(collect_files())
        exp_set = set(expected.keys())
        extra = sorted(actual - exp_set)
        missing = sorted(exp_set - actual)
        if extra:
            raise SystemExit(f"ERROR: unexpected files not in manifest: {extra}")
        if missing:
            raise SystemExit(f"ERROR: missing files from manifest: {missing}")
        for rel, meta in sorted(expected.items()):
            full = os.path.join(ROOT, rel)
            got_sha = sha256_file(full)
            got_bytes = os.path.getsize(full)
            if got_sha != meta["sha256"] or got_bytes != meta["bytes"]:
                raise SystemExit(f"ERROR: hash/size mismatch for {rel}")
        print(f"MANIFEST_OK={len(expected)}/{len(expected)}")
        return

    raise SystemExit("Pass --build or --verify")


if __name__ == "__main__":
    main()
