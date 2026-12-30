#!/usr/bin/env python3
"""SHA-256 manifest builder and verifier for PC-473.
Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import hashlib, json, os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json"}
EXCLUDE_SUFFIXES = {".pyc", ".pyo", ".o"}

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

def collect_files():
    files = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if rel.name in EXCLUDE_FILES or p.suffix in EXCLUDE_SUFFIXES:
            continue
        # Exclude compiled binary cpp/verify_pc473 (rebuilt by verify.sh)
        if rel.as_posix() == "cpp/verify_pc473":
            continue
        files.append((rel.as_posix(), sha256_file(p), p.stat().st_size))
    return files

def write_manifest():
    entries = [{"path": rp, "sha256": d, "bytes": sz} for rp, d, sz in collect_files()]
    with MANIFEST.open("w") as f:
        json.dump({"schema": "pc-manifest/1", "files": entries}, f, indent=2)
    print(f"Wrote manifest.json with {len(entries)} files.")

def verify_manifest():
    if not MANIFEST.exists():
        sys.stderr.write("ERROR: manifest.json missing.\n")
        sys.exit(1)
    m = json.load(MANIFEST.open())
    expected = {e["path"]: (e["sha256"], e["bytes"]) for e in m["files"]}
    actual = {rp: (d, sz) for rp, d, sz in collect_files()}
    if set(expected) != set(actual):
        missing = sorted(set(expected) - set(actual))
        extra = sorted(set(actual) - set(expected))
        sys.stderr.write(f"ERROR: manifest file mismatch missing={missing} extra={extra}\n")
        sys.exit(1)
    for rp, (ed, esz) in expected.items():
        ad, asz = actual[rp]
        if ed != ad or esz != asz:
            sys.stderr.write(f"ERROR: SHA-256 mismatch for {rp}: {ad} != {ed}\n")
            sys.exit(1)
    print(f"manifest.json OK: {len(expected)} files verified.")

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--write":
        write_manifest()
    else:
        verify_manifest()
