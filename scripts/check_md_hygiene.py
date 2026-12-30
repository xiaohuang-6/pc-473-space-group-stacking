#!/usr/bin/env python3
"""Markdown / hygiene / leak / pyc validator for PC-473.
Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import os, re, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LEAK_PATTERNS = [
    r"/pscratch",
    r"/global/homes",
    r"/global/cfs",
    r"\bxhuang6\b",
    r"answer_keys",
    r"CODEX_API",
    r"OPENAI_API_KEY",
    r"GITHUB_TOKEN",
    r"ghp_[A-Za-z0-9]{20,}",
]

def check_balance_math(text, label):
    # Remove fenced code blocks before checking $ / $$ balance
    cleaned = re.sub(r"```.*?```", "", text, flags=re.S)
    # Remove inline code spans
    cleaned = re.sub(r"`[^`\n]*`", "", cleaned)
    # Count $$ first and remove
    dd = cleaned.count("$$")
    if dd % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $$ count={dd}")
    cleaned = cleaned.replace("$$", "")
    # Count unescaped $
    singles = len(re.findall(r"(?<!\\)\$", cleaned))
    if singles % 2 != 0:
        raise AssertionError(f"{label}: unbalanced single $ count={singles}")

def main():
    # 1. PYC_COUNT == 0
    pyc = list(ROOT.rglob("*.pyc")) + list(ROOT.rglob("*.pyo"))
    if pyc:
        raise AssertionError(f"PYC files present: {pyc}")
    # 2. Zero PDFs / .tex redistributed
    bad_ext = list(ROOT.rglob("*.pdf")) + list(ROOT.rglob("*.tex"))
    if bad_ext:
        raise AssertionError(f"Forbidden PDF/.tex files present: {bad_ext}")
    # 3. Leak scan across all text files
    leaks = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file() or ".git" in p.parts:
            continue
        if p.name == "check_md_hygiene.py":
            continue
        if p.suffix in (".png", ".jpg", "") and p.name == "verify_pc473":
            continue
        try:
            txt = p.read_text(encoding="utf-8")
        except Exception:
            continue
        for pat in LEAK_PATTERNS:
            if re.search(pat, txt):
                leaks.append((p.relative_to(ROOT).as_posix(), pat))
    if leaks:
        raise AssertionError(f"LEAK_HITS={len(leaks)}: {leaks[:10]}")
    # 4. Markdown math balance & hygiene on README.md, proof.md, log.md
    for md in ("README.md", "proof.md", "log.md"):
        mp = ROOT / md
        if mp.exists():
            txt = mp.read_text(encoding="utf-8")
            check_balance_math(txt, md)
            if "> ```math" in txt:
                raise AssertionError(f"{md}: forbidden '> ```math' block")
    # 5. Optional issue body check if passed as argv[1]
    if len(sys.argv) > 1:
        body = Path(sys.argv[1]).read_text(encoding="utf-8")
        check_balance_math(body, sys.argv[1])
        if "> ```math" in body:
            raise AssertionError("Issue body contains forbidden '> ```math'")
        h3 = re.findall(r"^### .+$", body, flags=re.M)
        if len(h3) != 18:
            raise AssertionError(f"Expected exactly 18 '### ' headers, got {len(h3)}: {h3}")
        if re.search(r"^#### ", body, flags=re.M):
            raise AssertionError("Issue body contains forbidden '#### ' header")
        # Check no nested ### inside fenced code blocks
        in_code = False
        for line in body.splitlines():
            if line.strip().startswith("```"):
                in_code = not in_code
            elif in_code and re.match(r"^###+ ", line):
                raise AssertionError(f"Nested heading inside code block: {line}")
        print(f"ISSUE_BODY_OK: 18 headers, 0 nested, 0 >```math, balanced $/$$")
    print("HYGIENE_OK: PYC_COUNT=0 LEAK_HITS=0 PDF_TEX_COUNT=0")

if __name__ == "__main__":
    main()
