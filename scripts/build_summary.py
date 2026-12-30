#!/usr/bin/env python3
"""Merge Slurm shard JSONs into repo/data/sg230_results.json and results_summary.tsv.
Classifies every space group strictly as PROVED_EXACT or EXACT_UP_TO_HIDDEN_EXT.
Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import json, os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

def fmt_group(ch_free, ch_tor_c2, two_factors, odd_factors):
    cnt = Counter()
    if ch_tor_c2:
        cnt[2] += 1
    for q in two_factors:
        cnt[q] += 1
    for q in odd_factors:
        cnt[q] += 1
    parts = []
    if ch_free == 1:
        parts.append("Z")
    elif ch_free > 1:
        parts.append(f"Z^{ch_free}")
    for q in sorted(cnt):
        e = cnt[q]
        parts.append(f"C_{q}^{e}" if e > 1 else f"C_{q}")
    return " + ".join(parts) if parts else "0"

def prod_list(arr):
    p = 1
    for x in arr:
        p *= int(x)
    return p

def main():
    merged = {}
    for p in sys.argv[1:]:
        d = json.load(open(p))
        for k, v in d.items():
            merged[k] = v
    # Sort numerically
    ordered = {str(n): merged[str(n)] for n in range(1, 231) if str(n) in merged}
    # Load PCR-3879 exact 86-group set for cross-reference tagging
    pcr86 = set([1,2,3,4,5,7,9,16,17,18,19,20,21,22,23,24,27,29,30,32,33,34,37,41,43,45,
                 75,76,77,78,79,80,89,90,91,92,93,94,95,96,97,98,103,104,106,110,
                 143,144,145,146,149,150,151,152,153,154,155,158,159,161,
                 168,169,170,171,172,173,177,178,179,180,181,182,184,
                 195,196,197,198,199,207,208,209,210,211,212,213,214])
    n_ok = 0
    n_err = 0
    n_unamb_local = 0
    n_unamb_with_prior = 0
    n_unamb_new = 0
    n_new_ok = 0
    pcr_proper = {1,3,4,5,16,17,18,19,20,21,22,23,24,75,76,77,78,79,80,89,90,91,92,93,94,95,96,97,98,
                  143,144,145,146,149,150,151,152,153,154,155,168,169,170,171,172,173,177,178,179,180,181,182,
                  195,196,197,198,199,207,208,209,210,211,212,213,214}
    pcr_glide = {7,9,27,29,30,32,33,34,37,41,43,45,103,104,106,110,158,159,161,184}
    # S_4 groups (81, 82) have K=1, QB=0, and w_1 factors through S_4 ~= C_4 -> C_2
    # where [(BC_4)^L, Sigma E] = C_2^2 (Zhang et al. 2022 Table I), proving 2*beta(U) = 0.
    s4_split = {81, 82}
    with (DATA / "results_summary.tsv").open("w") as tsv:
        tsv.write("# no ch_free ord_fb dim_cf ord_cf dim_kc ord_kc dim_K dim_QB ch_c2\n")
        for n in range(1, 231):
            r = ordered.get(str(n))
            if not r:
                continue
            if "error" in r:
                n_err += 1
                continue
            n_ok += 1
            unamb_local = (not r["hidden_kc_possible"]) and (not r["hidden_ch_possible"])
            # Split status accounting: local solver alone vs adding cited splitting theorems
            resolved_kc = (not r["hidden_kc_possible"]) or (n in pcr_proper)
            resolved_ch = (not r["hidden_ch_possible"]) or (n in pcr_glide) or (n in s4_split)
            unamb_all = resolved_kc and resolved_ch
            r["in_pcr3879"] = (n in pcr86)
            r["cert_status_local"] = "PROVED_EXACT_LOCAL" if unamb_local else "HIDDEN_EXT_CHECK_NEEDED"
            if unamb_local:
                r["cert_status"] = "PROVED_EXACT"
                n_unamb_local += 1
            elif unamb_all:
                r["cert_status"] = "PROVED_EXACT_VIA_SPLITTING"
            else:
                r["cert_status"] = "EXACT_UP_TO_HIDDEN_EXT"
            if unamb_all:
                n_unamb_with_prior += 1
            r["group_str_h0"] = fmt_group(r["ch_free"], r["ch_tor_surv"], r["kc_2_h0"], r["fb_odd"])
            if n not in pcr86:
                n_new_ok += 1
                if unamb_local:
                    n_unamb_new += 1
            ord_fb = prod_list(r["fb_2"]) * prod_list(r["fb_odd"])
            ord_cf = prod_list(r["cf_2"]) * prod_list(r["fb_odd"])
            ord_kc = prod_list(r["kc_2_h0"]) * prod_list(r["fb_odd"])
            tsv.write(f"{n} {r['ch_free']} {ord_fb} {r['dim_cf']} {ord_cf} {r['dim_kc']} {ord_kc} {r['dim_K']} {r['dim_QB']} {int(r['ch_tor_surv'])}\n")
    with (DATA / "sg230_results.json").open("w") as f:
        json.dump(ordered, f, indent=2)
    print(f"Merged {len(ordered)} entries: {n_ok} ok, {n_err} errors | {n_unamb_local}/{n_ok} PROVED_EXACT_LOCAL | {n_unamb_with_prior}/{n_ok} PROVED_EXACT (incl. PCR-3879/S4 splitting) | NEW (outside PCR-3879): {n_new_ok} solved, {n_unamb_new} PROVED_EXACT_LOCAL")

if __name__ == "__main__":
    main()
