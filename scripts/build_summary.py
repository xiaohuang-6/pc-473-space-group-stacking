#!/usr/bin/env python3
"""Merge Slurm shard JSONs into repo/data/sg230_results.json and results_summary.tsv.
Classifies every space group strictly into four disjoint statuses:
  - PROVED_EXACT: local solver (incl. exact d_4 / naturality C_4 survival) determines exact group
  - PROVED_EXACT_VIA_SPLITTING: exact group via cited splitting theorem (PCR-3879 or S_4 No. 82)
  - EXACT_UP_TO_HIDDEN_EXT: d_4 order fixed; only hidden KC->B, D_{2d}/T_d chiral, or F_CF ext open
  - UPPER_BOUND_D4_OPEN: Sq^1(a)!=0 branch of d_4 uncomputed; reported group/order is an upper bound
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
    # Load exact d_4 audit across all 165 orientation-reversing space groups (if present)
    d4_path = DATA / "d4_audit.json"
    d4_map = json.load(d4_path.open())["orientation_reversing"] if d4_path.exists() else {}
    n_ok = 0
    n_err = 0
    n_unamb_local = 0
    n_split = 0
    n_open_ext = 0
    n_upper_bound = 0
    n_unamb_new = 0
    n_new_ok = 0
    pcr_proper = {1,3,4,5,16,17,18,19,20,21,22,23,24,75,76,77,78,79,80,89,90,91,92,93,94,95,96,97,98,
                  143,144,145,146,149,150,151,152,153,154,155,168,169,170,171,172,173,177,178,179,180,181,182,
                  195,196,197,198,199,207,208,209,210,211,212,213,214}
    pcr_glide = {7,9,27,29,30,32,33,34,37,41,43,45,103,104,106,110,158,159,161,184}
    # S_4 groups (81, 82): w_1 factors through S_4 ~= C_4 -> C_2 where [(BC_4)^L, Sigma E] = C_2^2
    # (Zhang et al. 2022 Table I), proving 2*beta(U) = 0; only No. 82 has Sq^1=0 on ker(d_2).
    s4_split = {81, 82}
    with (DATA / "results_summary.tsv").open("w") as tsv:
        tsv.write("# no ch_free ord_fb dim_cf ord_cf dim_kc ord_kc dim_K dim_QB ch_c2 bound_type ord_fb_min d4_status cert_status\n")
        for n in range(1, 231):
            r = ordered.get(str(n))
            if not r:
                continue
            if "error" in r:
                n_err += 1
                continue
            n_ok += 1
            d4e = d4_map.get(str(n))
            r["is_upper_bound"] = False
            r["ord_fb_bound_type"] = "EXACT"
            d4_open_sq1 = False
            nat_cf_ext_open = False
            nat_cf_alt_str = None
            if d4e:
                r["d4_status"] = d4e["d4_status"]
                r["dim_ker_d2_1"] = d4e["dim_ker_d2_1"]
                r["dim_ker_d2_sq1"] = d4e["dim_ker_both"]
                r["n_sq1_nz_in_ker1"] = d4e["n_sq1_nz"]
                if d4e.get("ratio", 1) > 1 and d4e.get("tor_fb_new") is not None:
                    assert r["dim_kc"] == 0, f"Unexpected dim_kc>0 for d4-hit SG {n}"
                    r["fb_2_d2d3"] = list(r["fb_2"])
                    r["cf_2_d2d3"] = list(r["cf_2"])
                    r["kc_2_h0_d2d3"] = list(r["kc_2_h0"])
                    r["tor_fb"] = list(d4e["tor_fb_new"])
                    r["fb_2"] = [x for x in d4e["tor_fb_new"] if (x & (x - 1)) == 0]
                    r["tor_cf"] = list(d4e["tor_cf_new"])
                    r["cf_2"] = [x for x in d4e["tor_cf_new"] if (x & (x - 1)) == 0]
                    r["tor_kc_h0"] = list(d4e["tor_cf_new"])
                    r["kc_2_h0"] = list(r["cf_2"])
                    r["d4_killed_factor"] = d4e["ratio"]
                if d4e.get("nat_subgroup"):
                    r["d4_nat_subgroup"] = d4e["nat_subgroup"]
                if d4e.get("nat_cf_ext_status"):
                    r["nat_cf_ext_status"] = d4e["nat_cf_ext_status"]
                if d4e["d4_status"] == "NAT_NONZERO_SQ1_NZ":
                    # Exact naturality res*(d_4(a_G)) = d_4(a_H) != 0 kills >= factor 2 in elementary-abelian F_B!
                    assert r["dim_kc"] == 0 and all(x == 2 for x in r["fb_2"])
                    r["fb_2_d2d3"] = list(r["fb_2"])
                    r["cf_2_d2d3"] = list(r["cf_2"])
                    r["kc_2_h0_d2d3"] = list(r["kc_2_h0"])
                    r["fb_2"] = r["fb_2"][:-1]
                    r["tor_fb"] = list(r["fb_2"]) + list(r["fb_odd"])
                    r["d4_killed_factor_min"] = 2
                    r["d4_killed_factor_max"] = 1 << min(d4e["n_sq1_nz"], len(r["fb_2_d2d3"]))
                    if d4e["dim_ker_d2_1"] == 1:
                        # Exact order of F_B and F_CF is 100% determined (|im(d_4)| = 2 exact)!
                        r["d4_killed_factor"] = 2
                        k_fb = len(r["fb_2"])
                        assert r["dim_cf"] == 1 and r["cf_2_d2d3"] == [2] * k_fb + [4]
                        r["cf_2"] = [2] * (k_fb - 1) + [4]
                        r["tor_cf"] = list(r["cf_2"]) + list(r["fb_odd"])
                        r["tor_kc_h0"] = list(r["tor_cf"])
                        r["kc_2_h0"] = list(r["cf_2"])
                        if d4e.get("nat_cf_ext_status") == "C4_SURVIVES_PROVED":
                            # res*(2*g_CF(G)) != d_4(a_H) mod (2, im d_3) => C_4 survives in F_CF!
                            d4_resolved = True
                        else:
                            # Order is exact; C_2^{k+1} vs C_2^{k-1}+C_4 extension open
                            r["ord_fb_bound_type"] = "EXACT_ORDER_EXT_OPEN"
                            nat_cf_ext_open = True
                            nat_cf_alt_str = f"C_2^{k_fb + 1} or C_2^{k_fb - 1} + C_4 (|G|={1 << (k_fb + 1)})"
                            r["cf_2_ext_note"] = f"exact order {1 << (k_fb + 1)}; isomorphism class is C_2^{k_fb + 1} or C_2^{k_fb - 1}+C_4"
                            d4_resolved = False
                    else:
                        # SG 124 (dim_ker_d2_1 = 2): |F_B| in {64, 128}, |G| in {256, 512} -> UPPER_BOUND!
                        k_ub = len(r["fb_2"])
                        assert r["dim_cf"] == 2 and r["cf_2"] == [2] * (k_ub - 1) + [4, 4]
                        r["cf_2"] = [2] * (k_ub - 2) + [4, 4]
                        r["tor_cf"] = list(r["cf_2"]) + list(r["fb_odd"])
                        r["tor_kc_h0"] = list(r["tor_cf"])
                        r["kc_2_h0"] = list(r["cf_2"])
                        r["cf_2_upper_note"] = "upper bound |F_B|<=128, |G|<=512 (C_2^5+C_4^2 if C_4^2 survive; C_2^7+C_4 if one 2*g_CF killed)"
                        d4_open_sq1 = True
                        d4_resolved = False
                else:
                    d4_resolved = d4e["d4_status"] in ("FB2_ZERO", "KER1_ZERO", "B4W13_ZERO", "B4W13_HIT")
                    if d4e["d4_status"] in ("OPEN_SQ1_NZ", "B4W13_HIT_OPEN_SQ1_NZ"):
                        d4_open_sq1 = True
            else:
                r["d4_status"] = "PROPER_W1_ZERO" if not r["w1_nonzero"] else "NOT_SCANNED"
                d4_resolved = (not r["w1_nonzero"]) or (not r["fb_2"])

            unamb_local = (not r["hidden_kc_possible"]) and (not r["hidden_ch_possible"]) and d4_resolved
            resolved_kc = (not r["hidden_kc_possible"]) or (n in pcr_proper)
            resolved_ch = (not r["hidden_ch_possible"]) or (n in pcr_glide) or (n in s4_split)
            resolved_d4 = d4_resolved or (n in pcr_glide)
            unamb_all = resolved_kc and resolved_ch and resolved_d4
            r["in_pcr3879"] = (n in pcr86)

            ord_fb = prod_list(r["fb_2"]) * prod_list(r["fb_odd"])
            ord_cf = prod_list(r["cf_2"]) * prod_list(r["fb_odd"])
            ord_kc = prod_list(r["kc_2_h0"]) * prod_list(r["fb_odd"])
            ch_m = 2 if r["ch_tor_surv"] else 1
            ord_fb_min = ord_fb

            if unamb_local:
                r["cert_status"] = "PROVED_EXACT"
                r["cert_status_local"] = "PROVED_EXACT_LOCAL"
                n_unamb_local += 1
            elif unamb_all:
                r["cert_status"] = "PROVED_EXACT_VIA_SPLITTING"
                r["cert_status_local"] = "PROVED_VIA_SPLITTING"
                n_split += 1
            elif d4_open_sq1:
                r["cert_status"] = "UPPER_BOUND_D4_OPEN"
                r["cert_status_local"] = "UPPER_BOUND_D4_OPEN"
                r["is_upper_bound"] = True
                r["ord_fb_bound_type"] = "UPPER_BOUND"
                if r["d4_status"] == "NAT_NONZERO_SQ1_NZ":
                    # Already lowered by 2 from pre-d4; remaining open factor is 2^{min(nsq, len(fb_2_d2d3)) - 1}
                    rem_kill = r["d4_killed_factor_max"] // 2
                else:
                    rem_kill = 1 << min(r["n_sq1_nz_in_ker1"], len(r["fb_2"]))
                ord_fb_min = ord_fb // rem_kill
                r["ord_fb_upper_bound"] = ord_fb
                r["ord_fb_lower_bound"] = ord_fb_min
                r["ord_total_upper_bound"] = ord_kc * ch_m
                r["ord_total_lower_bound"] = ord_fb_min * (1 << (r["dim_cf"] + r["dim_kc"])) * ch_m
                n_upper_bound += 1
            else:
                r["cert_status"] = "EXACT_UP_TO_HIDDEN_EXT"
                r["cert_status_local"] = "HIDDEN_EXT_CHECK_NEEDED"
                n_open_ext += 1

            base_g = fmt_group(r["ch_free"], r["ch_tor_surv"], r["kc_2_h0"], r["fb_odd"])
            if r["is_upper_bound"]:
                r["group_str_h0"] = "<= " + base_g
            elif nat_cf_ext_open and nat_cf_alt_str:
                r["group_str_h0"] = nat_cf_alt_str
            else:
                r["group_str_h0"] = base_g

            if n not in pcr86:
                n_new_ok += 1
                if unamb_local:
                    n_unamb_new += 1
            tsv.write(
                f"{n} {r['ch_free']} {ord_fb} {r['dim_cf']} {ord_cf} {r['dim_kc']} {ord_kc} "
                f"{r['dim_K']} {r['dim_QB']} {int(r['ch_tor_surv'])} "
                f"{r['ord_fb_bound_type']} {ord_fb_min} {r['d4_status']} {r['cert_status']}\n"
            )
    with (DATA / "sg230_results.json").open("w") as f:
        json.dump(ordered, f, indent=2)
    print(
        f"Merged {len(ordered)} entries: {n_ok} ok, {n_err} errors | "
        f"{n_unamb_local}/{n_ok} PROVED_EXACT | {n_split}/{n_ok} PROVED_EXACT_VIA_SPLITTING | "
        f"{n_open_ext}/{n_ok} EXACT_UP_TO_HIDDEN_EXT | {n_upper_bound}/{n_ok} UPPER_BOUND_D4_OPEN | "
        f"NEW (outside PCR-3879): {n_new_ok} solved, {n_unamb_new} PROVED_EXACT"
    )

if __name__ == "__main__":
    main()
