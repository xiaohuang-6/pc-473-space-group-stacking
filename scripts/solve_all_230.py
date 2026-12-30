#!/usr/bin/env python3
"""Unified exact solver for ALL 230 3D crystallographic space groups:
Wall (1961) free Z[Gamma]-resolution + python-flint SNF H^*(BGamma; Z_{w1})
+ mod-2 cohomology + equivariant higher diagonals Delta_0, Delta_1 (Sq^1, Sq^2)
+ exact 4-stage Postnikov tower (F_B, F_CF, s_1, F_KC) + exact Ext_{A(1)} h_0 checks.
"""
import os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)
import json, sys, time
from pathlib import Path as _Path; sys.path.insert(0, str(_Path(__file__).resolve().parent))
import wall_engine as we
import wall_trig_hex as wth
import wall_cubic as wc  # sets we.build_point_group_res = build_pg_res_all
import solve_all_142 as s142

def main():
    sg_all = __import__("sg_hall_230").build_all_230()
    out_path = sys.argv[1]
    nos = []
    for arg in sys.argv[2:]:
        if '-' in arg:
            a, b = map(int, arg.split('-'))
            nos.extend(range(a, b + 1))
        else:
            nos.append(int(arg))
    results = {}
    for no in nos:
        t0 = time.time()
        try:
            res = s142.solve_sg(sg_all[str(no)])
            results[str(no)] = res
            flag = ""
            if res["hidden_kc_possible"]: flag += f" [K={res['dim_K']},QB={res['dim_QB']}]"
            if res["hidden_ch_possible"]: flag += " [CH_C2]"
            print(f"SG {no:3d} {res['hm']:12s} {res['pg']:3s} [{res['time_s']:5.2f}s] Z^{res['ch_free']} KC={res['dim_kc']} CF={res['dim_cf']} B2={res['fb_2']} B3={res['fb_odd']} -> F_KC(h=0)={res['kc_2_h0']}{flag}", flush=True)
        except Exception as e:
            print(f"SG {no:3d} FAILED [{time.time()-t0:.2f}s]: {type(e).__name__}: {e}", flush=True)
            results[str(no)] = {"no": no, "error": f"{type(e).__name__}: {e}"}
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    ok = [r for r in results.values() if "error" not in r]
    unamb = [r for r in ok if not r["hidden_kc_possible"] and not r["hidden_ch_possible"]]
    print(f"SUMMARY: {len(ok)}/{len(nos)} solved, {len(unamb)}/{len(ok)} automatically 100%-unambiguous (K=0 or QB=0, no ch_C2)", flush=True)

if __name__ == "__main__":
    main()
