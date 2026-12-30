#!/usr/bin/env python3
"""Run ONE index-2 subgroup of D_{4h} inside SG 228 (Fd-3c), saving its exact
pulled-forward linear system (rmats, cup(w1,.), Sq^2(H^2), Sq^2(H^3)) to JSON!
Running sub 2, 3, 5, 6 (or 4) in parallel finishes SG 228 in < 2 minutes!
"""
import os as _os, sys as _sys
if (not __debug__) or _os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    _sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    _sys.exit(2)
import json, sys, time
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import sg_hall_230 as sgh
import wall_engine as we
import wall_trig_hex as wth
import wall_cubic as wc
import cohom_a1_engine as ca
import solve_cubic_sylow2 as scs
import solve_228_230_cartan as s228
import solve_228_d4h_idx2 as s228d

def main():
    t0 = time.time()
    out_path = sys.argv[1]
    sub_idx = int(sys.argv[2])
    sg = we.SpaceGroupModel(sgh.build_all_230()["228"])
    W_big = we.WallResolution(sg, n_max=7)
    H_big, sq1_big = W_big.mod2_cohomology(max_deg=5)
    to_c_big = s228.make_coord_fn(W_big, H_big)
    w1v = 0
    for bi in range(len(W_big.basis[1])):
        for (c, g), val in W_big.d[1][bi].items():
            if (val & 1) and sg.det[g[0]] == -1:
                w1v ^= 1 << bi
    w1_c = to_c_big(w1v, 1)

    syl2 = sg.sylow2_subgroups()
    d4h = sg.subgroup(syl2)
    homs = s228d.homs_to_f2(d4h)
    ker = homs[sub_idx]
    inc = [syl2[q] for q in ker]
    sub8 = sg.subgroup(inc)
    W8 = we.WallResolution(sub8, n_max=7)
    W8.verify_d2_zero()
    H8, sq1_8 = W8.mod2_cohomology(max_deg=5)
    tc8 = s228.make_coord_fn(W8, H8)
    phi8 = scs.build_res_chain_map(W8, W_big, inc, n_max=5)
    rmats = {}
    for k in range(6):
        cols = []
        for rep in H_big[k][1]:
            vs = 0
            for bi_s in range(len(W8.basis[k])):
                s = 0
                for bbi in phi8[k][bi_s]:
                    if (rep >> bbi) & 1: s ^= 1
                if s: vs ^= 1 << bi_s
            cols.append(tc8(vs, k))
        rmats[k] = cols
    for k in range(5):
        for i in range(H_big[k][0]):
            assert s228.mat_vec_f2(rmats[k + 1], sq1_big[k][i]) == s228.mat_vec_f2(sq1_8[k], rmats[k][i])
    print(f"[SG 228 sub {sub_idx}] rmats+Sq1 OK ({time.time()-t0:.1f}s) H8={[H8[k][0] for k in range(6)]}", flush=True)

    red8 = ca.build_diagonals(W8, n_max=5, j_max=1)
    print(f"[SG 228 sub {sub_idx}] Delta_0+1 done ({time.time()-t0:.1f}s)", flush=True)

    def exp_s(k, vec):
        rep = 0; x = vec
        while x: lsb = x & -x; rep ^= H8[k][1][lsb.bit_length() - 1]; x ^= lsb
        return rep
    def cup_s(v1, k1, v2, k2):
        r1, r2 = exp_s(k1, v1), exp_s(k2, v2)
        kt = k1 + k2; v = 0; r0 = red8[0][kt]
        for bi in range(len(W8.basis[kt])):
            s = 0
            for (dl, bl, br) in r0[bi]:
                if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1): s ^= 1
            if s: v ^= 1 << bi
        return tc8(v, kt)
    def sq2_3_s(v3):
        r3 = exp_s(3, v3); v = 0; r1 = red8[1][5]
        for bi in range(len(W8.basis[5])):
            s = 0
            for (dl, bl, br) in r1[bi]:
                if dl == 3 and ((r3 >> bl) & 1) and ((r3 >> br) & 1): s ^= 1
            if s: v ^= 1 << bi
        return tc8(v, 5)

    wc = s228.mat_vec_f2(rmats[1], w1_c)
    mw1_rhs = {str(k): [cup_s(wc, 1, rmats[k][i], k) for i in range(H_big[k][0])] for k in range(5)}
    sq2_2_rhs = [cup_s(rmats[2][i], 2, rmats[2][i], 2) for i in range(H_big[2][0])]
    sq2_3_rhs = [sq2_3_s(rmats[3][i]) for i in range(H_big[3][0])]
    out = {
        "sub_idx": sub_idx,
        "time_s": round(time.time() - t0, 3),
        "h8_dims": [H8[k][0] for k in range(6)],
        "rmats": {str(k): rmats[k] for k in range(6)},
        "mw1_rhs": mw1_rhs,
        "sq2_2_rhs": sq2_2_rhs,
        "sq2_3_rhs": sq2_3_rhs,
    }
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[SG 228 sub {sub_idx}] SAVED {out_path} ({time.time()-t0:.1f}s)", flush=True)

if __name__ == "__main__":
    main()
