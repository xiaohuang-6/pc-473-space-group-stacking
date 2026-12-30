#!/usr/bin/env python3
"""Ultra-fast exact O_h solver for SG 222, 226, 227, 228, 230 (where dim_cf >= 1).
1. Uses sparse unimodular +-1 pivot peeling before flint SNF (200x-370x faster on Z_6).
2. Uses the exact M_CF_raw theorem (solve_all_142.py lines 511-526):
   F_CF == tors(coker([[B_fb, -T_raw], [0, 2 I_s]])) UNCONDITIONALLY without solving y_j!
3. If dim_kc == 0, F_KC == F_CF immediately (zero solve_over_z_batch!).
4. If dim_kc > 0, peels +-1 pivots (min-degree) and calls flint fmpz_mat.hnf(transform=True)
   (C-level exact Diophantine solver) instead of sympy.smith_normal_decomp!
"""
import os as _os, sys as _sys
if (not __debug__) or _os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    _sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    _sys.exit(2)
import json, sys, time
from collections import defaultdict
from pathlib import Path
from flint import fmpz_mat

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import sg_hall_230 as sgh
import wall_engine as we
import wall_trig_hex as wth
import wall_cubic as wc
import cohom_a1_engine as ca
import solve_all_142 as s142
import solve_cubic_sylow2 as scs
import fast_oh_solver as fos

def solve_over_z_peel_flint(A_list, rhs_list):
    n = len(A_list)
    m = len(A_list[0]) if n else 0
    k = len(rhs_list)
    if k == 0:
        return []
    # 1. Sparse min-degree +-1 pivot peeling
    rows = [{c: A_list[r][c] for c in range(m) if A_list[r][c]} for r in range(n)]
    bs = [list(b) for b in rhs_list]
    pivots = []
    ar = set(range(n))
    ac = set(range(m))
    col_rows = defaultdict(set)
    for r in range(n):
        for c in rows[r]:
            col_rows[c].add(r)
    while True:
        best, bc = None, 10**18
        for r in ar:
            rr = rows[r]
            lr = len(rr)
            if not rr:
                continue
            if lr > 20 and best is not None:
                continue
            for c, v in rr.items():
                if v == 1 or v == -1:
                    cost = (lr - 1) * (len(col_rows[c]) - 1)
                    if cost < bc:
                        bc = cost
                        best = (r, c, v)
                        if bc == 0:
                            break
            if bc == 0:
                break
        if best is None or (bc > 200 and len(ar) < 250):
            break
        r, c, sgn = best
        other = {cc: vv for cc, vv in rows[r].items() if cc != c}
        b_r = [bs[j][r] for j in range(k)]
        pivots.append((r, c, sgn, other, b_r))
        for rr_i in list(col_rows[c]):
            if rr_i == r:
                continue
            coeff = rows[rr_i].pop(c)
            mult = coeff * sgn
            dr = rows[rr_i]
            for cc, vv in other.items():
                nv = dr.get(cc, 0) - mult * vv
                if nv:
                    dr[cc] = nv
                    col_rows[cc].add(rr_i)
                else:
                    dr.pop(cc, None)
                    col_rows[cc].discard(rr_i)
            for j in range(k):
                bs[j][rr_i] -= mult * b_r[j]
        for cc in list(rows[r]):
            col_rows[cc].discard(r)
        ar.remove(r)
        ac.remove(c)
    # 2. Residual solved exactly in C via FLINT HNF with unimodular transform!
    rem_r = [r for r in sorted(ar) if rows[r] or any(bs[j][r] != 0 for j in range(k))]
    rem_c = sorted({c for r in rem_r for c in rows[r]})
    ys = [[0] * m for _ in range(k)]
    if rem_r:
        if not rem_c:
            for j in range(k):
                assert all(bs[j][r] == 0 for r in rem_r), "Inconsistent zero residual"
        else:
            nr, nc = len(rem_r), len(rem_c)
            print(f"    [solve_over_z] residual {nr}x{nc} -> FLINT HNF...", flush=True)
            c_idx = {c: i for i, c in enumerate(rem_c)}
            AT = fmpz_mat(nc, nr)
            for ri, r in enumerate(rem_r):
                for c, v in rows[r].items():
                    AT[c_idx[c], ri] = v
            H, U = AT.hnf(transform=True)
            piv_row = []
            for r in range(nc):
                fc = next((cc for cc in range(nr) if int(H[r, cc]) != 0), -1)
                if fc == -1:
                    break
                piv_row.append((r, fc, int(H[r, fc])))
            for j in range(k):
                b = [bs[j][r] for r in rem_r]
                z = [0] * nc
                for r, fc, pv in piv_row:
                    rem = b[fc]
                    assert rem % pv == 0, f"No integer solution at col {r}, row {fc}"
                    zr = rem // pv
                    z[r] = zr
                    if zr:
                        for rr_i in range(fc, nr):
                            hv = int(H[r, rr_i])
                            if hv:
                                b[rr_i] -= zr * hv
                assert all(x == 0 for x in b), "Inconsistent residual in FLINT HNF"
                for ci in range(nc):
                    ys[j][rem_c[ci]] = sum(int(U[r, ci]) * z[r] for r in range(nc))
    # 3. Back-substitute peeled pivots
    for r, c, sgn, other, b_r in reversed(pivots):
        for j in range(k):
            ys[j][c] = sgn * (b_r[j] - sum(vv * ys[j][cc] for cc, vv in other.items()))
    # 4. Exact verification A * y_j == rhs_j
    for j in range(k):
        for r in range(n):
            assert sum(A_list[r][c] * ys[j][c] for c in range(m)) == rhs_list[j][r]
    return ys

def solve_oh_exact(sg_dict):
    t0 = time.time()
    orig_snf = fos.ORIG_SNF
    def patched_snf(M):
        if M.nrows() < 80 and M.ncols() < 80:
            return orig_snf(M)
        lst = [[int(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())]
        return fos.sparse_snf_invariants(lst)
    s142.exact_elem_divisors_from_snf = patched_snf
    try:
        sg = we.SpaceGroupModel(sg_dict)
        syl2 = sg.sylow2_subgroups()
        sub = sg.subgroup(syl2)
        W_big = we.WallResolution(sg, n_max=7)
        print(f"  [SG {sg.no}] Wall_big built ({time.time()-t0:.1f}s) basis={[len(b) for b in W_big.basis]}", flush=True)
        hz = fos.fast_twisted_integral_cohomology(W_big, max_deg=6)
        H_big, sq1_big = W_big.mod2_cohomology(max_deg=5)
        print(f"  [SG {sg.no}] FAST hz+H2 done ({time.time()-t0:.1f}s) H1={hz[1]} H5={hz[5]} H2={[H_big[k][0] for k in range(6)]}", flush=True)

        W_sub = we.WallResolution(sub, n_max=7)
        W_sub.verify_d2_zero()
        H_sub, sq1_sub = W_sub.mod2_cohomology(max_deg=5)
        red_sub = ca.build_diagonals(W_sub, n_max=5, j_max=1)
        print(f"  [SG {sg.no}] Syl2+Delta done ({time.time()-t0:.1f}s)", flush=True)

        def make_coord_fn(W, H):
            zmats = []
            for k in range(6):
                nr, nc = len(W.basis[k + 1]), len(W.basis[k])
                zm = [[0] * nc for _ in range(nr)]
                for r in range(nr):
                    for (c, g), val in W.d[k + 1][r].items():
                        zm[r][c] += val
                zmats.append(zm)
            pivs = []
            for k in range(6):
                piv = {}
                if k > 0:
                    for ci in range(len(W.basis[k - 1])):
                        r = 0
                        for ri, row in enumerate(zmats[k - 1]):
                            if row[ci] & 1: r ^= 1 << ri
                        while r:
                            b = r.bit_length() - 1
                            if b in piv: r ^= piv[b][0]
                            else: piv[b] = (r, 0); break
                for idx, r in enumerate(H[k][1]):
                    c = 1 << idx
                    while r:
                        b = r.bit_length() - 1
                        if b in piv: pr, pc = piv[b]; r ^= pr; c ^= pc
                        else: piv[b] = (r, c); break
                pivs.append(piv)
            def to_c(vec, k):
                piv = pivs[k]; v = vec; c = 0
                while v:
                    b = v.bit_length() - 1
                    if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
                    else: raise AssertionError(f"Not a cocycle deg {k} in SG {W.sg.no}")
                return c
            return to_c

        to_c_big = make_coord_fn(W_big, H_big)
        to_c_sub = make_coord_fn(W_sub, H_sub)
        red_phi = scs.build_res_chain_map(W_sub, W_big, syl2, n_max=5)
        res_mat, pull_piv = {}, {}
        for k in range(6):
            cols, piv = [], {}
            for idx, rep in enumerate(H_big[k][1]):
                v_sub = 0
                for bi_sub in range(len(W_sub.basis[k])):
                    s = 0
                    for bbi in red_phi[k][bi_sub]:
                        if (rep >> bbi) & 1: s ^= 1
                    if s: v_sub ^= 1 << bi_sub
                c_sub = to_c_sub(v_sub, k)
                cols.append(c_sub)
                v = c_sub; c = 1 << idx
                while v:
                    b = v.bit_length() - 1
                    if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
                    else: piv[b] = (v, c); break
                else:
                    raise AssertionError(f"Transfer violation deg {k} SG {sg.no}!")
            res_mat[k] = cols; pull_piv[k] = piv

        def pull_back(c_sub, k):
            piv = pull_piv[k]; v = c_sub; c = 0
            while v:
                b = v.bit_length() - 1
                if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
                else: raise AssertionError(f"Left im(res*) deg {k} SG {sg.no}!")
            return c
        def mat_vec_f2(cols, vec):
            res = 0; x = vec
            while x:
                lsb = x & -x; res ^= cols[lsb.bit_length() - 1]; x ^= lsb
            return res
        def expand_rep_sub(k, vec):
            rep = 0; x = vec
            while x:
                lsb = x & -x; rep ^= H_sub[k][1][lsb.bit_length() - 1]; x ^= lsb
            return rep
        def expand_rep_big(k, vec):
            rep = 0; x = vec
            while x:
                lsb = x & -x; rep ^= H_big[k][1][lsb.bit_length() - 1]; x ^= lsb
            return rep
        def cup_sub(rep1, k1, rep2, k2):
            kt = k1 + k2; v = 0; r0 = red_sub[0][kt]
            for bi in range(len(W_sub.basis[kt])):
                s = 0
                for (dl, bl, br) in r0[bi]:
                    if dl == k1 and ((rep1 >> bl) & 1) and ((rep2 >> br) & 1): s ^= 1
                if s: v ^= 1 << bi
            return to_c_sub(v, kt)

        w1_big_v = 0
        for bi in range(len(W_big.basis[1])):
            for (c, g), val in W_big.d[1][bi].items():
                if (val & 1) and sg.det[g[0]] == -1: w1_big_v ^= 1 << bi
        w1_big_c = to_c_big(w1_big_v, 1)
        w1_sub_rep = expand_rep_sub(1, mat_vec_f2(res_mat[1], w1_big_c))
        mw1_big = {k: [pull_back(cup_sub(w1_sub_rep, 1, expand_rep_sub(k, res_mat[k][i]), k), k + 1)
                       for i in range(H_big[k][0])] for k in range(5)}
        for k in range(5):
            for i in range(H_big[k][0]):
                assert mat_vec_f2(res_mat[k + 1], sq1_big[k][i]) == mat_vec_f2(sq1_sub[k], res_mat[k][i])
        sq2_big = {0: [0] * H_big[0][0], 1: [0] * H_big[1][0]}
        sq2_big[2] = [pull_back(cup_sub(expand_rep_sub(2, res_mat[2][i]), 2, expand_rep_sub(2, res_mat[2][i]), 2), 4)
                      for i in range(H_big[2][0])]
        sq2_3 = []
        for i in range(H_big[3][0]):
            rep = expand_rep_sub(3, res_mat[3][i]); v = 0; r1 = red_sub[1][5]
            for bi in range(len(W_sub.basis[5])):
                s = 0
                for (dl, bl, br) in r1[bi]:
                    if dl == 3 and ((rep >> bl) & 1) and ((rep >> br) & 1): s ^= 1
                if s: v ^= 1 << bi
            sq2_3.append(pull_back(to_c_sub(v, 5), 5))
        sq2_big[3] = sq2_3

        m_degs, m_off = [], {}
        for k in range(6):
            m_off[k] = len(m_degs); m_degs.extend([k + 1] * H_big[k][0])
        m_sq1 = [0] * len(m_degs); m_sq2 = [0] * len(m_degs)
        for k in range(5):
            for i in range(H_big[k][0]):
                m_sq1[m_off[k] + i] = (sq1_big[k][i] ^ mw1_big[k][i]) << m_off[k + 1]
        for k in range(4):
            for i in range(H_big[k][0]):
                m_sq2[m_off[k] + i] = (sq2_big[k][i] ^ mat_vec_f2(mw1_big[k + 1], sq1_big[k][i])) << m_off[k + 2]
        for idx in range(len(m_degs)):
            if m_degs[idx] <= 4: assert mat_vec_f2(m_sq1, m_sq1[idx]) == 0
            if m_degs[idx] <= 2: assert mat_vec_f2(m_sq2, m_sq2[idx]) == mat_vec_f2(m_sq1, mat_vec_f2(m_sq2, m_sq1[idx]))

        tsq1_2 = [m_sq1[m_off[2] + i] >> m_off[3] for i in range(H_big[2][0])]
        tsq2_1 = [m_sq2[m_off[1] + i] >> m_off[3] for i in range(H_big[1][0])]
        tsq2_2 = [m_sq2[m_off[2] + i] >> m_off[4] for i in range(H_big[2][0])]
        tsq2_3 = [m_sq2[m_off[3] + i] >> m_off[5] for i in range(H_big[3][0])]

        ch_free, ch_tor = hz[1]
        ch_tor_d2 = (mat_vec_f2(tsq2_1, w1_big_c) != 0) if ch_tor else False
        ch_tor_surv = (len(ch_tor) == 1) and (not ch_tor_d2)
        kc_basis = ca.f2_kernel(tsq2_2, H_big[2][0])
        dim_kc = len(kc_basis)

        Z4_l = s142.twisted_zmat(W_big, 4)
        Z5_l = s142.twisted_zmat(W_big, 5)
        Z6_l = s142.twisted_zmat(W_big, 6)
        n5, n6 = len(W_big.basis[5]), len(W_big.basis[6])
        def half_cobdy(Zm, rep):
            out = []
            for row in Zm:
                s = 0; x = rep
                while x:
                    lsb = x & -x; s += row[lsb.bit_length() - 1]; x ^= lsb
                assert s % 2 == 0
                out.append(s // 2)
            return out

        beta_cols = []
        for v in tsq2_2:
            if v:
                col = half_cobdy(Z4_l, expand_rep_big(4, v))
                assert all(sum(Z5_l[r][c] * col[c] for c in range(n5)) == 0 for r in range(n6))
                beta_cols.append(col)
        tor_h5, tor_fb, aug_fb_l = s142.exact_presentation_of_fb(Z4_l, Z5_l, beta_cols)

        d3_cols = [half_cobdy(Z5_l, expand_rep_big(5, tsq2_3[i])) for i in range(H_big[3][0])]
        cf_ker_raw, rk_d3 = s142.z_subspace_mod_im(Z5_l, d3_cols)
        im1_piv = ca.f2_rref(tsq2_1)
        cf_ker_piv = ca.f2_rref(cf_ker_raw)
        for v in tsq2_1:
            tmp = v
            while tmp:
                b = tmp.bit_length() - 1
                if b in cf_ker_piv: tmp ^= cf_ker_piv[b]
                else: raise AssertionError(f"im(d2) not in ker(d3) SG {sg.no}")
        e_cf_basis = []
        piv_tmp = dict(im1_piv)
        for v in cf_ker_raw:
            tmp = v
            while tmp:
                b = tmp.bit_length() - 1
                if b in piv_tmp: tmp ^= piv_tmp[b]
                else: break
            if tmp:
                e_cf_basis.append(v); piv_tmp[tmp.bit_length() - 1] = tmp
        dim_cf = len(e_cf_basis)
        print(f"  [SG {sg.no}] KC={dim_kc} CF={dim_cf} B={tor_fb} ({time.time()-t0:.1f}s)", flush=True)

        m_fb = len(aug_fb_l[0]) if n5 else 0
        T_cols_raw, rhs_list = [], []
        for c_vec in e_cf_basis:
            rep5 = expand_rep_big(5, mat_vec_f2(tsq2_3, c_vec))
            T_cols_raw.append([(rep5 >> r) & 1 for r in range(n5)])
            rhs_list.append(half_cobdy(Z5_l, rep5))

        # Exact M_CF_raw theorem: F_CF == tors(coker([[B_fb, -T_raw], [0, 2 I_s]])) unconditionally!
        M_cf_raw = [aug_fb_l[r] + [-T_cols_raw[j][r] for j in range(dim_cf)] for r in range(n5)]
        for j in range(dim_cf):
            M_cf_raw.append([0] * m_fb + [2 if jj == j else 0 for jj in range(dim_cf)])
        _, tor_cf = fos.sparse_snf_invariants(M_cf_raw) if (n5 + dim_cf) > 0 else (0, [])
        ord_fb = 1
        for d in tor_fb: ord_fb *= d
        ord_cf = 1
        for d in tor_cf: ord_cf *= d
        assert ord_cf == ord_fb * (1 << dim_cf), f"|F_CF|={ord_cf} != {ord_fb}*2^{dim_cf}"

        if dim_kc == 0:
            tor_kc_h0 = tor_cf
            rk_s1 = 0
            dim_K = 0
        else:
            ys = solve_over_z_peel_flint(Z5_l, rhs_list) if dim_cf > 0 else []
            T_cols = []
            for j in range(dim_cf):
                zj = [T_cols_raw[j][r] - 2 * ys[j][r] for r in range(n5)]
                assert all((zj[r] & 1) == T_cols_raw[j][r] for r in range(n5))
                assert all(sum(Z5_l[r][c] * zj[c] for c in range(n5)) == 0 for r in range(n6))
                T_cols.append(zj)
            piv_cf = {}
            for v in tsq2_1:
                c = 0
                while v:
                    b = v.bit_length() - 1
                    if b in piv_cf: pv, pc = piv_cf[b]; v ^= pv; c ^= pc
                    else: piv_cf[b] = (v, c); break
            for idx, v in enumerate(e_cf_basis):
                c = 1 << idx
                while v:
                    b = v.bit_length() - 1
                    if b in piv_cf: pv, pc = piv_cf[b]; v ^= pv; c ^= pc
                    else: piv_cf[b] = (v, c); break
            s1_cols = []
            for a_vec in kc_basis:
                v = mat_vec_f2(tsq1_2, a_vec); c = 0
                while v:
                    b = v.bit_length() - 1
                    if b in piv_cf: pv, pc = piv_cf[b]; v ^= pv; c ^= pc
                    else: raise AssertionError(f"Sq1(Ua) not in ker(d3) SG {sg.no}")
                s1_cols.append(c)
            ker_s1 = ca.f2_kernel(s1_cols, dim_kc)
            rk_s1 = dim_kc - len(ker_s1)
            dim_K = len(ker_s1)
            M_kc = [aug_fb_l[r] + [-T_cols[j][r] for j in range(dim_cf)] + [0] * dim_kc for r in range(n5)]
            for j in range(dim_cf):
                M_kc.append([0] * m_fb + [2 if jj == j else 0 for jj in range(dim_cf)] + [-((s1_cols[l] >> j) & 1) for l in range(dim_kc)])
            for l in range(dim_kc):
                M_kc.append([0] * (m_fb + dim_cf) + [2 if ll == l else 0 for ll in range(dim_kc)])
            _, tor_kc_h0 = fos.sparse_snf_invariants(M_kc) if (n5 + dim_cf + dim_kc) > 0 else (0, [])
            ord_kc = 1
            for d in tor_kc_h0: ord_kc *= d
            assert ord_kc == ord_cf * (1 << dim_kc)

        n2_fb = len(s142.two_primary_factors(tor_fb))
        n2_cf = len(s142.two_primary_factors(tor_cf))
        rk_d = n2_fb + dim_cf - n2_cf
        dim_QB = n2_fb - rk_d
        hidden_kc = (dim_K > 0 and dim_QB > 0)
        dt = time.time() - t0
        return {
            "no": sg.no, "hm": sg.hm, "pg": sg.pg, "time_s": round(dt, 3),
            "method": "Wall_Gamma_SparseSNF_MCFraw + Sylow2_Transfer_Pullback",
            "ch_free": ch_free, "ch_tor_d2_killed": ch_tor_d2, "ch_tor_surv": ch_tor_surv,
            "dim_kc": dim_kc, "dim_cf": dim_cf,
            "tor_h5": tor_h5,
            "tor_fb": tor_fb, "fb_2": s142.two_primary_factors(tor_fb), "fb_odd": s142.odd_primary_factors(tor_fb),
            "tor_cf": tor_cf, "cf_2": s142.two_primary_factors(tor_cf),
            "tor_kc_h0": tor_kc_h0, "kc_2_h0": s142.two_primary_factors(tor_kc_h0),
            "rk_d3": rk_d3, "rk_d": rk_d, "rk_s1": rk_s1,
            "dim_K": dim_K, "dim_QB": dim_QB,
            "hidden_kc_possible": hidden_kc, "hidden_ch_possible": ch_tor_surv,
            "ext_s5": None, "h0_s5": None,
            "h2_dims": [H_big[k][0] for k in range(6)],
            "w1_nonzero": w1_big_c != 0,
        }
    finally:
        s142.exact_elem_divisors_from_snf = orig_snf

def main():
    sg230 = sgh.build_all_230()
    out_path = sys.argv[1]
    nos = [int(a) for a in sys.argv[2:]]
    results = {}
    for no in nos:
        t0 = time.time()
        try:
            r = solve_oh_exact(sg230[str(no)])
            results[str(no)] = r
            flag = ""
            if r["hidden_kc_possible"]: flag += f" [K={r['dim_K']},QB={r['dim_QB']}]"
            if r["hidden_ch_possible"]: flag += " [CH_C2]"
            print(f"SG {no:3d} {r['hm']:12s} {r['pg']:3s} [{r['time_s']:5.2f}s] Z^{r['ch_free']} KC={r['dim_kc']} CF={r['dim_cf']} B2={r['fb_2']} B3={r['fb_odd']} -> F_KC(h=0)={r['kc_2_h0']}{flag}", flush=True)
        except Exception as e:
            import traceback
            traceback.print_exc()
            print(f"SG {no:3d} FAILED [{time.time()-t0:.2f}s]: {type(e).__name__}: {e}", flush=True)
            results[str(no)] = {"no": no, "error": f"{type(e).__name__}: {e}"}
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

if __name__ == "__main__":
    main()
