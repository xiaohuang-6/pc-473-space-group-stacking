#!/usr/bin/env python3
"""Exact index-2 subgroup pullback solver for SG 230 (Ia-3d) (zero Delta_0 on D_{4h}!).
Restricts H^*(B(Ia-3d); F2) to the 3 index-2 subgroups O (I4_1 32), T_h (Ia-3),
T_d (I-43d) -> their Sylow-2 subgroups (D_4, D_{2h}, D_2), checks joint injectivity
on H^4 and H^5 (and H^2, H^3), pulls back cup(w1, .), Sq^2: H^2->H^4, Sq^2: H^3->H^5,
verifies ALL twisted Adem relations + im(d_2) <= ker(d_3), and solves exact SNF!
"""
import os as _os, sys as _sys
if (not __debug__) or _os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    _sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    _sys.exit(2)
import json, sys, time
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
import fast_oh_cf as foc
import solve_228_230_cartan as s228

def solve_linear_mod2(eq_blocks, ncols, label):
    """Solve stacked linear system M_k * x = rhs_k over F2, asserting uniqueness & consistency."""
    piv = {}
    for (mc, rhs, nd) in eq_blocks:
        for bit in range(nd):
            row = 0
            for ci, cv in enumerate(mc):
                if (cv >> bit) & 1:
                    row ^= 1 << ci
            rb = (rhs >> bit) & 1
            while row:
                b = row.bit_length() - 1
                if b in piv:
                    pr, pb = piv[b]; row ^= pr; rb ^= pb
                else:
                    piv[b] = (row, rb); break
            else:
                assert rb == 0, f"Inconsistent F2 system: {label}"
    assert len(piv) == ncols, f"Underdetermined F2 system {label}: rank {len(piv)}/{ncols}"
    x = 0
    for b in sorted(piv):
        pr, pb = piv[b]
        rem = pr ^ (1 << b)
        v = pb
        while rem:
            lsb = rem & -rem; q = lsb.bit_length() - 1
            if (x >> q) & 1: v ^= 1
            rem ^= lsb
        if v: x ^= 1 << b
    return x

def solve_230_exact(sg_dict):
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
        W_big = we.WallResolution(sg, n_max=7)
        hz = fos.fast_twisted_integral_cohomology(W_big, max_deg=6)
        H_big, sq1_big = W_big.mod2_cohomology(max_deg=5)
        to_c_big = s228.make_coord_fn(W_big, H_big)
        print(f"[SG {sg.no}] hz+H2 ({time.time()-t0:.1f}s) H1={hz[1]} H5={hz[5]} H2={[H_big[k][0] for k in range(6)]}", flush=True)

        w1v = 0
        for bi in range(len(W_big.basis[1])):
            for (c, g), val in W_big.d[1][bi].items():
                if (val & 1) and sg.det[g[0]] == -1: w1v ^= 1 << bi
        w1_c = to_c_big(w1v, 1)

        # Restrict to Th (206, 5s!), O (214, 65s!), and Td (220, 152s!) — order fastest first!
        subs = dict(s228.find_index2_subgroups_of_oh(sg))
        order = [("Th", subs["Th"]), ("O", subs["O"]), ("Td", subs["Td"])]

        res_data = [] # per subgroup: (sname, H_s2, res_mats, cup_fn, sq2_3_fn)
        def check_joint_rank(deg):
            rows = []
            for (_, H_s2, rmats, _, _) in res_data:
                mc = rmats[deg]
                for bit in range(H_s2[deg][0]):
                    row = 0
                    for ci, cv in enumerate(mc):
                        if (cv >> bit) & 1: row ^= 1 << ci
                    rows.append(row)
            return len(ca.f2_rref(rows))

        for sname, qlist in order:
            sub24 = sg.subgroup(qlist)
            syl2 = sub24.sylow2_subgroups()
            sub_s2 = sub24.subgroup(syl2)
            inc = [qlist[q] for q in syl2]
            W_s2 = we.WallResolution(sub_s2, n_max=7)
            W_s2.verify_d2_zero()
            H_s2, sq1_s2 = W_s2.mod2_cohomology(max_deg=5)
            to_c_s2 = s228.make_coord_fn(W_s2, H_s2)
            phi_s2 = scs.build_res_chain_map(W_s2, W_big, inc, n_max=5)
            rmats = {}
            for k in range(6):
                cols = []
                for rep in H_big[k][1]:
                    vs = 0
                    for bi_s in range(len(W_s2.basis[k])):
                        s = 0
                        for bbi in phi_s2[k][bi_s]:
                            if (rep >> bbi) & 1: s ^= 1
                        if s: vs ^= 1 << bi_s
                    cols.append(to_c_s2(vs, k))
                rmats[k] = cols
            # Cross-check Sq^1 commutes with res*!
            for k in range(5):
                for i in range(H_big[k][0]):
                    assert s228.mat_vec_f2(rmats[k + 1], sq1_big[k][i]) == s228.mat_vec_f2(sq1_s2[k], rmats[k][i])
            red_s2 = ca.build_diagonals(W_s2, n_max=5, j_max=1)
            print(f"  [SG {sg.no}] {sname} Syl2(|Q|={sub_s2.nQ}) Delta_0+1 done ({time.time()-t0:.1f}s)", flush=True)
            def make_ops(W_s, H_s, red_s, tc_s):
                def exp_s(k, vec):
                    rep = 0; x = vec
                    while x: lsb = x & -x; rep ^= H_s[k][1][lsb.bit_length() - 1]; x ^= lsb
                    return rep
                def cup_s(v1, k1, v2, k2):
                    r1, r2 = exp_s(k1, v1), exp_s(k2, v2)
                    kt = k1 + k2; v = 0; r0 = red_s[0][kt]
                    for bi in range(len(W_s.basis[kt])):
                        s = 0
                        for (dl, bl, br) in r0[bi]:
                            if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1): s ^= 1
                        if s: v ^= 1 << bi
                    return tc_s(v, kt)
                def sq2_3_s(v3):
                    r3 = exp_s(3, v3); v = 0; r1 = red_s[1][5]
                    for bi in range(len(W_s.basis[5])):
                        s = 0
                        for (dl, bl, br) in r1[bi]:
                            if dl == 3 and ((r3 >> bl) & 1) and ((r3 >> br) & 1): s ^= 1
                        if s: v ^= 1 << bi
                    return tc_s(v, 5)
                return cup_s, sq2_3_s
            cup_s, sq2_3_s = make_ops(W_s2, H_s2, red_s2, to_c_s2)
            res_data.append((sname, H_s2, rmats, cup_s, sq2_3_s))
            ranks = [check_joint_rank(k) for k in range(6)]
            print(f"  [SG {sg.no}] joint ranks = {ranks} vs { [H_big[k][0] for k in range(6)] }", flush=True)
            if all(ranks[k] == H_big[k][0] for k in range(1, 6)):
                break

        for k in range(1, 6):
            assert check_joint_rank(k) == H_big[k][0], f"Joint res* NOT injective at deg {k}!"

        # Pull back mw1[k], sq2[2], sq2[3]!
        mw1_big = {}
        for k in range(5):
            cols = []
            for i in range(H_big[k][0]):
                eqs = []
                for (_, H_s2, rmats, cup_s, _) in res_data:
                    wc = s228.mat_vec_f2(rmats[1], w1_c)
                    rhs = cup_s(wc, 1, rmats[k][i], k)
                    eqs.append((rmats[k + 1], rhs, H_s2[k + 1][0]))
                cols.append(solve_linear_mod2(eqs, H_big[k + 1][0], f"mw1[{k}][{i}]"))
            mw1_big[k] = cols

        sq2_big = {0: [0] * H_big[0][0], 1: [0] * H_big[1][0]}
        sq2_2 = []
        for i in range(H_big[2][0]):
            eqs = []
            for (_, H_s2, rmats, cup_s, _) in res_data:
                rhs = cup_s(rmats[2][i], 2, rmats[2][i], 2)
                eqs.append((rmats[4], rhs, H_s2[4][0]))
            sq2_2.append(solve_linear_mod2(eqs, H_big[4][0], f"sq2_2[{i}]"))
        sq2_big[2] = sq2_2

        sq2_3 = []
        for i in range(H_big[3][0]):
            eqs = []
            for (_, H_s2, rmats, _, sq2_3_s) in res_data:
                rhs = sq2_3_s(rmats[3][i])
                eqs.append((rmats[5], rhs, H_s2[5][0]))
            sq2_3.append(solve_linear_mod2(eqs, H_big[5][0], f"sq2_3[{i}]"))
        sq2_big[3] = sq2_3

        # Build M_{<=6} and verify ALL twisted Adem relations!
        m_degs, m_off = [], {}
        for k in range(6):
            m_off[k] = len(m_degs); m_degs.extend([k + 1] * H_big[k][0])
        m_sq1 = [0] * len(m_degs); m_sq2 = [0] * len(m_degs)
        for k in range(5):
            for i in range(H_big[k][0]):
                m_sq1[m_off[k] + i] = (sq1_big[k][i] ^ mw1_big[k][i]) << m_off[k + 1]
        for k in range(4):
            for i in range(H_big[k][0]):
                m_sq2[m_off[k] + i] = (sq2_big[k][i] ^ s228.mat_vec_f2(mw1_big[k + 1], sq1_big[k][i])) << m_off[k + 2]
        for idx in range(len(m_degs)):
            if m_degs[idx] <= 4: assert s228.mat_vec_f2(m_sq1, m_sq1[idx]) == 0
            if m_degs[idx] <= 2: assert s228.mat_vec_f2(m_sq2, m_sq2[idx]) == s228.mat_vec_f2(m_sq1, s228.mat_vec_f2(m_sq2, m_sq1[idx]))

        tsq1_2 = [m_sq1[m_off[2] + i] >> m_off[3] for i in range(H_big[2][0])]
        tsq2_1 = [m_sq2[m_off[1] + i] >> m_off[3] for i in range(H_big[1][0])]
        tsq2_2 = [m_sq2[m_off[2] + i] >> m_off[4] for i in range(H_big[2][0])]
        tsq2_3 = [m_sq2[m_off[3] + i] >> m_off[5] for i in range(H_big[3][0])]

        ch_free, ch_tor = hz[1]
        ch_tor_d2 = (s228.mat_vec_f2(tsq2_1, w1_c) != 0) if ch_tor else False
        ch_tor_surv = (len(ch_tor) == 1) and (not ch_tor_d2)
        kc_basis = ca.f2_kernel(tsq2_2, H_big[2][0])
        dim_kc = len(kc_basis)

        def exp_b(k, vec):
            rep = 0; x = vec
            while x: lsb = x & -x; rep ^= H_big[k][1][lsb.bit_length() - 1]; x ^= lsb
            return rep
        Z4_l = s142.twisted_zmat(W_big, 4)
        Z5_l = s142.twisted_zmat(W_big, 5)
        Z6_l = s142.twisted_zmat(W_big, 6)
        n5, n6 = len(W_big.basis[5]), len(W_big.basis[6])
        def half_cobdy(Zm, rep):
            out = []
            for row in Zm:
                s = 0; x = rep
                while x: lsb = x & -x; s += row[lsb.bit_length() - 1]; x ^= lsb
                assert s % 2 == 0
                out.append(s // 2)
            return out
        beta_cols = []
        for v in tsq2_2:
            if v:
                col = half_cobdy(Z4_l, exp_b(4, v))
                assert all(sum(Z5_l[r][c] * col[c] for c in range(n5)) == 0 for r in range(n6))
                beta_cols.append(col)
        tor_h5, tor_fb, aug_fb_l = s142.exact_presentation_of_fb(Z4_l, Z5_l, beta_cols)

        d3_cols = [half_cobdy(Z5_l, exp_b(5, tsq2_3[i])) for i in range(H_big[3][0])]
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
            if tmp: e_cf_basis.append(v); piv_tmp[tmp.bit_length() - 1] = tmp
        dim_cf = len(e_cf_basis)

        m_fb = len(aug_fb_l[0]) if n5 else 0
        T_cols_raw, rhs_list = [], []
        for c_vec in e_cf_basis:
            rep5 = exp_b(5, s228.mat_vec_f2(tsq2_3, c_vec))
            T_cols_raw.append([(rep5 >> r) & 1 for r in range(n5)])
            rhs_list.append(half_cobdy(Z5_l, rep5))

        M_cf_raw = [aug_fb_l[r] + [-T_cols_raw[j][r] for j in range(dim_cf)] for r in range(n5)]
        for j in range(dim_cf):
            M_cf_raw.append([0] * m_fb + [2 if jj == j else 0 for jj in range(dim_cf)])
        _, tor_cf = fos.sparse_snf_invariants(M_cf_raw) if (n5 + dim_cf) > 0 else (0, [])
        ord_fb = 1
        for d in tor_fb: ord_fb *= d
        ord_cf = 1
        for d in tor_cf: ord_cf *= d
        assert ord_cf == ord_fb * (1 << dim_cf)

        assert dim_kc == 0, f"Unexpected KC={dim_kc} in SG 230"
        tor_kc_h0, rk_s1, dim_K = tor_cf, 0, 0
        n2_fb = len(s142.two_primary_factors(tor_fb))
        n2_cf = len(s142.two_primary_factors(tor_cf))
        rk_d = n2_fb + dim_cf - n2_cf
        dim_QB = n2_fb - rk_d
        dt = time.time() - t0
        return {
            "no": sg.no, "hm": sg.hm, "pg": sg.pg, "time_s": round(dt, 3),
            "method": "Wall_Gamma_SparseSNF_MCFraw + Index2_Subgroup_Pullback",
            "ch_free": ch_free, "ch_tor_d2_killed": ch_tor_d2, "ch_tor_surv": ch_tor_surv,
            "dim_kc": dim_kc, "dim_cf": dim_cf,
            "tor_h5": tor_h5,
            "tor_fb": tor_fb, "fb_2": s142.two_primary_factors(tor_fb), "fb_odd": s142.odd_primary_factors(tor_fb),
            "tor_cf": tor_cf, "cf_2": s142.two_primary_factors(tor_cf),
            "tor_kc_h0": tor_kc_h0, "kc_2_h0": s142.two_primary_factors(tor_kc_h0),
            "rk_d3": rk_d3, "rk_d": rk_d, "rk_s1": rk_s1,
            "dim_K": dim_K, "dim_QB": dim_QB,
            "hidden_kc_possible": False, "hidden_ch_possible": ch_tor_surv,
            "ext_s5": None, "h0_s5": None,
            "h2_dims": [H_big[k][0] for k in range(6)],
            "w1_nonzero": w1_c != 0,
        }
    finally:
        s142.exact_elem_divisors_from_snf = orig_snf

def main():
    sg230 = sgh.build_all_230()
    out_path = sys.argv[1]
    no = int(sys.argv[2])
    r = solve_230_exact(sg230[str(no)])
    print(f"SG {no:3d} {r['hm']:12s} {r['pg']:3s} [{r['time_s']:5.2f}s] Z^{r['ch_free']} KC={r['dim_kc']} CF={r['dim_cf']} B2={r['fb_2']} B3={r['fb_odd']} -> F_KC(h=0)={r['kc_2_h0']}", flush=True)
    with open(out_path, "w") as f:
        json.dump({str(no): r}, f, indent=2)

if __name__ == "__main__":
    main()
