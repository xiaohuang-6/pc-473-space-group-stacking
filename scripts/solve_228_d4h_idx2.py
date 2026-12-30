#!/usr/bin/env python3
"""Exact D4h index-2 subgroup pullback solver for SG 228 (Fd-3c) — 230th & final SG!
Enumerates all 7 index-2 subgroups of D_{4h} (Sylow-2 of O_h, each |Q|=8),
picks a minimal subset whose joint restriction res^* is injective on ALL degrees k=1..5
(zero Delta_0/Delta_1 on D_{4h}!), pulls back cup(w1,.), Sq^2: H^2->H^4, Sq^2: H^3->H^5,
verifies ALL twisted Adem relations + im(d_2) <= ker(d_3), and solves exact SNF!
"""
import os as _os, sys as _sys
if (not __debug__) or _os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    _sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    _sys.exit(2)
import json, sys, time
from itertools import product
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
import solve_230_idx2 as s230

def homs_to_f2(G):
    gen_set = {G.id_q}
    gens_idx = []
    for q in range(G.nQ):
        if q not in gen_set:
            gens_idx.append(q)
            while True:
                sz = len(gen_set)
                for a in list(gen_set):
                    for b in gens_idx:
                        gen_set.add(G.qmul[a][b])
                        gen_set.add(G.qmul[b][a])
                if len(gen_set) == sz:
                    break
    out = []
    for bits in product((0, 1), repeat=len(gens_idx)):
        vals = {G.id_q: 0}
        for g, b in zip(gens_idx, bits):
            vals[g] = b
        ok, changed = True, True
        while changed and ok:
            changed = False
            for a in list(vals):
                for b in list(vals):
                    c = G.qmul[a][b]
                    v = vals[a] ^ vals[b]
                    if c in vals:
                        if vals[c] != v:
                            ok = False
                            break
                    else:
                        vals[c] = v
                        changed = True
                if not ok:
                    break
        if ok and len(vals) == G.nQ and any(vals.values()):
            ker = sorted(q for q, v in vals.items() if v == 0)
            if ker not in out:
                out.append(ker)
    return out

def solve_228_exact(sg_dict):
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
                if (val & 1) and sg.det[g[0]] == -1:
                    w1v ^= 1 << bi
        w1_c = to_c_big(w1v, 1)

        syl2 = sg.sylow2_subgroups()
        d4h = sg.subgroup(syl2)
        homs = homs_to_f2(d4h)
        assert len(homs) == 7

        # Precompute res_mats for all 7 subgroups (fast: ~10s total!) to pick minimal subset
        # preferring smaller sum(H2_dims) and avoiding slow D2d/Th where possible!
        cands = []
        for idx, ker in enumerate(homs):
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
            # Prefer smallest H8[5] and fastest known (sub 2=D4 took 6s, sub 3/4/5/6 small)
            # Heuristic: penalize sub 0 (Td, 200s) and sub 1 (Th, 145s) slightly
            cost = sum(H8[k][0] for k in range(6)) + (50 if idx in (0, 1) else 0)
            cands.append((cost, idx, W8, H8, rmats))
        cands.sort(key=lambda x: x[0])
        print(f"[SG {sg.no}] 7 D4h-idx2 rmats ready ({time.time()-t0:.1f}s); order={[(x[1], [x[3][k][0] for k in range(6)]) for x in cands]}", flush=True)

        # Greedily select subgroups that strictly increase sum of joint ranks across deg 1..5!
        selected = []
        def joint_ranks(sel):
            rks = [0]
            for k in range(1, 6):
                rows = []
                for (_, H8, rmats) in sel:
                    mc = rmats[k]
                    for bit in range(H8[k][0]):
                        row = 0
                        for ci, cv in enumerate(mc):
                            if (cv >> bit) & 1: row ^= 1 << ci
                        rows.append(row)
                rks.append(len(ca.f2_rref(rows)))
            return rks

        cur_rks = [0, 0, 0, 0, 0, 0]
        target = [0] + [H_big[k][0] for k in range(1, 6)]
        for (cost, idx, W8, H8, rmats) in cands:
            if cur_rks == target:
                break
            trial_rks = joint_ranks([(w, h, rm) for (_, _, w, h, rm) in selected] + [(W8, H8, rmats)])
            if sum(trial_rks) > sum(cur_rks):
                selected.append((cost, idx, W8, H8, rmats))
                cur_rks = trial_rks
                print(f"  [SG {sg.no}] picked sub {idx} -> joint ranks {cur_rks} vs {target}", flush=True)
        assert cur_rks == target, f"Joint ranks {cur_rks} != {target}"

        res_data = []
        for (cost, idx, W8, H8, rmats) in selected:
            red8 = ca.build_diagonals(W8, n_max=5, j_max=1)
            tc8 = s228.make_coord_fn(W8, H8)
            print(f"  [SG {sg.no}] sub {idx} Delta_0+1 done ({time.time()-t0:.1f}s)", flush=True)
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
            cup_s, sq2_3_s = make_ops(W8, H8, red8, tc8)
            res_data.append((idx, H8, rmats, cup_s, sq2_3_s))

        mw1_big = {}
        for k in range(5):
            cols = []
            for i in range(H_big[k][0]):
                eqs = []
                for (_, H8, rmats, cup_s, _) in res_data:
                    wc = s228.mat_vec_f2(rmats[1], w1_c)
                    rhs = cup_s(wc, 1, rmats[k][i], k)
                    eqs.append((rmats[k + 1], rhs, H8[k + 1][0]))
                cols.append(s230.solve_linear_mod2(eqs, H_big[k + 1][0], f"mw1[{k}][{i}]"))
            mw1_big[k] = cols

        sq2_big = {0: [0] * H_big[0][0], 1: [0] * H_big[1][0]}
        sq2_big[2] = [s230.solve_linear_mod2(
            [(rmats[4], cup_s(rmats[2][i], 2, rmats[2][i], 2), H8[4][0]) for (_, H8, rmats, cup_s, _) in res_data],
            H_big[4][0], f"sq2_2[{i}]") for i in range(H_big[2][0])]
        sq2_big[3] = [s230.solve_linear_mod2(
            [(rmats[5], sq2_3_s(rmats[3][i]), H8[5][0]) for (_, H8, rmats, _, sq2_3_s) in res_data],
            H_big[5][0], f"sq2_3[{i}]") for i in range(H_big[3][0])]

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

        if dim_kc == 0:
            tor_kc_h0, rk_s1, dim_K = tor_cf, 0, 0
        else:
            ys = foc.solve_over_z_peel_flint(Z5_l, rhs_list) if dim_cf > 0 else []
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
                v = s228.mat_vec_f2(tsq1_2, a_vec); c = 0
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
            "method": "Wall_Gamma_SparseSNF_MCFraw + D4h_Index2_Subgroup_Pullback",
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
            "w1_nonzero": w1_c != 0,
        }
    finally:
        s142.exact_elem_divisors_from_snf = orig_snf

def main():
    sg230 = sgh.build_all_230()
    out_path = sys.argv[1]
    r = solve_228_exact(sg230["228"])
    flag = ""
    if r["hidden_kc_possible"]: flag += f" [K={r['dim_K']},QB={r['dim_QB']}]"
    if r["hidden_ch_possible"]: flag += " [CH_C2]"
    print(f"SG 228 {r['hm']:12s} {r['pg']:3s} [{r['time_s']:5.2f}s] Z^{r['ch_free']} KC={r['dim_kc']} CF={r['dim_cf']} B2={r['fb_2']} B3={r['fb_odd']} -> F_KC(h=0)={r['kc_2_h0']}{flag}", flush=True)
    with open(out_path, "w") as f:
        json.dump({"228": r}, f, indent=2)

if __name__ == "__main__":
    main()
