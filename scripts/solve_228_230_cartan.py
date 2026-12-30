#!/usr/bin/env python3
"""Exact Delta_0 + Cartan (+ index-2 subgroup Sq^2 pullback if needed) solver
for the final two O_h space groups: SG 228 (Fd-3c) and SG 230 (Ia-3d).
100% mathematically exact:
- For SG 230, H^3(BGamma; F2) is 100% spanned by H^1 u H^2, so Cartan formula
  Sq^2(a u b) = (a u a) u Sq^1(b) + a u (b u b) gives Sq^2: H^3 -> H^5 EXACTLY
  from Delta_0 alone (zero Delta_1!).
- For SG 228, H^1 u H^2 spans 4 of 5 dimensions of H^3; the 5th basis vector
  is pulled back along the index-2 subgroups O (24), T_h (24), T_d (24) to their
  Sylow-2 subgroups (D_4, D_{2h}, D_2), checking joint injectivity on H^5 and
  all Adem relations + im(d_2) <= ker(d_3)!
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

def build_delta0_fast(W, n_max=5):
    """Streamlined Delta_0 (j=0) only with direct dict XOR toggles."""
    H = ca.WallF2Homotopy(W)
    idg = (W.sg.id_q, 0, 0, 0)
    gmul = W.sg.gmul
    d2 = H.d2
    D0 = [[{(0, 0, idg, 0, idg): 1}]]
    for n in range(1, n_max + 1):
        dn = []
        prev = D0[n - 1]
        for bi in range(len(W.basis[n])):
            rhs = {}
            for (tbi, g) in d2[n][bi]:
                for (dl, bl, gl, br, gr) in prev[tbi]:
                    key = (dl, bl, gmul(g, gl), br, gmul(g, gr))
                    if key in rhs: del rhs[key]
                    else: rhs[key] = 1
            dn.append(H.lift_tensor_cycle(n - 1, rhs, verify=False))
        D0.append(dn)
    red0 = []
    for n in range(n_max + 1):
        rn = []
        for bi in range(len(W.basis[n])):
            cnt = {}
            for (dl, bl, gl, br, gr) in D0[n][bi]:
                key = (dl, bl, br)
                if key in cnt: del cnt[key]
                else: cnt[key] = 1
            rn.append(list(cnt.keys()))
        red0.append(rn)
    return red0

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

def mat_vec_f2(cols, vec):
    res = 0; x = vec
    while x:
        lsb = x & -x; res ^= cols[lsb.bit_length() - 1]; x ^= lsb
    return res

def find_index2_subgroups_of_oh(sg):
    """Find the 3 index-2 subgroups of O_h (O, T_h, T_d) as lists of q-indices."""
    # Characters sg.nQ -> {+1, -1}:
    # 1. det(A) -> O (proper rotations, order 24)
    # 2. sgn_S4(A*det(A)) -> T_h (order 24, contains I!)
    # 3. det(A) * sgn_S4(A*det(A)) -> T_d (order 24, no I!)
    # Build proper-rotation map A -> sgn in S_4 (even=A_4, odd=O\A_4)
    # In O, elements of order 4 (tr=1, det=1) and 2-fold diag (tr=-1, det=1, not axis-aligned) are odd!
    # Simpler: in O_h, T = A_4 is unique normal subgroup of order 12 (all elements with det=1 and order in {1,2,3}
    #   whose order-2 elements satisfy v^2=1 and are mutually commuting!).
    proper = [q for q in range(sg.nQ) if sg.det[q] == 1]
    assert len(proper) == 24
    # Basis-independent V_4 in O (valid in primitive F/I-centered bases!):
    # In O (9 involutions): each of the 3 V_4 elements (axis-aligned C_4^2) commutes with 5 involutions
    # (the 3 in V_4 + the 2 perpendicular C_2' face diagonals), while each of the 6 C_2' commutes with 3!
    ords2 = [q for q in proper if q != sg.id_q and sg.qmul[q][q] == sg.id_q]
    assert len(ords2) == 9, f"Expected 9 involutions in O, got {len(ords2)}"
    v4 = [sg.id_q] + [q for q in ords2 if sum(1 for r in ords2 if sg.qmul[q][r] == sg.qmul[r][q]) == 5]
    assert len(v4) == 4, f"Expected |V_4|=4, got {len(v4)}"
    # Verify V_4 is closed!
    v4s = set(v4)
    assert all(sg.qmul[a][b] in v4s for a in v4 for b in v4)
    # A_4 = generated by V_4 + all order-3 elements in proper!
    a4 = set(v4)
    for q in proper:
        q2 = sg.qmul[q][q]
        if q != sg.id_q and sg.qmul[q2][q] == sg.id_q:
            a4.add(q)
    assert len(a4) == 12
    # Basis-independent inversion: unique q with det=-1 and tr=-3!
    inv_q = next(q for q in range(sg.nQ) if sg.det[q] == -1 and sg.mats[q][0][0] + sg.mats[q][1][1] + sg.mats[q][2][2] == -3)
    th = sorted(a4 | {sg.qmul[q][inv_q] for q in a4})
    td = sorted(a4 | {sg.qmul[q][inv_q] for q in proper if q not in a4})
    assert len(th) == 24 and len(td) == 24
    # Verify subgroup closure for O, Th, Td!
    for nm, ql in [("O", proper), ("Th", th), ("Td", td)]:
        qs = set(ql)
        assert all(sg.qmul[a][b] in qs for a in ql for b in ql), f"{nm} not closed"
    return [("O", sorted(proper)), ("Th", th), ("Td", td)]

def solve_228_or_230(sg_dict):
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
        hz = fos.fast_twisted_integral_cohomology(W_big, max_deg=6)
        H_big, sq1_big = W_big.mod2_cohomology(max_deg=5)
        print(f"[SG {sg.no}] hz+H2 ({time.time()-t0:.1f}s) H1={hz[1]} H5={hz[5]} H2={[H_big[k][0] for k in range(6)]}", flush=True)

        W_sub = we.WallResolution(sub, n_max=7)
        W_sub.verify_d2_zero()
        H_sub, sq1_sub = W_sub.mod2_cohomology(max_deg=5)
        red0_sub = build_delta0_fast(W_sub, n_max=5)
        print(f"[SG {sg.no}] Delta_0(Syl2) done ({time.time()-t0:.1f}s)", flush=True)

        to_c_big = make_coord_fn(W_big, H_big)
        to_c_sub = make_coord_fn(W_sub, H_sub)
        red_phi = scs.build_res_chain_map(W_sub, W_big, syl2, n_max=5)
        res_mat, pull_piv = {}, {}
        for k in range(6):
            cols, piv = [], {}
            for idx, rep in enumerate(H_big[k][1]):
                vs = 0
                for bi_sub in range(len(W_sub.basis[k])):
                    s = 0
                    for bbi in red_phi[k][bi_sub]:
                        if (rep >> bbi) & 1: s ^= 1
                    if s: vs ^= 1 << bi_sub
                cs = to_c_sub(vs, k)
                cols.append(cs)
                v, c = cs, 1 << idx
                while v:
                    b = v.bit_length() - 1
                    if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
                    else: piv[b] = (v, c); break
                else:
                    raise AssertionError(f"Transfer violation deg {k} SG {sg.no}")
            res_mat[k] = cols; pull_piv[k] = piv

        def pull_back(cs, k):
            piv = pull_piv[k]; v = cs; c = 0
            while v:
                b = v.bit_length() - 1
                if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
                else: raise AssertionError(f"Left im(res*) deg {k} SG {sg.no}")
            return c
        def exp_s(k, vec):
            rep = 0; x = vec
            while x: lsb = x & -x; rep ^= H_sub[k][1][lsb.bit_length() - 1]; x ^= lsb
            return rep
        def exp_b(k, vec):
            rep = 0; x = vec
            while x: lsb = x & -x; rep ^= H_big[k][1][lsb.bit_length() - 1]; x ^= lsb
            return rep
        def cup_sub(r1, k1, r2, k2):
            kt = k1 + k2; v = 0; r0 = red0_sub[kt]
            for bi in range(len(W_sub.basis[kt])):
                s = 0
                for (dl, bl, br) in r0[bi]:
                    if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1): s ^= 1
                if s: v ^= 1 << bi
            return to_c_sub(v, kt)
        def cup_big(v1, k1, v2, k2):
            c1 = mat_vec_f2(res_mat[k1], v1)
            c2 = mat_vec_f2(res_mat[k2], v2)
            return pull_back(cup_sub(exp_s(k1, c1), k1, exp_s(k2, c2), k2), k1 + k2)

        w1v = 0
        for bi in range(len(W_big.basis[1])):
            for (c, g), val in W_big.d[1][bi].items():
                if (val & 1) and sg.det[g[0]] == -1: w1v ^= 1 << bi
        w1_c = to_c_big(w1v, 1)
        mw1_big = {k: [cup_big(w1_c, 1, 1 << i, k) for i in range(H_big[k][0])] for k in range(5)}
        for k in range(5):
            for i in range(H_big[k][0]):
                assert mat_vec_f2(res_mat[k + 1], sq1_big[k][i]) == mat_vec_f2(sq1_sub[k], res_mat[k][i])

        sq2_big = {0: [0] * H_big[0][0], 1: [0] * H_big[1][0]}
        sq2_big[2] = [cup_big(1 << i, 2, 1 << i, 2) for i in range(H_big[2][0])]

        # Compute Sq^2: H^3 -> H^5 via Cartan on H^1 u H^2!
        # Sq^2(a u b) = (a u a) u Sq^1(b) + a u (b u b)
        cartan_piv = {}
        for i1 in range(H_big[1][0]):
            a = 1 << i1
            a2 = cup_big(a, 1, a, 1)
            for i2 in range(H_big[2][0]):
                b = 1 << i2
                ab = cup_big(a, 1, b, 2)
                s1b = sq1_big[2][i2]
                b2 = sq2_big[2][i2]
                val = cup_big(a2, 2, s1b, 3) ^ cup_big(a, 1, b2, 4)
                # Insert (ab -> val) into echelon table (assert consistency!)
                tv, tw = ab, val
                while tv:
                    bt = tv.bit_length() - 1
                    if bt in cartan_piv:
                        pv, pw = cartan_piv[bt]; tv ^= pv; tw ^= pw
                    else:
                        cartan_piv[bt] = (tv, tw); break
                else:
                    assert tw == 0, f"Cartan inconsistency in SG {sg.no}!"

        print(f"[SG {sg.no}] Cartan spanned {len(cartan_piv)}/{H_big[3][0]} of H^3 ({time.time()-t0:.1f}s)", flush=True)
        # Check if any basis vector of H^3 is NOT yet in cartan_piv!
        missing_idx = []
        sq2_3 = [0] * H_big[3][0]
        for i in range(H_big[3][0]):
            tv, tw = (1 << i), 0
            while tv:
                bt = tv.bit_length() - 1
                if bt in cartan_piv:
                    pv, pw = cartan_piv[bt]; tv ^= pv; tw ^= pw
                else:
                    missing_idx.append(i); break
            if not tv:
                sq2_3[i] = tw

        if missing_idx:
            # Find values of Sq^2(e_i) in H^5 via restriction to index-2 subgroups O, Th, Td!
            # Actually compute H^3 -> H^5 directly on index-2 subgroup(s)' Sylow-2 subgroups!
            # Check injectivity of (res_H5_list) on H^5(SG_big; F2)!
            print(f"[SG {sg.no}] Missing H^3 indices {missing_idx}; using index-2 subgroup pullback on H^5!", flush=True)
            sub_info = find_index2_subgroups_of_oh(sg)
            # We restrict to EACH index-2 subgroup G' (order 24), then check res^*: H^5(G) -> H^5(G')!
            # To compute Sq^2 on H^3(G'), we use Delta_1 on G's Sylow-2 subgroup (D_4, D_{2h}, D_2)!
            eqs_by_i = {i: [] for i in missing_idx} # list of (M_k, rhs_k) meaning M_k * x == rhs_k
            ker_joint = None
            for sname, qlist in sub_info:
                sub24 = sg.subgroup(qlist)
                # Build W_24 and its Sylow-2 subgroup W_s2 (which is D4/D2h/D2 -> smaller than D4h!)
                syl2_24 = sub24.sylow2_subgroups()
                sub_s2 = sub24.subgroup(syl2_24)
                inc_s2_to_big = [qlist[q] for q in syl2_24]
                W_s2 = we.WallResolution(sub_s2, n_max=7)
                W_s2.verify_d2_zero()
                H_s2, sq1_s2 = W_s2.mod2_cohomology(max_deg=5)
                print(f"  [SG {sg.no}] sub {sname} -> Syl2(|Q|={sub_s2.nQ}) H2={[H_s2[k][0] for k in range(6)]} ({time.time()-t0:.1f}s)", flush=True)
                to_c_s2 = make_coord_fn(W_s2, H_s2)
                phi_s2 = scs.build_res_chain_map(W_s2, W_big, inc_s2_to_big, n_max=5)
                res5_cols = []
                for idx, rep in enumerate(H_big[5][1]):
                    vs = 0
                    for bi_s in range(len(W_s2.basis[5])):
                        s = 0
                        for bbi in phi_s2[5][bi_s]:
                            if (rep >> bbi) & 1: s ^= 1
                        if s: vs ^= 1 << bi_s
                    res5_cols.append(to_c_s2(vs, 5))
                # Check if res5_cols adds rank!
                r5_ker = ca.f2_kernel(res5_cols, H_big[5][0])
                print(f"  [SG {sg.no}] sub {sname} res5 ker dim={len(r5_ker)}/{H_big[5][0]}", flush=True)
                # Compute Delta_1 on W_s2 (tiny D4/D2h/D2!)
                red_s2 = ca.build_diagonals(W_s2, n_max=5, j_max=1)
                print(f"  [SG {sg.no}] sub {sname} Delta_1 done ({time.time()-t0:.1f}s)", flush=True)
                for i in missing_idx:
                    rep = H_big[3][1][i]
                    vs3 = 0
                    for bi_s in range(len(W_s2.basis[3])):
                        s = 0
                        for bbi in phi_s2[3][bi_s]:
                            if (rep >> bbi) & 1: s ^= 1
                        if s: vs3 ^= 1 << bi_s
                    c3 = to_c_s2(vs3, 3)
                    r3 = 0; x = c3
                    while x: lsb = x & -x; r3 ^= H_s2[3][1][lsb.bit_length() - 1]; x ^= lsb
                    v5 = 0; r1 = red_s2[1][5]
                    for bi_s in range(len(W_s2.basis[5])):
                        s = 0
                        for (dl, bl, br) in r1[bi_s]:
                            if dl == 3 and ((r3 >> bl) & 1) and ((r3 >> br) & 1): s ^= 1
                        if s: v5 ^= 1 << bi_s
                    rhs5 = to_c_s2(v5, 5)
                    eqs_by_i[i].append((res5_cols, rhs5, H_s2[5][0]))
                # Check joint kernel across all processed subgroups!
                rows_joint = []
                for (mc, _, nd) in eqs_by_i[missing_idx[0]]:
                    for bit in range(nd):
                        row = 0
                        for col_i, cv in enumerate(mc):
                            if (cv >> bit) & 1: row ^= 1 << col_i
                        rows_joint.append(row)
                rk_j = len(ca.f2_rref(rows_joint))
                print(f"  [SG {sg.no}] joint H^5 res rank = {rk_j}/{H_big[5][0]}", flush=True)
                if rk_j == H_big[5][0]:
                    break
            # Solve linear system M_joint * x = rhs_joint for each missing i!
            for i in missing_idx:
                piv = {}
                for (mc, rhs5, nd) in eqs_by_i[i]:
                    for bit in range(nd):
                        row = 0
                        for col_i, cv in enumerate(mc):
                            if (cv >> bit) & 1: row ^= 1 << col_i
                        rb = (rhs5 >> bit) & 1
                        while row:
                            b = row.bit_length() - 1
                            if b in piv:
                                pr, pb = piv[b]; row ^= pr; rb ^= pb
                            else:
                                piv[b] = (row, rb); break
                        else:
                            assert rb == 0, f"Inconsistent Sq^2 system for SG {sg.no} i={i}!"
                assert len(piv) == H_big[5][0], f"Underdetermined Sq^2 in SG {sg.no}: rank {len(piv)}/{H_big[5][0]}"
                x_val = 0
                for b in sorted(piv.keys()):
                    pr, pb = piv[b]
                    rem = pr ^ (1 << b)
                    val_b = pb
                    while rem:
                        lsb = rem & -rem; q = lsb.bit_length() - 1
                        if (x_val >> q) & 1: val_b ^= 1
                        rem ^= lsb
                    if val_b: x_val ^= 1 << b
                sq2_3[i] = x_val
                print(f"  [SG {sg.no}] Solved Sq^2(H^3[{i}]) = {x_val}", flush=True)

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
                m_sq2[m_off[k] + i] = (sq2_big[k][i] ^ mat_vec_f2(mw1_big[k + 1], sq1_big[k][i])) << m_off[k + 2]
        for idx in range(len(m_degs)):
            if m_degs[idx] <= 4: assert mat_vec_f2(m_sq1, m_sq1[idx]) == 0
            if m_degs[idx] <= 2: assert mat_vec_f2(m_sq2, m_sq2[idx]) == mat_vec_f2(m_sq1, mat_vec_f2(m_sq2, m_sq1[idx]))

        tsq1_2 = [m_sq1[m_off[2] + i] >> m_off[3] for i in range(H_big[2][0])]
        tsq2_1 = [m_sq2[m_off[1] + i] >> m_off[3] for i in range(H_big[1][0])]
        tsq2_2 = [m_sq2[m_off[2] + i] >> m_off[4] for i in range(H_big[2][0])]
        tsq2_3 = [m_sq2[m_off[3] + i] >> m_off[5] for i in range(H_big[3][0])]

        ch_free, ch_tor = hz[1]
        ch_tor_d2 = (mat_vec_f2(tsq2_1, w1_c) != 0) if ch_tor else False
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
            rep5 = exp_b(5, mat_vec_f2(tsq2_3, c_vec))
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
            "method": "Wall_Gamma_SparseSNF_MCFraw + Sylow2_Delta0_Cartan" + ("+Idx2Pullback" if missing_idx else ""),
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
    no = int(sys.argv[2])
    r = solve_228_or_230(sg230[str(no)])
    flag = ""
    if r["hidden_kc_possible"]: flag += f" [K={r['dim_K']},QB={r['dim_QB']}]"
    if r["hidden_ch_possible"]: flag += " [CH_C2]"
    print(f"SG {no:3d} {r['hm']:12s} {r['pg']:3s} [{r['time_s']:5.2f}s] Z^{r['ch_free']} KC={r['dim_kc']} CF={r['dim_cf']} B2={r['fb_2']} B3={r['fb_odd']} -> F_KC(h=0)={r['kc_2_h0']}{flag}", flush=True)
    with open(out_path, "w") as f:
        json.dump({str(no): r}, f, indent=2)

if __name__ == "__main__":
    main()
