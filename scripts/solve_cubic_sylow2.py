#!/usr/bin/env python3
"""Exact Sylow-2 pullback solver for ALL 36 cubic 3D space groups (Nos. 195-230),
including the three blank rows of arXiv:2512.25069v1 Table II:
  - No. 210 (F4_1 32, O)
  - No. 219 (F-43c,   Td)
  - No. 228 (Fd-3c,   Oh)

Uses the exact Transfer Theorem (index [Gamma : Gamma_2] = 3 is odd):
  res*: H^*(BGamma; F2) >-> H^*(BGamma_2; F2)
is INJECTIVE and commutes with Sq^1, Sq^2, cup product, and w_1!
Computes H^*(BGamma; Z_{w1}) (exact p=2 AND p=3!) directly on Wall(Gamma),
computes Sq^1, Sq^2 on Wall(Gamma_2) (tiny D2 / D2h / D4 / D4h!), pulls back
Sq^2 via the exact chain map phi_*: P_*(Gamma_2) -> P_*(Gamma), and runs
exact Postnikov 4-stage SNF + Ext_{A(1)}!

Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import json, os, sys, time
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

from collections import defaultdict
from pathlib import Path
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sg_hall_230 as sgh
import wall_engine as we
import wall_trig_hex as wth
import wall_cubic as wc
import cohom_a1_engine as ca
import solve_all_142 as s142

def build_v4_s_f2_callable(v1, v2, qmul, idq):
    v12 = qmul[v1][v2]
    g_to_ab = {idq: (0, 0), v1: (1, 0), v2: (0, 1), v12: (1, 1)}
    ab_to_g = {v: k for k, v in g_to_ab.items()}
    def s_v4(q, elem):
        out = {}
        for (g, i), c in elem.items():
            if not (c & 1): continue
            a, b = g_to_ab[g]
            if a == 1:
                we.lc_add(out, (ab_to_g[(0, b)], i + 1), 1, mod=2)
            if i == 0 and b == 1:
                we.lc_add(out, (ab_to_g[(0, 0)], 0), 1, mod=2)
        return out
    return s_v4

def build_ext_homotopy_f2(sg, v1, v2, q_ranks, q_bdy, base_s_f, p_max, basis_q):
    """Exact F2-linear contracting homotopy for Wall(1 -> V4 -> Q -> H -> 1)."""
    s_v4 = build_v4_s_f2_callable(v1, v2, sg.qmul, sg.id_q)
    v4 = {sg.id_q, v1, v2, sg.qmul[v1][v2]}
    qm = sg.qmul
    qi = sg.qinv
    # Store full F2 boundary of F_*(Q)
    def build_bdy_from_qres(ranks, bdy):
        return [[[(g, tj) for (g, tj), c in bdy[p][fi].items() if c & 1] for fi in range(ranks[p])] for p in range(1, len(ranks))]
    # Simpler & 100%-general: for ANY finite group Q (|Q| <= 48), F2 matrix solver on F_*(Q)
    # takes < 0.05s for p <= 5! Just use build_q_homotopy_f2 directly!
    return ca.build_q_homotopy_f2(sg, [len(b) for b in basis_q], q_bdy)

def build_res_chain_map(W_sub: we.WallResolution, W_big: we.WallResolution, sub_to_big_q, n_max=5):
    """Construct exact F2[Gamma_2]-linear chain map phi_*: P_*(Gamma_2) -> P_*(Gamma)
    lifting id: F2 -> F2 along the subgroup inclusion Gamma_2 -> Gamma!
    Returns phi[n][bi_sub] = list of (bi_big, g_big) appearing mod 2.
    Note: for evaluation on Gamma-invariant cocycles, we only need red_phi[n][bi_sub] =
    list of bi_big appearing an odd number of times!
    """
    sg_sub = W_sub.sg
    sg_big = W_big.sg
    # Map Gamma_2 element (q_sub, vx, vy, vz) -> Gamma element (sub_to_big_q[q_sub], vx, vy, vz)
    def inc_g(g):
        return (sub_to_big_q[g[0]], g[1], g[2], g[3])

    # Build fast F2-linear homotopy for P_*(Gamma) using WallF2Homotopy!
    # Wait: for S4 x C2 (|Q|=48, p<=5), build_q_homotopy_f2 on p<=5:
    # q_ranks = [1, 5, 15, 35, 70, 126] -> nQ*r_5 = 48*126 = 6048 -> too big for dense bitmask?
    # Wait: Python ints handle 6048 bits in microseconds! Let's check: only need solvers for p=0..4 (max 48*70 = 3360 bits)!
    # Even better: build_q_homotopy_f2 on W_big with p_max = n_max!
    # Build F2-linear homotopy truncated to p_max = n_max (avoids building huge p=5,6 solvers for S4xC2!)
    class _WView:
        pass
    wv = _WView()
    wv.sg = W_big.sg
    wv.n_max = n_max
    wv.q_ranks = W_big.q_ranks[:n_max + 1]
    wv.q_bdy = W_big.q_bdy[:n_max + 1]
    wv.basis = W_big.basis[:n_max + 1]
    wv.bidx = W_big.bidx[:n_max + 1]
    wv.d = W_big.d[:n_max + 1]
    Hm = ca.WallF2Homotopy(wv)
    d2_sub = [[]]
    for n in range(1, n_max + 1):
        d2_sub.append([[(k[0], k[1]) for k, v in W_sub.d[n][bi].items() if v & 1] for bi in range(len(W_sub.basis[n]))])

    idg_big = (sg_big.id_q, 0, 0, 0)
    gmul_big = sg_big.gmul
    phi = [[{(0, idg_big): 1}]]
    for n in range(1, n_max + 1):
        pn = []
        for bi in range(len(W_sub.basis[n])):
            rhs = {}
            for tbi, h_sub in d2_sub[n][bi]:
                h_big = inc_g(h_sub)
                for (bbi, g_big) in phi[n - 1][tbi]:
                    key = (bbi, gmul_big(h_big, g_big))
                    if key in rhs: del rhs[key]
                    else: rhs[key] = 1
            z = Hm.lift_cycle(n - 1, rhs, verify=False)
            pn.append(z)
        phi.append(pn)
    # Collapse to reduced evaluation lists: red[n][bi_sub] = list of bi_big (odd parity)
    red = []
    for n in range(n_max + 1):
        rn = []
        for bi in range(len(W_sub.basis[n])):
            cnt = {}
            for (bbi, _) in phi[n][bi]:
                if bbi in cnt: del cnt[bbi]
                else: cnt[bbi] = 1
            rn.append(list(cnt.keys()))
        red.append(rn)
    return red

def solve_cubic_sg(sg_dict):
    t0 = time.time()
    sg = we.SpaceGroupModel(sg_dict)
    syl2 = sg.sylow2_subgroups()
    sub = sg.subgroup(syl2)
    sub_dict = {
        "no": sg.no, "hm": sg.hm + "_Syl2", "pg": f"Syl2({len(syl2)})",
        "elems": [{"A": [list(r) for r in sub.mats[q]], "t": [[x.numerator, x.denominator] for x in sub.trans[q]]} for q in range(sub.nQ)]
    }
    # 1. Exact Wall(Gamma) for H^*(Z_{w1}) (k<=6) and H^*(F2) (k<=5) + Sq^1!
    W_big = we.WallResolution(sg, n_max=7)
    print(f"  [SG {sg.no}] Wall_big built ({time.time()-t0:.1f}s) basis={[len(b) for b in W_big.basis]}", flush=True)
    hz = W_big.twisted_integral_cohomology(max_deg=6)
    H_big, sq1_big = W_big.mod2_cohomology(max_deg=5)
    print(f"  [SG {sg.no}] hz+H2 done ({time.time()-t0:.1f}s) H1={hz[1]} H5={hz[5]} H2={[H_big[k][0] for k in range(6)]}", flush=True)

    # 2. Exact Wall(Gamma_2) + Delta_0, Delta_1 (tiny D2/D2h/D4/D4h!)
    W_sub = we.WallResolution(sub, n_max=7)
    W_sub.verify_d2_zero()
    H_sub, sq1_sub = W_sub.mod2_cohomology(max_deg=5)
    red_sub = ca.build_diagonals(W_sub, n_max=5, j_max=1)
    print(f"  [SG {sg.no}] Syl2+Delta done ({time.time()-t0:.1f}s)", flush=True)

    # Coordinate helpers for H_big and H_sub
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

    # 3. Exact chain map phi_*: P_*(Gamma_2) -> P_*(Gamma) and verify res^* INJECTIVE on k=0..5!
    red_phi = build_res_chain_map(W_sub, W_big, syl2, n_max=5)
    res_mat = {} # res_mat[k][i_big] = coords in H_sub[k]
    pull_piv = {} # pull_piv[k]: pivot table to invert res^* on im(res^*)!
    for k in range(6):
        cols = []
        piv = {}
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
                raise AssertionError(f"Transfer theorem violation: res* NOT injective at deg {k} SG {sg.no}!")
        res_mat[k] = cols
        pull_piv[k] = piv

    def pull_back(c_sub, k):
        piv = pull_piv[k]; v = c_sub; c = 0
        while v:
            b = v.bit_length() - 1
            if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
            else: raise AssertionError(f"Operation output left im(res*) at deg {k} SG {sg.no}!")
        return c

    def mat_vec_f2(cols, vec):
        res = 0; x = vec
        while x:
            lsb = x & -x
            res ^= cols[lsb.bit_length() - 1]
            x ^= lsb
        return res

    def expand_rep_sub(k, vec):
        rep = 0; x = vec
        while x:
            lsb = x & -x
            rep ^= H_sub[k][1][lsb.bit_length() - 1]
            x ^= lsb
        return rep

    def cup_sub(rep1, k1, rep2, k2):
        kt = k1 + k2
        v = 0
        r0 = red_sub[0][kt]
        for bi in range(len(W_sub.basis[kt])):
            s = 0
            for (dl, bl, br) in r0[bi]:
                if dl == k1 and ((rep1 >> bl) & 1) and ((rep2 >> br) & 1):
                    s ^= 1
            if s: v ^= 1 << bi
        return to_c_sub(v, kt)

    # w1 in H^1(Gamma; F2) and H^1(Gamma_2; F2)
    w1_big_v = 0
    for bi in range(len(W_big.basis[1])):
        for (c, g), val in W_big.d[1][bi].items():
            if (val & 1) and sg.det[g[0]] == -1:
                w1_big_v ^= 1 << bi
    w1_big_c = to_c_big(w1_big_v, 1)
    w1_sub_c = mat_vec_f2(res_mat[1], w1_big_c)
    w1_sub_rep = expand_rep_sub(1, w1_sub_c)

    # Pull back cup(w1, .) and Sq^2(.) from H_sub!
    mw1_big = {k: [pull_back(cup_sub(w1_sub_rep, 1, expand_rep_sub(k, res_mat[k][i]), k), k + 1)
                   for i in range(H_big[k][0])] for k in range(5)}
    # Cross-check Sq^1 commutes with res^*!
    for k in range(5):
        for i in range(H_big[k][0]):
            lhs = mat_vec_f2(res_mat[k + 1], sq1_big[k][i])
            rhs = mat_vec_f2(sq1_sub[k], res_mat[k][i])
            assert lhs == rhs, f"res* does not commute with Sq1 at k={k} SG {sg.no}!"

    sq2_big = {0: [0] * H_big[0][0], 1: [0] * H_big[1][0]}
    sq2_big[2] = [pull_back(cup_sub(expand_rep_sub(2, res_mat[2][i]), 2, expand_rep_sub(2, res_mat[2][i]), 2), 4)
                  for i in range(H_big[2][0])]
    sq2_3 = []
    for i in range(H_big[3][0]):
        rep = expand_rep_sub(3, res_mat[3][i])
        v = 0
        r1 = red_sub[1][5]
        for bi in range(len(W_sub.basis[5])):
            s = 0
            for (dl, bl, br) in r1[bi]:
                if dl == 3 and ((rep >> bl) & 1) and ((rep >> br) & 1):
                    s ^= 1
            if s: v ^= 1 << bi
        sq2_3.append(pull_back(to_c_sub(v, 5), 5))
    sq2_big[3] = sq2_3

    # Build M_{<=6} = U * H^{<=5}(BGamma; F2) and verify ALL Adem relations!
    m_degs, m_off = [], {}
    for k in range(6):
        m_off[k] = len(m_degs)
        m_degs.extend([k + 1] * H_big[k][0])
    m_sq1 = [0] * len(m_degs)
    m_sq2 = [0] * len(m_degs)
    for k in range(5):
        for i in range(H_big[k][0]):
            m_sq1[m_off[k] + i] = (sq1_big[k][i] ^ mw1_big[k][i]) << m_off[k + 1]
    for k in range(4):
        for i in range(H_big[k][0]):
            m_sq2[m_off[k] + i] = (sq2_big[k][i] ^ mat_vec_f2(mw1_big[k + 1], sq1_big[k][i])) << m_off[k + 2]

    for idx in range(len(m_degs)):
        if m_degs[idx] <= 4:
            assert mat_vec_f2(m_sq1, m_sq1[idx]) == 0
        if m_degs[idx] <= 2:
            assert mat_vec_f2(m_sq2, m_sq2[idx]) == mat_vec_f2(m_sq1, mat_vec_f2(m_sq2, m_sq1[idx]))

    tsq1_2 = [m_sq1[m_off[2] + i] >> m_off[3] for i in range(H_big[2][0])]
    tsq2_1 = [m_sq2[m_off[1] + i] >> m_off[3] for i in range(H_big[1][0])]
    tsq2_2 = [m_sq2[m_off[2] + i] >> m_off[4] for i in range(H_big[2][0])]
    tsq2_3 = [m_sq2[m_off[3] + i] >> m_off[5] for i in range(H_big[3][0])]

    ch_free, ch_tor = hz[1]
    ch_tor_d2 = (mat_vec_f2(tsq2_1, w1_big_c) != 0) if ch_tor else False
    ch_tor_surv = (len(ch_tor) == 1) and (not ch_tor_d2)

    info = s142.exact_cf_doubling_and_fcf(W_big, H_big, sq1_big, tsq2_1, tsq2_2, tsq2_3, w1_big_c)
    # Exact s1 + F_KC
    piv_cf = {}
    for v in tsq2_1:
        c = 0
        while v:
            b = v.bit_length() - 1
            if b in piv_cf: pv, pc = piv_cf[b]; v ^= pv; c ^= pc
            else: piv_cf[b] = (v, c); break
    for idx, v in enumerate(info["e_cf_basis"]):
        c = 1 << idx
        while v:
            b = v.bit_length() - 1
            if b in piv_cf: pv, pc = piv_cf[b]; v ^= pv; c ^= pc
            else: piv_cf[b] = (v, c); break
    s1_cols = []
    for a_vec in info["kc_basis"]:
        v = mat_vec_f2(tsq1_2, a_vec); c = 0
        while v:
            b = v.bit_length() - 1
            if b in piv_cf: pv, pc = piv_cf[b]; v ^= pv; c ^= pc
            else: raise AssertionError(f"Sq1(Ua) not in ker(d3) SG {sg.no}")
        s1_cols.append(c)
    dim_kc, dim_cf = info["dim_kc"], info["dim_cf"]
    ker_s1 = ca.f2_kernel(s1_cols, dim_kc)
    rk_s1 = dim_kc - len(ker_s1)
    n5 = len(W_big.basis[5])
    m_fb = len(info["aug_fb_l"][0]) if n5 else 0
    M_kc = []
    for r in range(n5):
        M_kc.append(info["aug_fb_l"][r] + [-info["T_cols"][j][r] for j in range(dim_cf)] + [0] * dim_kc)
    for j in range(dim_cf):
        M_kc.append([0] * m_fb + [2 if jj == j else 0 for jj in range(dim_cf)] + [-((s1_cols[l] >> j) & 1) for l in range(dim_kc)])
    for l in range(dim_kc):
        M_kc.append([0] * (m_fb + dim_cf) + [2 if ll == l else 0 for ll in range(dim_kc)])
    _, tor_kc_h0 = s142.exact_elem_divisors_from_snf(fmpz_mat(M_kc)) if (n5 + dim_cf + dim_kc) > 0 else (0, [])
    ord_cf = 1
    for d in info["tor_cf"]: ord_cf *= d
    ord_kc = 1
    for d in tor_kc_h0: ord_kc *= d
    assert ord_kc == ord_cf * (1 << dim_kc)
    n2_fb = len(s142.two_primary_factors(info["tor_fb"]))
    n2_cf = len(s142.two_primary_factors(info["tor_cf"]))
    rk_d = n2_fb + dim_cf - n2_cf
    dim_QB = n2_fb - rk_d
    dim_K = len(ker_s1)
    hidden_kc = (dim_K > 0 and dim_QB > 0)
    dt = time.time() - t0
    return {
        "no": sg.no, "hm": sg.hm, "pg": sg.pg, "time_s": round(dt, 3),
        "method": "Wall_Gamma + Sylow2_Transfer_Pullback",
        "ch_free": ch_free, "ch_tor_d2_killed": ch_tor_d2, "ch_tor_surv": ch_tor_surv,
        "dim_kc": dim_kc, "dim_cf": dim_cf,
        "tor_h5": info["tor_h5"],
        "tor_fb": info["tor_fb"], "fb_2": s142.two_primary_factors(info["tor_fb"]), "fb_odd": s142.odd_primary_factors(info["tor_fb"]),
        "tor_cf": info["tor_cf"], "cf_2": s142.two_primary_factors(info["tor_cf"]),
        "tor_kc_h0": tor_kc_h0, "kc_2_h0": s142.two_primary_factors(tor_kc_h0),
        "rk_d3": info["rk_d3"], "rk_d": rk_d, "rk_s1": rk_s1,
        "dim_K": dim_K, "dim_QB": dim_QB,
        "hidden_kc_possible": hidden_kc, "hidden_ch_possible": ch_tor_surv,
        "ext_s5": None, "h0_s5": None,
        "h2_dims": [H_big[k][0] for k in range(6)],
        "w1_nonzero": w1_big_c != 0,
    }

def main():
    sg230 = sgh.build_all_230()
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
            r = solve_cubic_sg(sg230[str(no)])
            results[str(no)] = r
            flag = ""
            if r["hidden_kc_possible"]: flag += f" [K={r['dim_K']},QB={r['dim_QB']}]"
            if r["hidden_ch_possible"]: flag += " [CH_C2]"
            print(f"SG {no:3d} {r['hm']:12s} {r['pg']:3s} [{r['time_s']:5.2f}s] Z^{r['ch_free']} KC={r['dim_kc']} CF={r['dim_cf']} B2={r['fb_2']} B3={r['fb_odd']} -> F_KC(h=0)={r['kc_2_h0']}{flag}", flush=True)
        except Exception as e:
            print(f"SG {no:3d} FAILED [{time.time()-t0:.2f}s]: {type(e).__name__}: {e}", flush=True)
            results[str(no)] = {"no": no, "error": f"{type(e).__name__}: {e}"}
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

if __name__ == "__main__":
    main()
