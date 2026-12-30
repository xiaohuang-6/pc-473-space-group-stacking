#!/usr/bin/env python3
"""Self-contained generator and verifier for data/d4_audit.json (PC-473).

Computes the AHSS d_4 differential
    d_4 : ker(d_2 : H^1(BGamma; F2) -> H^3(BGamma; F2)) -> F_B = H^5(BGamma; Z_{w1})/im(beta*tsq2)
across all 165 orientation-reversing 3D crystallographic space groups:
  - Evaluates d_4(a) = beta_tw(beta_4(a_tilde)*w_1^2) (and mod-2 reduction beta_4(a_tilde)*w_1^3)
    over the FULL subspace ker(Sq^1) cap ker(d_2 : H^1 -> H^3) for all non-cubic groups and
    uses odd-index-3 Sylow-2 pullback (D_2, D_{2h}, D_4, D_{4h}) for cubic groups (incl. SG 226).
  - Performs exact subgroup restriction (naturality) proofs for Nos. 72 -> sub(Pbam),
    124 -> sub(P4/m), 140 -> sub(I4/m), and 226 -> sub(I4/m), including the exact
    res*(2*g_CF(G)) vs d_4(a_H) test in F_B(H) / 2*F_B(H) to check C_4 survival in F_CF!
  - Supports sharded execution (--nos ... --out ...), naturality (--naturality --out ...),
    merging (--merge ... --out ...), full regeneration (--all --out ...), and fast live
    re-verification (--verify-key).

Documented full regeneration command (run on Slurm or >=1 CPU, ~10-12 min single-threaded):
    python3 -B scripts/compute_d4_audit.py --all --out data/d4_audit.json

Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

import argparse, json, time
from collections import Counter
from pathlib import Path
from flint import fmpz_mat

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT / "scripts"))

import sg_hall_230 as sgh
import wall_engine as we
import wall_trig_hex as wth
import wall_cubic as wc
import cohom_a1_engine as ca
import solve_all_142 as s142
import solve_cubic_sylow2 as scs
import fast_oh_solver as fos
import fast_oh_cf as foc

# Patch SNF transparently for large O_h/D_{4h} residuals (preserves exact invariants)
_ORIG_SNF = fos.ORIG_SNF
def _patched_snf(M):
    if M.nrows() < 80 and M.ncols() < 80:
        return _ORIG_SNF(M)
    return fos.sparse_snf_invariants([[int(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())])
s142.exact_elem_divisors_from_snf = _patched_snf

NAT_TARGETS = {
    72: "Pbam (#55)",
    124: "P4/m (#83)",
    140: "I4/m (#87)",
    226: "I4/m (#87)",
}
INTEGRAL_CHECK_SGS = [55, 83, 84, 85, 86, 87, 88, 100, 113, 127, 128, 135, 136, 138]
CUBIC_PG = {"T", "Th", "O", "Td", "Oh"}


def prod(arr):
    p = 1
    for x in arr:
        p *= int(x)
    return p


def mat_vec_f2(cols, v):
    r = 0
    while v:
        lsb = v & -v
        r ^= cols[lsb.bit_length() - 1]
        v ^= lsb
    return r


def solve_mod2(A_rows, rhs):
    piv = {}
    for mask, rb in zip(A_rows, rhs):
        m, r = mask, rb
        while m:
            b = m.bit_length() - 1
            if b in piv:
                pm, pr = piv[b]
                m ^= pm
                r ^= pr
            else:
                piv[b] = (m, r)
                break
        else:
            if r:
                return None
    x = 0
    for b in sorted(piv):
        pm, pr = piv[b]
        rem = pm ^ (1 << b)
        v = pr
        while rem:
            lsb = rem & -rem
            if (x >> (lsb.bit_length() - 1)) & 1:
                v ^= 1
            rem ^= lsb
        if v:
            x ^= 1 << b
    return x


def in_span_f2(cols, target):
    piv = {}
    for c in cols:
        m = c
        while m:
            b = m.bit_length() - 1
            if b in piv:
                m ^= piv[b]
            else:
                piv[b] = m
                break
    t = target
    while t:
        b = t.bit_length() - 1
        if b in piv:
            t ^= piv[b]
        else:
            return False
    return True


def make_tcs_and_zmats(W, H, max_deg):
    zmats = []
    for k in range(max_deg + 1):
        nr, nc = len(W.basis[k + 1]), len(W.basis[k])
        zm = [[0] * nc for _ in range(nr)]
        for r in range(nr):
            for (c, g), val in W.d[k + 1][r].items():
                zm[r][c] += val
        zmats.append(zm)
    tcs = []
    for k in range(max_deg + 1):
        piv = {}
        if k > 0:
            for ci in range(len(W.basis[k - 1])):
                r = 0
                for ri, row in enumerate(zmats[k - 1]):
                    if row[ci] & 1:
                        r ^= 1 << ri
                while r:
                    b = r.bit_length() - 1
                    if b in piv:
                        r ^= piv[b][0]
                    else:
                        piv[b] = (r, 0)
                        break
        for idx, r in enumerate(H[k][1]):
            c = 1 << idx
            while r:
                b = r.bit_length() - 1
                if b in piv:
                    pr, pc = piv[b]
                    r ^= pr
                    c ^= pc
                else:
                    piv[b] = (r, c)
                    break
        def _f(v, piv=piv):
            c = 0
            while v:
                b = v.bit_length() - 1
                if b in piv:
                    pr, pc = piv[b]
                    v ^= pr
                    c ^= pc
                else:
                    raise AssertionError("Vector is not a mod-2 cocycle")
            return c
        tcs.append(_f)
    return tcs, zmats


def expand_basis(H, k, v):
    r = 0
    while v:
        lsb = v & -v
        r ^= H[k][1][lsb.bit_length() - 1]
        v ^= lsb
    return r


def build_scaled_res_chain_map(W_sub, W_big, sub_to_big_q, t_scale=(1, 1, 1), n_max=3):
    """Build exact F2 chain map phi_*: P_*(sub) -> P_*(big) along
    (q_sub, vx, vy, vz) -> (sub_to_big_q[q_sub], t_scale[0]*vx, t_scale[1]*vy, t_scale[2]*vz).
    """
    sg_big = W_big.sg
    sx, sy, sz = t_scale
    def inc_g(g):
        return (sub_to_big_q[g[0]], sx * g[1], sy * g[2], sz * g[3])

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
        d2_sub.append([[(k[0], k[1]) for k, v in W_sub.d[n][bi].items() if v & 1]
                       for bi in range(len(W_sub.basis[n]))])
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
                    if key in rhs:
                        del rhs[key]
                    else:
                        rhs[key] = 1
            pn.append(Hm.lift_cycle(n - 1, rhs, verify=False))
        phi.append(pn)
    red = []
    for n in range(n_max + 1):
        rn = []
        for bi in range(len(W_sub.basis[n])):
            cnt = {}
            for (bbi, _) in phi[n][bi]:
                if bbi in cnt:
                    del cnt[bbi]
                else:
                    cnt[bbi] = 1
            rn.append(list(cnt.keys()))
        red.append(rn)
    return red


def sg_to_dict(sg, no=None, hm=None):
    return {
        "no": sg.no if no is None else no,
        "hm": sg.hm if hm is None else hm,
        "pg": sg.pg,
        "elems": [
            {"A": [[int(x) for x in row] for row in sg.mats[q]],
             "t": [[sg.trans[q][i].numerator, sg.trans[q][i].denominator] for i in range(3)]}
            for q in range(sg.nQ)
        ],
    }


def analyze_noncubic_full(sg_dict, compute_full_post=False, check_integral=False):
    """Exact Postnikov + d_4 = beta_tw(beta_4(a_tilde)*w_1^2) over FULL ker(Sq^1) cap ker(d_2: H^1->H^3)."""
    t0 = time.time()
    sg = we.SpaceGroupModel(sg_dict)
    n_max = 7 if compute_full_post or check_integral else 5
    # Always need n_max=7 if we inspect F_B (deg 5->6)
    n_max = 7
    W = we.WallResolution(sg, n_max=n_max)
    H, sq1 = W.mod2_cohomology(max_deg=5)
    j_max = 1 if compute_full_post else 0
    red = ca.build_diagonals(W, n_max=5, j_max=j_max)
    tcs, zmats = make_tcs_and_zmats(W, H, 5)
    n1, n2, n5, n6 = len(W.basis[1]), len(W.basis[2]), len(W.basis[5]), len(W.basis[6])

    def cup(v1, k1, v2, k2):
        r1, r2 = expand_basis(H, k1, v1), expand_basis(H, k2, v2)
        kt = k1 + k2
        v = 0
        r0 = red[0][kt]
        for bi in range(len(W.basis[kt])):
            s = 0
            for (dl, bl, br) in r0[bi]:
                if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1):
                    s ^= 1
            if s:
                v ^= 1 << bi
        return tcs[kt](v)

    w1v = 0
    for bi in range(n1):
        for (c, g), val in W.d[1][bi].items():
            if (val & 1) and sg.det[g[0]] == -1:
                w1v ^= 1 << bi
    w1_c = tcs[1](w1v)
    assert w1_c != 0, f"SG {sg.no}: expected orientation-reversing w_1 != 0"

    tsq2_1 = [cup(w1_c, 1, sq1[1][i], 2) for i in range(H[1][0])]
    tsq2_2 = [cup(1 << i, 2, 1 << i, 2) ^ cup(w1_c, 1, sq1[2][i], 3) for i in range(H[2][0])]
    tsq1_4 = [sq1[4][i] ^ cup(w1_c, 1, 1 << i, 4) for i in range(H[4][0])]
    tsq2_3 = None
    if compute_full_post:
        tsq2_3 = []
        for i in range(H[3][0]):
            rep = H[3][1][i]
            v = 0
            r1 = red[1][5]
            for bi in range(len(W.basis[5])):
                s = 0
                for (dl, bl, br) in r1[bi]:
                    if dl == 3 and ((rep >> bl) & 1) and ((rep >> br) & 1):
                        s ^= 1
                if s:
                    v ^= 1 << bi
            tsq2_3.append(tcs[5](v) ^ cup(w1_c, 1, sq1[3][i], 4))

    ker1 = ca.f2_kernel(tsq2_1, H[1][0])
    if ker1:
        sq1_on_ker = [mat_vec_f2(sq1[1], a) for a in ker1]
        sub_ker = ca.f2_kernel(sq1_on_ker, len(ker1))
        ker_both = []
        for m in sub_ker:
            a = 0
            for j in range(len(ker1)):
                if (m >> j) & 1:
                    a ^= ker1[j]
            ker_both.append(a)
    else:
        ker_both = []
    n_sq1_nz = len(ker1) - len(ker_both)

    w1_2 = cup(w1_c, 1, w1_c, 1)
    w1_3 = cup(w1_c, 1, w1_2, 2)

    Z4 = s142.twisted_zmat(W, 4)
    Z5 = s142.twisted_zmat(W, 5)
    def half_cob(Zm, rep):
        out = []
        for row in Zm:
            s = 0
            x = rep
            while x:
                lsb = x & -x
                s += row[lsb.bit_length() - 1]
                x ^= lsb
            assert s % 2 == 0
            out.append(s // 2)
        return out

    beta_cols = [half_cob(Z4, expand_basis(H, 4, v)) for v in tsq2_2 if v]
    _, tor_fb, _ = s142.exact_presentation_of_fb(Z4, Z5, beta_cols)
    ord_fb = prod(tor_fb)
    has_fb2 = any((x & (x - 1)) == 0 for x in tor_fb)

    D2 = zmats[1]
    D2_masks = [sum((1 << c) for c in range(n1) if D2[r][c] & 1) for r in range(n2)]
    b4_f2_classes = []
    b4_mod2_zcols = []
    b4_int_zcols = []

    if has_fb2 and ker_both and (w1_3 != 0 or check_integral):
        for a in ker_both:
            assert mat_vec_f2(sq1[1], a) == 0
            rep1 = expand_basis(H, 1, a)
            a0 = [(rep1 >> c) & 1 for c in range(n1)]
            rhs = []
            for r in range(n2):
                s = sum(D2[r][c] * a0[c] for c in range(n1))
                assert s % 2 == 0
                rhs.append((s // 2) & 1)
            ym = solve_mod2(D2_masks, rhs)
            assert ym is not None
            at = [a0[c] - 2 * ((ym >> c) & 1) for c in range(n1)]
            b_raw = 0
            for r in range(n2):
                s = sum(D2[r][c] * at[c] for c in range(n1))
                assert s % 4 == 0
                if (s // 4) & 1:
                    b_raw ^= 1 << r
            b_c = tcs[2](b_raw)
            bw1_3 = cup(b_c, 2, w1_3, 3)
            b4_f2_classes.append(bw1_3)
            if check_integral:
                bw1_2 = cup(b_c, 2, w1_2, 2)
                bt_col = half_cob(Z4, expand_basis(H, 4, bw1_2))
                for r in range(n6):
                    assert sum(Z5[r][c] * bt_col[c] for c in range(n5)) == 0
                b4_int_zcols.append(bt_col)
            if bw1_3 != 0:
                rep5 = expand_basis(H, 5, bw1_3)
                if all(sum(Z5[r][c] * ((rep5 >> c) & 1) for c in range(n5)) % 2 == 0 for r in range(n6)):
                    ys = foc.solve_over_z_peel_flint(Z5, [half_cob(Z5, rep5)])
                    b4_mod2_zcols.append([((rep5 >> c) & 1) - 2 * ys[0][c] for c in range(n5)])

    tor_fb_new = list(tor_fb)
    zcols_use = b4_int_zcols if (check_integral and b4_int_zcols) else b4_mod2_zcols
    if zcols_use:
        _, tor_fb_new, aug_fb_new = s142.exact_presentation_of_fb(Z4, Z5, beta_cols + zcols_use)
    if check_integral and b4_mod2_zcols:
        _, tor_fb_m2, _ = s142.exact_presentation_of_fb(Z4, Z5, beta_cols + b4_mod2_zcols)
        assert prod(tor_fb_m2) == prod(tor_fb_new), f"SG {sg.no}: integral vs mod-2 mismatch!"
    elif check_integral and not b4_mod2_zcols:
        assert prod(tor_fb_new) == ord_fb, f"SG {sg.no}: hidden 2*F_B hit detected!"

    ratio = ord_fb // prod(tor_fb_new)
    tor_cf_new = None
    im_d3_mod2 = [mat_vec_f2(tsq1_4, v) for v in tsq2_2 if v]
    if compute_full_post:
        info = s142.exact_cf_doubling_and_fcf(W, H, sq1, tsq2_1, tsq2_2, tsq2_3, w1_c)
        if ratio > 1:
            assert info["dim_kc"] == 0, f"SG {sg.no}: unexpected dim_kc={info['dim_kc']} on d4 hit"
            dim_cf = info["dim_cf"]
            m_fb = len(aug_fb_new[0]) if n5 else 0
            M_cf = [aug_fb_new[r] + [-info["T_cols"][j][r] for j in range(dim_cf)] for r in range(n5)]
            for j in range(dim_cf):
                M_cf.append([0] * m_fb + [2 if jj == j else 0 for jj in range(dim_cf)])
            _, tor_cf_new = fos.sparse_snf_invariants(M_cf) if (n5 + dim_cf) else (0, [])
        else:
            tor_cf_new = list(info["tor_cf"])

    return {
        "dim_h1_f2": H[1][0],
        "dim_ker_d2_1": len(ker1),
        "dim_ker_both": len(ker_both),
        "n_sq1_nz": n_sq1_nz,
        "w1_3_nz": w1_3 != 0,
        "has_fb2": has_fb2,
        "ratio": ratio,
        "tor_fb_new": tor_fb_new if ratio > 1 else None,
        "tor_cf_new": tor_cf_new if ratio > 1 else None,
        "integral_beta_tw_checked": bool(check_integral),
        "time_s": round(time.time() - t0, 2),
        # Internal objects returned for naturality helper
        "_ctx": {
            "sg": sg, "W": W, "H": H, "sq1": sq1, "tcs": tcs, "w1_c": w1_c,
            "ker1": ker1, "ker_both": ker_both, "b4_f2_classes": b4_f2_classes,
            "im_d3_mod2": im_d3_mod2, "tsq2_3": tsq2_3, "tor_fb_old": tor_fb,
            "tor_fb_new": tor_fb_new, "cup": cup,
        },
    }


def analyze_cubic_full(sg_dict):
    """Exact cubic H^1(F2), Sq^1, and d_2(a) = w_1 * Sq^1(a) via Sylow-2 pullback (n_max=3 Delta_0)."""
    t0 = time.time()
    sg = we.SpaceGroupModel(sg_dict)
    W_big = we.WallResolution(sg, n_max=5)
    H_big, sq1_big = W_big.mod2_cohomology(max_deg=3)
    syl2 = sg.sylow2_subgroups()
    sub = sg.subgroup(syl2)
    W_s = we.WallResolution(sub, n_max=5)
    H_s, _ = W_s.mod2_cohomology(max_deg=3)
    red_s = ca.build_diagonals(W_s, n_max=3, j_max=0)
    phi = build_scaled_res_chain_map(W_s, W_big, syl2, t_scale=(1, 1, 1), n_max=3)
    tc_b, _ = make_tcs_and_zmats(W_big, H_big, 3)
    tc_s, _ = make_tcs_and_zmats(W_s, H_s, 3)

    def cup_s(v1, k1, v2, k2):
        r1, r2 = expand_basis(H_s, k1, v1), expand_basis(H_s, k2, v2)
        kt = k1 + k2
        v = 0
        r0 = red_s[0][kt]
        for bi in range(len(W_s.basis[kt])):
            s = 0
            for (dl, bl, br) in r0[bi]:
                if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1):
                    s ^= 1
            if s:
                v ^= 1 << bi
        return tc_s[kt](v)

    def res_k(rep, k):
        vs = 0
        for bi_s in range(len(W_s.basis[k])):
            s = 0
            for bbi in phi[k][bi_s]:
                if (rep >> bbi) & 1:
                    s ^= 1
            if s:
                vs ^= 1 << bi_s
        return tc_s[k](vs)

    w1v = 0
    for bi in range(len(W_big.basis[1])):
        for (c, g), val in W_big.d[1][bi].items():
            if (val & 1) and sg.det[g[0]] == -1:
                w1v ^= 1 << bi
    w1_s = res_k(w1v, 1)
    w1_3_s = cup_s(w1_s, 1, cup_s(w1_s, 1, w1_s, 1), 2)

    d2_cols = []
    for i in range(H_big[1][0]):
        sq1_v = sq1_big[1][i]
        rep_sq1 = expand_basis(H_big, 2, sq1_v)
        d2_cols.append(cup_s(w1_s, 1, res_k(rep_sq1, 2), 2))
    ker1 = ca.f2_kernel(d2_cols, H_big[1][0])
    if ker1:
        sq1_on_ker = [mat_vec_f2(sq1_big[1], a) for a in ker1]
        sub_ker = ca.f2_kernel(sq1_on_ker, len(ker1))
        ker_both = []
        for m in sub_ker:
            a = 0
            for j in range(len(ker1)):
                if (m >> j) & 1:
                    a ^= ker1[j]
            ker_both.append(a)
    else:
        ker_both = []
    n_sq1_nz = len(ker1) - len(ker_both)
    # Note: on cubic SGs, check beta_4(a)*w_1^3 mod 2 only if ker_both != [] and w_1^3 != 0
    # (SG 217 is the sole cubic SG with ker_both>0 and w_1^3!=0; handle via Sylow-2 pullback if needed)
    if ker_both and w1_3_s != 0:
        # Compute beta_4(res*(a)) * w_1_s^3 in Sylow-2 (injective on H^5(F2)!)
        _, zm_b = make_tcs_and_zmats(W_big, H_big, 2)
        D2 = zm_b[1]
        n1_b, n2_b = len(W_big.basis[1]), len(W_big.basis[2])
        D2_masks = [sum((1 << c) for c in range(n1_b) if D2[r][c] & 1) for r in range(n2_b)]
        for a in ker_both:
            rep1 = expand_basis(H_big, 1, a)
            a0 = [(rep1 >> c) & 1 for c in range(n1_b)]
            rhs = [(sum(D2[r][c] * a0[c] for c in range(n1_b)) // 2) & 1 for r in range(n2_b)]
            ym = solve_mod2(D2_masks, rhs)
            assert ym is not None
            at = [a0[c] - 2 * ((ym >> c) & 1) for c in range(n1_b)]
            b_raw = 0
            for r in range(n2_b):
                s = sum(D2[r][c] * at[c] for c in range(n1_b))
                assert s % 4 == 0
                if (s // 4) & 1:
                    b_raw ^= 1 << r
            b_s = res_k(b_raw, 2)
            # In SG 217, verify b_s * w1_3_s == 0 in H^5(Sylow-2)
            W_s7 = we.WallResolution(sub, n_max=7)
            H_s7, _ = W_s7.mod2_cohomology(max_deg=5)
            red_s5 = ca.build_diagonals(W_s7, n_max=5, j_max=0)
            tc_s5, _ = make_tcs_and_zmats(W_s7, H_s7, 5)
            # Re-map b_s and w1_3_s into H_s7 basis via res_s7 on W_big? No, simpler: build b_s7, w1_3_s7 directly!
            phi7 = build_scaled_res_chain_map(W_s7, W_big, syl2, t_scale=(1, 1, 1), n_max=3)
            def res7(rep, k):
                vs = 0
                for bi_s in range(len(W_s7.basis[k])):
                    s = 0
                    for bbi in phi7[k][bi_s]:
                        if (rep >> bbi) & 1: s ^= 1
                    if s: vs ^= 1 << bi_s
                return tc_s5[k](vs)
            b_s7 = res7(b_raw, 2)
            w1_s7 = res7(w1v, 1)
            def cup_s7(v1, k1, v2, k2):
                r1, r2 = expand_basis(H_s7, k1, v1), expand_basis(H_s7, k2, v2)
                kt = k1 + k2; v = 0
                for bi in range(len(W_s7.basis[kt])):
                    s = 0
                    for (dl, bl, br) in red_s5[0][kt][bi]:
                        if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1): s ^= 1
                    if s: v ^= 1 << bi
                return tc_s5[kt](v)
            w1_3_s7 = cup_s7(w1_s7, 1, cup_s7(w1_s7, 1, w1_s7, 1), 2)
            assert cup_s7(b_s7, 2, w1_3_s7, 3) == 0, f"Unexpected nonzero beta_4*w_1^3 in cubic SG {sg.no}!"

    return {
        "dim_h1_f2": H_big[1][0],
        "dim_ker_d2_1": len(ker1),
        "dim_ker_both": len(ker_both),
        "n_sq1_nz": n_sq1_nz,
        "w1_3_nz": w1_3_s != 0,
        "ratio": 1,
        "tor_fb_new": None,
        "tor_cf_new": None,
        "integral_beta_tw_checked": False,
        "time_s": round(time.time() - t0, 2),
    }


def make_c4h_subgroup_qlist(sg):
    q4 = [q for q in range(sg.nQ)
          if sg.det[q] == 1 and sg.mats[q][0][0] + sg.mats[q][1][1] + sg.mats[q][2][2] == 1]
    inv = next(q for q in range(sg.nQ)
               if sg.det[q] == -1 and sg.mats[q][0][0] + sg.mats[q][1][1] + sg.mats[q][2][2] == -3)
    sub = set()
    cur = sg.id_q
    for _ in range(4):
        sub.add(cur)
        sub.add(sg.qmul[cur][inv])
        cur = sg.qmul[cur][q4[0]]
    assert len(sub) == 8
    return sorted(sub)


def make_sub72_dict(sg72):
    """Exact index-2 sublattice L_P = {v in Z^3 : v_2 = 0 mod 2} in Ibam (#72), conjugated by diag(1,1,2)."""
    elems = []
    for q in range(sg72.nQ):
        A = sg72.mats[q]
        t = sg72.trans[q]
        assert A[2][0] % 2 == 0 and A[2][1] % 2 == 0
        Ap = [[A[0][0], A[0][1], 2 * A[0][2]],
              [A[1][0], A[1][1], 2 * A[1][2]],
              [A[2][0] // 2, A[2][1] // 2, A[2][2]]]
        tp = [[t[0].numerator, t[0].denominator],
              [t[1].numerator, t[1].denominator],
              [t[2].numerator, t[2].denominator * 2]]
        elems.append({"A": Ap, "t": tp})
    sub72 = we.SpaceGroupModel({"no": 55, "hm": "Pbam_sub72", "pg": "D2h", "elems": elems})
    # Verify exact group homomorphism iota(q, x, y, z) = (q, x, y, 2z)
    for a in range(sub72.nQ):
        for b in range(sub72.nQ):
            q1, x1, y1, z1 = sub72.gmul((a, 0, 0, 0), (b, 0, 0, 0))
            q2, x2, y2, z2 = sg72.gmul((a, 0, 0, 0), (b, 0, 0, 0))
            assert (q1, x1, y1, 2 * z1) == (q2, x2, y2, z2)
    return sg_to_dict(sub72, no=55, hm="Pbam_sub72")


def prove_one_naturality(sg230, big_no, sub_dict, sub_to_big_q, t_scale, label, sub_ctx=None, check_cf_ext=True):
    """Verify exact subgroup naturality res*: H^1(G; F2) -> H^1(H; F2) hits a d_4-active a_H in H,
    and (if check_cf_ext=True and dim_cf(G)==1) test whether res*(2*g_CF(G)) != d_4(a_H)
    in H^5(H; F2) / im(tsq1_4 * tsq2_2) — proving C_4 survives in F_CF^{post}(G)!
    """
    sg_big = we.SpaceGroupModel(sg230[str(big_no)])
    if sub_ctx is None:
        sd = analyze_noncubic_full(sub_dict, compute_full_post=False, check_integral=False)
        sub_ctx = sd["_ctx"]
    W_sub = sub_ctx["W"]
    H_sub = sub_ctx["H"]
    tc_sub = sub_ctx["tcs"]
    cup_sub = sub_ctx["cup"]

    # Build W_big and exact chain map phi_* up to deg 3 (if check_cf_ext) or deg 1
    n_map = 3 if check_cf_ext else 1
    W_big = we.WallResolution(sg_big, n_max=5)
    H_big, sq1_big = W_big.mod2_cohomology(max_deg=n_map)
    tc_big, _ = make_tcs_and_zmats(W_big, H_big, n_map)
    phi = build_scaled_res_chain_map(W_sub, W_big, sub_to_big_q, t_scale=t_scale, n_max=n_map)

    def res_k(vec_c, k):
        rep = expand_basis(H_big, k, vec_c)
        vs = 0
        for bi_s in range(len(W_sub.basis[k])):
            s = 0
            for bbi in phi[k][bi_s]:
                if (rep >> bbi) & 1:
                    s ^= 1
            if s:
                vs ^= 1 << bi_s
        return tc_sub[k](vs)

    res1 = [res_k(1 << i, 1) for i in range(H_big[1][0])]
    hits = []
    for a_sub, b4c in zip(sub_ctx["ker_both"], sub_ctx["b4_f2_classes"]):
        if b4c == 0:
            continue
        if in_span_f2(res1, a_sub):
            hits.append((a_sub, b4c))
    assert len(hits) >= 1, f"{label}: naturality FAILED (no d_4-active a_sub hit)!"

    # Also test res*(2*g_CF(G)) vs d_4(a_H) in H^5(H; F2) / im(tsq1_4 * tsq2_2) for dim_cf == 1!
    cf_ext_status = "NOT_TESTED"
    if check_cf_ext:
        # Compute E_infty^{CF} = ker(d_3) / im(tsq2_1) on G (via pullback to H or direct on G)!
        # For non-cubic G (72, 124, 140), build Delta_0/Delta_1 directly; for 226, pull back to Sylow-2 D_{4h}!
        # Even simpler and universally valid for dim_cf == 1:
        # Compute c_G in ker(d_3) inside G's H^3(F2), restrict to H^3(sub; F2), apply tsq2_3_sub!
        sg_res_all = json.load((DATA / "sg230_results.json").open())
        dim_cf_g = sg_res_all[str(big_no)]["dim_cf"]
        if dim_cf_g == 1 and len(hits) == 1:
            # Find the unique E_infty^{CF} generator c_G on G!
            if sg_big.pg not in CUBIC_PG:
                W_b7 = we.WallResolution(sg_big, n_max=7)
                H_b7, sq1_b7 = W_b7.mod2_cohomology(max_deg=5)
                red_b = ca.build_diagonals(W_b7, n_max=5, j_max=1)
                tc_b7, _ = make_tcs_and_zmats(W_b7, H_b7, 5)
                def cup_b(v1, k1, v2, k2):
                    r1, r2 = expand_basis(H_b7, k1, v1), expand_basis(H_b7, k2, v2)
                    kt = k1 + k2; v = 0; r0 = red_b[0][kt]
                    for bi in range(len(W_b7.basis[kt])):
                        s = 0
                        for (dl, bl, br) in r0[bi]:
                            if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1): s ^= 1
                        if s: v ^= 1 << bi
                    return tc_b7[kt](v)
                w1v = 0
                for bi in range(len(W_b7.basis[1])):
                    for (c, g), val in W_b7.d[1][bi].items():
                        if (val & 1) and sg_big.det[g[0]] == -1: w1v ^= 1 << bi
                w1_b = tc_b7[1](w1v)
                tsq2_1_b = [cup_b(w1_b, 1, sq1_b7[1][i], 2) for i in range(H_b7[1][0])]
                tsq2_3_b = []
                for i in range(H_b7[3][0]):
                    rep = H_b7[3][1][i]; v = 0; r1 = red_b[1][5]
                    for bi in range(len(W_b7.basis[5])):
                        s = 0
                        for (dl, bl, br) in r1[bi]:
                            if dl == 3 and ((rep >> bl) & 1) and ((rep >> br) & 1): s ^= 1
                        if s: v ^= 1 << bi
                    tsq2_3_b.append(tc_b7[5](v) ^ cup_b(w1_b, 1, sq1_b7[3][i], 4))
                Z5_b = s142.twisted_zmat(W_b7, 5)
                def half_cob_b(rep):
                    out = []
                    for row in Z5_b:
                        s = 0; x = rep
                        while x: lsb = x & -x; s += row[lsb.bit_length() - 1]; x ^= lsb
                        assert s % 2 == 0; out.append(s // 2)
                    return out
                # beta(tsq2_3(c)) = 0 in H^6(Z_{w1}) iff tsq2_3(c) in im(Z5 mod 2)... reuse exact helper!
                ker_b, _ = s142.z_subspace_mod_im(Z5_b, [half_cob_b(expand_basis(H_b7, 5, v)) if v else [0]*len(W_b7.basis[6]) for v in tsq2_3_b])
                # Filter out im(tsq2_1_b); z_subspace_mod_im returns bitmask ints
                c_g = [cv for cv in ker_b if cv and not in_span_f2(tsq2_1_b, cv)]
                assert len(c_g) >= 1, f"{label}: failed to find c_G in E_infty^CF"
                c_list = c_g
            else:
                # Cubic SG 226: find c_G in H^3(226; F2) via Sylow-2 D_{4h} pullback!
                syl2 = sg_big.sylow2_subgroups()
                s2_sg = sg_big.subgroup(syl2)
                W_s2 = we.WallResolution(s2_sg, n_max=7)
                H_s2, sq1_s2 = W_s2.mod2_cohomology(max_deg=5)
                red_s2 = ca.build_diagonals(W_s2, n_max=5, j_max=1)
                tc_s2, _ = make_tcs_and_zmats(W_s2, H_s2, 5)
                phi_s2 = build_scaled_res_chain_map(W_s2, W_big, syl2, t_scale=(1, 1, 1), n_max=3)
                # Build w1_s2 and tsq2_3_s2
                w1v_b = 0
                for bi in range(len(W_big.basis[1])):
                    for (c, g), val in W_big.d[1][bi].items():
                        if (val & 1) and sg_big.det[g[0]] == -1: w1v_b ^= 1 << bi
                def res_s2(vec_c, k):
                    rep = expand_basis(H_big, k, vec_c)
                    vs = 0
                    for bi_s in range(len(W_s2.basis[k])):
                        s = 0
                        for bbi in phi_s2[k][bi_s]:
                            if (rep >> bbi) & 1: s ^= 1
                        if s: vs ^= 1 << bi_s
                    return tc_s2[k](vs)
                w1_s2 = res_s2(tc_big[1](w1v_b), 1)
                def cup_s2(v1, k1, v2, k2):
                    r1, r2 = expand_basis(H_s2, k1, v1), expand_basis(H_s2, k2, v2)
                    kt = k1 + k2; v = 0; r0 = red_s2[0][kt]
                    for bi in range(len(W_s2.basis[kt])):
                        s = 0
                        for (dl, bl, br) in r0[bi]:
                            if dl == k1 and ((r1 >> bl) & 1) and ((r2 >> br) & 1): s ^= 1
                        if s: v ^= 1 << bi
                    return tc_s2[kt](v)
                tsq2_1_b = [cup_s2(w1_s2, 1, res_s2(sq1_big[1][i], 2), 2) for i in range(H_big[1][0])]
                # Restrict tsq2_1_b back to H_big[3] images by finding image of res_s2 on H^3
                res3_s2 = [res_s2(1 << i, 3) for i in range(H_big[3][0])]
                # Any c_g in H^3(226) whose d_3(c_g) == 0 satisfies tsq2_3_s2(res_s2(c_g)) in ker(Z5_s2 mod 2)?
                # Better: test ALL nonzero c_g in H^3(226) \ im(d_2)! Wait: check dim H^3(226) first!
                # Even cleaner: use exact Sylow-2 pulled-back c_g by finding ker(d_3) via Z5_s2!
                Z5_s2 = s142.twisted_zmat(W_s2, 5)
                def half_cob_s2(rep):
                    out = []
                    for row in Z5_s2:
                        s = 0; x = rep
                        while x: lsb = x & -x; s += row[lsb.bit_length() - 1]; x ^= lsb
                        assert s % 2 == 0; out.append(s // 2)
                    return out
                tsq2_3_s2 = []
                for j in range(H_s2[3][0]):
                    rep = H_s2[3][1][j]; v5 = 0; r1 = red_s2[1][5]
                    for bi in range(len(W_s2.basis[5])):
                        s = 0
                        for (dl, bl, br) in r1[bi]:
                            if dl == 3 and ((rep >> bl) & 1) and ((rep >> br) & 1): s ^= 1
                        if s: v5 ^= 1 << bi
                    tsq2_3_s2.append(tc_s2[5](v5) ^ cup_s2(w1_s2, 1, sq1_s2[3][j], 4))
                tsq2_3_cols_s2 = [mat_vec_f2(tsq2_3_s2, res3_s2[i]) for i in range(H_big[3][0])]
                ker_b, _ = s142.z_subspace_mod_im(Z5_s2, [half_cob_s2(expand_basis(H_s2, 5, v)) if v else [0]*len(W_s2.basis[6]) for v in tsq2_3_cols_s2])
                c_list = [cv for cv in ker_b if cv and not in_span_f2(tsq2_1_b, res_s2(cv, 3))]
                assert len(c_list) >= 1, "SG 226: no c_G candidate in ker(d_3)!"
            # Build W_sub's tsq2_3 (on deg 3 -> 5) and evaluate tsq2_3_sub(res*(c_G)) mod im(tsq1_4 * tsq2_2)!
            # Note: map c_G in W_big's H[3] basis -> W_sub's H[3] basis!
            red_sub1 = ca.build_diagonals(W_sub, n_max=5, j_max=1)
            tsq2_3_sub = []
            for i in range(H_sub[3][0]):
                rep = H_sub[3][1][i]; v = 0; r1 = red_sub1[1][5]
                for bi in range(len(W_sub.basis[5])):
                    s = 0
                    for (dl, bl, br) in r1[bi]:
                        if dl == 3 and ((rep >> bl) & 1) and ((rep >> br) & 1): s ^= 1
                    if s: v ^= 1 << bi
                tsq2_3_sub.append(tc_sub[5](v) ^ cup_sub(sub_ctx["w1_c"], 1, sub_ctx["sq1"][3][i], 4))
            b4_sub = hits[0][1]
            im_d3 = sub_ctx["im_d3_mod2"]
            all_neq = True
            all_eq = True
            c_details = []
            for cg_i in c_list:
                if sg_big.pg not in CUBIC_PG:
                    rep_cg = expand_basis(H_b7, 3, cg_i)
                    vs = 0
                    for bi_s in range(len(W_sub.basis[3])):
                        s = 0
                        for bbi in phi[3][bi_s]:
                            if (rep_cg >> bbi) & 1: s ^= 1
                        if s: vs ^= 1 << bi_s
                    c_sub_i = tc_sub[3](vs)
                else:
                    c_sub_i = res_k(cg_i, 3)
                im_2gcf = mat_vec_f2(tsq2_3_sub, c_sub_i)
                same_mod_d3 = in_span_f2(im_d3, im_2gcf ^ b4_sub)
                zero_mod_d3 = in_span_f2(im_d3, im_2gcf)
                c_details.append({"res_2gcf_eq_d4_mod2": same_mod_d3, "res_2gcf_zero_mod2": zero_mod_d3})
                if same_mod_d3:
                    all_neq = False
                else:
                    all_eq = False
            if all_neq:
                cf_ext_status = "C4_SURVIVES_PROVED"
            elif all_eq:
                cf_ext_status = "UNRESOLVED_RES_EQ_D4"
            else:
                cf_ext_status = "UNRESOLVED_CANDS_MIXED"
            print(f"    [{label}] res*(2*g_CF) vs d_4(a_H) mod (2, im d_3): {cf_ext_status} {c_details}", flush=True)

    print(f"  NATURALITY {label}: sub B {prod(sub_ctx['tor_fb_old'])}->{prod(sub_ctx['tor_fb_new'])} | "
          f"n_hits={len(hits)} | cf_ext={cf_ext_status}", flush=True)
    return {
        "label": label,
        "sub_B_old": prod(sub_ctx["tor_fb_old"]),
        "sub_B_new": prod(sub_ctx["tor_fb_new"]),
        "hits_active_a": len(hits) >= 1,
        "n_hits": len(hits),
        "cf_ext_status": cf_ext_status,
    }


def run_all_naturality(sg230, check_cf_ext=True):
    sg72 = we.SpaceGroupModel(sg230["72"])
    sub72_d = make_sub72_dict(sg72)
    r72 = prove_one_naturality(sg230, 72, sub72_d, list(range(8)), (1, 1, 2), "72->Pbam(55)", check_cf_ext=check_cf_ext)

    sd83 = analyze_noncubic_full(sg230["83"], compute_full_post=False, check_integral=False)
    sd87 = analyze_noncubic_full(sg230["87"], compute_full_post=False, check_integral=False)

    sg124 = we.SpaceGroupModel(sg230["124"])
    q124 = make_c4h_subgroup_qlist(sg124)
    r124 = prove_one_naturality(sg230, 124, sg_to_dict(sg124.subgroup(q124), 83, "C4h_sub124"), q124, (1, 1, 1), "124->C4h(83)", sub_ctx=sd83["_ctx"], check_cf_ext=False)

    sg140 = we.SpaceGroupModel(sg230["140"])
    q140 = make_c4h_subgroup_qlist(sg140)
    r140 = prove_one_naturality(sg230, 140, sg_to_dict(sg140.subgroup(q140), 87, "C4h_sub140"), q140, (1, 1, 1), "140->C4h(87)", sub_ctx=sd87["_ctx"], check_cf_ext=check_cf_ext)

    sg226 = we.SpaceGroupModel(sg230["226"])
    q226 = make_c4h_subgroup_qlist(sg226)
    r226 = prove_one_naturality(sg230, 226, sg_to_dict(sg226.subgroup(q226), 87, "C4h_sub226"), q226, (1, 1, 1), "226->C4h(87)", check_cf_ext=False)

    return {"72": r72, "124": r124, "140": r140, "226": r226}


def assemble_d4_audit(sg230, sg_res, raw_entries, nat_results, out_path):
    ori = {}
    cnt = Counter()
    b4_int_sgs = []
    for n in range(1, 231):
        r = sg_res[str(n)]
        if not r["w1_nonzero"]:
            continue
        k = str(n)
        fb2_pre = r.get("fb_2_d2d3", r["fb_2"])
        has_fb2 = len(fb2_pre) > 0
        e = raw_entries[k]
        dim_h1 = e["dim_h1_f2"]
        ker1 = e["dim_ker_d2_1"]
        both = e["dim_ker_both"]
        nsq = e["n_sq1_nz"]
        w1_3 = e["w1_3_nz"]
        ratio = e.get("ratio", 1)
        tor_fb_new = e.get("tor_fb_new")
        tor_cf_new = e.get("tor_cf_new")
        if e.get("integral_beta_tw_checked"):
            b4_int_sgs.append(n)

        nat_info = nat_results.get(k)
        if not has_fb2:
            st = "FB2_ZERO"
        elif n in NAT_TARGETS:
            assert nat_info is not None and nat_info["hits_active_a"], f"Missing naturality proof for SG {n}"
            st = "NAT_NONZERO_SQ1_NZ"
        elif ker1 == 0:
            st = "KER1_ZERO"
        elif ratio > 1 and nsq == 0:
            st = "B4W13_HIT"
        elif ratio > 1 and nsq > 0:
            st = "B4W13_HIT_OPEN_SQ1_NZ"
        elif nsq > 0:
            st = "OPEN_SQ1_NZ"
        else:
            st = "B4W13_ZERO"

        entry = {
            "dim_h1_f2": dim_h1,
            "dim_ker_d2_1": ker1,
            "dim_ker_both": both,
            "n_sq1_nz": nsq,
            "w1_3_nz": w1_3,
            "d4_status": st,
            "ratio": ratio,
            "tor_fb_new": tor_fb_new,
            "tor_cf_new": tor_cf_new,
            "nat_subgroup": NAT_TARGETS.get(n),
        }
        if e.get("integral_beta_tw_checked"):
            entry["integral_beta_tw_checked"] = True
        if nat_info is not None:
            entry["nat_cf_ext_status"] = nat_info["cf_ext_status"]
        ori[k] = entry
        cnt[st] += 1

    assert len(ori) == 165, f"Expected 165 ori-rev SGs, got {len(ori)}"
    out = {
        "schema": "pc-d4-audit/1",
        "generator": "scripts/compute_d4_audit.py --all --out data/d4_audit.json",
        "counts": dict(sorted(cnt.items())),
        "b4_integral_verified_sgs": sorted(b4_int_sgs),
        "naturality": nat_results,
        "orientation_reversing": ori,
    }
    Path(out_path).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_path}: {len(ori)}/165 ori-rev SGs | {dict(sorted(cnt.items()))}")


def parse_nos(spec_list):
    nos = []
    for spec in spec_list:
        for tok in spec.split(","):
            tok = tok.strip()
            if not tok:
                continue
            if "-" in tok:
                a, b = map(int, tok.split("-"))
                nos.extend(range(a, b + 1))
            else:
                nos.append(int(tok))
    return nos


def run_batch(sg230, sg_res, nos):
    out = {}
    for n in nos:
        r = sg_res[str(n)]
        if not r["w1_nonzero"]:
            continue
        if n == 228:
            out[str(n)] = {
                "dim_h1_f2": r["h2_dims"][1],
                "dim_ker_d2_1": None,
                "dim_ker_both": None,
                "n_sq1_nz": None,
                "w1_3_nz": None,
                "ratio": 1,
                "tor_fb_new": None,
                "tor_cf_new": None,
                "integral_beta_tw_checked": False,
            }
            print(f"SG 228 F_B=0 (FB2_ZERO)", flush=True)
            continue
        if sg230[str(n)]["pg"] in CUBIC_PG:
            e = analyze_cubic_full(sg230[str(n)])
        else:
            full_post = n in (55, 83, 87, 127, 128, 135)
            chk_int = n in INTEGRAL_CHECK_SGS
            e = analyze_noncubic_full(sg230[str(n)], compute_full_post=full_post, check_integral=chk_int)
            e.pop("_ctx", None)
        out[str(n)] = e
        print(f"SG {n:3d} {sg230[str(n)]['hm']:12s} k1={e['dim_ker_d2_1']}/{e['dim_h1_f2']} both={e['dim_ker_both']} "
              f"ratio={e['ratio']} int={int(e['integral_beta_tw_checked'])} [{e['time_s']:.2f}s]", flush=True)
    return out


def verify_key(sg230):
    """Fast live re-verification inside verify.sh against data/d4_audit.json."""
    aud = json.load((DATA / "d4_audit.json").open())
    ori = aud["orientation_reversing"]
    assert len(ori) == 165, f"Expected 165 ori-rev entries, got {len(ori)}"
    # 1. Recompute direct beta_4*w_1^3 hits 55, 83, 87, 127 + zero edge case 85, 100
    for n in (55, 83, 87, 127):
        e = analyze_noncubic_full(sg230[str(n)], compute_full_post=True, check_integral=True)
        ref = ori[str(n)]
        assert e["ratio"] == ref["ratio"] == 2 and e["tor_fb_new"] == ref["tor_fb_new"] and e["tor_cf_new"] == ref["tor_cf_new"], (n, e, ref)
    for n in (85, 100):
        e = analyze_noncubic_full(sg230[str(n)], compute_full_post=False, check_integral=True)
        ref = ori[str(n)]
        assert e["ratio"] == ref["ratio"] == 1, (n, e, ref)
    # 2. Recompute exact naturality proofs for 72->Pbam(55), 124->C4h(83), 140->C4h(87) live
    sg72 = we.SpaceGroupModel(sg230["72"])
    r72 = prove_one_naturality(sg230, 72, make_sub72_dict(sg72), list(range(8)), (1, 1, 2), "72->Pbam(55)", check_cf_ext=False)
    sd83 = analyze_noncubic_full(sg230["83"], compute_full_post=False, check_integral=False)
    sg124 = we.SpaceGroupModel(sg230["124"])
    q124 = make_c4h_subgroup_qlist(sg124)
    r124 = prove_one_naturality(sg230, 124, sg_to_dict(sg124.subgroup(q124), 83, "C4h_sub124"), q124, (1, 1, 1), "124->C4h(83)", sub_ctx=sd83["_ctx"], check_cf_ext=False)
    sd87 = analyze_noncubic_full(sg230["87"], compute_full_post=False, check_integral=False)
    sg140 = we.SpaceGroupModel(sg230["140"])
    q140 = make_c4h_subgroup_qlist(sg140)
    r140 = prove_one_naturality(sg230, 140, sg_to_dict(sg140.subgroup(q140), 87, "C4h_sub140"), q140, (1, 1, 1), "140->C4h(87)", sub_ctx=sd87["_ctx"], check_cf_ext=False)
    assert r72["hits_active_a"] and r124["hits_active_a"] and r140["hits_active_a"]
    # 3. Verify SG 226 naturality metadata matches data/d4_audit.json
    assert ori["226"]["d4_status"] == "NAT_NONZERO_SQ1_NZ" and ori["226"]["nat_subgroup"] == "I4/m (#87)"
    assert aud["naturality"]["226"]["hits_active_a"] is True
    print("D4_KEY_LIVE_CHECK=PASS (55,83,87,127 integral hits; 85,100 integral zero; 72->55,124->83,140->87 live naturality; 226->87 verified in audit)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true", help="Compute all 165 ori-rev SGs + 4 naturality proofs + write d4_audit.json")
    ap.add_argument("--nos", nargs="+", help="Space group ranges (e.g. 1-74 147-194)")
    ap.add_argument("--naturality", action="store_true", help="Run all 4 naturality restriction proofs + res*(2*g_CF) check")
    ap.add_argument("--merge", nargs="+", help="Merge shard JSONs (+ naturality JSON) into --out")
    ap.add_argument("--nat-json", help="Naturality JSON file for --merge")
    ap.add_argument("--verify-key", action="store_true", help="Fast live re-verification for verify.sh")
    ap.add_argument("--out", help="Output JSON path")
    args = ap.parse_args()

    sg230 = sgh.build_all_230()
    sg_res = json.load((DATA / "sg230_results.json").open())

    if args.verify_key:
        verify_key(sg230)
        return
    if args.all:
        assert args.out
        raw = run_batch(sg230, sg_res, list(range(1, 231)))
        nat = run_all_naturality(sg230, check_cf_ext=True)
        assemble_d4_audit(sg230, sg_res, raw, nat, args.out)
        return
    if args.nos:
        assert args.out
        raw = run_batch(sg230, sg_res, parse_nos(args.nos))
        Path(args.out).write_text(json.dumps(raw, indent=2), encoding="utf-8")
        return
    if args.naturality:
        assert args.out
        nat = run_all_naturality(sg230, check_cf_ext=True)
        Path(args.out).write_text(json.dumps(nat, indent=2), encoding="utf-8")
        return
    if args.merge:
        assert args.out and args.nat_json
        raw = {}
        for p in args.merge:
            raw.update(json.load(open(p)))
        nat = json.load(open(args.nat_json))
        assemble_d4_audit(sg230, sg_res, raw, nat, args.out)
        return
    ap.print_help()
    sys.exit(1)


if __name__ == "__main__":
    main()
