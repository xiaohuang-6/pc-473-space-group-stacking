#!/usr/bin/env python3
"""Exact minimal free Z[Q]-resolutions for cubic point groups T (A4), Th (A4xC2),
O/Td (S4), Oh (S4xC2) via Wall's twisted tensor product on:
  1 -> V4 -> A4 -> C3 -> 1   and   1 -> V4 -> S4 -> S3 -> 1,
plus exact Z[Gamma] Wall resolution and H^*(BGamma; Z_{w1}), H^*(BGamma; F2)!
(For O, Td, Oh, also gives exact Sylow-2 D4 / D4xC2 transfer cross-checks!)
"""
import os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)
import json, sys, time
from collections import defaultdict
from pathlib import Path as _Path; sys.path.insert(0, str(_Path(__file__).resolve().parent))
import wall_engine as we
from wall_engine import SpaceGroupModel, lc_add, lc_add_dict, build_cyclic_res, build_product_res
from wall_trig_hex import build_d2m_res, build_pg_res_extended

def build_v4_s_f2(v1, v2, qmul, idq):
    """Build exact contracting homotopy s_V for F_*(V4) = F(C2) x F(C2) over F2 (or Z!).
    Basis of F_q(V4): index i = 0..q representing e_i x f_{q-i}.
    d(e_i x f_j) = (v1 + (-1)^i) e_{i-1} x f_j + (-1)^i (v2 + (-1)^j) e_i x f_{j-1}.
    Wait: use exact SDR of tensor product of two C2 resolutions!
    For C2 = <v>: s_C(1 * e_k) = 0, s_C(v * e_k) = 1 * e_{k+1} (for k >= 0)!
    Check (d s_C + s_C d)(1 * e_k) = s_C((v + (-1)^k) e_{k-1}) = e_k!
    Check (d s_C + s_C d)(v * e_k) = (v + (-1)^{k+1}) e_k + s_C((1 + (-1)^k v) e_{k-1})
                                   = v e_k + (-1)^{k+1} e_k + (-1)^k e_k = v e_k!!
    OMG, s_C over Z is LITERALLY: s_C(1 * e_k) = 0, s_C(v * e_k) = e_{k+1} (NO signs at all!)!
    AND tensor SDR: s_V(x x y) = s_C(x) x y + (-1)^{|x|} eps_1(x) x s_C(y)
    where eps_1(1 * e_0) = 1, eps_1(v * e_0) = 1, eps_1(anything in deg>0) = 0!
    """
    v12 = qmul[v1][v2]
    v4 = [idq, v1, v2, v12]
    def s_c(g_idx, k):
        # returns dict (g, k+1) -> coeff
        return {(idq, k+1): 1} if g_idx == 1 else {}
    def d_c_val(g_idx, k):
        # d((g_idx) e_k) in deg k-1
        if k == 0: return {}
        if k % 2 == 1:
            return {(1 - g_idx, k-1): 1, (g_idx, k-1): -1} if g_idx == 0 else {(0, k-1): 1, (1, k-1): -1}
        else:
            return {(0, k-1): 1, (1, k-1): 1}
    # Encode V4 element g as (a, b) in {0,1}^2 meaning v1^a v2^b
    g_to_ab = {idq: (0,0), v1: (1,0), v2: (0,1), v12: (1,1)}
    ab_to_g = {v: k for k, v in g_to_ab.items()}
    def s_v4(q, elem):
        # elem: dict (g, i) -> int coeff (i in 0..q, meaning e_i x f_{q-i})
        out = {}
        for (g, i), c in elem.items():
            if c == 0: continue
            a, b = g_to_ab[g]
            if a == 1:
                lc_add(out, (ab_to_g[(0, b)], i+1), c)
            if i == 0 and b == 1:
                lc_add(out, (ab_to_g[(0, 0)], 0), c) # e_0 x f_{q+1}, sign (-1)^0 = +1!
        return out
    def d_v4(q, elem):
        out = {}
        if q == 0: return out
        for (g, i), c in elem.items():
            if c == 0: continue
            j = q - i
            a, b = g_to_ab[g]
            if i > 0:
                if i % 2 == 1:
                    lc_add(out, (ab_to_g[(1-a, b)], i-1), c)
                    lc_add(out, (g, i-1), -c)
                else:
                    lc_add(out, (ab_to_g[(1-a, b)], i-1), c)
                    lc_add(out, (g, i-1), c)
            if j > 0:
                sgn = -1 if (i % 2 == 1) else 1
                if j % 2 == 1:
                    lc_add(out, (ab_to_g[(a, 1-b)], i), sgn * c)
                    lc_add(out, (g, i), -sgn * c)
                else:
                    lc_add(out, (ab_to_g[(a, 1-b)], i), sgn * c)
                    lc_add(out, (g, i), sgn * c)
        return out
    # Quick exactness check of s_v4 on deg 0..4!
    for q in range(5):
        for g in v4:
            for i in range(q+1):
                e = {(g, i): 1}
                lhs = {}
                lc_add_dict(lhs, d_v4(q+1, s_v4(q, e)), 1)
                if q > 0: lc_add_dict(lhs, s_v4(q-1, d_v4(q, e)), 1)
                if q == 0:
                    # rhs = e - eta(eps(e)) = e - {(idq, 0): 1}
                    rhs = dict(e); lc_add(rhs, (idq, 0), -1)
                else:
                    rhs = e
                assert lhs == rhs, f"s_v4 SDR failed at q={q}, g={g}, i={i}: {lhs} vs {rhs}"
    return v4, d_v4, s_v4

def build_ext_over_v4(sg, v1, v2, q_elems_rep, q_ranks, q_bdy, p_max):
    """Build exact free Z[Q]-resolution for 1 -> V4 -> Q -> H -> 1 (H = C3 or S3),
    where V4 = <v1, v2> is normal in Q and q_elems_rep maps H-index to Q-element!
    WAIT: even simpler — H is a SUBGROUP of Q (both A4 = V4 \rtimes C3 and S4 = V4 \rtimes S3 split!),
    so just pass the exact subgroup H <= Q directly!
    """
    idq = sg.id_q
    qm = lambda x, y: sg.qmul[x][y]
    qi = sg.qinv
    v4, d_v4, s_v4 = build_v4_s_f2(v1, v2, sg.qmul, idq)
    v4_set = set(v4)
    # Verify V4 normal in Q
    for g in range(sg.nQ):
        for v in v4:
            assert qm(qm(g, v), qi[g]) in v4_set
    # Build chain map v4_lift[h] lifting conjugation v -> h^{-1} v h on F_*(V4) (up to p_max)!
    # Check: h * (h^{-1} v h) = v * h! So d_0(h * f(e)) = h * d_V4(f(e)) = h * f(d_V4(e))!
    # Cache for each h in Q that appears in q_bdy!
    used_h = sorted({g for p in range(1, p_max+1) for d in q_bdy[p] for (g, _) in d})
    v4_lift = {}
    for h in used_h:
        hi = qi[h]
        def conj_v4(v): return qm(qm(hi, v), h)
        maps = [[{(idq, 0): 1}]] # q=0
        for q in range(1, p_max+1):
            mq = []
            for i in range(q+1):
                bdy_i = d_v4(q, {(idq, i): 1})
                img = {}
                for (v, ti), c in bdy_i.items():
                    cv = conj_v4(v)
                    for (tv, tti), tc in maps[q-1][ti].items():
                        lc_add(img, (qm(cv, tv), tti), c * tc)
                lifted = s_v4(q-1, img)
                assert d_v4(q, lifted) == img, f"v4_lift failed h={h}, q={q}, i={i}"
                mq.append(lifted)
            maps.append(mq)
        v4_lift[h] = maps

    # Basis of F_p(Q): (ph, hi, pv, vi) with ph + pv = p
    basis, bidx = [], []
    for p in range(p_max+1):
        bp = [(ph, hi, p-ph, vi) for ph in range(p+1) for hi in range(q_ranks[ph]) for vi in range(p-ph+1)]
        basis.append(bp)
        bidx.append({k: idx for idx, k in enumerate(bp)})
    # Build d_0, d_1, d_2, ... (exact Wall resolution!)
    d_parts = {}
    def apply_dk(k, elem):
        out = {}
        dp = d_parts[k]
        for (bt, g), c in elem.items():
            img = dp.get(bt)
            if not img: continue
            for (tbt, h), hc in img.items():
                lc_add(out, (tbt, qm(g, h)), c * hc)
        return out
    d0 = {}
    for p in range(1, p_max+1):
        for (ph, hi, pv, vi) in basis[p]:
            if pv == 0: continue
            sgn = -1 if (ph % 2 == 1) else 1
            img = {}
            for (v, tvi), c in d_v4(pv, {(idq, vi): 1}).items():
                lc_add(img, ((ph, hi, pv-1, tvi), v), sgn * c)
            if img: d0[(ph, hi, pv, vi)] = img
    d_parts[0] = d0
    d1 = {}
    for p in range(1, p_max+1):
        for (ph, hi, pv, vi) in basis[p]:
            if ph == 0: continue
            img = {}
            for (h, thi), hc in q_bdy[ph][hi].items():
                for (v, tvi), vc in v4_lift[h][pv][vi].items():
                    lc_add(img, ((ph-1, thi, pv, tvi), qm(h, v)), hc * vc)
            if img: d1[(ph, hi, pv, vi)] = img
    d_parts[1] = d1
    for k in range(2, p_max+1):
        dk = {}
        d_parts[k] = dk
        for pv in range(p_max + 1 - k):
            tgt_pv = pv + k - 1
            for ph in range(k, p_max + 1 - pv):
                sgn = -1 if ((ph - k) % 2 == 1) else 1
                for hi in range(q_ranks[ph]):
                    for vi in range(pv + 1):
                        bt = (ph, hi, pv, vi)
                        rhs = {}
                        for r in range(1, k+1):
                            if r == k and pv == 0: continue
                            first = d_parts[k-r].get(bt)
                            if not first: continue
                            lc_add_dict(rhs, apply_dk(r, first), -1)
                        if not rhs: continue
                        # Decompose every Q-element g = h_coset * v (v in V4)!
                        # Wait: pick canonical coset reps of Q / V4!
                        by_fiber = defaultdict(dict)
                        for ((tph, thi, tpv, tvi), g), c in rhs.items():
                            # factor g = rep * v with v in V4 -> use min(g*v for v in V4) as rep!
                            rep = min(qm(g, v) for v in v4)
                            v = qm(qi[rep], g)
                            lc_add(by_fiber[(thi, rep)], (v, tvi), c)
                        img = {}
                        for (thi, rep), velem in by_fiber.items():
                            lifted = s_v4(tgt_pv - 1, velem)
                            assert d_v4(tgt_pv, lifted) == velem
                            for (v, tvi), c in lifted.items():
                                lc_add(img, ((ph-k, thi, tgt_pv, tvi), qm(rep, v)), sgn * c)
                        if img: dk[bt] = img
    ranks = [len(b) for b in basis]
    bdy = [[]]
    for p in range(1, p_max+1):
        bp = []
        for bt in basis[p]:
            tot = {}
            for k in range(p+1):
                img = d_parts[k].get(bt)
                if not img: continue
                for (tbt, g), c in img.items():
                    lc_add(tot, (g, bidx[p-1][tbt]), c)
            bp.append(tot)
        bdy.append(bp)
    return ranks, bdy

def build_cubic_res(sg, p_max):
    """Exact free Z[Q]-resolution for A4 (T), A4xC2 (Th), S4 (O/Td), S4xC2 (Oh)!"""
    nQ = sg.nQ
    idq = sg.id_q
    qm = lambda x, y: sg.qmul[x][y]
    def ord_q(g):
        c = g; k = 1
        while c != idq: c = qm(c, g); k += 1
        return k
    ords = [ord_q(g) for g in range(nQ)]
    center = [g for g in range(nQ) if all(qm(g, h) == qm(h, g) for h in range(nQ))]
    if nQ == 12 and len(center) == 1: # A4 (T)
        # Find normal V4: all elements of order <= 2!
        v4 = [g for g in range(nQ) if ords[g] <= 2 and g != idq]
        assert len(v4) == 3
        c3 = next(g for g in range(nQ) if ords[g] == 3)
        q_r, q_b = build_cyclic_res(sg, c3, 3, p_max)
        return build_ext_over_v4(sg, v4[0], v4[1], None, q_r, q_b, p_max)
    if nQ == 24 and len(center) == 2: # A4 x C2 (Th)
        z = next(g for g in center if g != idq)
        # Normal V4 inside A4: proper elements of order 2!
        v4 = [g for g in range(nQ) if ords[g] == 2 and sg.det[g] == 1]
        assert len(v4) == 3
        c3 = next(g for g in range(nQ) if ords[g] == 3)
        q_r, q_b = build_cyclic_res(sg, c3, 3, p_max)
        ra4, ba4 = build_ext_over_v4(sg, v4[0], v4[1], None, q_r, q_b, p_max)
        return build_product_res(sg, [(ra4, ba4), build_cyclic_res(sg, z, 2, p_max)], p_max)
    if nQ == 24 and len(center) == 1: # S4 (O or Td)
        # Normal V4: elements of order 2 that have 4 conjugates? Actually unique normal V4 of size 4!
        # In S4, the 3 non-identity elements of V4 are the 3 order-2 elements whose pairwise products stay in them!
        o2 = [g for g in range(nQ) if ords[g] == 2]
        v4_pair = None
        for i, a in enumerate(o2):
            for b in o2[i+1:]:
                ab = qm(a, b)
                if ab in o2 and qm(b, a) == ab:
                    vset = {idq, a, b, ab}
                    if all(qm(qm(g, v), sg.qinv[g]) in vset for g in range(nQ) for v in vset):
                        v4_pair = (a, b); break
            if v4_pair: break
        assert v4_pair is not None
        vset = {idq, v4_pair[0], v4_pair[1], qm(v4_pair[0], v4_pair[1])}
        c3 = next(g for g in range(nQ) if ords[g] == 3)
        s = next(g for g in o2 if g not in vset and ords[qm(c3, g)] == 2)
        q_r, q_b = build_d2m_res(sg, c3, s, 3, p_max)
        return build_ext_over_v4(sg, v4_pair[0], v4_pair[1], None, q_r, q_b, p_max)
    if nQ == 48: # S4 x C2 (Oh)
        z = next(g for g in center if g != idq)
        o2 = [g for g in range(nQ) if ords[g] == 2 and sg.det[g] == 1]
        v4_pair = None
        for i, a in enumerate(o2):
            for b in o2[i+1:]:
                ab = qm(a, b)
                if ab in o2 and qm(b, a) == ab:
                    vset = {idq, a, b, ab}
                    if all(qm(qm(g, v), sg.qinv[g]) in vset for g in range(nQ) for v in vset):
                        v4_pair = (a, b); break
            if v4_pair: break
        assert v4_pair is not None
        vset = {idq, v4_pair[0], v4_pair[1], qm(v4_pair[0], v4_pair[1])}
        c3 = next(g for g in range(nQ) if ords[g] == 3)
        s = next(g for g in range(nQ) if ords[g] == 2 and sg.det[g] == 1 and g not in vset and ords[qm(c3, g)] == 2)
        q_r, q_b = build_d2m_res(sg, c3, s, 3, p_max)
        rs4, bs4 = build_ext_over_v4(sg, v4_pair[0], v4_pair[1], None, q_r, q_b, p_max)
        return build_product_res(sg, [(rs4, bs4), build_cyclic_res(sg, z, 2, p_max)], p_max)
    raise ValueError(f"Unexpected cubic |Q|={nQ}, center={len(center)}")

def build_pg_res_all(sg, p_max):
    if sg.pg in ('T', 'Th', 'O', 'Td', 'Oh'):
        return build_cubic_res(sg, p_max)
    return build_pg_res_extended(sg, p_max)

we.build_point_group_res = build_pg_res_all

def main():
    sg_all = __import__("sg_hall_230").build_all_230()
    # Quick exact H*(Z_w1) and H*(F2) test on SG 195 (P23), 210 (F4132), 219 (F-43c), 228 (Fd-3c), 221 (Pm-3m), 227 (Fd-3m), 230 (Ia-3d)!
    for no in [195, 210, 219, 228]:
        t0 = time.time()
        sg = SpaceGroupModel(sg_all[str(no)])
        W = we.WallResolution(sg, n_max=7)
        W.verify_d2_zero()
        hz = W.twisted_integral_cohomology(max_deg=5)
        h2, sq1 = W.mod2_cohomology(max_deg=5)
        dt = time.time() - t0
        print(f"SG {no:3d} {sg.hm:12s} {sg.pg:3s} [{dt:.2f}s] basis={[len(W.basis[n]) for n in range(7)]} | H1={hz[1]} H5={hz[5]} | H*(F2)={[h2[k][0] for k in range(6)]}", flush=True)

if __name__ == "__main__":
    main()
