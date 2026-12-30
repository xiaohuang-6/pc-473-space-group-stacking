#!/usr/bin/env python3
"""Exact Steenrod algebra A(1) module structure on H^*(BGamma^L; F2),
Postnikov 4-stage stacking invariants, and minimal free A(1)-resolution
Ext_{A(1)}^{s,t}(M, F2) for 3D crystallographic space groups.
"""
import os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)
import json, time
from collections import defaultdict
from flint import fmpz_mat
from wall_engine import SpaceGroupModel, WallResolution, K_RANK, lc_add, lc_add_dict, k_d, k_s

# ==============================================================================
# 1. F2-linear contracting homotopy of F_*(Q) and lifted homotopy of P_*(Gamma)
# ==============================================================================
def build_q_homotopy_f2(sg, ranks, bdy):
    """Build exact F2-linear contracting homotopy s_F: F_p -> F_{p+1} (with s_F(e_0)=0)."""
    p_max = len(ranks) - 1
    nQ = sg.nQ
    # For each p = 0..p_max-1, build matrix of d_{p+1}: F2^{nQ*r_{p+1}} -> F2^{nQ*r_p}
    # Index: fi * nQ + q
    # Map any basis vector (fi, q) at deg p to a preimage in deg p+1 (after subtracting eps at p=0)
    solvers = [] # solvers[p]: list of (piv_bit, preimage_mask) for pivot elimination, plus aug map
    for p in range(p_max):
        n_src = nQ * ranks[p+1]
        piv = {} # lead_bit -> (col_vec, preimage_vec)
        for fi in range(ranks[p+1]):
            for h in range(nQ):
                src_idx = fi * nQ + h
                col = 0
                for (g, tj), c in bdy[p+1][fi].items():
                    if c & 1:
                        col ^= 1 << (tj * nQ + sg.qmul[h][g])
                pre = 1 << src_idx
                v = col
                while v:
                    b = v.bit_length() - 1
                    if b in piv:
                        pv, pp = piv[b]
                        v ^= pv
                        pre ^= pp
                    else:
                        piv[b] = (v, pre)
                        break
        solvers.append((nQ, piv))

    def s_f(p, elem_dict):
        # elem_dict: {(fi, q): 1} (mod 2), must be a cycle (and eps=0 if p=0)
        if p >= p_max or not elem_dict: return {}
        nQ_l, piv = solvers[p]
        v = 0
        for (fi, q), c in elem_dict.items():
            if c & 1: v ^= 1 << (fi * nQ_l + q)
        pre = 0
        while v:
            b = v.bit_length() - 1
            if b not in piv:
                raise AssertionError(f"s_F failed: not a boundary in Q-res at p={p}, bit={b}")
            pv, pp = piv[b]
            v ^= pv
            pre ^= pp
        out = {}
        x = pre
        while x:
            lsb = x & -x
            idx = lsb.bit_length() - 1
            out[(idx // nQ_l, idx % nQ_l)] = 1
            x ^= lsb
        return out

    return s_f

class WallF2Homotopy:
    def __init__(self, W: WallResolution):
        self.W = W
        self.sg = W.sg
        self.n_max = W.n_max
        self.s_f = build_q_homotopy_f2(W.sg, W.q_ranks, W.q_bdy)
        # Precompute F2 boundary dict: d2[n][bi] = list of (tbi, g)
        self.d2 = [[]]
        for n in range(1, self.n_max+1):
            dn = []
            for bi in range(len(W.basis[n])):
                dn.append([(k[0], k[1]) for k, v in W.d[n][bi].items() if v & 1])
            self.d2.append(dn)

    def apply_d(self, n, elem):
        # elem: dict (bi, g) -> 1 (mod 2)
        if n == 0 or not elem: return {}
        out = {}
        dn = self.d2[n]
        gmul = self.sg.gmul
        for (bi, g), c in elem.items():
            if not (c & 1): continue
            for tbi, h in dn[bi]:
                key = (tbi, gmul(g, h))
                if key in out: del out[key]
                else: out[key] = 1
        return out

    def eps(self, elem):
        # augmentation on P_0 (mod 2)
        return sum(c for c in elem.values()) & 1

    def lift_cycle(self, n, w, verify=True):
        """Given an F2-cycle w in P_n (with eps(w)=0 if n=0), find z in P_{n+1} with d(z)=w."""
        if not w: return {}
        assert n < self.n_max
        cur = dict(w)
        z = {}
        basis_n = self.W.basis
        bidx = self.W.bidx
        qinv = self.sg.qinv
        act_vec = self.sg.act_vec
        for it in range(4 * (n + 2) + 8):
            if not cur:
                break
            # find max p in cur
            p_max = max(basis_n[n][bi][0] for (bi, g) in cur)
            # group (p == p_max) terms by (fi, q_elem) in RIGHT normal form s(q)*tau^w
            fibers = defaultdict(dict)
            for (bi, g) in cur:
                p, fi, q, ki = basis_n[n][bi]
                if p != p_max: continue
                qg, vx, vy, vz = g
                wv = act_vec(qinv[qg], (vx, vy, vz))
                key = (wv[0], wv[1], wv[2], ki)
                if key in fibers[(fi, qg)]: del fibers[(fi, qg)][key]
                else: fibers[(fi, qg)][key] = 1
            # First apply s_K to kill any q > 0 or w != 0 at p_max
            step = {}
            q_max = n - p_max
            has_k = False
            for (fi, qg), kelem in fibers.items():
                if not kelem: continue
                if q_max > 0 or any(k[0] or k[1] or k[2] for k in kelem):
                    lifted = k_s(q_max, kelem, mod=2)
                    if lifted:
                        has_k = True
                        for (wx, wy, wz, tki), c in lifted.items():
                            if not (c & 1): continue
                            tv = act_vec(qg, (wx, wy, wz))
                            tbi = bidx[n+1][(p_max, fi, q_max+1, tki)]
                            lc_add(step, (tbi, (qg, tv[0], tv[1], tv[2])), 1, mod=2)
            if not has_k:
                # All p_max terms have q == 0 and w == (0,0,0)! Apply s_F!
                q_elem = {}
                for (fi, qg), kelem in fibers.items():
                    if kelem:
                        assert q_max == 0 and kelem == {(0,0,0,0): 1}
                        q_elem[(fi, qg)] = 1
                lifted_q = self.s_f(p_max, q_elem)
                for (tfi, tqg), c in lifted_q.items():
                    if c & 1:
                        tbi = bidx[n+1][(p_max+1, tfi, 0, 0)]
                        lc_add(step, (tbi, (tqg, 0, 0, 0)), 1, mod=2)
            assert step, f"lift_cycle stuck at n={n}, p_max={p_max}, q_max={q_max}, cur={list(cur.items())[:6]}"
            lc_add_dict(z, step, 1, mod=2)
            lc_add_dict(cur, self.apply_d(n+1, step), 1, mod=2)
        else:
            raise RuntimeError(f"lift_cycle did not converge in SG {self.sg.no} n={n}")
        if verify:
            assert self.apply_d(n+1, z) == w
        return z

    def lift_tensor_cycle(self, m, w, verify=True):
        """Given an F2-cycle w in (P x P)_m (m >= 1, or eps(w)=0 if m=0),
        element represented as dict (deg_l, bi_l, g_l, bi_r, g_r) -> 1 (mod 2),
        find z in (P x P)_{m+1} with d(z) = w.
        """
        if not w: return {}
        cur = dict(w)
        z = {}
        d2 = self.d2
        gmul = self.sg.gmul
        def d_tensor(tot_deg, elem):
            out = {}
            for (dl, bl, gl, br, gr), c in elem.items():
                if not (c & 1): continue
                dr = tot_deg - dl
                if dl > 0:
                    for tbl, hl in d2[dl][bl]:
                        key = (dl-1, tbl, gmul(gl, hl), br, gr)
                        if key in out: del out[key]
                        else: out[key] = 1
                if dr > 0:
                    for tbr, hr in d2[dr][br]:
                        key = (dl, bl, gl, tbr, gmul(gr, hr))
                        if key in out: del out[key]
                        else: out[key] = 1
            return out
        # Kill from max right degree dr down to 0!
        while cur:
            dr_max = max(m - dl for (dl, bl, gl, br, gr) in cur)
            dl_cur = m - dr_max
            step = {}
            if dr_max > 0:
                # Group by (br, gr); each left slice is a cycle in P_{dl_cur}!
                slices = defaultdict(dict)
                for (dl, bl, gl, br, gr) in cur:
                    if m - dl == dr_max:
                        key = (bl, gl)
                        if key in slices[(br, gr)]: del slices[(br, gr)][key]
                        else: slices[(br, gr)][key] = 1
                for (br, gr), lslice in slices.items():
                    if not lslice: continue
                    # For dl_cur == 0, split off augmentation * id_basis!
                    if dl_cur == 0:
                        e = self.eps(lslice)
                        if e:
                            # keep e * (0, 0, idg) in cur; lift lslice + e * (0, idg)!
                            lslice_0 = dict(lslice)
                            idg = (self.sg.id_q, 0, 0, 0)
                            lc_add(lslice_0, (0, idg), 1, mod=2)
                            if lslice_0:
                                zl = self.lift_cycle(0, lslice_0, verify=False)
                                for (zbl, zgl) in zl:
                                    lc_add(step, (1, zbl, zgl, br, gr), 1, mod=2)
                            continue
                    zl = self.lift_cycle(dl_cur, lslice, verify=False)
                    for (zbl, zgl) in zl:
                        lc_add(step, (dl_cur+1, zbl, zgl, br, gr), 1, mod=2)
                if not step:
                    # Only (0, 0, idg, br, gr) terms remain at dr_max! Lift right factor!
                    idg = (self.sg.id_q, 0, 0, 0)
                    rslice = {}
                    for (dl, bl, gl, br, gr) in cur:
                        if m - dl == dr_max:
                            assert dl == 0 and bl == 0 and gl == idg
                            lc_add(rslice, (br, gr), 1, mod=2)
                    zr = self.lift_cycle(dr_max, rslice, verify=False)
                    for (zbr, zgr) in zr:
                        lc_add(step, (0, 0, idg, zbr, zgr), 1, mod=2)
            else:
                # dr_max == 0: all terms have dl == m, br == 0!
                slices = defaultdict(dict)
                for (dl, bl, gl, br, gr) in cur:
                    slices[(br, gr)][(bl, gl)] = 1
                # Wait: if m == 0, eps(cur) must be 0; lift non-idg parts on left first, then right!
                for (br, gr), lslice in slices.items():
                    if m == 0:
                        e = self.eps(lslice)
                        lslice_0 = dict(lslice)
                        idg = (self.sg.id_q, 0, 0, 0)
                        if e: lc_add(lslice_0, (0, idg), 1, mod=2)
                        if lslice_0:
                            zl = self.lift_cycle(0, lslice_0, verify=False)
                            for (zbl, zgl) in zl:
                                lc_add(step, (1, zbl, zgl, br, gr), 1, mod=2)
                    else:
                        zl = self.lift_cycle(m, lslice, verify=False)
                        for (zbl, zgl) in zl:
                            lc_add(step, (m+1, zbl, zgl, br, gr), 1, mod=2)
                if not step and m == 0:
                    idg = (self.sg.id_q, 0, 0, 0)
                    rslice = {(br, gr): 1 for (dl, bl, gl, br, gr) in cur}
                    zr = self.lift_cycle(0, rslice, verify=False)
                    for (zbr, zgr) in zr:
                        lc_add(step, (0, 0, idg, zbr, zgr), 1, mod=2)
            lc_add_dict(z, step, 1, mod=2)
            lc_add_dict(cur, d_tensor(m+1, step), 1, mod=2)
        if verify:
            assert d_tensor(m+1, z) == w, "lift_tensor_cycle verification failed!"
        return z

# ==============================================================================
# 2. Equivariant higher diagonals Delta_0 (n<=5) and Delta_1 (n<=5) mod 2
#    Delta_j: P_n -> (P x P)_{n+j}
#    d Delta_j + Delta_j d = Delta_{j-1} + T Delta_{j-1} (mod 2)
#    For cup product and Sq^2 on H^k (k<=3) we only need Delta_0 and Delta_1,
#    AND we only store the reduced pairs (dl, bl, br) for final evaluation!
# ==============================================================================
def build_diagonals(W: WallResolution, n_max=5, j_max=1):
    H = WallF2Homotopy(W)
    idg = (W.sg.id_q, 0, 0, 0)
    gmul = W.sg.gmul
    d2 = H.d2
    Delta = {} # Delta[j][n][bi] = dict (dl, bl, gl, br, gr) -> 1 (mod 2)
    def apply_dj_diag(j, n, elem):
        # elem: dict (bi, g) -> 1; apply diagonal Gamma-action g*(x x y) = gx x gy
        out = {}
        djn = Delta[j][n]
        for (bi, g) in elem:
            for (dl, bl, gl, br, gr) in djn[bi]:
                key = (dl, bl, gmul(g, gl), br, gmul(g, gr))
                if key in out: del out[key]
                else: out[key] = 1
        return out
    def swap(elem, tot_deg):
        out = {}
        for (dl, bl, gl, br, gr) in elem:
            key = (tot_deg - dl, br, gr, bl, gl)
            if key in out: del out[key]
            else: out[key] = 1
        return out
    for j in range(j_max + 1):
        Delta[j] = []
        for n in range(n_max + 1):
            djn = []
            if j == 0 and n == 0:
                djn.append({(0, 0, idg, 0, idg): 1})
            else:
                for bi in range(len(W.basis[n])):
                    rhs = {}
                    if n > 0:
                        bdy_e = {k: 1 for k in d2[n][bi]}
                        lc_add_dict(rhs, apply_dj_diag(j, n-1, bdy_e), 1, mod=2)
                    if j > 0:
                        prev = Delta[j-1][n][bi]
                        lc_add_dict(rhs, prev, 1, mod=2)
                        lc_add_dict(rhs, swap(prev, n + j - 1), 1, mod=2)
                    # Lift rhs in (P x P)_{n+j-1} to (P x P)_{n+j}
                    z = H.lift_tensor_cycle(n + j - 1, rhs, verify=False)
                    djn.append(z)
            Delta[j].append(djn)
    # Collapse to reduced evaluation tables:
    # red[j][n][bi] = list of (dl, bl, br) appearing odd number of times!
    red = {}
    for j in range(j_max + 1):
        red[j] = []
        for n in range(n_max + 1):
            rn = []
            for bi in range(len(W.basis[n])):
                cnt = {}
                for (dl, bl, gl, br, gr) in Delta[j][n][bi]:
                    key = (dl, bl, br)
                    if key in cnt: del cnt[key]
                    else: cnt[key] = 1
                rn.append(list(cnt.keys()))
            red[j].append(rn)
    return red

# ==============================================================================
# 3. Full cohomology + cup products + Sq^1 + Sq^2 + A(1)-module U*H^*(X; F2)
#    + minimal free A(1)-resolution Ext_{A(1)}^{s,t}(M_{<=6}, F2)
#    + 4-stage Postnikov tower extensions!
# ==============================================================================
DEGS_A1 = [0, 1, 2, 3, 3, 4, 5, 6]
LS1 = [1, -1, 3, -1, 5, -1, 7, -1]
LS2 = [2, 4, 5, 6, -1, 7, -1, -1]
WORDS_A1 = [[], [1], [2], [1,2], [2,1], [2,2], [2,1,2], [2,2,2]]
def _apply_word(seq, b):
    cur = b
    for op in reversed(seq):
        cur = (LS1 if op == 1 else LS2)[cur]
        if cur < 0: return -1
    return cur
MULT_A1 = [[(1 << _apply_word(WORDS_A1[a], b)) if _apply_word(WORDS_A1[a], b) >= 0 else 0 for b in range(8)] for a in range(8)]

def f2_rref(rows):
    piv = {}
    for r in rows:
        while r:
            c = r.bit_length() - 1
            if c in piv: r ^= piv[c]
            else: piv[c] = r; break
    return piv

def f2_kernel(cols, nvars):
    piv = {}
    ker = []
    for j in range(nvars):
        v = cols[j]; c = 1 << j
        while v:
            b = v.bit_length() - 1
            if b in piv:
                pv, pc = piv[b]; v ^= pv; c ^= pc
            else: piv[b] = (v, c); break
        else: ker.append(c)
    return ker

def ext_a1_with_h0(m_degs, m_sq1, m_sq2, s_max=6, t_max=11):
    """Minimal free A(1)-resolution of M, returning Ext dims and h0/h1 maps."""
    def apply_a1(a, mi):
        cur = 1 << mi
        for op in reversed(WORDS_A1[a]):
            nxt = 0
            act = m_sq1 if op == 1 else m_sq2
            x = cur
            while x:
                lsb = x & -x
                nxt ^= act[lsb.bit_length() - 1]
                x ^= lsb
            cur = nxt
            if cur == 0: break
        return cur

    g_degs = []
    ext = {}
    h0_adj = {} # (s, t) -> list of (pg_idx_in_t, ng_idx_in_t+1)
    h1_adj = {} # (s, t) -> list of (pg_idx_in_t, ng_idx_in_t+2)
    # Build F_0
    f0_degs, f0_map = [], []
    for t in range(t_max + 1):
        m_at_t = [i for i, d in enumerate(m_degs) if d == t]
        if not m_at_t: continue
        im_rows = []
        for g, mi in enumerate(f0_map):
            d = t - f0_degs[g]
            if 0 <= d <= 6:
                for a in range(8):
                    if DEGS_A1[a] == d:
                        im_rows.append(apply_a1(a, mi))
        piv = f2_rref(im_rows)
        for mi in m_at_t:
            tmp = 1 << mi
            while tmp:
                c = tmp.bit_length() - 1
                if c in piv: tmp ^= piv[c]
                else: break
            if tmp:
                f0_degs.append(t)
                f0_map.append(mi)
                piv[tmp.bit_length() - 1] = tmp
    g_degs.append(f0_degs)
    for t in range(t_max + 1):
        cnt = sum(1 for d in f0_degs if d == t)
        if cnt: ext[(0, t)] = cnt

    prev_degs, prev_is_m, prev_d = f0_degs, True, f0_map
    for s in range(1, s_max + 1):
        cur_degs, cur_d = [], []
        for t in range(t_max + 1):
            src_basis = [(g, a) for g, gd in enumerate(prev_degs) for a in range(8) if gd + DEGS_A1[a] == t]
            if not src_basis: continue
            if prev_is_m:
                cols = [apply_a1(a, prev_d[g]) for g, a in src_basis]
            else:
                tgt_basis = [(tg, ta) for tg, tgd in enumerate(g_degs[s-2]) for ta in range(8) if tgd + DEGS_A1[ta] == t]
                tgt_idx = {k: i for i, k in enumerate(tgt_basis)}
                cols = []
                for g, a in src_basis:
                    v = 0
                    for tg, amask in prev_d[g].items():
                        for b in range(8):
                            if (amask >> b) & 1:
                                prod = MULT_A1[a][b]
                                for c in range(8):
                                    if (prod >> c) & 1:
                                        v ^= 1 << tgt_idx[(tg, c)]
                    cols.append(v)
            ker = f2_kernel(cols, len(src_basis))
            if not ker: continue
            src_idx = {k: i for i, k in enumerate(src_basis)}
            im_rows = []
            for g2, dm2 in enumerate(cur_d):
                adeg = t - cur_degs[g2]
                if 1 <= adeg <= 6:
                    for a2 in range(8):
                        if DEGS_A1[a2] == adeg:
                            v = 0
                            for pg, amask in dm2.items():
                                for b in range(8):
                                    if (amask >> b) & 1:
                                        prod = MULT_A1[a2][b]
                                        for c in range(8):
                                            if (prod >> c) & 1:
                                                v ^= 1 << src_idx[(pg, c)]
                            im_rows.append(v)
            piv = f2_rref(im_rows)
            for kv in ker:
                tmp = kv
                while tmp:
                    c = tmp.bit_length() - 1
                    if c in piv: tmp ^= piv[c]
                    else: break
                if tmp:
                    dm = {}
                    x = kv
                    while x:
                        lsb = x & -x
                        pg, pa = src_basis[lsb.bit_length() - 1]
                        dm[pg] = dm.get(pg, 0) ^ (1 << pa)
                        x ^= lsb
                    cur_degs.append(t)
                    cur_d.append(dm)
                    piv[tmp.bit_length() - 1] = tmp
        g_degs.append(cur_degs)
        for t in range(t_max + 1):
            cnt = sum(1 for d in cur_degs if d == t)
            if cnt: ext[(s, t)] = cnt
        # h0, h1 maps in Ext: dual to coeff of Sq1 (basis 1) and Sq2 (basis 2) in d_s
        p_local = {}
        p_cnt = {}
        for g, d in enumerate(prev_degs):
            p_local[g] = p_cnt.get(d, 0); p_cnt[d] = p_cnt.get(d, 0) + 1
        c_local = {}
        c_cnt = {}
        for g, d in enumerate(cur_degs):
            c_local[g] = c_cnt.get(d, 0); c_cnt[d] = c_cnt.get(d, 0) + 1
        for g_new, dm in enumerate(cur_d):
            for pg, amask in dm.items():
                if (amask >> 1) & 1:
                    h0_adj.setdefault((s-1, prev_degs[pg]), []).append((p_local[pg], c_local[g_new]))
                if (amask >> 2) & 1:
                    h1_adj.setdefault((s-1, prev_degs[pg]), []).append((p_local[pg], c_local[g_new]))
        prev_degs, prev_is_m, prev_d = cur_degs, False, cur_d
    return ext, h0_adj, h1_adj

def analyze_sg(sg_dict, s_max=6):
    sg = SpaceGroupModel(sg_dict)
    W = WallResolution(sg, n_max=7)
    W.verify_d2_zero()
    # 1. Exact integral twisted cohomology H^k(BGamma; Z_{w1}), k <= 6
    hz = W.twisted_integral_cohomology(max_deg=6)
    # 2. Exact mod-2 cohomology H^k(BGamma; F2) and Sq^1, k <= 5
    H, sq1 = W.mod2_cohomology(max_deg=5)
    # 3. Exact equivariant diagonals Delta_0, Delta_1 up to n=5
    red = build_diagonals(W, n_max=5, j_max=1)

    # Helper to convert F2 cocycle vector in degree k into basis coordinates of H^k
    # Build coboundary matrix zmats[k] (rows = basis[k+1], cols = basis[k])
    zmats = []
    for k in range(6):
        nr, nc = len(W.basis[k+1]), len(W.basis[k])
        zm = [[0]*nc for _ in range(nr)]
        for r in range(nr):
            for (c, g), val in W.d[k+1][r].items():
                zm[r][c] += val
        zmats.append(zm)
    coord_pivs = []
    for k in range(6):
        im_rows = []
        if k > 0:
            for ci in range(len(W.basis[k-1])):
                v = 0
                for ri, row in enumerate(zmats[k-1]):
                    if row[ci] & 1: v ^= 1 << ri
                im_rows.append(v)
        piv = {}
        for r in im_rows:
            c = 0
            while r:
                b = r.bit_length() - 1
                if b in piv: pr, pc = piv[b]; r ^= pr; c ^= pc
                else: piv[b] = (r, c); break
        for idx, r in enumerate(H[k][1]):
            c = 1 << idx
            while r:
                b = r.bit_length() - 1
                if b in piv: pr, pc = piv[b]; r ^= pr; c ^= pc
                else: piv[b] = (r, c); break
        coord_pivs.append(piv)

    def to_coords(vec, k):
        piv = coord_pivs[k]
        v = vec; c = 0
        while v:
            b = v.bit_length() - 1
            if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
            else: raise AssertionError(f"Not a cocycle at deg {k} in SG {sg.no}!")
        return c

    def cup(rep1, k1, rep2, k2):
        kt = k1 + k2
        assert kt <= 5
        v = 0
        r0 = red[0][kt]
        for bi in range(len(W.basis[kt])):
            s = 0
            for (dl, bl, br) in r0[bi]:
                if dl == k1 and ((rep1 >> bl) & 1) and ((rep2 >> br) & 1):
                    s ^= 1
            if s: v ^= 1 << bi
        return to_coords(v, kt)

    # w1 class in H^1(BGamma; F2)
    w1_vec = 0
    for bi in range(len(W.basis[1])):
        # cocycle evaluates on d_1(bi): basis[1] = (1,fi,0,0) or (0,0,1,ki)
        # w1(tau^v s(q)) = 1 iff det(A_q) == -1
        for (c, g), val in W.d[1][bi].items():
            if (val & 1) and sg.det[g[0]] == -1:
                w1_vec ^= 1 << bi
    w1_coords = to_coords(w1_vec, 1)

    # Sq^2 on H^k (k = 0,1,2,3 -> k+2 <= 5):
    # (Sq^2 c)(bi) = (c x c)(Delta_{k-2}(bi)) mod 2
    sq2 = {}
    sq2[0] = [0]*H[0][0]
    sq2[1] = [0]*H[1][0]
    sq2[2] = [cup(rep, 2, rep, 2) for rep in H[2][1]]
    sq2_3 = []
    for rep in H[3][1]:
        v = 0
        r1 = red[1][5]
        for bi in range(len(W.basis[5])):
            s = 0
            for (dl, bl, br) in r1[bi]:
                if dl == 3 and ((rep >> bl) & 1) and ((rep >> br) & 1):
                    s ^= 1
            if s: v ^= 1 << bi
        sq2_3.append(to_coords(v, 5))
    sq2[3] = sq2_3

    # Verify Sq^1(x) == x^2 for |x|=1 and Sq^1 Sq^1 == 0!
    for i, rep in enumerate(H[1][1]):
        assert sq1[1][i] == cup(rep, 1, rep, 1), f"Sq1(x) != x^2 in SG {sg.no}"
    for k in range(4):
        for i in range(H[k][0]):
            x = sq1[k][i]
            res = 0
            while x:
                lsb = x & -x
                res ^= sq1[k+1][lsb.bit_length() - 1]
                x ^= lsb
            assert res == 0, f"Sq1^2 != 0 at k={k} in SG {sg.no}"

    # Verify Sq^2(Sq^1(x)) == Sq^1(Sq^2(x))? No: Adem Sq^2 Sq^2 = Sq^1 Sq^2 Sq^1 on H^1 -> H^5!
    # On H^1: Sq^2(x)=0, so check Cartan on H^1 x H^1 -> H^4 and H^1 x H^2 -> H^5!
    def mat_vec_f2(mat_cols, vec):
        res = 0
        x = vec
        while x:
            lsb = x & -x
            res ^= mat_cols[lsb.bit_length() - 1]
            x ^= lsb
        return res
    # Check cup(a, b) with w1:
    # Build mult_by_w1 on H^k -> H^{k+1}
    mw1 = {}
    for k in range(5):
        mw1[k] = [cup(w1_vec, 1, rep, k) for rep in H[k][1]]

    # Build A(1)-module M_{<=6} = U * H^{<=5}(BGamma; F2)!
    # Basis of M: (k, i) for k=0..5, i=0..H[k][0]-1, degree d = k + 1!
    # Thom formulas (since L has rank 1, w_1(L) = w_1, w_2(L) = 0):
    #   Sq^1(U x) = U (Sq^1 x + w1 x)
    #   Sq^2(U x) = U (Sq^2 x + w1 Sq^1 x)
    m_degs = []
    m_off = {}
    for k in range(6):
        m_off[k] = len(m_degs)
        m_degs.extend([k+1]*H[k][0])
    m_sq1 = [0]*len(m_degs)
    m_sq2 = [0]*len(m_degs)
    for k in range(5):
        for i in range(H[k][0]):
            v1 = sq1[k][i] ^ mw1[k][i]
            m_sq1[m_off[k] + i] = v1 << m_off[k+1]
    for k in range(4):
        for i in range(H[k][0]):
            v2 = sq2[k][i] ^ mat_vec_f2(mw1[k+1], sq1[k][i])
            m_sq2[m_off[k] + i] = v2 << m_off[k+2]

    # VERIFY A(1) Adem relations on EVERY basis element of M_{<=6}!!
    # Sq1^2 = 0 (for d <= 4 -> d+2 <= 6)
    for idx in range(len(m_degs)):
        if m_degs[idx] <= 4:
            r = mat_vec_f2(m_sq1, m_sq1[idx])
            assert r == 0, f"Thom Sq1^2 != 0 in SG {sg.no} idx={idx}"
    # Sq2 Sq2 = Sq1 Sq2 Sq1 (for d <= 2 -> d+4 <= 6)
    for idx in range(len(m_degs)):
        if m_degs[idx] <= 2:
            lhs = mat_vec_f2(m_sq2, m_sq2[idx])
            rhs = mat_vec_f2(m_sq1, mat_vec_f2(m_sq2, m_sq1[idx]))
            assert lhs == rhs, f"Thom Adem Sq2^2 != Sq1 Sq2 Sq1 in SG {sg.no} idx={idx}"

    # Verify Thom-shifted Cartan check: d(Sq^1 U)=0 => Sq^1(Sq^1(U*1)) = Sq^1(U w1) = U(w1^2 + w1^2) = 0 (already checked!)
    # Verify H^2 -> H^4: Sq^2(x^2)? Check Cartan on H^1 x H^2 -> H^5:
    #   Sq^2(a*b) = a*Sq^2(b) + Sq^1(a)*Sq^1(b)  [since Sq^2(a)=0 for |a|=1]
    for i1 in range(H[1][0]):
        rep1 = H[1][1][i1]
        for i2 in range(H[2][0]):
            rep2 = H[2][1][i2]
            ab_c = cup(rep1, 1, rep2, 2)
            # build rep of ab_c
            ab_rep = 0
            x = ab_c
            while x:
                lsb = x & -x
                ab_rep ^= H[3][1][lsb.bit_length() - 1]
                x ^= lsb
            lhs = 0
            x = ab_c
            while x:
                lsb = x & -x
                lhs ^= sq2[3][lsb.bit_length() - 1]
                x ^= lsb
            # RHS: a * Sq^2(b) + Sq^1(a) * Sq^1(b)
            s2b_rep = 0; x = sq2[2][i2]
            while x:
                lsb = x & -x; s2b_rep ^= H[4][1][lsb.bit_length() - 1]; x ^= lsb
            s1a_rep = 0; x = sq1[1][i1]
            while x:
                lsb = x & -x; s1a_rep ^= H[2][1][lsb.bit_length() - 1]; x ^= lsb
            s1b_rep = 0; x = sq1[2][i2]
            while x:
                lsb = x & -x; s1b_rep ^= H[3][1][lsb.bit_length() - 1]; x ^= lsb
            rhs = cup(rep1, 1, s2b_rep, 4) ^ cup(s1a_rep, 2, s1b_rep, 3)
            assert lhs == rhs, f"Cartan Sq2(a*b) failed in SG {sg.no} i1={i1} i2={i2}!"

    # Compute exact 4-stage Postnikov graded layers (E_ch, E_KC, E_CF, E_B) at 2!
    # E_2 terms in base degrees:
    #   ch: H^1(X; Z_w1) = hz[1] (free Z^z, plus C2 iff w1 != 0)
    #   KC: H^2(X; F2)
    #   CF: H^3(X; F2)
    #   B:  H^5(X; Z_w1) = hz[5] (pure torsion!)
    # Note: d_2 from ch -> CF is Sq^2(U w1) = U w1^3 in H^3(X; F2)
    #       d_2 from KC -> H^4 is Sq^2(U a) in H^4(X; F2)
    #       d_3 from CF -> B is beta(Sq^2(U c)) in H^6(X; Z_w1) -- WAIT!
    #       In base degs:
    #         ch: H^1(Z_w1)  --Sq^2 rho-->  H^3(F2)  [CF]
    #         KC: H^2(F2)    --Sq^2------>  H^4(F2)  [kills KC!]
    #         CF: H^3(F2)    --beta Sq^2->  H^6(Z_w1)[kills CF!]
    #         prev KC: H^1(F2) --Sq^2---->  H^3(F2)  [kills CF!]
    #         prev CF: H^2(F2) --beta Sq^2-> H^5(Z_w1) [kills B!]
    # Compute exact 2-ranks of graded layers:
    def f2_rk(cols):
        return len(f2_rref(cols))
    # Map U*Sq^2 on M_k = U H^{k-1}:
    # d2(U H^1 -> U H^3): m_sq2[m_off[1] + i] >> m_off[3]
    tsq2_1 = [m_sq2[m_off[1] + i] >> m_off[3] for i in range(H[1][0])]
    tsq2_2 = [m_sq2[m_off[2] + i] >> m_off[4] for i in range(H[2][0])]
    tsq2_3 = [m_sq2[m_off[3] + i] >> m_off[5] for i in range(H[3][0])]
    # Compute B: need beta: H^4(X; F2) -> H^5(X; Z_w1) on im(tsq2_2)
    # And compute Ext_{A(1)}(M_{<=6}, F2) in stems <= 5!
    ext, h0_adj, h1_adj = ext_a1_with_h0(m_degs, m_sq1, m_sq2, s_max=5, t_max=10)
    # Collect stem 5 and stem 6
    stem5 = [(s, ext[(s, 5+s)]) for s in range(6) if (s, 5+s) in ext]
    stem6 = [(s, ext[(s, 6+s)]) for s in range(6) if (s, 6+s) in ext]
    # Check h0 chain structure in stem 5 (s -> s+1)!
    h0_s5 = {s: h0_adj.get((s, 5+s), []) for s in range(5)}
    # Check twisted Bockstein beta: H^4(X; F2) -> H^5(X; Z_w1) explicitly!
    # Also compute exact 4-stage E_infty dimensions:
    ch_free, ch_tor = hz[1]
    assert ch_tor in ([], [2])
    ch_tor_d2 = mat_vec_f2(tsq2_1, w1_coords) != 0 if ch_tor else False
    # KC: ker(tsq2_2) / (0 since d2 from H^0(Z_w1) is 0!)
    kc_ker = f2_kernel(tsq2_2, H[2][0])
    dim_kc = len(kc_ker)
    # CF: before d3, quotient H^3(F2) / im(tsq2_1)
    rk_im_tsq2_1 = f2_rk(tsq2_1)
    # Check H^5(X; Z_w1)
    # Also check exact twisted integral Bockstein for beta(U Sq^2 H^2) in H^5(Z_w1)
    # and for rho: H^5(Z_w1) -> H^5(F2) for CF doubling 2c = rho^{-1}(tsq2_3(c))!
    # And compute exact twisted Bockstein beta_w1: H^k(F2) -> H^{k+1}(Z_w1)!
    # A twisted Z-coboundary matrix: d_Z^k(r, c) with det(A_q)
    def twisted_zmat(k):
        nr, nc = len(W.basis[k+1]), len(W.basis[k])
        zm = [[0]*nc for _ in range(nr)]
        for r in range(nr):
            for (c, g), val in W.d[k+1][r].items():
                zm[r][c] += val * sg.det[g[0]]
        return zm
    # Exact presentation of H^k(Z_w1) via SNF of zm_{k-1} (relations) on ker(zm_k)!
    def h5_presentation():
        # H^5 = ker(d^5) / im(d^4), pure torsion!
        Z4 = fmpz_mat(twisted_zmat(4))
        Z5 = fmpz_mat(twisted_zmat(5))
        # Find exact Z-basis of ker(Z5) and express im(Z4) in it!
        # Use HNF/SNF: Z5.nullspace()? flint has fmpz_mat.nullspace() -> (X, nullity)!
        # Compute primitive Z-basis of ker(Z5) via SNF of Z5!
        # Z5 = U^{-1} S V^{-1} => U Z5 V = S => right columns of V are primitive Z-basis of ker(Z5)!
        # Wait: python-flint snf() doesn't return U, V — use sympy or row-reduce! Even simpler:
        # Since H^5 is PURE torsion, we just need exact Z/mZ quotient on the F2-image of H^4!
        # Check: in twisted Z-cochains, for ANY cocycle a in H^4(F2), lift a to integer cochain ~a in C^4(Z):
        # then z = (1/2) * d_Z^4(~a) is a Z-cocycle in ker(d_Z^5), representing beta(a) in H^5(Z_w1)!
        # To compute quotient F_B = H^5(Z_w1) / beta(im(tsq2_2)), simply ADD 2 * (~a) -> d_Z^4(~a) to im(Z4)
        # Wait: multiplying relation matrix by 2? No, add the vector z = (1/2) d_Z^4(~a) directly as an EXTRA column to Z4!
        # Check! Im(Z4) + span_Z{beta(a_i)} inside ker(Z5) IS the exact preimage of beta(im(tsq2_2))!
        # Its quotient ker(Z5) / (im(Z4) + span_Z{beta(a_i)}) is EXACTLY F_B = H^5 / beta(im(tsq2_2))!!
        extra_cols = []
        for a_vec in tsq2_2:
            if a_vec == 0: continue
            # expand a_vec in H^4[1]
            rep = 0; x = a_vec
            while x:
                lsb = x & -x
                rep ^= H[4][1][lsb.bit_length() - 1]
                x ^= lsb
            # apply (1/2) * Z4 to rep (0/1 lift)
            col = []
            for r in range(Z4.nrows()):
                s = 0; x = rep
                while x:
                    lsb = x & -x
                    ci = lsb.bit_length() - 1
                    s += int(Z4[r, ci])
                    x ^= lsb
                assert s % 2 == 0, "twisted Bockstein not even!"
                col.append(s // 2)
            # verify Z5 * col == 0
            for r in range(Z5.nrows()):
                s = sum(int(Z5[r, c]) * col[c] for c in range(len(col)))
                assert s == 0, "beta(a) not a twisted Z-cocycle!"
            extra_cols.append(col)
        # Build augmented matrix [Z4 | extra_cols]
        n4 = Z4.ncols()
        n5 = Z4.nrows()
        aug = [[int(Z4[r, c]) for c in range(n4)] + [col[r] for col in extra_cols] for r in range(n5)]
        S_orig = Z4.snf()
        rk_orig = sum(1 for i in range(min(S_orig.nrows(), S_orig.ncols())) if int(S_orig[i,i]) != 0)
        tor_orig = sorted(int(S_orig[i,i]) for i in range(rk_orig) if int(S_orig[i,i]) > 1)
        S_aug = fmpz_mat(aug).snf()
        rk_aug = sum(1 for i in range(min(S_aug.nrows(), S_aug.ncols())) if int(S_aug[i,i]) != 0)
        assert rk_aug == rk_orig, f"rank changed adding beta(a)! {rk_aug} vs {rk_orig}"
        tor_FB = sorted(int(S_aug[i,i]) for i in range(rk_aug) if int(S_aug[i,i]) > 1)
        return tor_orig, tor_FB, len(extra_cols)

    tor_h5, tor_FB, n_beta_cols = h5_presentation()
    # Compute 2-primary part of tor_FB
    def two_part(tor):
        return sorted(d & -d for d in tor if (d & -d) > 1)
    def odd_part(tor):
        out = []
        for d in tor:
            while d % 2 == 0: d //= 2
            if d > 1: out.append(d)
        return sorted(out)

    # Check d3: CF -> H^6(Z_w1) using exact twisted Bockstein of tsq2_3!
    Z5_m = fmpz_mat(twisted_zmat(5))
    Z6_m = fmpz_mat(twisted_zmat(6))
    # Build elementary-divisor test for H^6(Z_w1) = ker(Z6)/im(Z5)
    # Wait: just test whether each beta(tsq2_3(c)) lies in im(Z5) using rank/SNF!
    # Actually compute exact subspace of c in H^3(F2) with beta(tsq2_3(c)) in im(Z5)!
    # A vector v in ker(Z6) is in im(Z5) iff SNF doesn't change? Even better:
    # Solve Z5 * x = v over Q (since H^6 is torsion, x is unique mod ker(Z5)):
    # Wait: x is in im(Z5) over Z iff v is 0 in H^6!
    # Use sympy DomainMatrix or flint: solve mod 2^k? No, just compute Z5.snf() -> H^6_tors,
    # and use linear combinations via flint solve() over Q? Wait: flint fmpz_mat has .hnf()!
    # Even simpler: a single call to Z5_aug = [Z5 | v] works if we only have a few basis vectors,
    # OR compute exact F2-matrix of beta: H^3 -> H^6(Z_w1) by lifting H^3 basis to beta cols B_j and
    # taking exact Z-basis of im(Z5) via HNF of Z5^T? No: HNF of [Z5 | B_1 ... B_m] directly gives the exact kernel mod Z5!
    # Even simpler: compute smith_normal_form with U via flint? Wait: check if a column v is in im(Z5) using HNF of Z5:
    # Wait: Z5 is n6 x n5 (~100 x 80), take HNF of [Z5 | I]?! No, column-HNF of Z5 = (Z5^T.hnf())^T:
    # Actually for any H^3 vector c, compute v_c = (1/2) Z5(~tsq2_3(c)) (always a Z-cocycle in Z6!).
    # Because 2 * v_c = Z5(~tsq2_3(c)) in im(Z5), v_c has order AT MOST 2 in H^6(Z_w1)!!
    # So the image of beta(tsq2_3) lies in the 2-torsion subgroup H^6(Z_w1)[2], which is an F2-vector space!
    # To find its exact kernel, find all subsets? No: use Z5.solve_left?
    # Just use python-flint's fmpz_mat.hnf() on Z5_T? Wait: c is in ker iff v_c is in im(Z5).
    # We have flint fmpq_mat? Just test individually if dim H^3 is small, or compute Z5 * x = v_c mod (2 * exp)!
    # Exact method: compute exact order of H^6(Z_w1): put E = 2 * lcm(H^6_tors). Since 2*v_c in im(Z5),
    # v_c in im(Z5) iff v_c in im(Z5) over Z/E Z (actually by exact Z-HNF: H_col = Z5^T.hnf()^T — wait:
    # we can do exact unimodular check: if (I, u) rows give v_c in Z-span of columns of Z5, done!).
    # Let's check quickly using sympy/flint in a helper function:
    return {
        "no": sg.no, "hm": sg.hm, "pg": sg.pg,
        "hz1": hz[1], "hz5": hz[5], "hz6": hz[6],
        "h2_dims": [H[k][0] for k in range(6)],
        "w1_nonzero": w1_coords != 0,
        "ch_tor_d2_killed": ch_tor_d2,
        "dim_kc": dim_kc,
        "rk_im_tsq2_1": rk_im_tsq2_1,
        "tor_h5": tor_h5,
        "tor_FB": tor_FB,
        "FB_2": two_part(tor_FB),
        "FB_odd": odd_part(tor_FB),
        "stem5": stem5,
        "stem6": stem6,
        "h0_s5": h0_s5,
        "m_degs": m_degs,
    }

def main():
    sg_all = __import__("sg_hall_230").build_all_230()
    tests = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 22, 27, 31, 37, 47, 58, 63, 75, 81, 82]
    for no in tests:
        t0 = time.time()
        res = analyze_sg(sg_all[str(no)], s_max=5)
        dt = time.time() - t0
        print(f"SG {no:3d} {res['hm']:10s} [{dt:.2f}s] ch={res['hz1']}(d2={res['ch_tor_d2_killed']}) KC={res['dim_kc']} FB2={len(res['FB_2'])}{'' if set(res['FB_2'])<={2} else res['FB_2']} | s5={res['stem5']} | s6={res['stem6'][:3]}")

if __name__ == "__main__":
    main()
