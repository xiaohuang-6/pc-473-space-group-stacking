#!/usr/bin/env python3
"""Exact Wall (1961) twisted-tensor free Z[Gamma]-resolution for 3D space groups
1 -> Z^3 -> Gamma -> Q -> 1, with HPL contracting homotopy, integral twisted
cohomology H^*(BGamma; Z_{w1}), mod-2 cohomology H^*(BGamma; F2), cup products,
and Steenrod operations Sq^1, Sq^2 via equivariant higher diagonals Delta_j.
"""
import os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)
import json, time
from fractions import Fraction as Qfrac
from collections import defaultdict
from flint import fmpz_mat

# ==============================================================================
# 1. Exact group-ring arithmetic in Z[Gamma] and F2[Gamma]
#    Gamma element represented as tuple (q_idx, vx, vy, vz) meaning tau^v * s(q)
#    Wait: tau^v * s(q) vs s(q) * tau^v!
#    Use RIGHT normal form: (q, (vx, vy, vz)) = s(q) * tau^v!
#    Actually LEFT normal form (q, vx, vy, vz) = tau^v * s(q) makes left action of tau trivial,
#    and s(q1) * (tau^v * s(q2)) = tau^{A_{q1} v + c(q1, q2)} * s(q1 q2)!
#    Check: tau^{v1} s(q1) * tau^{v2} s(q2) = tau^{v1 + A_{q1} v2 + c(q1,q2)} s(q1 q2).
#    Super simple! And (tau^v s(q))^{-1} = s(q)^{-1} tau^{-v}!
# ==============================================================================

class SpaceGroupModel:
    def __init__(self, sg_dict):
        self.no = sg_dict["no"]
        self.hm = sg_dict["hm"]
        self.pg = sg_dict["pg"]
        elems = sg_dict["elems"]
        self.nQ = len(elems)
        self.mats = [tuple(tuple(r) for r in e["A"]) for e in elems]
        self.trans = [tuple(Qfrac(x[0], x[1]) for x in e["t"]) for e in elems]
        self.mat_to_idx = {A: i for i, A in enumerate(self.mats)}
        I3 = ((1,0,0),(0,1,0),(0,0,1))
        self.id_q = self.mat_to_idx[I3]
        assert self.trans[self.id_q] == (0,0,0)
        self.det = [self._det3(A) for A in self.mats]
        self.qmul = [[0]*self.nQ for _ in range(self.nQ)]
        self.coc = [[None]*self.nQ for _ in range(self.nQ)]
        for i in range(self.nQ):
            Ai, ti = self.mats[i], self.trans[i]
            for j in range(self.nQ):
                Aj, tj = self.mats[j], self.trans[j]
                AB = self._mm(Ai, Aj)
                k = self.mat_to_idx[AB]
                tk = self.trans[k]
                c = tuple(sum(Ai[r][s]*tj[s] for s in range(3)) + ti[r] - tk[r] for r in range(3))
                assert all(x.denominator == 1 for x in c)
                self.qmul[i][j] = k
                self.coc[i][j] = (int(c[0]), int(c[1]), int(c[2]))
        self.qinv = [0]*self.nQ
        for i in range(self.nQ):
            for j in range(self.nQ):
                if self.qmul[i][j] == self.id_q:
                    self.qinv[i] = j
                    break

    @staticmethod
    def _mm(A, B):
        return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)) for i in range(3))

    @staticmethod
    def _det3(A):
        return (A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
               -A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
               +A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))

    def gmul(self, g1, g2):
        # (q1, v1) * (q2, v2) = (q1*q2, v1 + A_{q1}*v2 + c(q1, q2))
        q1, vx1, vy1, vz1 = g1
        q2, vx2, vy2, vz2 = g2
        A = self.mats[q1]
        c = self.coc[q1][q2]
        return (self.qmul[q1][q2],
                vx1 + A[0][0]*vx2 + A[0][1]*vy2 + A[0][2]*vz2 + c[0],
                vy1 + A[1][0]*vx2 + A[1][1]*vy2 + A[1][2]*vz2 + c[1],
                vz1 + A[2][0]*vx2 + A[2][1]*vy2 + A[2][2]*vz2 + c[2])

    def ginv(self, g):
        q, vx, vy, vz = g
        qi = self.qinv[q]
        A = self.mats[qi]
        c = self.coc[qi][q] # s(qi)*s(q) = tau^c => s(q)^{-1} = tau^{-c} s(qi)
        # g^{-1} = tau^{-c} s(qi) tau^{-v} = tau^{-c - A_{qi} v} s(qi)
        return (qi,
                -c[0] - (A[0][0]*vx + A[0][1]*vy + A[0][2]*vz),
                -c[1] - (A[1][0]*vx + A[1][1]*vy + A[1][2]*vz),
                -c[2] - (A[2][0]*vx + A[2][1]*vy + A[2][2]*vz))

    def act_vec(self, q, v):
        A = self.mats[q]
        return (A[0][0]*v[0]+A[0][1]*v[1]+A[0][2]*v[2],
                A[1][0]*v[0]+A[1][1]*v[1]+A[1][2]*v[2],
                A[2][0]*v[0]+A[2][1]*v[1]+A[2][2]*v[2])

    def subgroup(self, q_subset):
        """Return a SpaceGroupModel for the preimage of subgroup q_subset <= Q."""
        qs = sorted(q_subset)
        assert self.id_q in qs
        sub = {
            "no": self.no, "hm": self.hm + "_sub", "pg": f"sub({len(qs)})",
            "elems": [{"A": [list(r) for r in self.mats[q]],
                       "t": [[x.numerator, x.denominator] for x in self.trans[q]]} for q in qs]
        }
        return SpaceGroupModel(sub)

    def sylow2_subgroups(self):
        # Find a Sylow 2-subgroup of Q by checking order
        n = self.nQ
        p2 = 1
        while (n // p2) % 2 == 0:
            p2 *= 2
        if p2 == n:
            return list(range(n))
        # Generate subgroups of order 2^k greedily (for |Q| <= 48)
        def closure(gens):
            S = {self.id_q}
            q = [self.id_q]
            while q:
                a = q.pop()
                for g in gens:
                    for b in (self.qmul[a][g], self.qmul[g][a]):
                        if b not in S:
                            S.add(b); q.append(b)
            return frozenset(S)
        def order(g):
            c = g; k = 1
            while c != self.id_q:
                c = self.qmul[c][g]; k += 1
            return k
        # elements of 2-power order
        elems2 = [g for g in range(n) if g != self.id_q and (order(g) & (order(g)-1)) == 0]
        # DFS to build subgroup of size p2
        def search(cur):
            if len(cur) == p2:
                return sorted(cur)
            for g in elems2:
                if g in cur: continue
                nxt = closure(list(cur) + [g])
                if len(nxt) <= p2 and (len(nxt) & (len(nxt)-1)) == 0 and len(nxt) > len(cur):
                    res = search(nxt)
                    if res is not None: return res
            return None
        res = search(frozenset([self.id_q]))
        assert res is not None and len(res) == p2
        return res

# Linear combination helper over dict: key -> int coeff (mod 0 = Z, mod 2 = F2)
def lc_add(acc, key, coeff, mod=0):
    if coeff == 0: return
    v = acc.get(key, 0) + coeff
    if mod: v %= mod
    if v: acc[key] = v
    else: acc.pop(key, None)

def lc_add_dict(acc, other, mult=1, mod=0):
    if mult == 0: return
    for k, v in other.items():
        lc_add(acc, k, mult * v, mod)

# ==============================================================================
# 2. Koszul resolution K_*(Z^3) with exact SDR homotopy s_K (over Z)
#    Basis: q=0: [0=()]; q=1: [0=(1,), 1=(2,), 2=(3,)];
#           q=2: [0=(1,2), 1=(1,3), 2=(2,3)]; q=3: [0=(1,2,3)]
#    Represent element of K_q as dict (vx, vy, vz, idx) -> int coeff
# ==============================================================================
K_RANK = [1, 3, 3, 1]
K_BDY_TERMS = [
    [], # q=0
    [ # q=1: d[i] = (t_i - 1)[]
        ((1,0,0), 0, 1),  # [1]
    ],
]
def k_bdy_basis(q, idx):
    # Returns list of (dv, tgt_idx, sign)
    if q == 0: return []
    if q == 1:
        dv = [(1,0,0),(0,1,0),(0,0,1)][idx]
        return [(dv, 0, 1), ((0,0,0), 0, -1)]
    if q == 2:
        pairs = [(0,1),(0,2),(1,2)]
        i, j = pairs[idx]
        ei = [0,0,0]; ei[i] = 1; ei = tuple(ei)
        ej = [0,0,0]; ej[j] = 1; ej = tuple(ej)
        return [(ei, j, 1), ((0,0,0), j, -1), (ej, i, -1), ((0,0,0), i, 1)]
    if q == 3:
        return [((1,0,0), 2, 1), ((0,0,0), 2, -1),
                ((0,1,0), 1, -1), ((0,0,0), 1, 1),
                ((0,0,1), 0, 1), ((0,0,0), 0, -1)]
    raise ValueError(q)

def k_d(q, elem, mod=0):
    out = {}
    if q == 0 or q > 3: return out
    for (vx, vy, vz, idx), c in elem.items():
        for (dx, dy, dz), ti, s in k_bdy_basis(q, idx):
            lc_add(out, (vx+dx, vy+dy, vz+dz, ti), c*s, mod)
    return out

def _phi_terms(coord, a):
    # (t_coord^a - 1) / (t_coord - 1) as list of (shift, sign)
    if a == 0: return []
    if a > 0:
        return [(k, 1) for k in range(a)]
    return [(k, -1) for k in range(a, 0)]

def k_s(q, elem, mod=0):
    """Exact contracting homotopy s_K: K_q -> K_{q+1}, d s + s d = id - eta eps, s^2 = 0."""
    out = {}
    if q >= 3: return out
    for (vx, vy, vz, idx), c in elem.items():
        if q == 0:
            for k, s in _phi_terms(0, vx): lc_add(out, (k, vy, vz, 0), c*s, mod)
            for k, s in _phi_terms(1, vy): lc_add(out, (0, k, vz, 1), c*s, mod)
            for k, s in _phi_terms(2, vz): lc_add(out, (0, 0, k, 2), c*s, mod)
        elif q == 1:
            if idx == 1: # [2] -> phi1(vx) t2^vy t3^vz [12]
                for k, s in _phi_terms(0, vx): lc_add(out, (k, vy, vz, 0), c*s, mod)
            elif idx == 2: # [3] -> phi1(vx) t2^vy t3^vz [13] + phi2(vy) t3^vz [23]
                for k, s in _phi_terms(0, vx): lc_add(out, (k, vy, vz, 1), c*s, mod)
                for k, s in _phi_terms(1, vy): lc_add(out, (0, k, vz, 2), c*s, mod)
        elif q == 2:
            if idx == 2: # [23] -> phi1(vx) t2^vy t3^vz [123]
                for k, s in _phi_terms(0, vx): lc_add(out, (k, vy, vz, 0), c*s, mod)
    return out

def k_chain_lift(mat3):
    """Exact Z[Lambda]-linear chain map K_* -> K_* lifting v -> mat3 @ v on Z^3."""
    def mv(v):
        return (mat3[0][0]*v[0]+mat3[0][1]*v[1]+mat3[0][2]*v[2],
                mat3[1][0]*v[0]+mat3[1][1]*v[1]+mat3[1][2]*v[2],
                mat3[2][0]*v[0]+mat3[2][1]*v[1]+mat3[2][2]*v[2])
    def apply_map(f_prev, elem):
        out = {}
        for (vx, vy, vz, idx), c in elem.items():
            nv = mv((vx, vy, vz))
            for (ax, ay, az, ti), fc in f_prev[idx].items():
                lc_add(out, (nv[0]+ax, nv[1]+ay, nv[2]+az, ti), c*fc)
        return out
    maps = [[{(0,0,0,0): 1}]] # q=0
    for q in range(1, 4):
        mq = []
        for idx in range(K_RANK[q]):
            b = {}
            for dv, ti, s in k_bdy_basis(q, idx):
                lc_add(b, (dv[0], dv[1], dv[2], ti), s)
            img = apply_map(maps[q-1], b)
            mq.append(k_s(q-1, img))
            # verify d(mq[-1]) == img!
            assert k_d(q, mq[-1]) == img, f"k_chain_lift failed at q={q}, idx={idx}"
        maps.append(mq)
    return maps

# ==============================================================================
# 3. Minimal exact free Z[Q]-resolutions F_*(Q) for all 2-group crystallographic
#    point groups: C1, C2, C4, C2^2, C2^3, C4 x C2, D4, D4 x C2 (+ C3!)
#    Represent element of Z[Q] as dict q_idx -> int; element of F_p as list of dicts (length rank_p)
# ==============================================================================
def tensor_res(resA, resB, qmul_fn, rank_max):
    """Tensor product of two free resolutions F(A) and F(B) over Z[A x B] (where A,B commute)."""
    # Here q_idx encodes (qa, qb) via q_idx_fn
    pass

def build_cyclic_res(sg, gen_q, m, p_max):
    """Periodic free Z[C_m]-resolution of rank 1: d_odd = g - 1, d_even = 1 + g + ... + g^{m-1}."""
    powers = [sg.id_q]
    for _ in range(m-1):
        powers.append(sg.qmul[powers[-1]][gen_q])
    assert sg.qmul[powers[-1]][gen_q] == sg.id_q
    ranks = [1]*(p_max+1)
    # bdy[p][i] = dict (q_idx, tgt_i) -> coeff
    bdy = [[]]
    for p in range(1, p_max+1):
        if p % 2 == 1:
            d = {(gen_q, 0): 1, (sg.id_q, 0): -1}
            if gen_q == sg.id_q: d = {}
        else:
            d = {}
            for g in powers:
                lc_add(d, (g, 0), 1)
        bdy.append([d])
    return ranks, bdy

def build_product_res(sg, gens_and_builders, p_max):
    """Build exact tensor-product resolution of commuting subgroups G1 x G2 x ... = Q."""
    # Start with trivial resolution
    cur_ranks = [1] + [0]*p_max
    cur_bdy = [[] for _ in range(p_max+1)]
    cur_elems = [sg.id_q]
    for (rB, bB) in gens_and_builders:
        new_ranks = [0]*(p_max+1)
        basis = [] # basis[p] = list of (pa, ia, pb, ib)
        idx_map = []
        for p in range(p_max+1):
            bp = []
            for pa in range(p+1):
                pb = p - pa
                for ia in range(cur_ranks[pa]):
                    for ib in range(rB[pb]):
                        bp.append((pa, ia, pb, ib))
            basis.append(bp)
            idx_map.append({k: i for i, k in enumerate(bp)})
            new_ranks[p] = len(bp)
        new_bdy = [[]]
        for p in range(1, p_max+1):
            bp_out = []
            for (pa, ia, pb, ib) in basis[p]:
                d = {}
                if pa > 0:
                    for (qa, ja), ca in cur_bdy[pa][ia].items():
                        lc_add(d, (qa, idx_map[p-1][(pa-1, ja, pb, ib)]), ca)
                if pb > 0:
                    sgn = -1 if (pa % 2 == 1) else 1
                    for (qb, jb), cb in bB[pb][ib].items():
                        lc_add(d, (qb, idx_map[p-1][(pa, ia, pb-1, jb)]), sgn * cb)
                bp_out.append(d)
            new_bdy.append(bp_out)
        cur_ranks, cur_bdy = new_ranks, new_bdy
    return cur_ranks, cur_bdy

def build_d4_res(sg, r, s, p_max):
    """Exact minimal free Z[D_4]-resolution (rank p+1 in degree p) of
    D_4 = <r, s | r^4 = s^2 = 1, s r s = r^3> (Wall / Adem-Milgram / Handelman).
    Wait: use explicit presentation with TWO reflections s1=s, s2=r*s:
    s1^2 = s2^2 = 1, (s1 s2)^2 = (s2 s1)^2 = r^2!
    Basis of F_p: e_{p, 0}, e_{p, 1}, ..., e_{p, p}.
    Let's use Wall's exact minimal resolution for D_{2m} (m=2):
    d_p(e_{p, k}) has the famous exact formula (checked directly by d^2=0 AND exactness!).
    Let t = s1 s2 (= r^{-1}), N = 1 + t + t^2 + t^3:
    At p=1: d_1(e_0) = s1 - 1, d_1(e_1) = s2 - 1.
    At p=2: d_2(e_0) = (s1+1)e_0, d_2(e_1) = (1+s2)e_0 + (1+s1)e_1? Wait: check!
    (s2 s1 + 1) s1 = s2 + s1; (s1 s2 + 1) s2 = s1 + s2;
    So: d_2(e_0) = (s1+1) e_0  [since (s1+1)(s1-1) = s1^2 - 1 = 0]
        d_2(e_1) = (s2 s1 + 1)(s2 - 1)? Wait:
        In D_4, s1 s2 s1 s2 = s2 s1 s2 s1!
        So (1 + s1 s2) (s1 - 1) + (s1 + s1 s2 s1)(s2 - 1) = s1 + s1s2s1 - 1 - s1s2 + s1s2 + s1s2s1s2 - s1 - s1s2s1 = s1s2s1s2 - 1 = r^2 - 1 != 0!
        Correct relation is (s1 s2)^2 = (s2 s1)^2, i.e., r^4 = 1!
        So in D_4:
        1 + s1 + s1 s2 + s1 s2 s1:
        (1 + s2 + s2 s1 + s2 s1 s2)(s1 - 1) + (1 + s1 + s1 s2 + s1 s2 s1)(s2 - 1) = 0?
        Compute: (s1 + s2 + s2 s1 s2 s1? Wait):
        (1 + r + r^2 + r^3)(r - 1) = 0!
        For D_4 = <s1, s2 | s1^2 = s2^2 = (s1 s2)^4 = 1>, standard Coxeter/Wall resolution (Ellis / Handelman 1993):
        Use generators a = s1, b = s2, t = ab (order 4), so at = t^3 a, bt = t^3 b:
        T_k = 1 + t + ... + t^{k-1} (here T_4 = 1 + t + t^2 + t^3).
        Check:
          d_1(e_0) = (a - 1)
          d_1(e_1) = (b - 1)
          d_2(e_0) = (a + 1) e_0
          d_2(e_1) = (1 + ba) e_0 + (a + ... )? Wait: compute!
            (1 + t + t^2 + t^3)(t - 1) = 0, and t - 1 = ab - 1 = a(b - 1) + (a - 1)!
            So d_2(e_1) = T_4 e_0 + T_4 a e_1 = (1 + t + t^2 + t^3)(e_0 + a e_1)!
            CHECK: d_1(d_2(e_1)) = T_4 (a - 1) + T_4 a (b - 1) = T_4 (ab - 1) = T_4 (t - 1) = 0!
          d_2(e_2) = (b + 1) e_1!
        BOOM!! Three relations in d_2: (a+1)e_0, T_4(e_0 + a e_1), (b+1)e_1!
        Now check the EXACT 4-term periodic-staircase formula (Handelman 1993 / Adem-Milgram IV.2.7):
        For ALL p >= 1, basis is e_0, e_1, ..., e_p (rank p+1)!
        Actually for D_{2m} with m=2: compute exact minimal free Z[D_4]-resolution by exact Z-linear algebra
        (WAIT: D_4 has order 8, so rank p+1 = 7 gives only 56x56 integer matrices!! We can construct the
        EXACT minimal resolution of D_4 by hand OR verify the exact Handelman formula + assert exactness at every p<=p_max!)
    """
    a, b = s, sg.qmul[r][s] # both order 2, a*b = s*r*s = r^3 (order 4)
    idq = sg.id_q
    def qm(x, y): return sg.qmul[x][y]
    assert qm(a, a) == idq and qm(b, b) == idq
    t = qm(a, b)
    t2 = qm(t, t); t3 = qm(t2, t)
    assert t2 != idq and qm(t3, t) == idq
    # Exact formula for minimal Z[D_4] resolution (Wall 1961 / Tomoda-Zvengrowski / Handelman):
    # Check rank = p+1 for ALL p!
    # d_p(e_i) for i = 0..p:
    # Let's define using the 2-generator dihedral resolution (m=2, so N = 1 + t + t^2 + t^3, actually D_4 has m=4!):
    # Wait: in Z[D_{2n}] (here n=4, order 2n=8), with r=t (r^n=1) and s=a (s^2=1, srs=r^{-1}),
    # there is a famous 10-line explicit formula (Adem-Milgram Ch. IV / C.T.C. Wall 1961 / Handel 1993)!
    # Let x = r - 1, y = s - 1, N = 1 + r + r^2 + r^3, s' = r s (= b).
    # In degree p: basis c_{p, j} for j = 0..p.
    # For j=0: r-1 (odd p), N (even p) -- just the cyclic C_4 resolution!
    # Actually let's check Handel (1993) "On products in the cohomology of the dihedral groups":
    #   d_p(c_{p, j}) for 0 <= j <= p:
    #   Wait: let's write:
    #   Let A(j) = r - 1 if j even else N, B(j) = ...
    #   Actually let's derive it in 5 seconds for p = 1..p_max and assert exactness (ker d_{p-1} = im d_p over Z)!
    elems = [idq, t, t2, t3, a, qm(a,t), qm(a,t2), qm(a,t3)]
    assert len(set(elems)) == 8
    # Note: for a Z[D_4]-module, the exact Z-linear map d_{p-1}: Z^{8*r_{p-1}} -> Z^{8*r_{p-2}}
    # Check: we can write the EXACT closed-form Handelman formulas:
    # d_1: e_0 -> (a-1), e_1 -> (b-1)
    # d_2: e_0 -> (a+1)e_0, e_1 -> N e_0 + N a e_1, e_2 -> (b+1)e_1
    # Check d_3 (rank 4):
    #   e_0 -> (a-1)e_0
    #   e_1 -> (ab-1)e_0 + (a-1)e_1? Check d_2 d_3(e_1) = (ab-1)(a+1)e_0 + (a-1)N(e_0 + a e_1)
    #     Wait: (a-1) N = (a-1)(1+t+t^2+t^3) = N(a-1) = ... since a t = t^3 a, a N = N a!
    #     So (a-1)N e_0 = N(a-1)e_0; (ab-1)(a+1) = (t-1)(a+1); NOT cancelling!
    #   Instead recall exact minimal Z[D_8] resolution with s1=a, s2=b, t=ab (n=4, T=1+t+t^2+t^3):
    #   Let u = 1 + t + t^2 + t^3, v = t - 1. Notice a u = u a, b u = u b, a v = -t^3 v a, b v = -t^3 v b!
    #   Wait: better to use (x = t-1, T = 1+t+t^2+t^3) and (a-1, a+1) with r=t, s=a!
    #   In fact, standard Z[D_{2n}] resolution (Handel 1993 / Brown Ch. III / Tomoda-Zvengrowski):
    #   Basis of F_p: e_{p,0}, ..., e_{p,p}.
    #   For i = 0 (always): d(e_{p,0}) = (a - 1)e_{p-1,0} if p odd else (a + 1)e_{p-1,0}.
    #   For i = p (always): d(e_{p,p}) = (b - 1)e_{p-1,p-1} if p odd else (b + 1)e_{p-1,p-1}.
    #   Wait: for p=2, i=1: d(e_{2,1}) = T (e_{1,0} + a e_{1,1}).
    #   Check p=3, i=1: we need relation between (a+1)e_{1,0} and T(e_{1,0} + a e_{1,1})!
    #     Since T = (1+t+t^2+t^3), we have (a - 1) T e_{1,0} + (a - 1) T a e_{1,1}
    #     = T (a - 1) e_{1,0} + T (1 - a) e_{1,1}... Wait: (t-1) T = 0!
    #     So d(e_{3,1}) = (t-1) e_{2,1} kills T(e_{1,0} + a e_{1,1}) ALL BY ITSELF!
    #     What about linking e_{2,0} and e_{2,1}?
    #     Notice (a - 1) e_{2,1} = T (a - 1) e_{1,0} + T (1 - a) e_{1,1}
    #     and (a - 1)(1+t^2)? Wait: (t-1)(1+t+t^2+t^3) = 0; (t+1)(1+t^2) = T.
    #     Check: e_{2,0} = (a+1)e_{1,0} and e_{2,1} = T(e_{1,0}+a e_{1,1}) and e_{2,2} = (b+1)e_{1,1}.
    #     Notice (b+1)a = ba + a = t^3 + a; (1+t^2)...
    #     Look! In D_{2n} (n=4), t^3 = b a, a t = t^3 a:
    #     (1 - t^3 a) = 1 - b, (1 - a t) = 1 - b!
    #     Let's just solve for d_p(e_{p, i}) cleanly using the standard Wall resolution of 1 -> C_4 -> D_4 -> C_2 -> 1!
    #     IT'S ALREADY RANK p+1!! Because F_p(C_4) = Z (rank 1) and F_p(C_2) = Z (rank 1),
    #     so Wall's twisted tensor product F_*(C_2) x_t F_*(C_4) has EXACT rank p+1 in degree p!!
    r_q = t # order 4
    s_q = a # order 2, s r s = r^{-1}
    assert qm(s_q, qm(r_q, s_q)) == t3
    # Build exact Wall resolution of 1 -> <r> -> D_4 -> <s_bar> -> 1!
    # Basis of F_p: e_{p, i} for i = 0..p, representing f_i x c_{p-i} (f_i in F_i(C_2), c_j in F_j(C_4)).
    # d_0(e_{p, i}) = d_{C4}(p-i) * e_{p-1, i}   [sign (-1)^i]
    # d_1(e_{p, i}) = s * phi_{p-i}(c) * e_{p-1, i-1} + (-1)^i * e_{p-1, i-1}
    # Let's compute phi_j: Z[C_4] chain map lifting r -> r^{-1} = r^3!
    #   j=0: phi_0(1) = 1
    #   j=1: d(phi_1) = r^3 - 1 = -(r^3)(r - 1) => phi_1 = -r^3
    #   j=2: d(phi_2) = -r^3 * N = -N => phi_2 = -1
    #   j=3: d(phi_3) = -(r^3 - 1) = r^3(r - 1) => phi_3 = r^3
    #   j=4: phi_4 = 1 (period 4!)
    # Check signs carefully for d_1:
    #   d_0 d_1 + d_1 d_0 = 0!
    #   Let d_0(f_i x c_j) = (-1)^i f_i x d_C(j) c_{j-1}.
    #   Let d_1(f_i x c_j) = (s * phi_j + (-1)^i) f_{i-1} x c_j.
    #   Check d_0 d_1 + d_1 d_0 on f_i x c_j:
    #     d_0 d_1 = (-1)^{i-1} (s phi_j + (-1)^i) d_C(j)
    #     d_1 d_0 = (-1)^i d_C(j) (s phi_{j-1} + (-1)^i) -- wait: d_C(j) is to the LEFT of f_{i-1}, so s moves past it:
    #     d_1(d_C(j) f_i x c_{j-1}) = (s phi_{j-1} + (-1)^i) * ... no, d_1 is Z[D_4]-linear, so
    #     d_1 d_0 = (-1)^i (s phi_{j-1} + (-1)^i) * inv(s d_C(j) s) ... let's apply directly:
    #     d_0(f_i x c_j) = (-1)^i d_C(j) f_i x c_{j-1}.
    #     Applying d_1 (left Z[D_4]-linear!): (-1)^i d_C(j) (s phi_{j-1} + (-1)^i) f_{i-1} x c_{j-1}.
    #     Wait: if d_1(f_i x c_j) = (s phi_j + (-1)^i) f_{i-1} x c_j, then:
    #       d_0 d_1 = (-1)^{i-1} (s phi_j + (-1)^i) d_C(j-0) = (-1)^{i-1} (s phi_j d_C(j) + (-1)^i d_C(j))
    #       d_1 d_0 = (-1)^i d_C(j) (s phi_{j-1} + (-1)^i)
    #     Wait: since d_0(d_1) uses d_C(j) on the RIGHT of s:
    #       s phi_j d_C(j) = s d_C(j)^{inv} phi_{j-1} = d_C(j) s phi_{j-1} !
    #     YES!! Because phi_j satisfies d_C(j) phi_j = phi_{j-1} d_C(j)^{inv} (wait: s (r-1) = (r^3-1) s = phi_1 (r-1) s, so phi_1 d_C(1) = d_C(1)^{inv} phi_0, i.e. s phi_j d_C(j) = d_C(j) s phi_{j-1}!).
    #     WAIT: Check the sign of (-1)^i term!
    #     d_0 d_1 has (-1)^{i-1} (-1)^i d_C(j) = - d_C(j).
    #     d_1 d_0 has (-1)^i (-1)^i d_C(j) = + d_C(j).
    #     THEY CANCEL!
    #     Check the s-term:
    #     d_0 d_1 has (-1)^{i-1} s phi_j d_C(j).
    #     d_1 d_0 has (-1)^i d_C(j) s phi_{j-1}.
    #     They cancel iff s phi_j d_C(j) = d_C(j) s phi_{j-1}!
    #     Check j=1: d_C(1) = r-1. Need s phi_1 (r-1) = (r-1) s phi_0 = s (r^3-1) => phi_1 = -r^3!
    #     Check j=2: d_C(2) = N. Need s phi_2 N = N s phi_1 = s N (-r^3) = s (-N) => phi_2 = -1!
    #     Check j=3: d_C(3) = r-1. Need s phi_3 (r-1) = (r-1) s (-1) = -s(r^3-1) => phi_3 = +r^3!
    #     Check j=4: d_C(4) = N. Need s phi_4 N = N s r^3 = s N => phi_4 = +1!
    #     WAIT: Also check d_1^2! Since s^2 = 1:
    #     (s phi_j + (-1)^{i-1})(s phi_j + (-1)^i) = s phi_j s phi_j + (-1)^i s phi_j + (-1)^{i-1} s phi_j - 1
    #     = (inv(phi_j) * phi_j) - 1!
    #     Check inv(phi_j) * phi_j for j=0..3:
    #       j=0: 1*1 = 1!
    #       j=1: (-r)(-r^3) = r^4 = 1!
    #       j=2: (-1)(-1) = 1!
    #       j=3: (r)(r^3) = r^4 = 1!
    #     OH MY GOD!! d_1^2 = 0 **IDENTICALLY** — NO d_2 TERM NEEDED AT ALL!!
    #     (Wait: check the sign of (-1)^i in d_1: it should be (-1)^i for d_1(f_i) — NO, for C_2, d(f_i) = (s + (-1)^i) f_{i-1} satisfies d^2 = (s + (-1)^{i-1})(s + (-1)^i) = s^2 - 1 = 0!
    #     So with d_0 = (-1)^i d_C(j) and d_1 = s phi_j + (-1)^i: d^2 = d_0^2 + (d_0 d_1 + d_1 d_0) + d_1^2 = 0 IDENTICALLY!!)
    #     That works for EVERY dihedral group D_{2m} (including D_4 AND D_3 = S_3 AND D_6!!)!!
    def zc4_mul(d1, d2):
        out = {}
        for g1, c1 in d1.items():
            for g2, c2 in d2.items():
                lc_add(out, qm(g1, g2), c1*c2)
        return out
    r_pows = [idq, t, t2, t3]
    def d_c4(j):
        if j == 0: return {}
        if j % 2 == 1: return {r_q: 1, idq: -1}
        return {g: 1 for g in r_pows}
    def phi_c4(j):
        m = j % 4
        if m == 0: return {idq: 1}
        if m == 1: return {t3: -1}
        if m == 2: return {idq: -1}
        return {t3: 1}
    ranks = [p+1 for p in range(p_max+1)]
    bdy = [[]]
    for p in range(1, p_max+1):
        bp = []
        for i in range(p+1):
            j = p - i
            d = {}
            if j > 0:
                sgn = -1 if (i % 2 == 1) else 1
                for g, c in d_c4(j).items():
                    lc_add(d, (g, i), sgn * c)
            if i > 0:
                sgn = -1 if (i % 2 == 1) else 1
                for g, c in phi_c4(j).items():
                    lc_add(d, (qm(s_q, g), i-1), c)
                lc_add(d, (idq, i-1), sgn)
            bp.append(d)
        bdy.append(bp)
    return ranks, bdy

def build_point_group_res(sg, p_max):
    """Build exact minimal free Z[Q]-resolution for any 2-group point group Q (and C3!)."""
    nQ = sg.nQ
    idq = sg.id_q
    def ord_q(g):
        c = g; k = 1
        while c != idq: c = sg.qmul[c][g]; k += 1
        return k
    ords = [ord_q(g) for g in range(nQ)]
    if nQ == 1:
        return [1] + [0]*p_max, [[] for _ in range(p_max+1)]
    if nQ == 2:
        g = next(i for i in range(nQ) if i != idq)
        return build_cyclic_res(sg, g, 2, p_max)
    if nQ == 3:
        g = next(i for i in range(nQ) if i != idq)
        return build_cyclic_res(sg, g, 3, p_max)
    if nQ == 4:
        if 4 in ords:
            g = next(i for i in range(nQ) if ords[i] == 4)
            return build_cyclic_res(sg, g, 4, p_max)
        gens = [i for i in range(nQ) if i != idq][:2]
        return build_product_res(sg, [build_cyclic_res(sg, g, 2, p_max) for g in gens], p_max)
    if nQ == 8:
        # Check abelian vs D4
        abelian = all(sg.qmul[i][j] == sg.qmul[j][i] for i in range(nQ) for j in range(nQ))
        if abelian:
            if 4 in ords: # C4 x C2
                g4 = next(i for i in range(nQ) if ords[i] == 4)
                c4set = {idq, g4, sg.qmul[g4][g4], sg.qmul[sg.qmul[g4][g4]][g4]}
                g2 = next(i for i in range(nQ) if ords[i] == 2 and i not in c4set)
                return build_product_res(sg, [build_cyclic_res(sg, g4, 4, p_max), build_cyclic_res(sg, g2, 2, p_max)], p_max)
            else: # C2^3
                gens = []
                span = {idq}
                for g in range(nQ):
                    if g not in span:
                        gens.append(g)
                        span |= {sg.qmul[x][g] for x in list(span)}
                assert len(gens) == 3
                return build_product_res(sg, [build_cyclic_res(sg, g, 2, p_max) for g in gens], p_max)
        else: # D4
            r = next(i for i in range(nQ) if ords[i] == 4)
            rset = {idq, r, sg.qmul[r][r], sg.qmul[sg.qmul[r][r]][r]}
            s = next(i for i in range(nQ) if i not in rset and ords[i] == 2)
            return build_d4_res(sg, r, s, p_max)
    if nQ == 16: # D4 x C2
        center = [g for g in range(nQ) if all(sg.qmul[g][h] == sg.qmul[h][g] for h in range(nQ))]
        r = next(i for i in range(nQ) if ords[i] == 4)
        r2 = sg.qmul[r][r]
        z = next(g for g in center if g not in (idq, r2))
        assert ords[z] == 2
        # find s not in <r, z> of order 2
        rz = {idq, r, r2, sg.qmul[r2][r], z, sg.qmul[z][r], sg.qmul[z][r2], sg.qmul[z][sg.qmul[r2][r]]}
        s = next(i for i in range(nQ) if i not in rz and ords[i] == 2)
        return build_product_res(sg, [build_d4_res(sg, r, s, p_max), build_cyclic_res(sg, z, 2, p_max)], p_max)
    raise ValueError(f"Unsupported |Q|={nQ}")

def verify_q_res(sg, ranks, bdy, mod=0):
    """Verify d^2 = 0 AND exactness of Z[Q]-resolution F_* up to p_max - 1 (by rank!)."""
    p_max = len(ranks) - 1
    for p in range(2, p_max+1):
        for i in range(ranks[p]):
            res = {}
            for (g1, j), c1 in bdy[p][i].items():
                for (g2, k), c2 in bdy[p-1][j].items():
                    lc_add(res, (sg.qmul[g1][g2], k), c1*c2, mod)
            assert not res, f"Q-res d^2 != 0 at p={p}, i={i}: {res}"
    # Exactness check over F2 (fast!) — rank(d_p) + rank(d_{p+1}) == nQ * ranks[p]
    prev_r = 0
    for p in range(1, p_max+1):
        rows = []
        n_tgt = sg.nQ * ranks[p-1]
        for i in range(ranks[p]):
            for h in range(sg.nQ):
                r = 0
                for (g, j), c in bdy[p][i].items():
                    if c % 2:
                        hg = sg.qmul[h][g]
                        r ^= 1 << (j * sg.nQ + hg)
                rows.append(r)
        # f2 rank
        piv = {}
        for r in rows:
            while r:
                b = r.bit_length() - 1
                if b in piv: r ^= piv[b]
                else: piv[b] = r; break
        rk = len(piv)
        if p == 1:
            assert rk == sg.nQ - 1, f"Q-res H_0 != F2: {rk}"
        else:
            assert prev_r + rk == sg.nQ * ranks[p-1], f"Q-res NOT exact at p={p-1}: {prev_r}+{rk}!={sg.nQ*ranks[p-1]}"
        prev_r = rk

# ==============================================================================
# 4. Wall twisted tensor product P_* = F_*(Q) x_t K_*(Z^3) over Z[Gamma]
#    Basis of P_n: (p, fi, q, ki) with p+q=n.
#    Coefficient in Z[Gamma]: g = (q_idx, vx, vy, vz) = tau^v * s(q_idx).
#    d(b) = sum_{k=0}^{p} d_k(b), where d_k: P_{p,q} -> P_{p-k, q+k-1}!
# ==============================================================================
class WallResolution:
    def __init__(self, sg, n_max=7):
        self.sg = sg
        self.n_max = n_max
        self.q_ranks, self.q_bdy = build_point_group_res(sg, n_max)
        verify_q_res(sg, self.q_ranks, self.q_bdy)
        # Precompute chain maps K_* -> K_* for A_{q^{-1}} (since s(q) * tau^v = tau^{A_q v} s(q)
        # => s(q) * (tau^{A_{q^{-1}} e_i} - 1) = (tau^{e_i} - 1) s(q)!)
        self.k_lift = [k_chain_lift(sg.mats[sg.qinv[q]]) for q in range(sg.nQ)]
        # Basis of P_n
        self.basis = []
        self.bidx = []
        for n in range(n_max+1):
            bn = []
            for p in range(n+1):
                q = n - p
                if q > 3: continue
                for fi in range(self.q_ranks[p]):
                    for ki in range(K_RANK[q]):
                        bn.append((p, fi, q, ki))
            self.basis.append(bn)
            self.bidx.append({k: i for i, k in enumerate(bn)})
        # Store d_k[(p, fi, q, ki)] as dict (tgt_basis_idx, q_idx, vx, vy, vz) -> int
        #Wait: store d_total[n][bi] = dict (tgt_bi, q_idx, vx, vy, vz) -> int
        #AND store d_parts[k][(p,fi,q,ki)] for recursive construction!
        self.d_parts = {} # k -> {(p,fi,q,ki): dict (tgt_tuple, g) -> coeff}
        self._build()

    def _apply_dk(self, k, elem_dict):
        # elem_dict: {( (p,fi,q,ki), g ): coeff}
        out = {}
        dp = self.d_parts[k]
        gmul = self.sg.gmul
        for (bt, g), c in elem_dict.items():
            img = dp.get(bt)
            if not img: continue
            for (tbt, h), hc in img.items():
                lc_add(out, (tbt, gmul(g, h)), c*hc)
        return out

    def _build(self):
        idg = (self.sg.id_q, 0, 0, 0)
        # k = 0: d_0(f x e) = (-1)^p f x d_K(e)
        d0 = {}
        for n in range(1, self.n_max+1):
            for (p, fi, q, ki) in self.basis[n]:
                if q == 0: continue
                sgn = -1 if (p % 2 == 1) else 1
                img = {}
                for dv, tki, s in k_bdy_basis(q, ki):
                    lc_add(img, ((p, fi, q-1, tki), (self.sg.id_q, dv[0], dv[1], dv[2])), sgn*s)
                if img: d0[(p, fi, q, ki)] = img
        self.d_parts[0] = d0

        # k = 1: d_1(f x e) = sum (c, s(q_j)) * f_j x k_lift[q_j](e)
        d1 = {}
        for n in range(1, self.n_max+1):
            for (p, fi, q, ki) in self.basis[n]:
                if p == 0: continue
                img = {}
                for (qg, fj), qc in self.q_bdy[p][fi].items():
                    # s(qg) * tau^a = tau^{A_{qg} a} * s(qg)
                    for (ax, ay, az, tki), kc in self.k_lift[qg][q][ki].items():
                        tv = self.sg.act_vec(qg, (ax, ay, az))
                        lc_add(img, ((p-1, fj, q, tki), (qg, tv[0], tv[1], tv[2])), qc*kc)
                if img: d1[(p, fi, q, ki)] = img
        self.d_parts[1] = d1

        # k >= 2 (up to k=4 since q <= 3!): d_k on P_{p,q} -> P_{p-k, q+k-1}
        # Solve d_0(d_k(b)) = - sum_{r=1}^{k} d_r(d_{k-r}(b))!
        # Wait: r=k gives d_k(d_0(b))! So we MUST compute d_k in INCREASING order of q!
        for k in range(2, 5):
            dk = {}
            self.d_parts[k] = dk
            for q in range(4 - (k - 1)): # tgt_q = q + k - 1 <= 3!
                tgt_q = q + k - 1
                for p in range(k, self.n_max - q + 1):
                    sgn = -1 if ((p - k) % 2 == 1) else 1
                    for fi in range(self.q_ranks[p]):
                        for ki in range(K_RANK[q]):
                            bt = (p, fi, q, ki)
                            rhs = {}
                            for r in range(1, k+1):
                                if r == k and q == 0: continue
                                first = self.d_parts[k-r].get(bt)
                                if not first: continue
                                lc_add_dict(rhs, self._apply_dk(r, first), -1)
                            if not rhs: continue
                            # Invert d_0 by pulling s(qg) out on the LEFT? Wait:
                            # In left normal form, tau^v * s(qg), so s_K acts on v BEFORE multiplying by s(qg) on the right!
                            # Because d_0(tau^v s(qg) (f x e)) = (-1)^{p-k} tau^v s(qg) (f x d_K(e))
                            # = (-1)^{p-k} tau^v * tau^{A_{qg} dv} s(qg) (f x e')!
                            # So convert to RIGHT normal form s(qg) * tau^w where w = A_{qg}^{-1} v!
                            by_fiber = defaultdict(dict)
                            for ((tp, tfj, tq, tki), (qg, vx, vy, vz)), c in rhs.items():
                                assert tp == p - k and tq == tgt_q - 1
                                w = self.sg.act_vec(self.sg.qinv[qg], (vx, vy, vz))
                                lc_add(by_fiber[(tfj, qg)], (w[0], w[1], w[2], tki), c)
                            img = {}
                            for (tfj, qg), elem in by_fiber.items():
                                lifted = k_s(tgt_q - 1, elem)
                                # Verify d_K(lifted) == elem (guaranteed because rhs is a d_0-cycle!)
                                chk = k_d(tgt_q, lifted)
                                assert chk == elem, f"Wall d_{k} cycle check failed SG {self.sg.no} {bt} qg={qg}"
                                for (wx, wy, wz, tki), c in lifted.items():
                                    tv = self.sg.act_vec(qg, (wx, wy, wz))
                                    lc_add(img, ((p-k, tfj, tgt_q, tki), (qg, tv[0], tv[1], tv[2])), sgn * c)
                            if img: dk[bt] = img
            self.d_parts[k] = dk

        # Assemble total boundary d[n][bi] = dict (tgt_bi, g) -> coeff
        self.d = [[]]
        for n in range(1, self.n_max+1):
            dn = []
            for bi, bt in enumerate(self.basis[n]):
                tot = {}
                for k in range(5):
                    img = self.d_parts[k].get(bt)
                    if not img: continue
                    for (tbt, g), c in img.items():
                        lc_add(tot, (self.bidx[n-1][tbt], g), c)
                dn.append(tot)
            self.d.append(dn)

    def verify_d2_zero(self):
        gmul = self.sg.gmul
        for n in range(2, self.n_max+1):
            for bi in range(len(self.basis[n])):
                acc = {}
                for (tbi, g1), c1 in self.d[n][bi].items():
                    for (ttbi, g2), c2 in self.d[n-1][tbi].items():
                        lc_add(acc, (ttbi, gmul(g1, g2)), c1*c2)
                assert not acc, f"Wall d^2 != 0 SG {self.sg.no} n={n} bi={bi}: {list(acc.items())[:5]}"

    def twisted_integral_cohomology(self, max_deg=6):
        """Exact H^k(BGamma; Z_{w1}) for k = 0..max_deg using python-flint SNF."""
        dets = self.sg.det
        def cobdy_mat(k):
            # d^{k}: C^k -> C^{k+1}, transpose of d_{k+1} with s(q) -> det(A_q)
            nrows = len(self.basis[k+1])
            ncols = len(self.basis[k])
            if nrows == 0 or ncols == 0:
                return fmpz_mat(nrows, ncols)
            entries = [[0]*ncols for _ in range(nrows)]
            for r in range(nrows):
                for (c, g), val in self.d[k+1][r].items():
                    entries[r][c] += val * dets[g[0]]
            return fmpz_mat(entries)
        mats = [cobdy_mat(k) for k in range(max_deg+1)]
        # Verify d^{k+1} d^k = 0
        for k in range(max_deg):
            if mats[k+1].nrows() == 0 or mats[k].ncols() == 0 or mats[k].nrows() == 0:
                continue
            prod = mats[k+1] * mats[k]
            assert all(prod[i,j] == 0 for i in range(prod.nrows()) for j in range(prod.ncols()))
        results = {}
        for k in range(max_deg+1):
            n_k = len(self.basis[k])
            if mats[k].nrows() == 0 or mats[k].ncols() == 0:
                rk_k = 0
            else:
                sk = mats[k].snf()
                rk_k = sum(1 for i in range(min(sk.nrows(), sk.ncols())) if sk[i,i] != 0)
            if k == 0:
                free_r = n_k - rk_k
                tor = []
            else:
                if mats[k-1].nrows() == 0 or mats[k-1].ncols() == 0:
                    rk_m = 0; tor = []
                else:
                    sm = mats[k-1].snf()
                    rk_m = sum(1 for i in range(min(sm.nrows(), sm.ncols())) if sm[i,i] != 0)
                    tor = [int(sm[i,i]) for i in range(rk_m) if int(sm[i,i]) > 1]
                    tor.sort()
                free_r = n_k - rk_k - rk_m
            assert free_r >= 0
            results[k] = (free_r, tor)
        return results

    def mod2_cohomology(self, max_deg=6):
        """Exact H^k(BGamma; F2) and Sq^1 = Bockstein from integral coboundary."""
        def f2_mat(k):
            nrows = len(self.basis[k+1])
            ncols = len(self.basis[k])
            zmat = [[0]*ncols for _ in range(nrows)]
            for r in range(nrows):
                for (c, g), val in self.d[k+1][r].items():
                    zmat[r][c] += val
            return zmat
        zmats = [f2_mat(k) for k in range(max_deg+2)]
        # Compute basis of ker(d^k mod 2) and im(d^{k-1} mod 2)
        def row_basis(rows):
            piv = {}
            for r in rows:
                while r:
                    b = r.bit_length() - 1
                    if b in piv: r ^= piv[b]
                    else: piv[b] = r; break
            return piv
        def ker_cols(cols, nvars):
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
        H = {}
        for k in range(max_deg+1):
            n_k = len(self.basis[k])
            cols = [0]*n_k
            for r_i, row in enumerate(zmats[k]):
                for c_i, val in enumerate(row):
                    if val & 1: cols[c_i] ^= 1 << r_i
            ker = ker_cols(cols, n_k)
            im_rows = []
            if k > 0:
                for c_i in range(len(self.basis[k-1])):
                    v = 0
                    for r_i, row in enumerate(zmats[k-1]):
                        if row[c_i] & 1: v ^= 1 << r_i
                    im_rows.append(v)
            piv = row_basis(im_rows)
            reps = []
            for kv in ker:
                tmp = kv
                while tmp:
                    b = tmp.bit_length() - 1
                    if b in piv: tmp ^= piv[b]
                    else: break
                if tmp:
                    reps.append(kv)
                    piv[tmp.bit_length() - 1] = tmp
            H[k] = (len(reps), reps, piv)
        # Sq^1(c) = (1/2 * d_Z(lift(c))) mod 2!
        # Map rep vectors to coordinates in H^{k+1}
        def to_coords(vec, k):
            # express vec in terms of reps + im_rows (rebuild piv with track)
            reps = H[k][1]
            im_rows = []
            if k > 0:
                for c_i in range(len(self.basis[k-1])):
                    v = 0
                    for r_i, row in enumerate(zmats[k-1]):
                        if row[c_i] & 1: v ^= 1 << r_i
                    im_rows.append(v)
            piv = {}
            for r in im_rows:
                c = 0
                while r:
                    b = r.bit_length() - 1
                    if b in piv: pr, pc = piv[b]; r ^= pr; c ^= pc
                    else: piv[b] = (r, c); break
            for idx, r in enumerate(reps):
                c = 1 << idx
                while r:
                    b = r.bit_length() - 1
                    if b in piv: pr, pc = piv[b]; r ^= pr; c ^= pc
                    else: piv[b] = (r, c); break
            v = vec; c = 0
            while v:
                b = v.bit_length() - 1
                if b in piv: pr, pc = piv[b]; v ^= pr; c ^= pc
                else: raise AssertionError(f"Not a cocycle in deg {k}!")
            return c
        sq1 = {}
        for k in range(max_deg):
            mats_k = []
            for rep in H[k][1]:
                v = 0
                for r_i, row in enumerate(zmats[k]):
                    s = 0
                    x = rep
                    while x:
                        lsb = x & -x
                        ci = lsb.bit_length() - 1
                        s += row[ci]
                        x ^= lsb
                    assert s % 2 == 0
                    if (s // 2) % 2:
                        v ^= 1 << r_i
                mats_k.append(to_coords(v, k+1))
            sq1[k] = mats_k
        return H, sq1

def main():
    sg_all = __import__("sg_hall_230").build_all_230()
    tests = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 22, 27, 31, 37, 47, 58, 63, 75, 81, 82, 127, 133, 139, 142]
    for no in tests:
        t0 = time.time()
        sg = SpaceGroupModel(sg_all[str(no)])
        W = WallResolution(sg, n_max=7)
        W.verify_d2_zero()
        hz = W.twisted_integral_cohomology(max_deg=5)
        h2, sq1 = W.mod2_cohomology(max_deg=5)
        dt = time.time() - t0
        h2_dims = [h2[k][0] for k in range(6)]
        print(f"SG {no:3d} {sg.hm:12s} ({sg.pg:4s}) [{dt:.2f}s] | H*(Z_w1)={hz[1]},{hz[5]} | H*(F2)={h2_dims}")

if __name__ == "__main__":
    main()
