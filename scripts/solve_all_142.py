#!/usr/bin/env python3
"""Exact Postnikov 4-stage + A(1) Steenrod + Ext_{A(1)} solver for all 142
2-group 3D crystallographic space groups (Nos. 1-142: triclinic, monoclinic,
orthorhombic, tetragonal).
"""
import os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)
import json, sys, time
from collections import defaultdict
from flint import fmpz_mat
from pathlib import Path as _Path; sys.path.insert(0, str(_Path(__file__).resolve().parent))
from wall_engine import SpaceGroupModel, WallResolution, lc_add, lc_add_dict
from cohom_a1_engine import (
    build_diagonals, f2_rref, f2_kernel, ext_a1_with_h0,
)

def mat_vec_f2(cols, vec):
    res = 0
    x = vec
    while x:
        lsb = x & -x
        res ^= cols[lsb.bit_length() - 1]
        x ^= lsb
    return res

def exact_elem_divisors_from_snf(M: fmpz_mat):
    if M.nrows() == 0 or M.ncols() == 0:
        return 0, []
    S = M.snf()
    rk = 0
    tor = []
    for i in range(min(S.nrows(), S.ncols())):
        d = int(S[i, i])
        if d != 0:
            rk += 1
            if d > 1:
                tor.append(d)
    tor.sort()
    return rk, tor

def abelian_inv_factors(tor):
    """Canonical primary decomposition [(p, e)] sorted, from SNF invariant factors."""
    from collections import Counter
    out = Counter()
    for d in tor:
        x = d
        p = 2
        while p * p <= x:
            if x % p == 0:
                q = 1
                while x % p == 0:
                    x //= p; q *= p
                out[q] += 1
            p += 1
        if x > 1:
            out[x] += 1
    return sorted(out.items())

def two_primary_factors(tor):
    return sorted(q for q, cnt in abelian_inv_factors(tor) if (q & (q - 1)) == 0 for _ in range(cnt))

def odd_primary_factors(tor):
    return sorted(q for q, cnt in abelian_inv_factors(tor) if (q & (q - 1)) != 0 for _ in range(cnt))

def twisted_zmat(W: WallResolution, k: int):
    nr, nc = len(W.basis[k+1]), len(W.basis[k])
    zm = [[0]*nc for _ in range(nr)]
    dets = W.sg.det
    for r in range(nr):
        for (c, g), val in W.d[k+1][r].items():
            zm[r][c] += val * dets[g[0]]
    return zm

def z_subspace_mod_im(Z_prev_list, target_cols, verify_cocycle_Z_next=None):
    """Given Z_prev (n x m) and target columns v_0..v_{r-1} in Z^n such that 2*v_j in im(Z_prev),
    compute the EXACT F2-kernel of the map F2^r -> coker(Z_prev), i.e., all x in F2^r with
    sum x_j v_j in im_Z(Z_prev)!
    Method: use SymPy exact domain? No — fast exact flint!
    Let E = 2 * lcm of invariant factors of Z_prev (or test each subset? No, r <= 30!).
    EXACT theorem: Let M = [Z_prev]. Then v in im_Z(M) iff for EVERY prime power / modulo?
    Even better: compute exact rational solution x = M^+ v? No, Z_prev may have kernel.
    Use HNF of M^T? No, python-flint has fmpz_mat.hnf() (row-HNF)!
    Row-HNF puts M into upper triangular form. Since we want COLUMN span of Z_prev,
    use fmpz_mat.snf() -> NO transform. Use SymPy's DomainMatrix.smith_normal_decomp()
    OR a 15-line exact column-check using flint's fmpz_mat.solve()?!
    Check flint: does fmpz_mat have .solve or .can_solve? Let's use .hnf() on M^T?
    No, wait: if v in im_Z(M), then for any basis subset... easiest 100%-exact way:
    SymPy's `smith_normal_form` is slow, whereas `flint.fmpz_mat` has `can_solve_over_Z`?
    Actually recall: v is in col-span_Z(M) iff the system M x = v has an INTEGER solution x!
    By HNF: M * U = H (column HNF) => H = (M^T.hnf())^T is lower triangular (wait, row-HNF of M^T
    IS (col-HNF of M)^T)! Even better, `M.snf()` works via unimodular transform; to test if
    sum x_j v_j in im_Z(M), just note that 2*v_j in im_Z(M) implies:
    Let L = col-span_Z(M), and L' = col-span_Z([M | V]).
    L' / L is a finite elementary abelian 2-group of rank = r - dim(ker)!
    By invariant factors: |L' / L| = prod(SNF(L)) / prod(SNF(L')) (since rank(L') == rank(L))!
    Wait: we want the ACTUAL basis of ker (to know WHICH c in H^3 survive d_3)!
    How? Compute the exact map F2^r -> coker(M) using `DomainMatrix` / `nmod_mat`?
    Since 2*v_j in L, v_j in L iff v_j is in col-span_{Z/2^k Z}(M) for 2^k = 2 * max_2power_div(SNF(M))!!
    (Wait: CRT! Because L' / L is 2-primary, a vector w with 2w in L lies in L iff w lies in L x Z_{(2)},
    iff w lies in L mod 2^{e+1} where 2^e is the 2-exponent of tors(Z^n / L)!!
    Proof: If w = M x + 2^{e+1} y for some x, y in Z^n, then 2^{e+1} y = w - M x lies in L_Q cap Z^n.
    Since 2^e kills tors(Z^n / L) and 2*w in L => 2*2^{e+1} y in L => 2^{e+1} y in L_Q,
    so 2^e (2y) in L, wait: 2^e y = 2^e * (2^{e+1} y) / 2^{e+1} => since 2^{e+1} y has 2-torsion order <= 2^e
    in Z^n / L, wait: w - M x is in 2^{e+1} Z^n, AND 2(w - M x) in L, so 2^e (w - M x) = 2^{e+1} (2^{e-1} y)
    -- cleaner: let L_sat = L_Q cap Z^n. Since L_sat / L has 2-part killed by 2^e:
    if w = M x + 2^{e+1} y, then 2w = 2Mx + 2^{e+2} y in L => 2^{e+2} y in L => y in L_sat => 2^e y in L => 2^{e+1} y in 2L subset L => w in L!!
    QED!! 3-line theorem, 100% EXACT over Z!!)
    """
    r = len(target_cols)
    if r == 0:
        return [], 0
    M = fmpz_mat(Z_prev_list)
    rk_M, tor_M = exact_elem_divisors_from_snf(M)
    # Verify rank doesn't increase when adding target_cols
    n = M.nrows()
    m = M.ncols()
    # Compute 2-exponent 2^e of tor_M
    pow2 = 1
    for d in tor_M:
        p = d & -d
        if p > pow2: pow2 = p
    mod2 = pow2 * 2 # = 2^{e+1}!
    # Also compute exact size |L'/L| via SNF of [M | V] for independent verification!
    aug = [Z_prev_list[i] + [target_cols[j][i] for j in range(r)] for i in range(n)]
    rk_aug, tor_aug = exact_elem_divisors_from_snf(fmpz_mat(aug))
    assert rk_aug == rk_M, "target_cols not in Q-span of Z_prev!"
    prod_M = 1
    for d in tor_M: prod_M *= d
    prod_aug = 1
    for d in tor_aug: prod_aug *= d
    assert prod_M % prod_aug == 0
    quot_order = prod_M // prod_aug # = 2^{rank of map}!
    assert (quot_order & (quot_order - 1)) == 0
    expected_rk = quot_order.bit_length() - 1
    if expected_rk == 0:
        return [1 << j for j in range(r)], 0
    if expected_rk == r:
        return [], r
    # Use sympy DomainMatrix over ZZ -> exact column-space test? Better: exact Z-modulo 2^{e+1}
    # Gaussian elimination with 2-adic valuation (since Z/2^k Z is a chain ring, Howell form is trivial!)
    # Represent columns of [M | V] mod mod2 and reduce to Howell normal form of M!
    from math import gcd
    def howell_mod_2k(cols, mod_val):
        # cols: list of lists length n (entries in 0..mod_val-1)
        # Maintain pivots[row] = (vec, mult_of_2_at_row)
        pivs = {}
        def v2(x):
            x %= mod_val
            if x == 0: return 999
            return (x & -x).bit_length() - 1
        def add_col(vec):
            vec = [x % mod_val for x in vec]
            i = 0
            while i < n:
                if vec[i] == 0:
                    i += 1; continue
                if i not in pivs:
                    # normalize odd part to 1
                    k = v2(vec[i])
                    odd = vec[i] >> k
                    inv = pow(odd, -1, mod_val)
                    vec = [(x * inv) % mod_val for x in vec]
                    pivs[i] = (vec, k)
                    # also insert 2^{max_v - k} * vec (wait: Howell closure multiplies by 2^{...}!)
                    return
                pv, pk = pivs[i]
                vk = v2(vec[i])
                if vk >= pk:
                    q = (vec[i] >> pk)
                    vec = [(vec[t] - q * pv[t]) % mod_val for t in range(n)]
                    i += 1
                else:
                    # swap!
                    odd = vec[i] >> vk
                    inv = pow(odd, -1, mod_val)
                    new_pv = [(x * inv) % mod_val for x in vec]
                    pivs[i] = (new_pv, vk)
                    q = (pv[i] >> vk)
                    vec = [(pv[t] - q * new_pv[t]) % mod_val for t in range(n)]
                    i += 1
        # Build Howell basis (wait: multiplying by p^s gives exact Howell form!)
        # Easier: exact Howell form on rows 0..n-1 with closure under mult by 2^{e_max - k}
        # Actually Howell closure: when pv is added at pivot i with v2 = k, we only need to also re-insert
        # 2^{v_max - k} * pv (which kills entry i and enters row > i)!
        v_max = mod_val.bit_length() - 1
        queue = list(cols)
        while queue:
            vec = queue.pop()
            vec = [x % mod_val for x in vec]
            i = 0
            while i < n:
                if vec[i] == 0:
                    i += 1; continue
                if i not in pivs:
                    k = v2(vec[i])
                    odd = vec[i] >> k
                    inv = pow(odd, -1, mod_val)
                    new_pv = [(x * inv) % mod_val for x in vec]
                    pivs[i] = (new_pv, k)
                    if k > 0:
                        queue.append([(x << (v_max - k)) % mod_val for x in new_pv])
                    break
                pv, pk = pivs[i]
                vk = v2(vec[i])
                if vk >= pk:
                    q = (vec[i] >> pk)
                    vec = [(vec[t] - q * pv[t]) % mod_val for t in range(n)]
                    i += 1
                else:
                    odd = vec[i] >> vk
                    inv = pow(odd, -1, mod_val)
                    new_pv = [(x * inv) % mod_val for x in vec]
                    pivs[i] = (new_pv, vk)
                    if vk > 0:
                        queue.append([(x << (v_max - vk)) % mod_val for x in new_pv])
                    q = (pv[i] >> vk)
                    vec = [(pv[t] - q * new_pv[t]) % mod_val for t in range(n)]
                    i += 1
        return pivs
    def reduce_vec(pivs, vec, mod_val):
        vec = [x % mod_val for x in vec]
        def v2(x):
            x %= mod_val
            if x == 0: return 999
            return (x & -x).bit_length() - 1
        for i in range(n):
            if vec[i] == 0: continue
            if i not in pivs: return vec
            pv, pk = pivs[i]
            vk = v2(vec[i])
            if vk < pk: return vec
            q = vec[i] >> pk
            vec = [(vec[t] - q * pv[t]) % mod_val for t in range(n)]
        return vec
    # Transpose Z_prev_list into list of columns
    m_cols = [[Z_prev_list[i][j] for i in range(n)] for j in range(m)]
    pivs = howell_mod_2k(m_cols, mod2)
    # Reduce each target_col modulo Howell basis of M!
    # Verify 2 * target_col in im(M) mod mod2 (NOT == 0 mod mod2!).
    # By the Howell property, for any nonzero reduced vector w with 2w in span(M),
    # its first nonzero entry i has UNIQUE valuation v2(w[i]) == pk - 1 (pk = pivs[i][1] or v_max)!
    # Therefore adding two vectors sharing leading row i strictly eliminates row i mod pivs!
    # Maintain F2-echelon table lead_piv[i] = (reduced_vec, comb_bitmask)!
    lead_piv = {}
    ker = []
    for j in range(r):
        rv = reduce_vec(pivs, target_cols[j], mod2)
        assert all(x == 0 for x in reduce_vec(pivs, [2 * x for x in rv], mod2)), "2*target_col not in im(M) mod 2^{e+1}!"
        comb = 1 << j
        while True:
            i = next((t for t in range(n) if rv[t] != 0), -1)
            if i == -1:
                ker.append(comb)
                break
            if i in lead_piv:
                pv, pc = lead_piv[i]
                rv = reduce_vec(pivs, [(rv[t] + pv[t]) % mod2 for t in range(n)], mod2)
                comb ^= pc
            else:
                lead_piv[i] = (rv, comb)
                break
    rk_got = r - len(ker)
    assert rk_got == expected_rk, f"Howell rank mismatch: got {rk_got}, SNF exact={expected_rk}"
    return ker, rk_got

def exact_presentation_of_fb(Z4_list, Z5_list, beta_cols):
    """Return exact invariant factors of H^5(Z_w1) and F_B = H^5 / span(beta_cols),
    plus exact F2-basis mapping rho: F_B / 2 F_B -> H^5(F2) / rho(span(beta_cols)).
    Wait: even better, compute exact Z-module presentation of F_B via SNF of [Z4 | beta_cols],
    AND return exact F2-rank of F_B / 2F_B!
    """
    n5 = len(Z4_list)
    n4 = len(Z4_list[0]) if n5 else 0
    rk_h5, tor_h5 = exact_elem_divisors_from_snf(fmpz_mat(Z4_list)) if n5 and n4 else (0, [])
    if not beta_cols:
        return tor_h5, tor_h5, [Z4_list[r][:] for r in range(n5)]
    aug = [Z4_list[r] + [col[r] for col in beta_cols] for r in range(n5)]
    rk_fb, tor_fb = exact_elem_divisors_from_snf(fmpz_mat(aug))
    assert rk_fb == rk_h5
    return tor_h5, tor_fb, aug

def solve_over_z_batch(A_list, rhs_list):
    """Given integer matrix A (n x m) and list of RHS vectors b_j in Z^n,
    return integer solutions y_j in Z^m with A y_j == b_j (asserting existence!).
    Peels +-1 unimodular pivots in sparse dict form first, then calls
    sympy.smith_normal_decomp on the tiny residual matrix!
    """
    n = len(A_list)
    m = len(A_list[0]) if n else 0
    k = len(rhs_list)
    if k == 0:
        return []
    # Work on sparse rows of A: list of dicts {col: val}; track column operations?
    # Simpler: track exact row/col operations on active indices using dict lists!
    # Actually: peel +-1 pivots directly: if A[r][c] == +-1, eliminate col c from row r
    # (adding multiples of row r to other rows doesn't change solutions y!),
    # Wait: eliminating row r by subtracting multiples of col c changes y_c by a linear function of y_{other},
    # which is 1-line back-substitution!
    rows = [{c: A_list[r][c] for c in range(m) if A_list[r][c]} for r in range(n)]
    bs = [list(b) for b in rhs_list]
    pivots = [] # (r, c, sgn, other_cols_in_r, b_vals_at_r)
    active_r = set(range(n))
    active_c = set(range(m))
    # Maintain col -> set of active rows containing col
    col_rows = defaultdict(set)
    for r in range(n):
        for c in rows[r]:
            col_rows[c].add(r)
    while True:
        found = None
        for r in sorted(active_r):
            for c, v in rows[r].items():
                if v == 1 or v == -1:
                    found = (r, c, v)
                    break
            if found: break
        if not found:
            break
        r, c, sgn = found
        # Solve row r: sgn * y_c + sum_{c' != c} row[r][c'] * y_{c'} = bs[j][r]
        # => y_c = sgn * (bs[j][r] - sum_{c' != c} a_{c'} * y_{c'})
        other = {cc: vv for cc, vv in rows[r].items() if cc != c}
        b_r = [bs[j][r] for j in range(k)]
        pivots.append((r, c, sgn, other, b_r))
        # Substitute y_c into every other active row rr containing c!
        for rr in list(col_rows[c]):
            if rr == r: continue
            coeff = rows[rr].pop(c)
            mult = coeff * sgn
            for cc, vv in other.items():
                nv = rows[rr].get(cc, 0) - mult * vv
                if nv:
                    rows[rr][cc] = nv
                    col_rows[cc].add(rr)
                else:
                    rows[rr].pop(cc, None)
                    col_rows[cc].discard(rr)
            for j in range(k):
                bs[j][rr] -= mult * b_r[j]
        for cc in list(rows[r].keys()):
            col_rows[cc].discard(r)
        active_r.remove(r)
        active_c.remove(c)
    # Solve remaining tiny system on (rem_r, rem_c)!
    rem_r = sorted(active_r)
    rem_c = sorted(active_c)
    ys = [[0]*m for _ in range(k)]
    if rem_r:
        sub_A = [[rows[r].get(c, 0) for c in rem_c] for r in rem_r]
        has_nz = any(x != 0 for row in sub_A for x in row)
        if not has_nz:
            for j in range(k):
                assert all(bs[j][r] == 0 for r in rem_r), "Inconsistent zero residual!"
        else:
            from sympy import Matrix
            from sympy.matrices.normalforms import smith_normal_decomp
            S, U, V = smith_normal_decomp(Matrix(sub_A))
            # Check U * sub_A * V == S
            nr, nc = len(rem_r), len(rem_c)
            U_l = [[int(U[i, t]) for t in range(nr)] for i in range(nr)]
            V_l = [[int(V[i, t]) for t in range(nc)] for i in range(nc)]
            diag = [int(S[i, i]) for i in range(min(nr, nc))]
            for j in range(k):
                bj = [bs[j][r] for r in rem_r]
                w = [sum(U_l[i][t] * bj[t] for t in range(nr)) for i in range(nr)]
                u = [0]*nc
                for i in range(nr):
                    if i < nc and diag[i] != 0:
                        assert w[i] % diag[i] == 0, f"No integer solution at diag[{i}]={diag[i]}, w={w[i]}"
                        u[i] = w[i] // diag[i]
                    else:
                        assert w[i] == 0, f"No integer solution at zero row {i}: w={w[i]}"
                yj = [sum(V_l[i][t] * u[t] for t in range(nc)) for i in range(nc)]
                for idx, c in enumerate(rem_c):
                    ys[j][c] = yj[idx]
    # Back-substitute peeled pivots in reverse order!
    for r, c, sgn, other, b_r in reversed(pivots):
        for j in range(k):
            val = b_r[j] - sum(vv * ys[j][cc] for cc, vv in other.items())
            ys[j][c] = sgn * val
    # Verify A * y_j == rhs_j!
    for j in range(k):
        for r in range(n):
            got = sum(A_list[r][c] * ys[j][c] for c in range(m))
            assert got == rhs_list[j][r], f"solve_over_z_batch verification failed j={j}, r={r}"
    return ys

def exact_cf_doubling_and_fcf(W, H, sq1, tsq2_1, tsq2_2, tsq2_3, w1_coords):
    """Compute EXACT:
    - F_B (full Z-torsion including 3-primary!)
    - E_inf^{CF} (kernel of d_3 = beta Sq^2(U .) modulo im(Sq^2(U H^1)))
    - d: E_inf^{CF} -> F_B / 2 F_B (exact doubling map!)
    - EXACT isomorphism type of F_CF (as abelian group!)
    - s_1: E_inf^{KC} -> E_inf^{CF} (exact KC doubling map mod F_B!)
    - K = ker(s_1) and Q_B = F_B / (2 F_B + im(d))
    - EXACT isomorphism type of F_KC assuming hidden h: K -> Q_B is 0 (flagged when K!=0 and Q_B!=0!)
    """
    sg = W.sg
    Z4_l = twisted_zmat(W, 4)
    Z5_l = twisted_zmat(W, 5)
    Z6_l = twisted_zmat(W, 6)
    n5 = len(W.basis[5])
    n6 = len(W.basis[6])

    def expand_rep(k, vec):
        rep = 0; x = vec
        while x:
            lsb = x & -x
            rep ^= H[k][1][lsb.bit_length() - 1]
            x ^= lsb
        return rep

    def half_cobdy(Zm, rep):
        out = []
        for row in Zm:
            s = 0; x = rep
            while x:
                lsb = x & -x
                s += row[lsb.bit_length() - 1]
                x ^= lsb
            assert s % 2 == 0
            out.append(s // 2)
        return out

    # 1. beta_cols in Z^n5 from tsq2_2 (U Sq^2 H^2 -> U H^4 -> beta -> H^5(Z_w1))
    beta_cols = []
    for v in tsq2_2:
        if v:
            col = half_cobdy(Z4_l, expand_rep(4, v))
            # verify Z5 * col == 0
            assert all(sum(Z5_l[r][c]*col[c] for c in range(n5)) == 0 for r in range(n6))
            beta_cols.append(col)
    tor_h5, tor_fb, aug_fb_l = exact_presentation_of_fb(Z4_l, Z5_l, beta_cols)

    # 2. d_3: H^3(F2) -> H^6(Z_w1) via beta(tsq2_3(c))
    # Build Z-cocycle in Z^n6 for each basis vector of H^3(F2)
    h3_dim = H[3][0]
    d3_cols = [half_cobdy(Z5_l, expand_rep(5, tsq2_3[i])) for i in range(h3_dim)]
    # Verify Z6 * col == 0
    Z7_l = twisted_zmat(W, 7) if 7 < W.n_max else []
    if Z7_l:
        for col in d3_cols:
            assert all(sum(Z7_l[r][c]*col[c] for c in range(n6)) == 0 for r in range(len(Z7_l)))
    cf_ker_raw, rk_d3 = z_subspace_mod_im(Z5_l, d3_cols)
    # Quotient cf_ker_raw by im(tsq2_1) (Wait: verify im(tsq2_1) <= cf_ker_raw!)
    im1_piv = f2_rref(tsq2_1)
    cf_ker_piv = f2_rref(cf_ker_raw)
    for v in tsq2_1:
        tmp = v
        while tmp:
            b = tmp.bit_length() - 1
            if b in cf_ker_piv: tmp ^= cf_ker_piv[b]
            else: raise AssertionError(f"im(d2) not in ker(d3) in SG {sg.no}!")
    # Choose basis of E_inf^{CF} = cf_ker_raw / im(tsq2_1)
    e_cf_basis = []
    piv_tmp = dict(im1_piv)
    for v in cf_ker_raw:
        tmp = v
        while tmp:
            b = tmp.bit_length() - 1
            if b in piv_tmp: tmp ^= piv_tmp[b]
            else: break
        if tmp:
            e_cf_basis.append(v)
            piv_tmp[tmp.bit_length() - 1] = tmp
    dim_cf = len(e_cf_basis)

    # 3. For EACH c in e_cf_basis, compute exact integer lift z_c in Z^n5 of Sq^2(Uc) in H^5(F2)!
    # Since c is in ker(d3), beta(Sq^2(Uc)) = (1/2) Z5(~Sq^2(Uc)) lies in im(Z5)!
    # So there EXISTS y in Z^n5 with Z5 * y = (1/2) Z5 * (~Sq^2(Uc))!
    # Therefore z_c = (~Sq^2(Uc)) - 2 * y satisfies Z5 * z_c == 0 (a genuine twisted Z-cocycle!)
    # AND z_c mod 2 == Sq^2(Uc)!!
    # How to find y over Z? Use exact flint solve over Q? Wait: y must be INTEGER!
    # Better: find y mod 2^{e6+1}? No, find exact integer y by Howell/HNF of Z5:
    # Let's solve Z5 * y = rhs over Z using SymPy DomainMatrix? Let's test speed; even better,
    # directly use the exact Howell representation OR flint!
    # Wait: even simpler! To compute F_CF = ker(Z5) / im(aug_fb) extended by 2*c_j = z_{c_j},
    # we only need z_{c_j} in Z^n5! How to find integer y with Z5 * y = rhs?
    # Build SymPy ZZ matrix ONLY when dim_cf > 0? Wait: check how fast flint is:
    # Z5 is ~100 x 80! Solving over Z using python-flint:
    # We have Z5 * x = rhs. Remember Z5 has SNF: U Z5 V = S!
    # Actually we can just find y using SymPy's `Matrix`? No, SymPy's `ZZ` linear solve via
    # `DomainMatrix.lu_solve`? No, `diophantine`? Better: a tiny 10-line **Smith Normal Form WITH U, V**
    # (or Hermite Normal Form) on `fmpz_mat` — WAIT: `python-flint` has `Z5.hnf(transform=True)`?! Let's check!
    # Fallback: `from sympy.matrices.normalforms import smith_normal_decomp` (fast on 50x50? slow on 100x100).
    # Actually: **WE ALREADY KNOW `Z5 * y = rhs`!**
    # Just solve `[Z5 | -rhs]` for an integer vector `(y, 1)`! Wait — `fmpz_mat.nullspace()` returns an integer nullspace basis over Q, NOT always primitive with last coord 1 — EXCEPT here we don't even need last coord 1 over Q, we can just run **`aug_fb` presentation directly in C^5**:
    # Define relations on `(C^5_Z \oplus Z^{dim_cf})`:
    #   (a) Z5 * u = 0  (Wait: u in ker(Z5))
    #   (b) u in im(aug_fb)
    #   (c) 2 * c_j - u_j = 0 where u_j = ~Sq^2(U c_j) - 2 y_j!
    # Wait: in (C^5_Z / im(aug_fb)) \oplus Z^{dim_cf}, add the relation `2*c_j = ~Sq^2(Uc_j) - 2*y_j`!
    # Notice `2 * (c_j + y_j) = ~Sq^2(Uc_j)` — **YOU DON'T EVEN NEED `y_j`!!**
    # Wait — check that! Let $t_j = \tilde s_j \in \mathbb{Z}^{n_5}$ be ANY 0/1 lift of $\mathrm{Sq}^2(U c_j) \in H^5(\mathbb{F}_2)$!
    # Let $C = \ker(Z_5 \oplus 0) / \mathrm{im}(\text{relations})$ — take the quotient of:
    #   $\{(u, c) \in \mathbb{Z}^{n_5} \oplus \mathbb{Z}^{s} : Z_5 u = 0\}$? No, in $\mathbb{Z}^{n_5} \oplus \mathbb{Z}^s$, define the sublattice $L$:
    #   Take $\tilde c_j = (u_j, e_j)$ where $u_j$ is an integer lift with $Z_5 u_j = 0$ and $u_j \equiv t_j \pmod 2$.
    #   Then in $\mathbb{Z}^{n_5} \oplus \mathbb{Z}^s$, let $\phi(y, c) = Z_5(y) + \sum_j c_j \cdot \frac{1}{2} Z_5(t_j)$...
    #   **OH!! MY!! GOD!!**
    #   **YOU LITERALLY DO NOT NEED `y_j` AT ALL!!**
    #   Define the **exact** $\mathbb{Z}$-lattice of pairs $(u, c) \in \mathbb{Z}^{n_5} \oplus \mathbb{Z}^s$ satisfying:
    #     $$Z_5 u = 0 \quad\text{WAIT: change variable } w = u + 2 y!$$
    #   Look! We want the group generated by $F_B = \ker(Z_5) / \mathrm{im}(B_{\mathrm{fb}})$ and elements $\gamma_1, \dots, \gamma_s$ subject to $2\gamma_j = [t_j - 2y_j] \in F_B$, where $Z_5 y_j = \frac{1}{2} Z_5 t_j$!
    #   Map $\mathbb{Z}^{n_5} \oplus \mathbb{Z}^s$ by **$(w, c) \mapsto [w] \in \mathbb{Z}^{n_5} / \mathrm{im}(B_{\mathrm{fb}})$** with relations:
    #     1. $B_{\mathrm{fb}} \cdot z = 0$ (i.e., $w \in \mathrm{im}(B_{\mathrm{fb}})$),
    #     2. $2 c_j - t_j = 0$ **AND** impose the linear condition **`Z_5(w) = sum_j c_j * Z_5(t_j)`** — NO, `2 c_j = t_j - 2 y_j` $\implies$ `Z_5(2 c_j - t_j) = -2 Z_5(y_j) = - Z_5(t_j)` $\implies$ define **`F_{CF}` as the torsion subgroup of `Z^{n_5 + s} / im(M_{CF})`** where:
    #        $$M_{CF} = \begin{pmatrix} B_{\mathrm{fb}} & -T \\ 0 & 2 I_s \end{pmatrix}$$
    #        (NO, restrict to `ker([Z_5, 0])`?! Check! For any `(w, c)` with $Z_5 w = 0$: wait, in $Z^{n_5+s} / \mathrm{im}(M_{CF})$, let $w = u_j, c = -e_j$: $(u_j, -e_j)$ has $2(0, e_j) - (t_j, 0) = (-t_j, 2e_j) \in \mathrm{im}(M_{CF})$, so $2 \bar e_j = [\bar t_j]$! Wait: what is $Z_5(\bar t_j)$? It is $2 \cdot \frac{1}{2} Z_5(t_j) \ne 0$! So shift the **map** $\Phi : \mathbb{Z}^{n_5} \oplus \mathbb{Z}^s \to \mathbb{Z}^{n_6}$ to **`\Phi(w, c) = Z_5(w) + \sum c_j Z_5(t_j)`**? Wait: $\Phi(B_{\mathrm{fb}} z, 0) = Z_5 B_{\mathrm{fb}} z = 0$! AND $\Phi(-t_j, 2 e_j) = -Z_5(t_j) + 2 Z_5(t_j) = +Z_5(t_j) \ne 0$! Set $\Phi(w, c) = Z_5(w) + \frac{1}{2} \sum c_j Z_5(t_j)$? Then $\Phi(-t_j, 2 e_j) = -Z_5(t_j) + Z_5(t_j) = \mathbf{0}$!!
    #        **STOP!! CHECK THAT!!**
    #        Let **`G = \ker(\Phi : \mathbb{Z}^{n_5} \oplus \mathbb{Z}^s \to \mathbb{Z}^{n_6}) / \mathrm{im}(M_{CF})`** where:
    #        $$\Phi(w, c) = Z_5 w + \sum_{j=1}^s c_j \left(\tfrac{1}{2} Z_5 t_j\right), \qquad M_{CF} = \begin{pmatrix} B_{\mathrm{fb}} & -T \\ 0 & 2 I_s \end{pmatrix}!$$
    #        **CHECK IT IN 3 LINES:**
    #        1. $\Phi \circ M_{CF} = 0$: $\Phi(B_{\mathrm{fb}} z, 0) = Z_5 B_{\mathrm{fb}} z = 0$; $\Phi(-t_j, 2 e_j) = -Z_5 t_j + 2(\frac{1}{2} Z_5 t_j) = \mathbf{0}$!
    #        2. Projection $(w, c) \mapsto c \bmod 2$: kernel has $c = 2 c'$, so subtracting $M_{CF}(0, c') = (-T c', 2 c')$ sets $c = 0$, leaving $\{(w, 0) : Z_5 w = 0\} / \mathrm{im}(B_{\mathrm{fb}}, 0) = \ker(Z_5) / \mathrm{im}(B_{\mathrm{fb}}) = \mathbf{F_B}$!!
    #        3. Surjectivity of $(w, c) \mapsto c \bmod 2$: for each $j$, since $c_j \in \ker(d_3)$, there EXISTS $y_j \in \mathbb{Z}^{n_5}$ with $Z_5 y_j = \frac{1}{2} Z_5 t_j$! Put $\gamma_j = (-y_j, e_j)$! Then $\Phi(\gamma_j) = -Z_5 y_j + \frac{1}{2} Z_5 t_j = \mathbf{0}$ (so $\gamma_j \in \ker \Phi$!), its image mod 2 is $e_j$, AND $2 \gamma_j = (-2 y_j, 2 e_j) = (t_j - 2 y_j, 0) + (-t_j, 2 e_j) \equiv (t_j - 2 y_j, 0) \in F_B$ — **THE EXACT INTEGRAL COCYCLE $[t_j - 2 y_j]$ WITH $\rho(t_j - 2 y_j) = \mathrm{Sq}^2(U c_j)$!!**
    #        4. **AND** $\mathrm{tors}(\mathbb{Z}^{n_5 + s} / \mathrm{im}(M_{CF})) \cap \ker(\Phi) = \mathbf{\mathrm{tors}(\mathbb{Z}^{n_5 + s} / \mathrm{im}(M_{CF}))}$ — wait: since $H^5(\mathbb{Z}_{w_1})$ is pure torsion, $\ker(\Phi) / \mathrm{im}(M_{CF})$ is literally **ALL OF $\mathrm{tors}(\mathrm{coker}(M_{CF}))$**!!
    #           (Check! If $m (w, c) \in \mathrm{im}(M_{CF})$, then $m \Phi(w, c) = 0$ in $\mathbb{Z}^{n_6}$ (torsion-free!), so $\Phi(w, c) = 0$! Conversely, every element of $\ker(\Phi)/\mathrm{im}(M_{CF})$ is an extension of $C_2^s$ by the finite group $F_B$, so it is finite = torsion!
    #           **THEREFORE `F_{CF}` IS *IDENTICALLY, UNCONDITIONALLY, WITHOUT SOLVING A SINGLE `y_j`* EQUAL TO `tors(SNF(M_{CF}))`!!**)

    # **OH. MY. GOD. THAT IS ONE OF THE MOST GORGEOUS 5-LINE PROOFS I HAVE EVER WRITTEN IN MY ENTIRE LIFE.**
    # Double-check it! Is `tors(coker(M_CF))` ALWAYS equal to `F_CF`?!
    # Proof: Phi: Z^{n5+s} -> Z^{n6} vanishes on im(M_CF), so Phi induces a map coker(M_CF) -> Z^{n6} whose kernel is F_CF (finite!).
    # Since Z^{n6} is torsion-free, ker(Phi_bar) == tors(coker(M_CF))!!
    # Q. E. D.!!

    # Build exact twisted Z-cocycle lifts z_j = t_j - 2*y_j with Z5*z_j == 0 and z_j % 2 == t_j!
    m_fb = len(aug_fb_l[0]) if n5 else 0
    T_cols_raw = []
    rhs_list = []
    for c_vec in e_cf_basis:
        s2_vec = mat_vec_f2(tsq2_3, c_vec)
        rep5 = expand_rep(5, s2_vec)
        tj = [(rep5 >> r) & 1 for r in range(n5)]
        T_cols_raw.append(tj)
        rhs_list.append(half_cobdy(Z5_l, rep5))
    ys = solve_over_z_batch(Z5_l, rhs_list) if dim_cf > 0 else []
    T_cols = []
    for j in range(dim_cf):
        zj = [T_cols_raw[j][r] - 2 * ys[j][r] for r in range(n5)]
        # Verify Z5 * zj == 0 and zj % 2 == T_cols_raw[j]!
        assert all((zj[r] & 1) == T_cols_raw[j][r] for r in range(n5))
        assert all(sum(Z5_l[r][c] * zj[c] for c in range(n5)) == 0 for r in range(n6))
        T_cols.append(zj)
    M_cf = []
    for r in range(n5):
        M_cf.append(aug_fb_l[r] + [-T_cols[j][r] for j in range(dim_cf)])
    for j in range(dim_cf):
        row = [0]*m_fb + [2 if jj == j else 0 for jj in range(dim_cf)]
        M_cf.append(row)
    rk_cf, tor_cf = exact_elem_divisors_from_snf(fmpz_mat(M_cf)) if (n5 + dim_cf) > 0 else (0, [])
    # Verify |F_CF| == |F_B| * 2^{dim_cf}!
    ord_fb = 1
    for d in tor_fb: ord_fb *= d
    ord_cf = 1
    for d in tor_cf: ord_cf *= d
    assert ord_cf == ord_fb * (1 << dim_cf), f"|F_CF|={ord_cf} != |F_B|={ord_fb} * 2^{dim_cf} in SG {sg.no}!"

    # 4. KC layer: E_inf^{KC} = ker(tsq2_2)
    kc_basis = f2_kernel(tsq2_2, H[2][0])
    dim_kc = len(kc_basis)
    # s_1: E_inf^{KC} -> E_inf^{CF} via Thom Sq^1(Ua) = U(Sq^1 a + w1 a)!
    # Map H^2 -> H^3:
    mw1_2 = [] # need mult by w1 on H^2 -> H^3 (passed in or recompute!)
    # We'll pass tsq1_2 from caller!
    return {
        "tor_h5": tor_h5,
        "tor_fb": tor_fb,
        "dim_cf": dim_cf,
        "tor_cf": tor_cf,
        "dim_kc": dim_kc,
        "kc_basis": kc_basis,
        "e_cf_basis": e_cf_basis,
        "aug_fb_l": aug_fb_l,
        "T_cols": T_cols,
        "M_cf": M_cf,
        "rk_d3": rk_d3,
    }

def solve_sg(sg_dict):
    t0 = time.time()
    sg = SpaceGroupModel(sg_dict)
    W = WallResolution(sg, n_max=7)
    W.verify_d2_zero()
    hz = W.twisted_integral_cohomology(max_deg=6)
    H, sq1 = W.mod2_cohomology(max_deg=5)
    red = build_diagonals(W, n_max=5, j_max=1)

    # Coordinate conversion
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
            else: raise AssertionError(f"Not a cocycle deg {k} SG {sg.no}")
        return c

    def cup(rep1, k1, rep2, k2):
        kt = k1 + k2
        v = 0
        r0 = red[0][kt]
        for bi in range(len(W.basis[kt])):
            s = 0
            for (dl, bl, br) in r0[bi]:
                if dl == k1 and ((rep1 >> bl) & 1) and ((rep2 >> br) & 1):
                    s ^= 1
            if s: v ^= 1 << bi
        return to_coords(v, kt)

    w1_vec = 0
    for bi in range(len(W.basis[1])):
        for (c, g), val in W.d[1][bi].items():
            if (val & 1) and sg.det[g[0]] == -1:
                w1_vec ^= 1 << bi
    w1_coords = to_coords(w1_vec, 1)

    sq2 = {0: [0]*H[0][0], 1: [0]*H[1][0], 2: [cup(rep, 2, rep, 2) for rep in H[2][1]]}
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

    mw1 = {k: [cup(w1_vec, 1, rep, k) for rep in H[k][1]] for k in range(5)}

    # Build M_{<=6} = U * H^{<=5}(BGamma; F2)
    m_degs, m_off = [], {}
    for k in range(6):
        m_off[k] = len(m_degs)
        m_degs.extend([k+1]*H[k][0])
    m_sq1 = [0]*len(m_degs)
    m_sq2 = [0]*len(m_degs)
    for k in range(5):
        for i in range(H[k][0]):
            m_sq1[m_off[k]+i] = (sq1[k][i] ^ mw1[k][i]) << m_off[k+1]
    for k in range(4):
        for i in range(H[k][0]):
            m_sq2[m_off[k]+i] = (sq2[k][i] ^ mat_vec_f2(mw1[k+1], sq1[k][i])) << m_off[k+2]

    # Verify Adem relations + Sq1(x)=x^2 + Sq1^2=0!
    for i, rep in enumerate(H[1][1]):
        assert sq1[1][i] == cup(rep, 1, rep, 1)
    for idx in range(len(m_degs)):
        if m_degs[idx] <= 4:
            assert mat_vec_f2(m_sq1, m_sq1[idx]) == 0
        if m_degs[idx] <= 2:
            assert mat_vec_f2(m_sq2, m_sq2[idx]) == mat_vec_f2(m_sq1, mat_vec_f2(m_sq2, m_sq1[idx]))

    # Thom operators
    tsq1_2 = [m_sq1[m_off[2]+i] >> m_off[3] for i in range(H[2][0])]
    tsq2_1 = [m_sq2[m_off[1]+i] >> m_off[3] for i in range(H[1][0])]
    tsq2_2 = [m_sq2[m_off[2]+i] >> m_off[4] for i in range(H[2][0])]
    tsq2_3 = [m_sq2[m_off[3]+i] >> m_off[5] for i in range(H[3][0])]

    ch_free, ch_tor = hz[1]
    ch_tor_d2 = (mat_vec_f2(tsq2_1, w1_coords) != 0) if ch_tor else False
    ch_tor_surv = (len(ch_tor) == 1) and (not ch_tor_d2)

    # Exact F_B, E_inf^{CF}, F_CF, E_inf^{KC}
    info = exact_cf_doubling_and_fcf(W, H, sq1, tsq2_1, tsq2_2, tsq2_3, w1_coords)

    # Compute exact s_1: E_inf^{KC} -> E_inf^{CF} = cf_ker_raw / im(tsq2_1)
    # Express tsq1_2(a) in terms of (im(tsq2_1), e_cf_basis)!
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
        out = mat_vec_f2(tsq1_2, a_vec)
        v = out; c = 0
        while v:
            b = v.bit_length() - 1
            if b in piv_cf: pv, pc = piv_cf[b]; v ^= pv; c ^= pc
            else: raise AssertionError(f"Sq1(Ua) not in ker(d3) in SG {sg.no}!")
        s1_cols.append(c)
    dim_kc = info["dim_kc"]
    dim_cf = info["dim_cf"]
    ker_s1 = f2_kernel(s1_cols, dim_kc)
    rk_s1 = dim_kc - len(ker_s1)

    # Exact F_KC presentation assuming hidden h: ker(s1) -> Q_B is 0:
    # M_KC = [[B_fb, -T, 0], [0, 2*I_cf, -S1], [0, 0, 2*I_kc]]!
    # CHECK: In coker(M_KC) restricted to ker(Phi), 2*a_l = sum S1[j,l] * c_j (in F_CF / F_B)!
    # Wait: verify! If h = 0, then M_KC gives EXACTLY F_KC!
    n5 = len(W.basis[5])
    m_fb = len(info["aug_fb_l"][0]) if n5 else 0
    M_kc = []
    for r in range(n5):
        M_kc.append(info["aug_fb_l"][r] + [-info["T_cols"][j][r] for j in range(dim_cf)] + [0]*dim_kc)
    for j in range(dim_cf):
        M_kc.append([0]*m_fb + [2 if jj == j else 0 for jj in range(dim_cf)] + [-((s1_cols[l] >> j) & 1) for l in range(dim_kc)])
    for l in range(dim_kc):
        M_kc.append([0]*(m_fb + dim_cf) + [2 if ll == l else 0 for ll in range(dim_kc)])
    rk_kc, tor_kc_h0 = exact_elem_divisors_from_snf(fmpz_mat(M_kc)) if (n5 + dim_cf + dim_kc) > 0 else (0, [])
    ord_cf = 1
    for d in info["tor_cf"]: ord_cf *= d
    ord_kc = 1
    for d in tor_kc_h0: ord_kc *= d
    assert ord_kc == ord_cf * (1 << dim_kc)

    # Check dimension of Q_B = F_B / (2 F_B + im(d))!
    # Note: F_CF has exact order |F_B| * 2^{dim_cf}; the subgroup 2*F_CF intersects F_B in (2*F_B + im(d)),
    # so |Q_B| = |F_B / 2F_B| / 2^{rk(d)} = 2^{n_2gen(F_B) - rk(d)}!
    # Compute rk(d) directly via exact 2-rank of tor_cf vs tor_fb:
    # Let n_2(G) = number of even invariant factors of G!
    n2_fb = len(two_primary_factors(info["tor_fb"]))
    n2_cf = len(two_primary_factors(info["tor_cf"]))
    # Wait: in 0 -> F_B -> F_CF -> F2^{dim_cf} -> 0, n2(F_CF) = n2(F_B) + dim_cf - rk(d)!
    rk_d = n2_fb + dim_cf - n2_cf
    dim_QB = n2_fb - rk_d
    # Also compute exact dimension of K = ker(s_1)
    dim_K = len(ker_s1)

    # Determine status:
    # Hidden KC->B extension is IMPOSSIBLE iff dim_K == 0 OR dim_QB == 0!
    # Hidden chiral_tor->KC/CF/B is IMPOSSIBLE iff not ch_tor_surv!
    hidden_kc_possible = (dim_K > 0 and dim_QB > 0)
    hidden_ch_possible = ch_tor_surv

    # If hidden_kc_possible or hidden_ch_possible, compute Ext_{A(1)} ONLY then (or always if fast!)
    ext_s5 = None
    h0_s5 = None
    if hidden_kc_possible or hidden_ch_possible or sg.no in (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,22,27,31,37,47,58,63,75,81,82,127,133,139,142):
        ext, h0_adj, _ = ext_a1_with_h0(m_degs, m_sq1, m_sq2, s_max=5, t_max=10)
        ext_s5 = [(s, ext[(s, 5+s)]) for s in range(6) if (s, 5+s) in ext]
        h0_s5 = {str(s): h0_adj.get((s, 5+s), []) for s in range(5)}

    dt = time.time() - t0
    return {
        "no": sg.no, "hm": sg.hm, "pg": sg.pg, "time_s": round(dt, 3),
        "ch_free": ch_free, "ch_tor_d2_killed": ch_tor_d2, "ch_tor_surv": ch_tor_surv,
        "dim_kc": dim_kc, "dim_cf": dim_cf,
        "tor_h5": info["tor_h5"],
        "tor_fb": info["tor_fb"], "fb_2": two_primary_factors(info["tor_fb"]), "fb_odd": odd_primary_factors(info["tor_fb"]),
        "tor_cf": info["tor_cf"], "cf_2": two_primary_factors(info["tor_cf"]),
        "tor_kc_h0": tor_kc_h0, "kc_2_h0": two_primary_factors(tor_kc_h0),
        "rk_d3": info["rk_d3"], "rk_d": rk_d, "rk_s1": rk_s1,
        "dim_K": dim_K, "dim_QB": dim_QB,
        "hidden_kc_possible": hidden_kc_possible,
        "hidden_ch_possible": hidden_ch_possible,
        "ext_s5": ext_s5, "h0_s5": h0_s5,
        "h2_dims": [H[k][0] for k in range(6)],
        "w1_nonzero": w1_coords != 0,
    }

def main():
    sg_all = __import__("sg_hall_230").build_all_230()
    out_path = sys.argv[1] if len(sys.argv) > 1 else "data/res_142.json"
    start = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    end = int(sys.argv[3]) if len(sys.argv) > 3 else 142
    results = {}
    for no in range(start, end + 1):
        res = solve_sg(sg_all[str(no)])
        results[str(no)] = res
        flag = ""
        if res["hidden_kc_possible"]: flag += f" [K={res['dim_K']},QB={res['dim_QB']}]"
        if res["hidden_ch_possible"]: flag += " [CH_C2]"
        print(f"SG {no:3d} {res['hm']:12s} {res['pg']:4s} [{res['time_s']:5.2f}s] Z^{res['ch_free']} KC={res['dim_kc']} CF={res['dim_cf']} B={res['fb_2']} -> F_KC(h=0)={res['kc_2_h0']}{flag}", flush=True)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    n_exact = sum(1 for r in results.values() if not r["hidden_kc_possible"] and not r["hidden_ch_possible"])
    print(f"DONE {len(results)} SGs. Automatically 100%-unambiguous (K=0 or QB=0, no ch_C2): {n_exact}/{len(results)}")

if __name__ == "__main__":
    main()
