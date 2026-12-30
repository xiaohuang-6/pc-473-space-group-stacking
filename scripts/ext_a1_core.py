#!/usr/bin/env python3
"""Minimal free A(1)-resolution engine computing Ext_{A(1)}^{s,t}(M, F2)
together with h_0 and h_1 multiplication maps.
Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import os, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

DEGS_A1 = [0, 1, 2, 3, 3, 4, 5, 6]
LS1 = [1, -1, 3, -1, 5, -1, 7, -1]
LS2 = [2, 4, 5, 6, -1, 7, -1, -1]
WORDS_A1 = [[], [1], [2], [1, 2], [2, 1], [2, 2], [2, 1, 2], [2, 2, 2]]

def _apply_word(seq, b):
    cur = b
    for op in reversed(seq):
        cur = (LS1 if op == 1 else LS2)[cur]
        if cur < 0:
            return -1
    return cur

MULT_A1 = [
    [(1 << _apply_word(WORDS_A1[a], b)) if _apply_word(WORDS_A1[a], b) >= 0 else 0 for b in range(8)]
    for a in range(8)
]

def verify_a1_axioms():
    for b in range(8):
        x = LS1[b]
        if not (x == -1 or LS1[x] == -1):
            raise AssertionError("Sq1^2 != 0 in A(1)")
        y = LS2[b]
        yy = LS2[y] if y >= 0 else -1
        z = LS1[b]
        z = LS2[z] if z >= 0 else -1
        z = LS1[z] if z >= 0 else -1
        if yy != z:
            raise AssertionError("Sq2^2 != Sq1 Sq2 Sq1 in A(1)")
    for a in range(8):
        for b in range(8):
            for c in range(8):
                ab = MULT_A1[a][b]
                r1 = 0
                for i in range(8):
                    if (ab >> i) & 1:
                        r1 ^= MULT_A1[i][c]
                bc = MULT_A1[b][c]
                r2 = 0
                for i in range(8):
                    if (bc >> i) & 1:
                        r2 ^= MULT_A1[a][i]
                if r1 != r2:
                    raise AssertionError("A(1) associativity failed")
    return True

def f2_rref(rows):
    piv = {}
    for r in rows:
        while r:
            c = r.bit_length() - 1
            if c in piv:
                r ^= piv[c]
            else:
                piv[c] = r
                break
    return piv

def f2_kernel(cols, nvars):
    piv = {}
    ker = []
    for j in range(nvars):
        v = cols[j]
        c = 1 << j
        while v:
            b = v.bit_length() - 1
            if b in piv:
                pv, pc = piv[b]
                v ^= pv
                c ^= pc
            else:
                piv[b] = (v, c)
                break
        else:
            ker.append(c)
    return ker

def ext_a1_with_h0(m_degs, m_sq1, m_sq2, s_max=6, t_max=11):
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
            if cur == 0:
                break
        return cur

    g_degs = []
    ext = {}
    h0_adj = {}
    h1_adj = {}
    f0_degs, f0_map = [], []
    for t in range(t_max + 1):
        m_at_t = [i for i, d in enumerate(m_degs) if d == t]
        if not m_at_t:
            continue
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
                if c in piv:
                    tmp ^= piv[c]
                else:
                    break
            if tmp:
                f0_degs.append(t)
                f0_map.append(mi)
                piv[tmp.bit_length() - 1] = tmp
    g_degs.append(f0_degs)
    for t in range(t_max + 1):
        cnt = sum(1 for d in f0_degs if d == t)
        if cnt:
            ext[(0, t)] = cnt

    prev_degs, prev_is_m, prev_d = f0_degs, True, f0_map
    for s in range(1, s_max + 1):
        cur_degs, cur_d = [], []
        for t in range(t_max + 1):
            src_basis = [(g, a) for g, gd in enumerate(prev_degs) for a in range(8) if gd + DEGS_A1[a] == t]
            if not src_basis:
                continue
            if prev_is_m:
                cols = [apply_a1(a, prev_d[g]) for g, a in src_basis]
            else:
                tgt_basis = [(tg, ta) for tg, tgd in enumerate(g_degs[s - 2]) for ta in range(8) if tgd + DEGS_A1[ta] == t]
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
            if not ker:
                continue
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
                    if c in piv:
                        tmp ^= piv[c]
                    else:
                        break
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
            if cnt:
                ext[(s, t)] = cnt
        p_local, p_cnt = {}, {}
        for g, d in enumerate(prev_degs):
            p_local[g] = p_cnt.get(d, 0)
            p_cnt[d] = p_cnt.get(d, 0) + 1
        c_local, c_cnt = {}, {}
        for g, d in enumerate(cur_degs):
            c_local[g] = c_cnt.get(d, 0)
            c_cnt[d] = c_cnt.get(d, 0) + 1
        for g_new, dm in enumerate(cur_d):
            for pg, amask in dm.items():
                if (amask >> 1) & 1:
                    h0_adj.setdefault((s - 1, prev_degs[pg]), []).append((p_local[pg], c_local[g_new]))
                if (amask >> 2) & 1:
                    h1_adj.setdefault((s - 1, prev_degs[pg]), []).append((p_local[pg], c_local[g_new]))
        prev_degs, prev_is_m, prev_d = cur_degs, False, cur_d
    return ext, h0_adj, h1_adj

if __name__ == "__main__":
    verify_a1_axioms()
    print("A(1) Adem relations and 512-triple associativity verified.")
