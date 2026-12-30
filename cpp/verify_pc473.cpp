// Independent zero-dependency ISO C++17 cross-check for PC-473.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o verify_pc473 cpp/verify_pc473.cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using u64 = std::uint64_t;
using i64 = std::int64_t;

// Dynamic F2 vector (for arbitrary dimension up to 256 bits using 4x uint64_t)
struct BitVec {
    std::array<u64, 4> w{{0, 0, 0, 0}};
    bool is_zero() const { return (w[0] | w[1] | w[2] | w[3]) == 0; }
    void flip(int i) { w[i >> 6] ^= (u64{1} << (i & 63)); }
    bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    BitVec& operator^=(const BitVec& o) {
        for (int k = 0; k < 4; ++k) w[k] ^= o.w[k];
        return *this;
    }
    int msb() const {
        for (int k = 3; k >= 0; --k) {
            if (w[k] != 0) return (k << 6) + (63 - __builtin_clzll(w[k]));
        }
        return -1;
    }
};

// A(1) basis (dim 8): 0:1, 1:s1, 2:s2, 3:s1s2, 4:s2s1, 5:s2s2, 6:s2s1s2, 7:s2s2s2
static constexpr int A1_DEGS[8] = {0, 1, 2, 3, 3, 4, 5, 6};
static constexpr int A1_LS1[8]  = {1, -1, 3, -1, 5, -1, 7, -1};
static constexpr int A1_LS2[8]  = {2, 4, 5, 6, -1, 7, -1, -1};

int apply_word_a1(const std::vector<int>& seq, int b) {
    int cur = b;
    for (int i = static_cast<int>(seq.size()) - 1; i >= 0; --i) {
        cur = (seq[i] == 1 ? A1_LS1 : A1_LS2)[cur];
        if (cur < 0) return -1;
    }
    return cur;
}

static std::vector<std::vector<int>> A1_WORDS = {
    {}, {1}, {2}, {1, 2}, {2, 1}, {2, 2}, {2, 1, 2}, {2, 2, 2}
};
static int A1_MULT[8][8];

void init_and_verify_a1() {
    for (int b = 0; b < 8; ++b) {
        int x = A1_LS1[b];
        if (!(x == -1 || A1_LS1[x] == -1)) {
            std::cerr << "FAIL: Sq1^2 != 0\n";
            std::exit(1);
        }
        int y = A1_LS2[b];
        int yy = (y >= 0 ? A1_LS2[y] : -1);
        int z = A1_LS1[b];
        z = (z >= 0 ? A1_LS2[z] : -1);
        z = (z >= 0 ? A1_LS1[z] : -1);
        if (yy != z) {
            std::cerr << "FAIL: Sq2^2 != Sq1 Sq2 Sq1\n";
            std::exit(1);
        }
    }
    for (int a = 0; a < 8; ++a) {
        for (int b = 0; b < 8; ++b) {
            int r = apply_word_a1(A1_WORDS[a], b);
            A1_MULT[a][b] = (r >= 0 ? (1 << r) : 0);
        }
    }
    for (int a = 0; a < 8; ++a) {
        for (int b = 0; b < 8; ++b) {
            for (int c = 0; c < 8; ++c) {
                int ab = A1_MULT[a][b], r1 = 0;
                for (int i = 0; i < 8; ++i) if ((ab >> i) & 1) r1 ^= A1_MULT[i][c];
                int bc = A1_MULT[b][c], r2 = 0;
                for (int i = 0; i < 8; ++i) if ((bc >> i) & 1) r2 ^= A1_MULT[a][i];
                if (r1 != r2) {
                    std::cerr << "FAIL: A(1) associativity\n";
                    std::exit(1);
                }
            }
        }
    }
}

std::map<int, BitVec> f2_rref(const std::vector<BitVec>& rows) {
    std::map<int, BitVec> piv;
    for (BitVec r : rows) {
        while (!r.is_zero()) {
            int c = r.msb();
            auto it = piv.find(c);
            if (it != piv.end()) r ^= it->second;
            else { piv[c] = r; break; }
        }
    }
    return piv;
}

std::vector<BitVec> f2_kernel(const std::vector<BitVec>& cols, int nvars) {
    std::map<int, std::pair<BitVec, BitVec>> piv;
    std::vector<BitVec> ker;
    for (int j = 0; j < nvars; ++j) {
        BitVec v = cols[j];
        BitVec c;
        c.flip(j);
        while (!v.is_zero()) {
            int b = v.msb();
            auto it = piv.find(b);
            if (it != piv.end()) {
                v ^= it->second.first;
                c ^= it->second.second;
            } else {
                piv[b] = {v, c};
                break;
            }
        }
        if (v.is_zero()) ker.push_back(c);
    }
    return ker;
}

struct ExtResult {
    std::map<std::pair<int, int>, int> dims;
    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> h0;
};

ExtResult compute_ext_a1(const std::vector<int>& m_degs,
                         const std::vector<u64>& m_sq1,
                         const std::vector<u64>& m_sq2,
                         int s_max, int t_max) {
    auto apply_a1 = [&](int a, int mi) -> BitVec {
        u64 cur = (u64{1} << mi);
        const auto& seq = A1_WORDS[a];
        for (int i = static_cast<int>(seq.size()) - 1; i >= 0; --i) {
            u64 nxt = 0;
            const auto& act = (seq[i] == 1 ? m_sq1 : m_sq2);
            u64 x = cur;
            while (x) {
                int idx = __builtin_ctzll(x);
                nxt ^= act[idx];
                x &= (x - 1);
            }
            cur = nxt;
            if (cur == 0) break;
        }
        BitVec bv;
        bv.w[0] = cur;
        return bv;
    };

    ExtResult out;
    std::vector<std::vector<int>> g_degs;
    std::vector<int> f0_degs, f0_map;
    for (int t = 0; t <= t_max; ++t) {
        std::vector<int> m_at_t;
        for (int i = 0; i < static_cast<int>(m_degs.size()); ++i)
            if (m_degs[i] == t) m_at_t.push_back(i);
        if (m_at_t.empty()) continue;
        std::vector<BitVec> im_rows;
        for (int g = 0; g < static_cast<int>(f0_map.size()); ++g) {
            int d = t - f0_degs[g];
            if (d < 0 || d > 6) continue;
            for (int a = 0; a < 8; ++a)
                if (A1_DEGS[a] == d) im_rows.push_back(apply_a1(a, f0_map[g]));
        }
        auto piv = f2_rref(im_rows);
        for (int mi : m_at_t) {
            BitVec tmp; tmp.flip(mi);
            while (!tmp.is_zero()) {
                int c = tmp.msb();
                auto it = piv.find(c);
                if (it != piv.end()) tmp ^= it->second;
                else break;
            }
            if (!tmp.is_zero()) {
                f0_degs.push_back(t);
                f0_map.push_back(mi);
                piv[tmp.msb()] = tmp;
            }
        }
    }
    g_degs.push_back(f0_degs);
    for (int d : f0_degs) out.dims[{0, d}]++;

    bool prev_is_m = true;
    std::vector<std::map<int, int>> prev_d_map;
    for (int s = 1; s <= s_max; ++s) {
        const std::vector<int> prev_degs = g_degs[s - 1];
        std::vector<int> cur_degs;
        std::vector<std::map<int, int>> cur_d;
        for (int t = 0; t <= t_max; ++t) {
            std::vector<std::pair<int, int>> src_basis;
            for (int g = 0; g < static_cast<int>(prev_degs.size()); ++g)
                for (int a = 0; a < 8; ++a)
                    if (prev_degs[g] + A1_DEGS[a] == t) src_basis.emplace_back(g, a);
            if (src_basis.empty()) continue;
            if (src_basis.size() > 255) {
                std::cerr << "FAIL: src_basis overflow in C++17 BitVec\n";
                std::exit(1);
            }
            std::vector<BitVec> cols;
            if (prev_is_m) {
                for (auto [g, a] : src_basis) cols.push_back(apply_a1(a, f0_map[g]));
            } else {
                std::vector<std::pair<int, int>> tgt_basis;
                std::map<std::pair<int, int>, int> tgt_idx;
                for (int tg = 0; tg < static_cast<int>(g_degs[s - 2].size()); ++tg) {
                    for (int ta = 0; ta < 8; ++ta) {
                        if (g_degs[s - 2][tg] + A1_DEGS[ta] == t) {
                            tgt_idx[{tg, ta}] = static_cast<int>(tgt_basis.size());
                            tgt_basis.emplace_back(tg, ta);
                        }
                    }
                }
                for (auto [g, a] : src_basis) {
                    BitVec v;
                    for (auto [tg, amask] : prev_d_map[g]) {
                        for (int b = 0; b < 8; ++b) {
                            if ((amask >> b) & 1) {
                                int prod = A1_MULT[a][b];
                                for (int c = 0; c < 8; ++c)
                                    if ((prod >> c) & 1) v.flip(tgt_idx[{tg, c}]);
                            }
                        }
                    }
                    cols.push_back(v);
                }
            }
            auto ker = f2_kernel(cols, static_cast<int>(src_basis.size()));
            if (ker.empty()) continue;
            std::map<std::pair<int, int>, int> src_idx;
            for (int i = 0; i < static_cast<int>(src_basis.size()); ++i) src_idx[src_basis[i]] = i;
            std::vector<BitVec> im_rows;
            for (int g2 = 0; g2 < static_cast<int>(cur_d.size()); ++g2) {
                int adeg = t - cur_degs[g2];
                if (adeg < 1 || adeg > 6) continue;
                for (int a2 = 0; a2 < 8; ++a2) {
                    if (A1_DEGS[a2] == adeg) {
                        BitVec v;
                        for (auto [pg, amask] : cur_d[g2]) {
                            for (int b = 0; b < 8; ++b) {
                                if ((amask >> b) & 1) {
                                    int prod = A1_MULT[a2][b];
                                    for (int c = 0; c < 8; ++c)
                                        if ((prod >> c) & 1) v.flip(src_idx[{pg, c}]);
                                }
                            }
                        }
                        im_rows.push_back(v);
                    }
                }
            }
            auto piv = f2_rref(im_rows);
            for (const BitVec& kv : ker) {
                BitVec tmp = kv;
                while (!tmp.is_zero()) {
                    int c = tmp.msb();
                    auto it = piv.find(c);
                    if (it != piv.end()) tmp ^= it->second;
                    else break;
                }
                if (!tmp.is_zero()) {
                    std::map<int, int> dm;
                    for (int i = 0; i < static_cast<int>(src_basis.size()); ++i) {
                        if (kv.test(i)) {
                            auto [pg, pa] = src_basis[i];
                            dm[pg] ^= (1 << pa);
                        }
                    }
                    cur_degs.push_back(t);
                    cur_d.push_back(dm);
                    piv[tmp.msb()] = tmp;
                }
            }
        }
        g_degs.push_back(cur_degs);
        for (int d : cur_degs) out.dims[{s, d}]++;
        std::map<int, int> p_loc, p_cnt, c_loc, c_cnt;
        for (int g = 0; g < static_cast<int>(prev_degs.size()); ++g) p_loc[g] = p_cnt[prev_degs[g]]++;
        for (int g = 0; g < static_cast<int>(cur_degs.size()); ++g) c_loc[g] = c_cnt[cur_degs[g]]++;
        for (int gn = 0; gn < static_cast<int>(cur_d.size()); ++gn) {
            for (auto [pg, amask] : cur_d[gn]) {
                if ((amask >> 1) & 1)
                    out.h0[{s - 1, prev_degs[pg]}].emplace_back(p_loc[pg], c_loc[gn]);
            }
        }
        prev_is_m = false;
        prev_d_map = std::move(cur_d);
    }
    return out;
}

int binom_mod2(int n, int k) {
    return ((n & k) == k) ? 1 : 0; // Lucas theorem
}

std::tuple<std::vector<int>, std::vector<u64>, std::vector<u64>> rp_module(int kmin, int dmax) {
    std::vector<int> degs;
    std::vector<u64> sq1, sq2;
    for (int d = kmin; d <= dmax; ++d) degs.push_back(d);
    int n = static_cast<int>(degs.size());
    sq1.assign(n, 0); sq2.assign(n, 0);
    for (int i = 0; i < n; ++i) {
        if (binom_mod2(degs[i], 1) && i + 1 < n) sq1[i] = (u64{1} << (i + 1));
        if (binom_mod2(degs[i], 2) && i + 2 < n) sq2[i] = (u64{1} << (i + 2));
    }
    return {degs, sq1, sq2};
}

int count_stem(const ExtResult& er, int stem, int s_max) {
    int tot = 0;
    for (int s = 0; s <= s_max; ++s) {
        auto it = er.dims.find({s, stem + s});
        if (it != er.dims.end()) tot += it->second;
    }
    return tot;
}

// Check 230-space-group primitive Seitz matrices exported in TSV
int check_sg230_tsv(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "FAIL: cannot open " << path << "\n";
        std::exit(1);
    }
    std::string line;
    int checked_sgs = 0;
    int sum_z = 0;
    int total_elems = 0;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int sg_no, pg_ord, expected_z;
        iss >> sg_no >> pg_ord >> expected_z;
        int acc_z = 0;
        std::set<std::array<int, 9>> mats;
        for (int e = 0; e < pg_ord; ++e) {
            std::array<int, 9> A{};
            for (int k = 0; k < 9; ++k) iss >> A[k];
            int det = A[0]*(A[4]*A[8]-A[5]*A[7])
                    - A[1]*(A[3]*A[8]-A[5]*A[6])
                    + A[2]*(A[3]*A[7]-A[4]*A[6]);
            if (det != 1 && det != -1) {
                std::cerr << "FAIL: SG " << sg_no << " bad det " << det << "\n";
                std::exit(1);
            }
            int tr = A[0] + A[4] + A[8];
            acc_z += det * tr;
            mats.insert(A);
            total_elems++;
        }
        if (static_cast<int>(mats.size()) != pg_ord) {
            std::cerr << "FAIL: SG " << sg_no << " duplicate point-group matrix\n";
            std::exit(1);
        }
        // Check closure of point group!
        for (const auto& A : mats) {
            for (const auto& B : mats) {
                std::array<int, 9> C{};
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        C[3*r+c] = A[3*r+0]*B[0*3+c] + A[3*r+1]*B[1*3+c] + A[3*r+2]*B[2*3+c];
                if (mats.find(C) == mats.end()) {
                    std::cerr << "FAIL: SG " << sg_no << " point group not closed\n";
                    std::exit(1);
                }
            }
        }
        if (acc_z % pg_ord != 0 || acc_z / pg_ord != expected_z) {
            std::cerr << "FAIL: SG " << sg_no << " z mismatch: " << acc_z << "/" << pg_ord << " vs " << expected_z << "\n";
            std::exit(1);
        }
        sum_z += expected_z;
        checked_sgs++;
    }
    if (checked_sgs != 230) {
        std::cerr << "FAIL: expected 230 space groups, got " << checked_sgs << "\n";
        std::exit(1);
    }
    std::cout << "C++17 sg230: 230/230 closed, det=+-1, sum_z=" << sum_z << " total_pg_elems=" << total_elems << "\n";
    return sum_z;
}

// Check exported results summary TSV: no, ch_free, ord_fb, dim_cf, ord_cf, dim_kc, ord_kc
int check_results_tsv(const std::string& path) {
    std::ifstream in(path);
    if (!in) return 0;
    std::string line;
    int n_rows = 0;
    int n_unamb = 0;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int no, ch_free, dim_cf, dim_kc, k_dim, qb_dim, ch_c2;
        u64 ord_fb, ord_cf, ord_kc;
        iss >> no >> ch_free >> ord_fb >> dim_cf >> ord_cf >> dim_kc >> ord_kc >> k_dim >> qb_dim >> ch_c2;
        if (ord_cf != (ord_fb << dim_cf)) {
            std::cerr << "FAIL: SG " << no << " |F_CF| != |F_B| * 2^dim_cf\n";
            std::exit(1);
        }
        if (ord_kc != (ord_cf << dim_kc)) {
            std::cerr << "FAIL: SG " << no << " |F_KC| != |F_CF| * 2^dim_kc\n";
            std::exit(1);
        }
        if ((k_dim == 0 || qb_dim == 0) && ch_c2 == 0) n_unamb++;
        n_rows++;
    }
    std::cout << "C++17 results: " << n_rows << " rows order-consistent, " << n_unamb << " unambiguous\n";
    return n_rows;
}

int main(int argc, char** argv) {
    init_and_verify_a1();
    std::cout << "C++17 A(1): Adem relations & 512-triple associativity PASS\n";

    // 1. S^0 (ko_*)
    auto er_s0 = compute_ext_a1({0}, {0}, {0}, 6, 12);
    if (er_s0.dims[{1, 2}] != 1 || er_s0.dims[{2, 4}] != 1 || count_stem(er_s0, 3, 6) != 0 || count_stem(er_s0, 5, 6) != 0) {
        std::cerr << "FAIL: S^0 ko_*\n"; return 1;
    }

    // 2. P-1 = U_1 vee 3 U_2 vee 3 U_3 vee U_4 (check stem 5: 0 + 0 + 3*1 + 2 = 5 -> C_2^5)
    int pm1_tor = 0;
    int pm1_free = 0;
    int pm1_mult[4] = {1, 3, 3, 1};
    for (int k = 1; k <= 4; ++k) {
        auto [d, s1, s2] = rp_module(k, 10);
        auto er = compute_ext_a1(d, s1, s2, 5, 10);
        int st5 = count_stem(er, 5, 5);
        pm1_tor += pm1_mult[k - 1] * st5;
        if (k == 2 && er.dims[{2, 8}] == 1 && er.dims[{3, 9}] == 1) pm1_free += pm1_mult[k - 1];
    }
    if (pm1_tor != 5 || pm1_free != 3) {
        std::cerr << "FAIL: P-1 tor=" << pm1_tor << " free=" << pm1_free << "\n"; return 1;
    }

    // 3. Pm = (T^2)_+ wedge (U_1 vee U_2) -> Sigma^2 U_1 (C_8) + Sigma^2 U_2 (C_4)
    auto [d1, s1_1, s2_1] = rp_module(1, 10);
    auto er_u1 = compute_ext_a1(d1, s1_1, s2_1, 5, 10);
    auto [d2, s1_2, s2_2] = rp_module(2, 10);
    auto er_u2 = compute_ext_a1(d2, s1_2, s2_2, 5, 10);
    if (er_u1.dims[{0, 3}] != 1 || er_u1.dims[{1, 4}] != 1 || er_u1.dims[{2, 5}] != 1 ||
        er_u1.h0[{0, 3}].size() != 1 || er_u1.h0[{1, 4}].size() != 1) {
        std::cerr << "FAIL: Pm U_1 C_8 chain\n"; return 1;
    }
    if (er_u2.dims[{0, 3}] != 1 || er_u2.dims[{1, 4}] != 1 || er_u2.dims[{2, 5}] != 0 ||
        er_u2.h0[{0, 3}].size() != 1) {
        std::cerr << "FAIL: Pm U_2 C_4 chain\n"; return 1;
    }
    // Check Cm/K2 = RP^inf stem 3 = C_8!
    if (count_stem(er_u1, 3, 5) != 3) {
        std::cerr << "FAIL: BC_2 stem 3 != 3 (C_8)\n"; return 1;
    }

    // 4. BC_4^sigma (S_4 point group)
    std::vector<int> db4; std::vector<u64> b1, b2;
    for (int k = 0; k < 11; ++k) {
        db4.push_back(k + 1);
        b1.push_back((k % 2 == 0 && k + 1 < 11) ? (u64{1} << (k + 1)) : 0);
        b2.push_back((((k / 2) % 2) == 1 && k + 2 < 11) ? (u64{1} << (k + 2)) : 0);
    }
    auto er_s4 = compute_ext_a1(db4, b1, b2, 5, 10);
    if (er_s4.dims[{1, 6}] != 1 || er_s4.dims[{3, 8}] != 1 || count_stem(er_s4, 5, 5) != 2 || count_stem(er_s4, 6, 5) != 0) {
        std::cerr << "FAIL: BC_4^sigma (S_4)\n"; return 1;
    }
    std::cout << "C++17 Ext_A(1): S^0, P-1 (Z^3+C2^5), Pm (Z+C4+C8), BC_2 (C8), S_4 (C2^2) PASS\n";

    // Optional TSV arguments: sg230_pg.tsv [results.tsv]
    if (argc >= 2) check_sg230_tsv(argv[1]);
    if (argc >= 3) check_results_tsv(argv[2]);
    std::cout << "CPP_CROSSCHECK=PASS\n";
    return 0;
}
