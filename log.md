# PC-473 Research & Verification Log

Chronological summary of derivations, implementation, bugs caught by self-checking assertions/ASan, and cross-checks.

1. **Prior-work & literature audit (first step):**
   - Checked `OpenRSI-Foundation/physics-commons` (`--state all`): found accepted Grade-B submission `#3879` (`PCR-3879`, Yu & Qian, 2026) evaluating 86/230 space groups (65 orientation-preserving + 20 glide + `P-1` No. 2) in the twisted spin-bordism model `[X^L, Sigma E]`, leaving 144/230 unevaluated and noting its graph theorem and 20 glide extensions were read but not independently proved.
   - Visually inspected rendered PNGs of primary sources: `arXiv:2512.25069v1` (pp. 4–7, 18–21, including Tables I–II at 180 dpi), `arXiv:2310.19058v2` (pp. 2–4, Table I of 17 spin-1/2 wallpaper groups), `arXiv:2204.13558v2` (pp. 4–5, Table I of 32 spin-1/2 3D point groups), and `arXiv:2102.02941` (pp. 2–3).
   - Dynamic arithmetic audit of `arXiv:2512.25069v1` Tables I–II flagged **3 blank rows** (`Nos. 210, 219, 228`, footnote `a`), **12 arithmetic mismatches** (`Nos. 22, 27, 31, 37, 58, 63, 82, 83, 85, 127, 133, 142` — `PCR-3879` caught only `No. 22` and blank `No. 210`), **1 plain-`Z` typo** (`No. 68`), and text typos in Sec. V.1.1 (`C_{2h}` listed as `No. 6-9` instead of `10-15`) and Sec. V.1.2 (`No. 188` KC written as `Z_2^2` then `Z_2`).

2. **Space-group Hall decoder (`scripts/sg_hall_230.py`):**
   - Parsed ITVB 2001 Table A1.4.2.7 standard settings for all 230 3D crystallographic space groups.
   - **Caught bug 1:** Origin-shift suffix `(0_0_4)` uses underscores rather than commas; fixed parser regex.
   - **Caught bug 2:** Raw-string quote escape `\"` in token regex; fixed.
   - Verified 230/230 space groups close to exact `|Q| * centering_mult`, map integrally into `GL_3(Z)` primitive bases, match all 32 point-group fingerprints, yield exact 73 symmorphic default settings, and satisfy exact 2-cocycle integrality.

3. **Exact Wall (1961) resolution, `Delta_0, Delta_1`, and `Ext_{A(1)}` (`scripts/wall_engine.py`, `scripts/cohom_a1_engine.py`, `scripts/solve_all_142.py`, `scripts/wall_trig_hex.py`, `scripts/wall_cubic.py`, `scripts/solve_cubic_sylow2.py`):**
   - **Caught bug 3:** `0x0` `fmpz_mat` shape mismatch for trivial `C_1` higher degrees (`SG 1`); guarded empty matrices.
   - **Caught bug 4:** `self.d_parts[k] = dk` initialized after loop instead of before (`KeyError: 2` on `SG 2`).
   - **Caught bug 5:** `Thom Adem Sq^2 Sq^2 != Sq^1 Sq^2 Sq^1` fired immediately on `SG 10` (`P2/m`) `idx=1`; root cause was passing integer `idx` instead of bitmask `1 << idx` to `mat_vec_f2`. Fixed to `m_sq1[idx]`.
   - **Caught bug 6:** Howell `mod 2^{e+1}` assertion checked `2 * rv == 0 mod 2^{e+1}` instead of `2 * rv in span(pivs)` (`SG 3`). Fixed to exact Howell reduction + `F_2` leading-row elimination cross-checked against `flint` SNF quotient order.
   - **Caught bug 7:** `SG 149` (`P312`) tripped `assert ord_kc == ord_cf * 2^{dim_kc}` because `M_kc` set `2 a_l = c_j` without subtracting the coboundary correction `y_j` when `Z_5 t_j != 0`. Fixed via sparse unimodular `+-1` pivot peeling + `sympy.smith_normal_decomp` (`solve_over_z_batch`) producing exact twisted `Z`-cocycles `z_j = t_j - 2 y_j` verified to satisfy `Z_5 z_j == 0` and `z_j mod 2 == t_j`.
   - **Caught bug 8:** `build_v4_s_f2` in `wall_cubic.py` used `elif i == 0 and b == 1` instead of `if i == 0 and b == 1`, omitting the `eps_1(v_1 e_0) = 1` tensor-SDR term; caught immediately by the built-in SDR self-test on `SG 195`.
   - **Caught bug 9:** `Delta_1` directly on `Wall(S_4)` for `SG 210` exceeded 60s; replaced cubic `Sq^2` computation with the exact Transfer Theorem pullback along the odd-index-3 Sylow-2 inclusion `Gamma_2 <= Gamma` (`D_2, D_{2h}, D_4, D_{4h}`).
   - **Caught bug 10:** `audit_literature.py` parser correctly decoded `Z_4^2 = 16`, surfacing three additional arithmetic errors (`SG 82: 1024 vs 256`, `SG 83: 8192 vs 2048`, `SG 85: 256 vs 64`) missed by initial regex check.

4. **Independent C++17 cross-check (`cpp/verify_pc473.cpp`):**
   - Compiled cleanly with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`.
   - **Caught bug 11:** ASan (`-fsanitize=address,undefined`) immediately caught a heap-use-after-free in `compute_ext_a1` where `const auto& prev_degs = g_degs[s - 1]` dangled after `g_degs.push_back(cur_degs)` reallocated. Changed to value copy `const std::vector<int> prev_degs = g_degs[s - 1]`.

5. **Tamper test suite (`tests/tamper_suite.py`):**
   - **Caught bug 12:** `T12` used translation `(1/3, 0, 0)` on `C_2` (`-x, -y, z`), which is a valid origin shift; switched to axial `1/3` screw `(0, 0, 1/3)` giving a genuine non-integral 2-cocycle.
   - All 34/34 adversarial tests pass/reject.

6. **Sparse-SNF acceleration & $O_h$ index-2 subgroup pullback (`scripts/fast_oh_solver.py`, `scripts/fast_oh_cf.py`, `scripts/solve_228_230_cartan.py`, `scripts/solve_230_idx2.py`, `scripts/solve_228_d4h_idx2.py`, `scripts/run_228_one_sub.py`, `scripts/merge_228.py`):**
   - **Caught bug 13:** `fast_oh_solver.py` patched `s142.exact_elem_divisors_from_snf` and recursively called itself on residuals >= 80x80 (`RecursionError` on `Nos. 123, 131, 221-230`). Fixed by saving `ORIG_SNF` at import time.
   - **Caught bug 14:** `fast_twisted_integral_cohomology` looped `range(1, max_deg+2)` with `ranks[k]+ranks[k+1]` (off-by-one rank index triggering `assert free >= 0` on `Nos. 221-230`). Fixed to `range(0, max_deg+1)` with `ranks[k]+ranks[k-1]`, verified 30/30 random matrices and 4/4 exact against direct `flint` SNF on `Nos. 221, 224, 227, 229` (200x-371x speedup: `2.07-5.40s` vs `768-1012s`).
   - **Caught bug 15:** `sympy.smith_normal_decomp` hung on `288x113` residuals for `O_h` groups with `dim_cf >= 1` (`Nos. 222, 226, 227, 228, 230`). Fixed in `fast_oh_cf.py` using the exact `M_CF_raw` presentation (bypassing `y_j` when `dim_kc == 0`) and C-level FLINT `hnf(transform=True)`.
   - **Caught bug 16:** Direct `Delta_0` on `D_{4h}` for `Nos. 228, 230` hit memory/time limits. Solved `No. 230 (Ia-3d)` in `87.99s` via index-2 pullback to `T_h` and `O` (`C_2^3`, matching Table II).
   - **Caught bug 17:** Primitive F-centered basis for `No. 228 (Fd-3c)` is non-diagonal, breaking axis-aligned `V_4` detection. Replaced with basis-independent involution centralizer count (`== 5` in `O`), verified `[('O', 24), ('Th', 24), ('Td', 24)]`. Because `(O, T_h, T_d)` gave joint `H^5` rank `4/5`, switched to parallel index-2 subgroups of `D_{4h}` achieving full joint rank `[2, 4, 5, 4, 5]` on `H^1..H^5`.
   - **Primary-source audit findings (`AUD-06`, `AUD-08`):** Visually confirmed Table II column shift at `No. 176 (P6_3/m)` (`E_1D=Z_2^2, E_0D=Z_1` vs `Z_1, Z_2^2`), `10` factor-of-2 `E_b` discrepancies (`Nos. 55, 72, 83, 87, 124, 127, 128, 135, 140, 226`; `Nos. 83, 87` have `pure_d4_src = 0`, while `55, 72, 124, 127, 128, 135, 140, 226` have `>= 1`), and exact geometric `ch_C2` criterion matching all `32/32` surviving groups (`0` mismatches).
