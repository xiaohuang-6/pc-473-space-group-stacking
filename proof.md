# PC-473: Stacking Groups of Interacting 3D Crystalline Superconductors — Exact Full-230 Wall + Postnikov Evaluation & Primary-Source Audit

## 1. Scope, Honest Claim, and Relation to Prior Work

We compute the twisted spin-bordism stacking group
$$[B\Gamma^L,\, \Sigma E], \qquad E = \Sigma^5 F(M\mathrm{Spin}, I_{\mathbb Z}), \qquad L = \det(T\mathbb{R}^3),$$
across **all 230/230** ordinary 3D crystallographic space groups $\Gamma$ (standard ITVB 2001 Table A1.4.2.7 settings, spinful double-group convention $C_n^n = (-1)^F$, $m^2 = (-1)^F$, $I^2 = +1$, matching `arXiv:2512.25069v1` Eqs. (12)–(13) and `arXiv:2204.13558v2` Eq. (4) & Table I). We explicitly credit and build upon the accepted Grade-B submission [Issue #3879 (`PCR-3879`, Yu & Qian 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/3879), which proved a geometric rotation-graph formula for **86/230** space groups (65 orientation-preserving, 20 fixed-point-free glide, and $P\bar{1}$ No. 2) and left **144/230** unevaluated.

This submission is a **partial result** on `PC-473` (rigorous within the twisted spin-bordism classification model $[B\Gamma^L, \Sigma E]$; we do not prove microscopic completeness for arbitrary interacting lattice Hamiltonians):

- **All 230/230 space groups evaluated** (144 new beyond `PCR-3879`'s 86), with **86/86 exact agreement** with `PCR-3879` (0 mismatches).
- **`185/230` (`121` new) proved exact purely locally** by our solver (both $K = 0$ or $Q_B = 0$ and no surviving chiral torsion $C_2$, leaving zero possible hidden extensions).
- **`24/230` proved exact via cited splitting theorems** (`PCR-3879` proper/glide splitting plus $S_4$ Nos. 81–82 where $w_1 : \Gamma \to C_4 \twoheadrightarrow C_2$ and $[(BC_4)^L, \Sigma E] = C_2^2$ from `arXiv:2204.13558v2` Table I force $2\beta U = 0$).
- **`21/230` honestly tagged `EXACT_UP_TO_HIDDEN_EXT`** where a hidden $KC \to B$ extension ($K = \ker s_1 \neq 0$ and $Q_B = F_B/(2F_B + \operatorname{im} d) \neq 0$) or a non-glide mirrorless $D_{2d}/T_d$ chiral-torsion extension ($2\beta U$ into $F_{KC}$) is not yet ruled out by our two-step Postnikov+SNF calculation alone.

## 2. Mathematical Framework and Exact Algorithm

### 2.1 Postnikov 4-Stage Tower and Spectrum Identification
By Atiyah–Bott–Shapiro ($M\mathrm{Spin} \to KO$ is a 7-equivalence) and Anderson self-duality of $KO$ (Heard–Stojanoska, `arXiv:1401.2581`), $\Sigma KO \to E$ induces isomorphisms on $\pi_i$ for $i \le 5$: $\pi_1 E = \mathbb{Z}$, $\pi_2 E = C_2$, $\pi_3 E = C_2$, $\pi_4 E = 0$, $\pi_5 E = \mathbb{Z}$, $\pi_0 E = 0$. The successive two-stage Postnikov invariants are $\mathrm{Sq}^2\rho$, $\mathrm{Sq}^2$, and $\beta\mathrm{Sq}^2$ (Zibrowius, `arXiv:1110.1879`, Remark 3.11). Thom isomorphism yields the four filtration layers (chiral, KC, CF, B):
$$H^1(B\Gamma; \mathbb{Z}_{w_1}), \qquad H^2(B\Gamma; \mathbb{F}_2), \qquad H^3(B\Gamma; \mathbb{F}_2), \qquad H^5(B\Gamma; \mathbb{Z}_{w_1}),$$
with twisted Steenrod action $\mathrm{Sq}^1(Ux) = U(\mathrm{Sq}^1 x + w_1 x)$ and $\mathrm{Sq}^2(Ux) = U(\mathrm{Sq}^2 x + w_1\mathrm{Sq}^1 x)$ (since $w_2(L) = 0$ for a real line bundle $L$).

### 2.2 Exact Wall (1961) Twisted-Tensor Resolutions
For every standard ITVB 2001 space group $\Gamma$ (`scripts/sg_hall_230.py`), we decode primitive-cell Seitz matrices $(A \in GL_3(\mathbb{Z}), t \in \mathbb{Q}^3)$ and verify group closure, point-group fingerprints, integral 2-cocycles $c(g,h) \in \mathbb{Z}^3$, and the 73 symmorphic defaults. Using the extension $1 \to \mathbb{Z}^3 \to \Gamma \to Q \to 1$, we construct an exact free $\mathbb{Z}[\Gamma]$-resolution $P_*(\Gamma) = F_*(Q) \otimes_t K_*(\mathbb{Z}^3)$ (`scripts/wall_engine.py`, `scripts/wall_trig_hex.py`, `scripts/wall_cubic.py`) using periodic cyclic, dihedral $D_{2m}$ ($m=3,4,6$), and $V_4$-extended $A_4/S_4$ resolutions with Koszul SDR on $K_*(\mathbb{Z}^3)$. Every resolution is verified by $\partial^2 = 0$ over $\mathbb{Z}[\Gamma]$ and exactness over $\mathbb{F}_2$.

For large $O_h$ boundary matrices (up to $1408 \times 833$ at degree 6), sparse unimodular $\pm 1$ pivot peeling (`scripts/fast_oh_solver.py`) preserves rank delta and all elementary divisors $>1$ identically before handing the small residual matrix to `python-flint` `fmpz_mat.snf()`, cutting runtime from $\sim 770\,\mathrm{s}$ to $\sim 1.5\,\mathrm{s}$ (verified 30/30 against direct `flint` SNF and 4/4 exact on Nos. 221, 224, 227, 229). For $O_h$ groups with $\dim CF \ge 1$, `scripts/fast_oh_cf.py` evaluates $F_{CF}$ directly via the exact $M_{CF,\mathrm{raw}}$ presentation and solves any remaining coboundary lifts using sparse peeling + C-level FLINT `hnf(transform=True)`.

### 2.3 Equivariant Higher Diagonals, Sylow-2 Transfer, and Exact SNF Presentations
For the 194 non-cubic space groups, we build reduced equivariant higher diagonals $\Delta_0, \Delta_1$ mod 2 (`scripts/cohom_a1_engine.py`) directly on $P_*(\Gamma)$, obtaining exact cup products, $w_1$, $\mathrm{Sq}^1$, and $\mathrm{Sq}^2$ on $H^{\le 5}(B\Gamma; \mathbb{F}_2)$ and checking the twisted Adem relations $\widetilde{\mathrm{Sq}}^1{}^2 = 0$ and $\widetilde{\mathrm{Sq}}^2{}^2 = \widetilde{\mathrm{Sq}}^1\widetilde{\mathrm{Sq}}^2\widetilde{\mathrm{Sq}}^1$.

For all 36 cubic space groups (Nos. 195–230), index $[\Gamma : \Gamma_2] = 3$ is odd, so by the Transfer Theorem the restriction $\mathrm{res}^* : H^*(B\Gamma; \mathbb{F}_2) \hookrightarrow H^*(B\Gamma_2; \mathbb{F}_2)$ to a Sylow-2 subgroup $\Gamma_2$ (point group $D_2, D_{2h}, D_4$, or $D_{4h}$) is injective and commutes with $\mathrm{Sq}^1, \mathrm{Sq}^2$, cup product, and $w_1$ (`scripts/solve_cubic_sylow2.py`). We compute $H^*(B\Gamma; \mathbb{Z}_{w_1})$ (including exact 3-primary torsion) on $P_*(\Gamma)$, construct an exact chain map $\phi_* : P_*(\Gamma_2) \to P_*(\Gamma)$, verify injectivity of $\mathrm{res}^*$ and commutativity with $\mathrm{Sq}^1$ in degrees $\le 5$, pull back $\mathrm{Sq}^2$ and $w_1\cup(-)$, and verify all twisted Adem relations. For the two largest $O_h$ groups (Nos. 228 and 230), where direct $\Delta_0$ on $D_{4h}$ exceeded memory/time, we pull back along jointly injective index-2 subgroup collections (`scripts/solve_230_idx2.py`: $T_h + O$ Sylow-2 for No. 230; `scripts/solve_228_d4h_idx2.py`, `scripts/run_228_one_sub.py`, `scripts/merge_228.py`: index-2 subgroups of $D_{4h}$ for No. 228), verifying uniqueness, consistency, $\mathrm{Sq}^1$ commutativity, and all twisted Adem relations.

**Exact twisted-cocycle doubling lemma.** Let $B_{\mathrm{fb}} = [Z_4 \mid \beta\widetilde{\mathrm{Sq}}^2]$ present $F_B = \ker(Z_5)/\operatorname{im}(B_{\mathrm{fb}})$ (pure torsion). For a basis $c_1,\dots,c_s$ of $E_\infty^{CF} = \ker(d_3)/\operatorname{im}(\widetilde{\mathrm{Sq}}^2_1)$, pick 0/1 lifts $t_j$ of $\widetilde{\mathrm{Sq}}^2(Uc_j)$ and solve $Z_5 y_j = \frac{1}{2} Z_5 t_j$ over $\mathbb{Z}$ (`solve_over_z_batch`: sparse unimodular peeling + `sympy.smith_normal_decomp`). Then $z_j = t_j - 2y_j$ satisfies $Z_5 z_j = 0$ and $z_j \equiv t_j \pmod 2$ exactly, and
$$F_{CF} \cong \operatorname{tors}\!\operatorname{coker}\begin{pmatrix} B_{\mathrm{fb}} & -Z \\ 0 & 2I_s \end{pmatrix}, \qquad F_{KC}(h=0) \cong \operatorname{tors}\!\operatorname{coker}\begin{pmatrix} B_{\mathrm{fb}} & -Z & 0 \\ 0 & 2I_s & -S_1 \\ 0 & 0 & 2I_r \end{pmatrix},$$
where $S_1$ presents $s_1 : E_\infty^{KC} \to E_\infty^{CF}$ via $\widetilde{\mathrm{Sq}}^1(Ua)$. Both identities are cross-checked by $|F_{CF}| = |F_B|\cdot 2^s$ and $|F_{KC}| = |F_{CF}|\cdot 2^r$. A hidden $KC \to B$ extension $h : K \to Q_B$ can only be nonzero when both $K = \ker s_1$ and $Q_B = F_B/(2F_B + \operatorname{im} d)$ are nonzero.

### 2.4 Chiral-Torsion Geometric Criterion (`AUD-08`)
Across all 230/230 space groups, `scripts/audit_literature.py` verifies with **zero mismatches** that the torsion chiral class $\beta U \in H^1(B\Gamma; \mathbb{Z}_{w_1})_{\mathrm{tors}} \cong C_2$ survives $d_2 = \mathrm{Sq}^2(Uw_1) = Uw_1^3$ **if and only if** $\Gamma$ contains orientation-reversing operations with **zero inversion centers and zero true (non-glide) mirror planes**. Exactly **32/230** space groups satisfy this criterion: the 20 glide groups (`PCR-3879`), the 2 $S_4$ groups (Nos. 81, 82), the **7 mirrorless $D_{2d}$ groups** (Nos. 112, 114, 116, 117, 118, 120, 122), and the **3 mirrorless $T_d$ groups** (Nos. 218, 219, 220).

### 2.5 SymPy, 80-dps Arb, and ISO C++17 Cross-Checks
- **SymPy (`scripts/symbolic_and_arb_proofs.py`):** 360 Koszul SDR monomial identities, $D_6/D_8/D_{12}$ chain-complex identities, `Pmmm` Poincaré series `[1, 6, 18, 38, 66, 102, 146, 198]`, $\mathbb{RP}^\infty$ Adem/Cartan pairs (144), $P\bar{1}$ multiplicities `[1, 3, 3, 1]`, and 230-group chiral-rank histogram `{'0': 186, '1': 42, '3': 2}` ($\sum z = 48$).
- **80-dps `python-flint` Arb:** Exact table-discrepancy $\log_2$-ratios certified to radius $\le 1.14\times 10^{-80}$, `Pmmm` Poincaré convergence at $(1/3)$ reaching `8.989e-35` at $N=80$, and $\operatorname{Ext}_{\mathcal{A}(1)}^{s, s+5}(U_k, \mathbb{F}_2)$ stabilization at truncation $D=6$ for $k=1..4$.
- **Independent ISO C++17 (`cpp/verify_pc473.cpp`, `-std=c++17 -O2 -Wall -Wextra -Werror`):** Verifies $\mathcal{A}(1)$ Adem relations and 512-triple associativity, minimal-resolution `Ext_{A(1)}` on $S^0, P\bar{1}, Pm, BC_2, S_4$, closure/$\det=\pm 1$/chiral-rank $\sum z = 48$ over all 230 point groups (`2609` matrices), and $|F_{CF}| = |F_B|\cdot 2^{\dim CF}$, $|F_{KC}| = |F_{CF}|\cdot 2^{\dim KC}$ across all 230 exported rows.

## 3. Highlighted Discrepancies vs `arXiv:2512.25069v1` Tables I–II

Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`) checks all 230 printed rows of `arXiv:2512.25069v1` Tables I–II (visually verified at 180 dpi), 17 rows of `arXiv:2310.19058v2` Table I (0 arithmetic mismatches; 17/17 $W\times\mathbb{Z}$ order-divisibility checks pass in `AUD-07`), and 32 rows of `arXiv:2204.13558v2` Table I (0 arithmetic mismatches). Key findings in `arXiv:2512.25069v1`:

### 3.1 Three Previously Blank Rows Filled (Footnote `a`)
| No. | HM | PG | Exact $H^1_{\mathrm{tor}}$ | KC | CF | $F_B$ | Stacking group ($h=0$) | Status |
|---:|---|---|---:|---:|---:|---|---|---|
| 210 | `F_41_3_2` | O | 0 | 1 | 1 | $C_2$ | $C_{8}$ | `PROVED_EXACT` |
| 219 | `F_-4_3_c` | Td | $C_2$ | 1 | 2 | $0$ | $C_{2}^{4}$ | `EXACT_UP_TO_HIDDEN_EXT` |
| 228 | `F_d_-3_c:1` | Oh | 0 | 1 | 1 | $0$ | $C_{2}^{2}$ | `PROVED_EXACT` |

- **No. 210 (`F4_132`):** $C_8$ (`PROVED_EXACT`), independently confirming `PCR-3879`.
- **No. 219 (`F-43c`):** $F_B = 0$, $F_{KC} = C_2^3$, plus surviving mirrorless-$T_d$ chiral torsion $C_2$ (total $C_2^4$ up to $2\beta U \in F_{KC}$).
- **No. 228 (`Fd-3c`):** $C_{2}^{2}$ (`PROVED_EXACT`; `K=1, QB=0`, $H^5 = [2, 2, 2]$).

### 3.2 Twelve Arithmetic Mismatches (`AUD-02`: $|E_{2D}||E_{1D}||E_{0D}||E_b| \neq$ printed Total)
| No. | HM | Layer product (printed) | Printed Total | Our exact group ($h=0$) | Status |
|---:|---|---|---|---|:---|
| 22 | `F_2_2_2` | 512 | 1024 | $C_{2}^{9}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 27 | `P_c_c_2` | 16 | 8 | $C_{2}^{5}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 31 | `P_m_n_21` | 8 | 64 | $C_{2} \oplus C_{4}$ | `PROVED_EXACT` |
| 37 | `C_c_c_2` | 32 | 16 | $C_{2}^{3} \oplus C_{8}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 58 | `P_n_n_m` | 64 | 16 | $C_{2}^{2} \oplus C_{4}^{2}$ | `PROVED_EXACT` |
| 63 | `C_m_c_m` | 16 | 8 | $C_{2}^{2} \oplus C_{4}$ | `PROVED_EXACT` |
| 82 | `I_-4` | 1024xZ | 256xZ | $\mathbb{Z} \oplus C_{2}^{4} \oplus C_{8}^{2}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 83 | `P_4/m` | 8192xZ | 2048xZ | $\mathbb{Z} \oplus C_{2}^{2} \oplus C_{4}^{3} \oplus C_{8}^{2}$ | `PROVED_EXACT` |
| 85 | `P_4/n:1` | 256xZ | 64xZ | $\mathbb{Z} \oplus C_{2}^{2} \oplus C_{8}^{2}$ | `PROVED_EXACT` |
| 127 | `P_4/m_b_m` | 2048 | 1024 | $C_{2}^{7} \oplus C_{4} \oplus C_{8}$ | `PROVED_EXACT` |
| 133 | `P_42/n_b_c:1` | 128 | 64 | $C_{2}^{7}$ | `PROVED_EXACT` |
| 142 | `I_41/a_c_d:1` | 16 | 16xZ | $C_{2}^{4}$ | `EXACT_UP_TO_HIDDEN_EXT` |

(`PCR-3879` previously flagged only No. 22; the remaining 11 include three $Z_4^2$-multiplied-as-4 errors at Nos. 82, 83, 85 and the spurious $\times\mathbb{Z}$ at No. 142 `I4_1/acd`, which has $H^1(\mathbb{Z}_{w_1}) = 0$.)

### 3.3 Layer Discrepancies, Column Shifts, and Chiral-Torsion Omissions (`AUD-06`, `AUD-08`)
- **Exact layer matches across non-blank rows:** **`184/227`**.
- **Chiral-torsion omissions (`29` non-blank rows):** `[7, 9, 27, 29, 30, 32, 33, 34, 37, 41, 43, 45, 103, 104, 106, 110, 112, 114, 116, 117, 118, 120, 122, 158, 159, 161, 184, 218, 220]` (20 glide groups from `PCR-3879`, plus 7 mirrorless $D_{2d}$ Nos. 112, 114, 116, 117, 118, 120, 122, and 2 mirrorless $T_d$ Nos. 218, 220; blank No. 219 also has surviving $C_2$).
- **Non-chiral layer discrepancies (`15` non-blank rows):**
  - **2 column-shift typos:** No. 1 `P1` (`Z_2^3, Z_2, Z_1` shifted right to `Z_1, Z_2^3, Z_2`) and No. 176 `P6_3/m` (`E_1D=Z_2^2, E_0D=Z_1` instead of `E_1D=Z_1, E_0D=Z_2^2`, visually verified in Table II).
  - **3 prior-confirmed discrepancies (`PCR-3879`):** No. 17 `P222_1` (KC=8 vs 2), No. 75 `P4` (CF=8 vs 4), No. 159 `P31c` ($F_B = C_3$ vs $C_2$).
  - **10 additional layer discrepancies (10 factor-of-2 $E_b$ differences):**
    - No. 55 (`P_b_a_m`): ours $(z=0, KC=1, CF=8, B=16)$ vs printed $(z=0, KC=1, CF=8, B=8)$.
    - No. 72 (`I_b_a_m`): ours $(z=0, KC=1, CF=2, B=32)$ vs printed $(z=0, KC=1, CF=2, B=16)$.
    - No. 83 (`P_4/m`): ours $(z=1, KC=1, CF=32, B=512)$ vs printed $(z=1, KC=1, CF=32, B=256)$.
    - No. 87 (`I_4/m`): ours $(z=1, KC=1, CF=16, B=32)$ vs printed $(z=1, KC=1, CF=16, B=16)$.
    - No. 124 (`P_4/m_c_c`): ours $(z=0, KC=1, CF=4, B=256)$ vs printed $(z=0, KC=1, CF=4, B=128)$.
    - No. 127 (`P_4/m_b_m`): ours $(z=0, KC=1, CF=4, B=1024)$ vs printed $(z=0, KC=1, CF=4, B=512)$.
    - No. 128 (`P_4/m_n_c`): ours $(z=0, KC=1, CF=8, B=64)$ vs printed $(z=0, KC=1, CF=8, B=32)$.
    - No. 135 (`P_42/m_b_c`): ours $(z=0, KC=1, CF=8, B=16)$ vs printed $(z=0, KC=1, CF=8, B=8)$.
    - No. 140 (`I_4/m_c_m`): ours $(z=0, KC=1, CF=2, B=128)$ vs printed $(z=0, KC=1, CF=2, B=64)$.
    - No. 226 (`F_m_-3_c`): ours $(z=0, KC=1, CF=2, B=16)$ vs printed $(z=0, KC=1, CF=2, B=8)$.
  - Independent Bockstein verification on Nos. 55, 83, 87, 127, 128, 140 confirms $\operatorname{rk}(\widetilde{\mathrm{Sq}}^3|_{H^2}) = \text{killed\_by\_}\beta\mathrm{Sq}^2$ identically and `n2_h5 - n_c4_h5 == rk(tsq1_4) == n_c2_h5`. Independent $\operatorname{Ext}_{\mathcal{A}(1)}(M_{\le 6}, \mathbb{F}_2)$ confirms No. 55 (`C_2 + C_4^3`, $B = C_2^4$), No. 83 (`Z + C_2^2 + C_4^3 + C_8^2`, $B = C_2^5 \oplus C_4^2$), and No. 127 (`ext_s5 = [[0, 9], [1, 2], [2, 1], [3, 1], [4, 1], [5, 1]]`). On Nos. 83 and 87, $\dim\ker(d_2: H^1 \to H^3) - z = 0$, ruling out any non-chiral $d_4$ source unconditionally; on Nos. 55, 72, 124, 127, 128, 135, 140, and 226, $\dim\ker(d_2: H^1 \to H^3) - z \ge 1$, so a potential higher AHSS $d_4 : H^1(\mathbb{F}_2) \to H^5(\mathbb{Z}_{w_1})$ is noted explicitly as outside the 3-stage Postnikov truncation (though `arXiv:2512.25069v1` uses the same $d_3 = \beta\mathrm{Sq}^2_{\mathrm{tw}}$ scheme). Note that No. 230 (`Ia-3d`) agrees exactly with Table II ($C_2^3$, $B = C_2^2$, $CF = 2$).
- **Typography & text typos:** Plain `Z_1` at No. `68` (`Ccca`); Sec. V.1.1 writes $C_{2h}$ as Nos. 6–9 instead of 10–15 and states only $S_4$ has surviving torsion $p+ip$; Sec. V.1.2 writes No. 188 KC as $\mathbb{Z}_2^2$ then $\mathbb{Z}_2$ (exact: $\mathbb{Z}_2$, total $C_4 \oplus C_8$).

## 4. Honest Limitations and Open Extensions

- **`17` groups have $K > 0$ and $Q_B > 0$:** `[14, 22, 42, 61, 64, 68, 90, 100, 101, 108, 113, 116, 117, 118, 120, 130, 142]`. (Nos. 22 and 90 are resolved to $h=0$ by `PCR-3879` proper-graph splitting; the remaining 15 are tagged `EXACT_UP_TO_HIDDEN_EXT`.)
- **Non-glide chiral torsion (`10` groups):** Nos. 81, 82 ($S_4$) split off $C_2$ because $w_1$ factors through $S_4 \cong C_4 \twoheadrightarrow C_2$ where $[(BC_4)^L, \Sigma E] = C_2^2$ (`arXiv:2204.13558v2` Table I). The 7 mirrorless $D_{2d}$ (Nos. 112, 114, 116, 117, 118, 120, 122) and 3 mirrorless $T_d$ (Nos. 218, 219, 220) groups are conservatively tagged `EXACT_UP_TO_HIDDEN_EXT` pending a dedicated check of $2\beta U$ in $F_{KC}$.
- **Higher-order spectral-sequence effects:** We work strictly in the twisted spin-bordism model $[B\Gamma^L, \Sigma E]$ with the 4-stage Postnikov tower (`Sq^2 rho`, `Sq^2`, `beta Sq^2`); potential $d_4$ differentials on groups with $\dim\ker(d_2: H^1 \to H^3) - z - c_{\mathrm{ch}} > 0$ are flagged in Section 3.3.

## 5. Complete 230-Space-Group Evaluated Table

Columns give ITVB No., HM symbol, point group, free chiral rank $z$, surviving chiral torsion $c_2$, layer dimensions $(KC, CF)$, bosonic torsion $F_B$, resulting abelian stacking group ($h=0$ where flagged), `in_pcr3879` tag, and certification status.

| No. | HM | PG | $z$ | $c_2$ | KC | CF | $F_B$ | Stacking group | $K,Q_B$ | Status |
|---:|---|---|---:|---:|---:|---:|---|---|---:|---|
| 1† | `P_1` | C1 | 3 | 0 | 3 | 1 | `0` | `Z^3+C_2^4` | 3,0 | `EXACT` |
| 2† | `P_-1` | Ci | 3 | 0 | 0 | 4 | `C2` | `Z^3+C_2^5` | 0,1 | `EXACT` |
| 3† | `P_1_2_1` | C2 | 1 | 0 | 3 | 4 | `C2^4` | `Z+C_4+C_8^3` | 0,0 | `EXACT` |
| 4† | `P_1_21_1` | C2 | 1 | 0 | 3 | 1 | `0` | `Z+C_2^4` | 3,0 | `EXACT` |
| 5† | `C_1_2_1` | C2 | 1 | 0 | 2 | 2 | `C2^2` | `Z+C_2+C_4+C_8` | 1,0 | `EXACT` |
| 6 | `P_1_m_1` | Cs | 1 | 0 | 1 | 2 | `C2^2` | `Z+C_4+C_8` | 0,0 | `EXACT` |
| 7† | `P_1_c_1` | Cs | 1 | 1 | 3 | 1 | `0` | `Z+C_2^5` | 3,0 | `EXACT*` |
| 8 | `C_1_m_1` | Cs | 1 | 0 | 1 | 1 | `C2` | `Z+C_2+C_4` | 1,0 | `EXACT` |
| 9† | `C_1_c_1` | Cs | 1 | 1 | 2 | 1 | `0` | `Z+C_2^4` | 2,0 | `EXACT*` |
| 10 | `P_1_2/m_1` | C2h | 1 | 0 | 0 | 5 | `C2^6` | `Z+C_2+C_4^5` | 0,1 | `EXACT` |
| 11 | `P_1_21/m_1` | C2h | 1 | 0 | 0 | 2 | `C2` | `Z+C_2+C_4` | 0,0 | `EXACT` |
| 12 | `C_1_2/m_1` | C2h | 1 | 0 | 0 | 3 | `C2^3` | `Z+C_2^2+C_4^2` | 0,1 | `EXACT` |
| 13 | `P_1_2/c_1` | C2h | 1 | 0 | 1 | 3 | `C2^2` | `Z+C_2+C_4+C_8` | 0,0 | `EXACT` |
| 14 | `P_1_21/c_1` | C2h | 1 | 0 | 1 | 2 | `C2` | `Z+C_2^4` | 1,1 | `EXT?` |
| 15 | `C_1_2/c_1` | C2h | 1 | 0 | 0 | 3 | `C2` | `Z+C_2^2+C_4` | 0,0 | `EXACT` |
| 16† | `P_2_2_2` | D2 | 0 | 0 | 0 | 0 | `C2^16` | `C_2^16` | 0,16 | `EXACT` |
| 17† | `P_2_2_21` | D2 | 0 | 0 | 3 | 4 | `C2^4` | `C_4+C_8^3` | 0,0 | `EXACT` |
| 18† | `P_21_21_2` | D2 | 0 | 0 | 2 | 2 | `C2^2` | `C_2+C_4+C_8` | 1,0 | `EXACT` |
| 19† | `P_21_21_21` | D2 | 0 | 0 | 2 | 1 | `0` | `C_2^3` | 2,0 | `EXACT` |
| 20† | `C_2_2_21` | D2 | 0 | 0 | 2 | 2 | `C2^2` | `C_2+C_4+C_8` | 1,0 | `EXACT` |
| 21† | `C_2_2_2` | D2 | 0 | 0 | 1 | 1 | `C2^9` | `C_2^8+C_8` | 0,8 | `EXACT` |
| 22† | `F_2_2_2` | D2 | 0 | 0 | 1 | 0 | `C2^8` | `C_2^9` | 1,8 | `EXACT*` |
| 23† | `I_2_2_2` | D2 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 24† | `I_21_21_21` | D2 | 0 | 0 | 2 | 3 | `C2^3` | `C_4+C_8^2` | 0,0 | `EXACT` |
| 25 | `P_m_m_2` | C2v | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 26 | `P_m_c_21` | C2v | 0 | 0 | 1 | 1 | `0` | `C_2^2` | 1,0 | `EXACT` |
| 27† | `P_c_c_2` | C2v | 0 | 1 | 3 | 1 | `0` | `C_2^5` | 3,0 | `EXACT*` |
| 28 | `P_m_a_2` | C2v | 0 | 0 | 2 | 3 | `C2^3` | `C_4+C_8^2` | 0,0 | `EXACT` |
| 29† | `P_c_a_21` | C2v | 0 | 1 | 3 | 1 | `0` | `C_2^5` | 3,0 | `EXACT*` |
| 30† | `P_n_c_2` | C2v | 0 | 1 | 2 | 2 | `C2^2` | `C_2^2+C_4+C_8` | 1,0 | `EXACT*` |
| 31 | `P_m_n_21` | C2v | 0 | 0 | 1 | 1 | `C2` | `C_2+C_4` | 1,0 | `EXACT` |
| 32† | `P_b_a_2` | C2v | 0 | 1 | 2 | 2 | `C2^2` | `C_2^2+C_4+C_8` | 1,0 | `EXACT*` |
| 33† | `P_n_a_21` | C2v | 0 | 1 | 2 | 1 | `0` | `C_2^4` | 2,0 | `EXACT*` |
| 34† | `P_n_n_2` | C2v | 0 | 1 | 2 | 2 | `C2^2` | `C_2^2+C_4+C_8` | 1,0 | `EXACT*` |
| 35 | `C_m_m_2` | C2v | 0 | 0 | 1 | 1 | `C2^5` | `C_2^4+C_8` | 0,4 | `EXACT` |
| 36 | `C_m_c_21` | C2v | 0 | 0 | 1 | 1 | `0` | `C_2^2` | 1,0 | `EXACT` |
| 37† | `C_c_c_2` | C2v | 0 | 1 | 2 | 2 | `C2` | `C_2^3+C_8` | 1,0 | `EXACT*` |
| 38 | `A_m_m_2` | C2v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 39 | `A_b_m_2` | C2v | 0 | 0 | 2 | 1 | `0` | `C_2^3` | 2,0 | `EXACT` |
| 40 | `A_m_a_2` | C2v | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 41† | `A_b_a_2` | C2v | 0 | 1 | 2 | 1 | `C2` | `C_2^3+C_4` | 2,0 | `EXACT*` |
| 42 | `F_m_m_2` | C2v | 0 | 0 | 1 | 0 | `C2^2` | `C_2^3` | 1,2 | `EXT?` |
| 43† | `F_d_d_2` | C2v | 0 | 1 | 1 | 1 | `C2` | `C_2^2+C_4` | 1,0 | `EXACT*` |
| 44 | `I_m_m_2` | C2v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 45† | `I_b_a_2` | C2v | 0 | 1 | 2 | 1 | `0` | `C_2^4` | 2,0 | `EXACT*` |
| 46 | `I_m_a_2` | C2v | 0 | 0 | 1 | 2 | `C2` | `C_2+C_8` | 0,0 | `EXACT` |
| 47 | `P_m_m_m` | D2h | 0 | 0 | 0 | 0 | `C2^24` | `C_2^24` | 0,24 | `EXACT` |
| 48 | `P_n_n_n:1` | D2h | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 49 | `P_c_c_m` | D2h | 0 | 0 | 0 | 1 | `C2^9` | `C_2^8+C_4` | 0,8 | `EXACT` |
| 50 | `P_b_a_n:1` | D2h | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 51 | `P_m_m_a` | D2h | 0 | 0 | 0 | 2 | `C2^6` | `C_2^4+C_4^2` | 0,4 | `EXACT` |
| 52 | `P_n_n_a` | D2h | 0 | 0 | 1 | 3 | `C2^2` | `C_2+C_4+C_8` | 0,0 | `EXACT` |
| 53 | `P_m_n_a` | D2h | 0 | 0 | 1 | 3 | `C2^4` | `C_2+C_4^2+C_8` | 0,1 | `EXACT` |
| 54 | `P_c_c_a` | D2h | 0 | 0 | 2 | 2 | `C2` | `C_2^2+C_8` | 1,0 | `EXACT` |
| 55 | `P_b_a_m` | D2h | 0 | 0 | 0 | 3 | `C2^4` | `C_2+C_4^3` | 0,1 | `EXACT` |
| 56 | `P_c_c_n` | D2h | 0 | 0 | 1 | 2 | `0` | `C_2^3` | 1,0 | `EXACT` |
| 57 | `P_b_c_m` | D2h | 0 | 0 | 1 | 2 | `C2` | `C_2+C_8` | 0,0 | `EXACT` |
| 58 | `P_n_n_m` | D2h | 0 | 0 | 0 | 3 | `C2^3` | `C_2^2+C_4^2` | 0,1 | `EXACT` |
| 59 | `P_m_m_n:1` | D2h | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 60 | `P_b_c_n` | D2h | 0 | 0 | 1 | 2 | `C2` | `C_2^2+C_4` | 1,0 | `EXACT` |
| 61 | `P_b_c_a` | D2h | 0 | 0 | 2 | 1 | `C2` | `C_2^4` | 2,1 | `EXT?` |
| 62 | `P_n_m_a` | D2h | 0 | 0 | 0 | 2 | `0` | `C_2^2` | 0,0 | `EXACT` |
| 63 | `C_m_c_m` | D2h | 0 | 0 | 0 | 1 | `C2^3` | `C_2^2+C_4` | 0,2 | `EXACT` |
| 64 | `C_m_c_a` | D2h | 0 | 0 | 1 | 1 | `C2^2` | `C_2^2+C_4` | 1,1 | `EXT?` |
| 65 | `C_m_m_m` | D2h | 0 | 0 | 0 | 1 | `C2^13` | `C_2^12+C_4` | 0,12 | `EXACT` |
| 66 | `C_c_c_m` | D2h | 0 | 0 | 0 | 2 | `C2^6` | `C_2^4+C_4^2` | 0,4 | `EXACT` |
| 67 | `C_m_m_a` | D2h | 0 | 0 | 0 | 1 | `C2^6` | `C_2^7` | 0,6 | `EXACT` |
| 68 | `C_c_c_a:1` | D2h | 0 | 0 | 1 | 0 | `C2^4` | `C_2^5` | 1,4 | `EXT?` |
| 69 | `F_m_m_m` | D2h | 0 | 0 | 0 | 1 | `C2^8` | `C_2^9` | 0,8 | `EXACT` |
| 70 | `F_d_d_d:1` | D2h | 0 | 0 | 0 | 1 | `C2^4` | `C_2^5` | 0,4 | `EXACT` |
| 71 | `I_m_m_m` | D2h | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | 0,12 | `EXACT` |
| 72 | `I_b_a_m` | D2h | 0 | 0 | 0 | 1 | `C2^5` | `C_2^4+C_4` | 0,4 | `EXACT` |
| 73 | `I_b_c_a` | D2h | 0 | 0 | 2 | 1 | `0` | `C_2^3` | 2,0 | `EXACT` |
| 74 | `I_m_m_a` | D2h | 0 | 0 | 0 | 2 | `C2^4` | `C_2^2+C_4^2` | 0,2 | `EXACT` |
| 75† | `P_4` | C4 | 1 | 0 | 2 | 3 | `C2+C4^2` | `Z+C_2+C_8^3` | 1,0 | `EXACT` |
| 76† | `P_41` | C4 | 1 | 0 | 2 | 1 | `0` | `Z+C_2^3` | 2,0 | `EXACT` |
| 77† | `P_42` | C4 | 1 | 0 | 2 | 3 | `C2^3` | `Z+C_4+C_8^2` | 0,0 | `EXACT` |
| 78† | `P_43` | C4 | 1 | 0 | 2 | 1 | `0` | `Z+C_2^3` | 2,0 | `EXACT` |
| 79† | `I_4` | C4 | 1 | 0 | 1 | 2 | `C2+C4` | `Z+C_8^2` | 0,0 | `EXACT` |
| 80† | `I_41` | C4 | 1 | 0 | 1 | 1 | `C2` | `Z+C_2+C_4` | 1,0 | `EXACT` |
| 81 | `P_-4` | S4 | 1 | 1 | 2 | 5 | `C2+C4^2` | `Z+C_2^4+C_8^3` | 1,0 | `EXACT*` |
| 82 | `I_-4` | S4 | 1 | 1 | 1 | 4 | `C4^2` | `Z+C_2^4+C_8^2` | 1,0 | `EXACT*` |
| 83 | `P_4/m` | C4h | 1 | 0 | 0 | 5 | `C2^5+C4^2` | `Z+C_2^2+C_4^3+C_8^2` | 0,2 | `EXACT` |
| 84 | `P_42/m` | C4h | 1 | 0 | 0 | 5 | `C2^4` | `Z+C_2+C_4^4` | 0,0 | `EXACT` |
| 85 | `P_4/n:1` | C4h | 1 | 0 | 1 | 3 | `C4^2` | `Z+C_2^2+C_8^2` | 1,0 | `EXACT` |
| 86 | `P_42/n:1` | C4h | 1 | 0 | 1 | 3 | `C2+C4` | `Z+C_2+C_8^2` | 0,0 | `EXACT` |
| 87 | `I_4/m` | C4h | 1 | 0 | 0 | 4 | `C2^3+C4` | `Z+C_2^2+C_4^2+C_8` | 0,1 | `EXACT` |
| 88 | `I_41/a:1` | C4h | 1 | 0 | 0 | 3 | `C4` | `Z+C_2^2+C_8` | 0,0 | `EXACT` |
| 89† | `P_4_2_2` | D4 | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | 0,12 | `EXACT` |
| 90† | `P_4_21_2` | D4 | 0 | 0 | 1 | 1 | `C2^4+C4` | `C_2^5+C_8` | 1,4 | `EXACT*` |
| 91† | `P_41_2_2` | D4 | 0 | 0 | 2 | 3 | `C2^3` | `C_4+C_8^2` | 0,0 | `EXACT` |
| 92† | `P_41_21_2` | D4 | 0 | 0 | 1 | 1 | `C2` | `C_2+C_4` | 1,0 | `EXACT` |
| 93† | `P_42_2_2` | D4 | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | 0,12 | `EXACT` |
| 94† | `P_42_21_2` | D4 | 0 | 0 | 1 | 1 | `C2^5` | `C_2^4+C_8` | 0,4 | `EXACT` |
| 95† | `P_43_2_2` | D4 | 0 | 0 | 2 | 3 | `C2^3` | `C_4+C_8^2` | 0,0 | `EXACT` |
| 96† | `P_43_21_2` | D4 | 0 | 0 | 1 | 1 | `C2` | `C_2+C_4` | 1,0 | `EXACT` |
| 97† | `I_4_2_2` | D4 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 98† | `I_41_2_2` | D4 | 0 | 0 | 1 | 1 | `C2^5` | `C_2^4+C_8` | 0,4 | `EXACT` |
| 99 | `P_4_m_m` | C4v | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | 0,6 | `EXACT` |
| 100 | `P_4_b_m` | C4v | 0 | 0 | 1 | 1 | `C2^2+C4` | `C_2^3+C_8` | 1,2 | `EXT?` |
| 101 | `P_42_c_m` | C4v | 0 | 0 | 1 | 0 | `C2^2` | `C_2^3` | 1,2 | `EXT?` |
| 102 | `P_42_n_m` | C4v | 0 | 0 | 1 | 1 | `C2^3` | `C_2^2+C_8` | 0,2 | `EXACT` |
| 103† | `P_4_c_c` | C4v | 0 | 1 | 2 | 2 | `0` | `C_2^5` | 2,0 | `EXACT*` |
| 104† | `P_4_n_c` | C4v | 0 | 1 | 1 | 2 | `C4` | `C_2+C_4+C_8` | 0,0 | `EXACT*` |
| 105 | `P_42_m_c` | C4v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 106† | `P_42_b_c` | C4v | 0 | 1 | 1 | 2 | `C2` | `C_2^2+C_8` | 0,0 | `EXACT*` |
| 107 | `I_4_m_m` | C4v | 0 | 0 | 0 | 0 | `C2^3` | `C_2^3` | 0,3 | `EXACT` |
| 108 | `I_4_c_m` | C4v | 0 | 0 | 1 | 1 | `C2` | `C_2^3` | 1,1 | `EXT?` |
| 109 | `I_41_m_d` | C4v | 0 | 0 | 0 | 0 | `C2^2` | `C_2^2` | 0,2 | `EXACT` |
| 110† | `I_41_c_d` | C4v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | 1,0 | `EXACT*` |
| 111 | `P_-4_2_m` | D2d | 0 | 0 | 0 | 0 | `C2^10` | `C_2^10` | 0,10 | `EXACT` |
| 112 | `P_-4_2_c` | D2d | 0 | 1 | 0 | 2 | `C2^8` | `C_2^11` | 0,8 | `EXT?` |
| 113 | `P_-4_21_m` | D2d | 0 | 0 | 1 | 2 | `C2^2+C4` | `C_2^4+C_8` | 1,2 | `EXT?` |
| 114 | `P_-4_21_c` | D2d | 0 | 1 | 1 | 3 | `C4` | `C_2^2+C_4+C_8` | 0,0 | `EXT?` |
| 115 | `P_-4_m_2` | D2d | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 116 | `P_-4_c_2` | D2d | 0 | 1 | 1 | 2 | `C2^4` | `C_2^8` | 1,4 | `EXT?` |
| 117 | `P_-4_b_2` | D2d | 0 | 1 | 1 | 2 | `C2^4+C4` | `C_2^7+C_8` | 1,4 | `EXT?` |
| 118 | `P_-4_n_2` | D2d | 0 | 1 | 1 | 2 | `C2^4+C4` | `C_2^7+C_8` | 1,4 | `EXT?` |
| 119 | `I_-4_m_2` | D2d | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | 0,6 | `EXACT` |
| 120 | `I_-4_c_2` | D2d | 0 | 1 | 1 | 2 | `C2^4` | `C_2^8` | 1,4 | `EXT?` |
| 121 | `I_-4_2_m` | D2d | 0 | 0 | 0 | 1 | `C2^5` | `C_2^6` | 0,5 | `EXACT` |
| 122 | `I_-4_2_d` | D2d | 0 | 1 | 1 | 3 | `C2+C4` | `C_2^2+C_8^2` | 0,0 | `EXT?` |
| 123 | `P_4/m_m_m` | D4h | 0 | 0 | 0 | 0 | `C2^18` | `C_2^18` | 0,18 | `EXACT` |
| 124 | `P_4/m_c_c` | D4h | 0 | 0 | 0 | 2 | `C2^8` | `C_2^6+C_4^2` | 0,6 | `EXACT` |
| 125 | `P_4/n_b_m:1` | D4h | 0 | 0 | 0 | 0 | `C2^7` | `C_2^7` | 0,7 | `EXACT` |
| 126 | `P_4/n_n_c:1` | D4h | 0 | 0 | 0 | 1 | `C2^6` | `C_2^7` | 0,6 | `EXACT` |
| 127 | `P_4/m_b_m` | D4h | 0 | 0 | 0 | 2 | `C2^8+C4` | `C_2^7+C_4+C_8` | 0,7 | `EXACT` |
| 128 | `P_4/m_n_c` | D4h | 0 | 0 | 0 | 3 | `C2^4+C4` | `C_2^4+C_4+C_8` | 0,3 | `EXACT` |
| 129 | `P_4/n_m_m:1` | D4h | 0 | 0 | 0 | 0 | `C2^5` | `C_2^5` | 0,5 | `EXACT` |
| 130 | `P_4/n_c_c:1` | D4h | 0 | 0 | 1 | 2 | `C2^2` | `C_2^5` | 1,2 | `EXT?` |
| 131 | `P_42/m_m_c` | D4h | 0 | 0 | 0 | 0 | `C2^14` | `C_2^14` | 0,14 | `EXACT` |
| 132 | `P_42/m_c_m` | D4h | 0 | 0 | 0 | 0 | `C2^10` | `C_2^10` | 0,10 | `EXACT` |
| 133 | `P_42/n_b_c:1` | D4h | 0 | 0 | 0 | 1 | `C2^6` | `C_2^7` | 0,6 | `EXACT` |
| 134 | `P_42/n_n_m:1` | D4h | 0 | 0 | 0 | 0 | `C2^7` | `C_2^7` | 0,7 | `EXACT` |
| 135 | `P_42/m_b_c` | D4h | 0 | 0 | 0 | 3 | `C2^4` | `C_2^3+C_4^2` | 0,2 | `EXACT` |
| 136 | `P_42/m_n_m` | D4h | 0 | 0 | 0 | 2 | `C2^7` | `C_2^7+C_4` | 0,6 | `EXACT` |
| 137 | `P_42/n_m_c:1` | D4h | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 138 | `P_42/n_c_m:1` | D4h | 0 | 0 | 0 | 2 | `C2^3` | `C_2^5` | 0,3 | `EXACT` |
| 139 | `I_4/m_m_m` | D4h | 0 | 0 | 0 | 0 | `C2^10` | `C_2^10` | 0,10 | `EXACT` |
| 140 | `I_4/m_c_m` | D4h | 0 | 0 | 0 | 1 | `C2^7` | `C_2^6+C_4` | 0,6 | `EXACT` |
| 141 | `I_41/a_m_d:1` | D4h | 0 | 0 | 0 | 1 | `C2^4` | `C_2^3+C_4` | 0,3 | `EXACT` |
| 142 | `I_41/a_c_d:1` | D4h | 0 | 0 | 1 | 1 | `C2^2` | `C_2^4` | 1,2 | `EXT?` |
| 143† | `P_3` | C3 | 1 | 0 | 1 | 1 | `C3^3` | `Z+C_2^2+C_3^3` | 1,0 | `EXACT` |
| 144† | `P_31` | C3 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | 1,0 | `EXACT` |
| 145† | `P_32` | C3 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | 1,0 | `EXACT` |
| 146† | `R_3:h` | C3 | 1 | 0 | 1 | 1 | `C3` | `Z+C_2^2+C_3` | 1,0 | `EXACT` |
| 147 | `P_-3` | S6 | 1 | 0 | 0 | 2 | `C2+C3^2` | `Z+C_2^3+C_3^2` | 0,1 | `EXACT` |
| 148 | `R_-3:h` | S6 | 1 | 0 | 0 | 2 | `C2+C3` | `Z+C_2^3+C_3` | 0,1 | `EXACT` |
| 149† | `P_3_1_2` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 150† | `P_3_2_1` | D3 | 0 | 0 | 1 | 2 | `C2^2+C3` | `C_3+C_4+C_8` | 0,0 | `EXACT` |
| 151† | `P_31_1_2` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 152† | `P_31_2_1` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 153† | `P_32_1_2` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 154† | `P_32_2_1` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 155† | `R_3_2:h` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 156 | `P_3_m_1` | C3v | 0 | 0 | 0 | 1 | `C2` | `C_4` | 0,0 | `EXACT` |
| 157 | `P_3_1_m` | C3v | 0 | 0 | 0 | 1 | `C2+C3` | `C_3+C_4` | 0,0 | `EXACT` |
| 158† | `P_3_c_1` | C3v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | 1,0 | `EXACT*` |
| 159† | `P_3_1_c` | C3v | 0 | 1 | 1 | 1 | `C3` | `C_2^3+C_3` | 1,0 | `EXACT*` |
| 160 | `R_3_m:h` | C3v | 0 | 0 | 0 | 1 | `C2` | `C_4` | 0,0 | `EXACT` |
| 161† | `R_3_c:h` | C3v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | 1,0 | `EXACT*` |
| 162 | `P_-3_1_m` | D3d | 0 | 0 | 0 | 2 | `C2^3` | `C_2+C_4^2` | 0,1 | `EXACT` |
| 163 | `P_-3_1_c` | D3d | 0 | 0 | 0 | 2 | `C2` | `C_2+C_4` | 0,0 | `EXACT` |
| 164 | `P_-3_m_1` | D3d | 0 | 0 | 0 | 2 | `C2^3` | `C_2+C_4^2` | 0,1 | `EXACT` |
| 165 | `P_-3_c_1` | D3d | 0 | 0 | 0 | 2 | `C2` | `C_2+C_4` | 0,0 | `EXACT` |
| 166 | `R_-3_m:h` | D3d | 0 | 0 | 0 | 2 | `C2^3` | `C_2+C_4^2` | 0,1 | `EXACT` |
| 167 | `R_-3_c:h` | D3d | 0 | 0 | 0 | 2 | `C2` | `C_2+C_4` | 0,0 | `EXACT` |
| 168† | `P_6` | C6 | 1 | 0 | 1 | 2 | `C2^2+C3^2` | `Z+C_3^2+C_4+C_8` | 0,0 | `EXACT` |
| 169† | `P_61` | C6 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | 1,0 | `EXACT` |
| 170† | `P_65` | C6 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | 1,0 | `EXACT` |
| 171† | `P_62` | C6 | 1 | 0 | 1 | 2 | `C2^2` | `Z+C_4+C_8` | 0,0 | `EXACT` |
| 172† | `P_64` | C6 | 1 | 0 | 1 | 2 | `C2^2` | `Z+C_4+C_8` | 0,0 | `EXACT` |
| 173† | `P_63` | C6 | 1 | 0 | 1 | 1 | `C3^2` | `Z+C_2^2+C_3^2` | 1,0 | `EXACT` |
| 174 | `P_-6` | C3h | 1 | 0 | 1 | 2 | `C2^2+C3^3` | `Z+C_3^3+C_4+C_8` | 0,0 | `EXACT` |
| 175 | `P_6/m` | C6h | 1 | 0 | 0 | 3 | `C2^4+C3^2` | `Z+C_2+C_3^2+C_4^3` | 0,1 | `EXACT` |
| 176 | `P_63/m` | C6h | 1 | 0 | 0 | 2 | `C2+C3^2` | `Z+C_2+C_3^2+C_4` | 0,0 | `EXACT` |
| 177† | `P_6_2_2` | D6 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 178† | `P_61_2_2` | D6 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 179† | `P_65_2_2` | D6 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 180† | `P_62_2_2` | D6 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 181† | `P_64_2_2` | D6 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | 0,8 | `EXACT` |
| 182† | `P_63_2_2` | D6 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 183 | `P_6_m_m` | C6v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 184† | `P_6_c_c` | C6v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | 1,0 | `EXACT*` |
| 185 | `P_63_c_m` | C6v | 0 | 0 | 0 | 1 | `0` | `C_2` | 0,0 | `EXACT` |
| 186 | `P_63_m_c` | C6v | 0 | 0 | 0 | 1 | `0` | `C_2` | 0,0 | `EXACT` |
| 187 | `P_-6_m_2` | D3h | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 188 | `P_-6_c_2` | D3h | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | 0,0 | `EXACT` |
| 189 | `P_-6_2_m` | D3h | 0 | 0 | 0 | 0 | `C2^4+C3` | `C_2^4+C_3` | 0,4 | `EXACT` |
| 190 | `P_-6_2_c` | D3h | 0 | 0 | 1 | 2 | `C2^2+C3` | `C_3+C_4+C_8` | 0,0 | `EXACT` |
| 191 | `P_6/m_m_m` | D6h | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | 0,12 | `EXACT` |
| 192 | `P_6/m_c_c` | D6h | 0 | 0 | 0 | 1 | `C2^5` | `C_2^4+C_4` | 0,4 | `EXACT` |
| 193 | `P_63/m_c_m` | D6h | 0 | 0 | 0 | 1 | `C2^3` | `C_2^2+C_4` | 0,2 | `EXACT` |
| 194 | `P_63/m_m_c` | D6h | 0 | 0 | 0 | 1 | `C2^3` | `C_2^2+C_4` | 0,2 | `EXACT` |
| 195† | `P_2_3` | T | 0 | 0 | 0 | 0 | `C2^4+C3` | `C_2^4+C_3` | 0,4 | `EXACT` |
| 196† | `F_2_3` | T | 0 | 0 | 1 | 0 | `C3` | `C_2+C_3` | 1,0 | `EXACT` |
| 197† | `I_2_3` | T | 0 | 0 | 0 | 0 | `C2^2+C3` | `C_2^2+C_3` | 0,2 | `EXACT` |
| 198† | `P_21_3` | T | 0 | 0 | 0 | 1 | `C3` | `C_2+C_3` | 0,0 | `EXACT` |
| 199† | `I_21_3` | T | 0 | 0 | 0 | 1 | `C2+C3` | `C_3+C_4` | 0,0 | `EXACT` |
| 200 | `P_m_-3` | Th | 0 | 0 | 0 | 0 | `C2^8+C3` | `C_2^8+C_3` | 0,8 | `EXACT` |
| 201 | `P_n_-3:1` | Th | 0 | 0 | 0 | 0 | `C2^2+C3` | `C_2^2+C_3` | 0,2 | `EXACT` |
| 202 | `F_m_-3` | Th | 0 | 0 | 0 | 1 | `C2^2+C3` | `C_2^3+C_3` | 0,2 | `EXACT` |
| 203 | `F_d_-3:1` | Th | 0 | 0 | 0 | 1 | `C3` | `C_2+C_3` | 0,0 | `EXACT` |
| 204 | `I_m_-3` | Th | 0 | 0 | 0 | 0 | `C2^4+C3` | `C_2^4+C_3` | 0,4 | `EXACT` |
| 205 | `P_a_-3` | Th | 0 | 0 | 0 | 1 | `C2+C3` | `C_2^2+C_3` | 0,1 | `EXACT` |
| 206 | `I_a_-3` | Th | 0 | 0 | 0 | 1 | `C3` | `C_2+C_3` | 0,0 | `EXACT` |
| 207† | `P_4_3_2` | O | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | 0,6 | `EXACT` |
| 208† | `P_42_3_2` | O | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | 0,6 | `EXACT` |
| 209† | `F_4_3_2` | O | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 210† | `F_41_3_2` | O | 0 | 0 | 1 | 1 | `C2` | `C_8` | 0,0 | `EXACT` |
| 211† | `I_4_3_2` | O | 0 | 0 | 0 | 0 | `C2^5` | `C_2^5` | 0,5 | `EXACT` |
| 212† | `P_43_3_2` | O | 0 | 0 | 0 | 1 | `C2` | `C_4` | 0,0 | `EXACT` |
| 213† | `P_41_3_2` | O | 0 | 0 | 0 | 1 | `C2` | `C_4` | 0,0 | `EXACT` |
| 214† | `I_41_3_2` | O | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 215 | `P_-4_3_m` | Td | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 216 | `F_-4_3_m` | Td | 0 | 0 | 0 | 0 | `C2^2` | `C_2^2` | 0,2 | `EXACT` |
| 217 | `I_-4_3_m` | Td | 0 | 0 | 0 | 1 | `C2^2` | `C_2^3` | 0,2 | `EXACT` |
| 218 | `P_-4_3_n` | Td | 0 | 1 | 0 | 2 | `C2^2` | `C_2^5` | 0,2 | `EXT?` |
| 219 | `F_-4_3_c` | Td | 0 | 1 | 1 | 2 | `0` | `C_2^4` | 1,0 | `EXT?` |
| 220 | `I_-4_3_d` | Td | 0 | 1 | 0 | 2 | `C4` | `C_2^2+C_8` | 0,0 | `EXT?` |
| 221 | `P_m_-3_m` | Oh | 0 | 0 | 0 | 0 | `C2^10` | `C_2^10` | 0,10 | `EXACT` |
| 222 | `P_n_-3_n:1` | Oh | 0 | 0 | 0 | 1 | `C2^3` | `C_2^4` | 0,3 | `EXACT` |
| 223 | `P_m_-3_n` | Oh | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | 0,6 | `EXACT` |
| 224 | `P_n_-3_m:1` | Oh | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | 0,4 | `EXACT` |
| 225 | `F_m_-3_m` | Oh | 0 | 0 | 0 | 0 | `C2^7` | `C_2^7` | 0,7 | `EXACT` |
| 226 | `F_m_-3_c` | Oh | 0 | 0 | 0 | 1 | `C2^4` | `C_2^3+C_4` | 0,3 | `EXACT` |
| 227 | `F_d_-3_m:1` | Oh | 0 | 0 | 0 | 1 | `C2^2` | `C_2+C_4` | 0,1 | `EXACT` |
| 228 | `F_d_-3_c:1` | Oh | 0 | 0 | 1 | 1 | `0` | `C_2^2` | 1,0 | `EXACT` |
| 229 | `I_m_-3_m` | Oh | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | 0,6 | `EXACT` |
| 230 | `I_a_-3_d` | Oh | 0 | 0 | 0 | 1 | `C2^2` | `C_2^3` | 0,2 | `EXACT` |

Legend: `†` = in `PCR-3879` (86/86 exact match); `EXACT` = locally unambiguous ($K=0$ or $Q_B=0$, no $c_2$); `EXACT*` = resolved via `PCR-3879` proper/glide splitting or $S_4 \to C_4$ pullback; `EXT?` = `EXACT_UP_TO_HIDDEN_EXT` (hidden $KC \to B$ or non-glide $D_{2d}/T_d$ chiral-torsion extension not ruled out).
