# PC-473: Stacking Groups of Interacting 3D Crystalline Superconductors — Full-230 Wall + Postnikov + AHSS $d_4$ Audit

## 1. Scope, Honest Claim, and Relation to Prior Work

We compute the twisted spin-bordism stacking group
$$[B\Gamma^L,\, \Sigma E], \qquad E = \Sigma^5 F(M\mathrm{Spin}, I_{\mathbb Z}), \qquad L = \det(T\mathbb{R}^3),$$
across **all 230/230** ordinary 3D crystallographic space groups $\Gamma$ (standard ITVB 2001 Table A1.4.2.7 settings, spinful double-group convention $C_n^n = (-1)^F$, $m^2 = (-1)^F$, $I^2 = +1$, matching `arXiv:2512.25069v1` Eqs. (12)–(13) and `arXiv:2204.13558v2` Eq. (4) & Table I). We explicitly credit and build upon the accepted Grade-B submission [Issue #3879 (`PCR-3879`, Yu & Qian 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/3879), which proved a geometric rotation-graph formula for **86/230** space groups (65 orientation-preserving, 20 fixed-point-free glide, and $P\bar{1}$ No. 2) and left **144/230** unevaluated.

This submission is a **partial result** on `PC-473` (rigorous within the twisted spin-bordism classification model $[B\Gamma^L, \Sigma E]$; we do not prove microscopic completeness for arbitrary interacting lattice Hamiltonians). Following reviews `iter103` (`#issuecomment-8215618384`) and `iter108` (`#issuecomment-8222768785`), we bundle the complete self-contained `d_4` generator (`scripts/compute_d4_audit.py`), apply post-$d_4$ bosonic/stacking corrections to all four naturality-resolved groups (`Nos. 72, 124, 140, 226`), verify the $C_{4h}$ point-group test ($C_4 \to C_2$), retract all 10 previously claimed factor-of-2 $E_b$ discrepancies, and partition all **230/230** space groups into **four strictly disjoint statuses**:

- **All 230/230 space groups evaluated** (144 new beyond `PCR-3879`'s 86), with **86/86 exact agreement** with `PCR-3879` (0 mismatches).
- **`139/230` (`75` new) `PROVED_EXACT`:** order **and** isomorphism class determined locally (zero possible hidden $KC \to B$ extension, no surviving chiral torsion $C_2$, and $d_4$ strictly resolved).
- **`23/230` `PROVED_EXACT_VIA_SPLITTING`:** order **and** isomorphism class determined via cited splitting theorems (`PCR-3879` proper-graph resolution of Nos. 22, 90; `PCR-3879` 20 glide groups incl. `[30, 32, 34, 37, 41, 43]`; and $S_4$ No. 82 `I-4`, which has `B4W13_ZERO` and $[(BC_4)^L, \Sigma E] = C_2^2$ from `arXiv:2204.13558v2` Table I forcing $2\beta U = 0$).
- **`12/230` `EXACT_UP_TO_HIDDEN_EXT`:** **$d_4$ order is FIXED** (`[14, 42, 64, 72, 100, 101, 114, 140, 218, 219, 220, 226]`); only an abelian extension remains open (hidden $KC \to B$ with $K>0, Q_B>0$, non-glide mirrorless $D_{2d}/T_d$ chiral torsion $2\beta U$, or $C_2$ vs $C_4$ extension inside $F_{CF}$ for naturality-resolved groups with exact `|F_B|` and `|G|`).
- **`56/230` `UPPER_BOUND_D4_OPEN`:** the $\mathrm{Sq}^1(a) \neq 0$ branch of AHSS $d_4$ is uncomputed (`OPEN_SQ1_NZ`, partial hits `128, 135`, and `124` with $\dim\ker d_2 = 2$). **Every such row is explicitly marked as an upper bound (`<=`)** in `data/sg230_results.json`, `data/results_summary.tsv`, and Section 5 below, with sharp group-theoretic lower/upper bounds on $|F_B|$ and $|G|$.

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

For all 36 cubic space groups (Nos. 195–230), index $[\Gamma : \Gamma_2] = 3$ is odd, so by the Transfer Theorem the restriction $\mathrm{res}^* : H^*(B\Gamma; \mathbb{F}_2) \hookrightarrow H^*(B\Gamma_2; \mathbb{F}_2)$ to a Sylow-2 subgroup $\Gamma_2$ (point group $D_2, D_{2h}, D_4$, or $D_{4h}$) is injective and commutes with $\mathrm{Sq}^1, \mathrm{Sq}^2$, cup product, and $w_1$ (`scripts/solve_cubic_sylow2.py`). For the two largest $O_h$ groups (Nos. 228 and 230), we pull back along jointly injective index-2 subgroup collections (`scripts/solve_230_idx2.py`: $T_h + O$ Sylow-2 for No. 230; `scripts/solve_228_d4h_idx2.py`, `scripts/run_228_one_sub.py`, `scripts/merge_228.py`: index-2 subgroups of $D_{4h}$ for No. 228), verifying uniqueness, consistency, $\mathrm{Sq}^1$ commutativity, and all twisted Adem relations.

**Exact twisted-cocycle doubling lemma.** Let $B_{\mathrm{fb}} = [Z_4 \mid \beta\widetilde{\mathrm{Sq}}^2]$ present $F_B = \ker(Z_5)/\operatorname{im}(B_{\mathrm{fb}})$ (pure torsion). For a basis $c_1,\dots,c_s$ of $E_\infty^{CF} = \ker(d_3)/\operatorname{im}(\widetilde{\mathrm{Sq}}^2_1)$, pick 0/1 lifts $t_j$ of $\widetilde{\mathrm{Sq}}^2(Uc_j)$ and solve $Z_5 y_j = \frac{1}{2} Z_5 t_j$ over $\mathbb{Z}$ (`solve_over_z_batch`). Then $z_j = t_j - 2y_j$ satisfies $Z_5 z_j = 0$ and $z_j \equiv t_j \pmod 2$ exactly, and
$$F_{CF} \cong \operatorname{tors}\!\operatorname{coker}\begin{pmatrix} B_{\mathrm{fb}} & -Z \\ 0 & 2I_s \end{pmatrix}, \qquad F_{KC}(h=0) \cong \operatorname{tors}\!\operatorname{coker}\begin{pmatrix} B_{\mathrm{fb}} & -Z & 0 \\ 0 & 2I_s & -S_1 \\ 0 & 0 & 2I_r \end{pmatrix},$$
where $S_1$ presents $s_1 : E_\infty^{KC} \to E_\infty^{CF}$ via $\widetilde{\mathrm{Sq}}^1(Ua)$. Both identities are cross-checked by $|F_{CF}| = |F_B|\cdot 2^s$ and $|F_{KC}| = |F_{CF}|\cdot 2^r$.

### 2.4 Chiral-Torsion Geometric Criterion (`AUD-08`)
Across all 230/230 space groups, `scripts/audit_literature.py` verifies with **zero mismatches** that the torsion chiral class $\beta U \in H^1(B\Gamma; \mathbb{Z}_{w_1})_{\mathrm{tors}} \cong C_2$ survives $d_2 = \mathrm{Sq}^2(Uw_1) = Uw_1^3$ **if and only if** $\Gamma$ contains orientation-reversing operations with **zero inversion centers and zero true (non-glide) mirror planes**. Exactly **32/230** space groups satisfy this criterion: the 20 glide groups (`PCR-3879`), the 2 $S_4$ groups (Nos. 81, 82), the **7 mirrorless $D_{2d}$ groups** (Nos. 112, 114, 116, 117, 118, 120, 122), and the **3 mirrorless $T_d$ groups** (Nos. 218, 219, 220).

### 2.5 SymPy, 80-dps Arb, and ISO C++17 Cross-Checks
- **SymPy (`scripts/symbolic_and_arb_proofs.py`):** 360 Koszul SDR monomial identities, $D_6/D_8/D_{12}$ chain-complex identities, `Pmmm` Poincaré series `[1, 6, 18, 38, 66, 102, 146, 198]`, $\mathbb{RP}^\infty$ Adem/Cartan pairs (144), $P\bar{1}$ multiplicities `[1, 3, 3, 1]`, and 230-group chiral-rank histogram `{'0': 186, '1': 42, '3': 2}` ($\sum z = 48$).
- **80-dps `python-flint` Arb:** Exact table-discrepancy $\log_2$-ratios certified to radius $\le 1.14\times 10^{-80}$, `Pmmm` Poincaré convergence at $(1/3)$ reaching `8.989e-35` at $N=80$, and $\operatorname{Ext}_{\mathcal{A}(1)}^{s, s+5}(U_k, \mathbb{F}_2)$ stabilization at truncation $D=6$ for $k=1..4$.
- **Independent ISO C++17 (`cpp/verify_pc473.cpp`, `-std=c++17 -O2 -Wall -Wextra -Werror`):** Verifies $\mathcal{A}(1)$ Adem relations and 512-triple associativity, minimal-resolution `Ext_{A(1)}` on $S^0, P\bar{1}, Pm, BC_2, S_4$, closure/$\det=\pm 1$/chiral-rank $\sum z = 48$ over all 230 point groups (`2609` matrices), and $|F_{CF}| = |F_B|\cdot 2^{\dim CF}$, $|F_{KC}| = |F_{CF}|\cdot 2^{\dim KC}$ across all 230 exported rows (incl. post-$d_4$ `72, 140, 226` and upper-bound `124`). *(Note: the C++17 summary message `185 unambiguous` counts pre-$d_4$ $(K, Q_B, c_2)$ unambiguity only; adding the $d_4$ gate yields `139` `PROVED_EXACT`.)*

### 2.6 Point-Group $C_{4h}$ Test, AHSS $d_4$ Differential, and Reproducible Generator (`scripts/compute_d4_audit.py`, `scripts/verify_c4h_and_d4.py`)
Beyond the three Postnikov invariants $(\mathrm{Sq}^2\rho, \mathrm{Sq}^2, \beta\mathrm{Sq}^2)$, the cohomological AHSS for $[B\Gamma^L, \Sigma E]$ admits a fourth differential on classes surviving $d_2 = \widetilde{\mathrm{Sq}}^2_1 : H^1(B\Gamma; \mathbb{F}_2) \to H^3(B\Gamma; \mathbb{F}_2)$ (while $d_3 : (1,-3) \to (4,-1)$ vanishes identically because $\pi_4 E = 0$):
$$d_4 : \ker\bigl(d_2 : H^1(B\Gamma; \mathbb{F}_2) \to H^3(B\Gamma; \mathbb{F}_2)\bigr) \longrightarrow F_B = H^5(B\Gamma; \mathbb{Z}_{w_1}) / \operatorname{im}(\beta\widetilde{\mathrm{Sq}}^2).$$
**Important correction:** Because $d_4$ acts on $H^1(B\Gamma; \mathbb{F}_2)$ (NOT $H^1(B\Gamma; \mathbb{Z}_{w_1})$), subtracting the free chiral rank $z$ does **not** rule out $d_4$ sources (e.g., `Nos. 83, 87` each have $\dim\ker(d_2 : H^1(\mathbb{F}_2) \to H^3(\mathbb{F}_2)) = 1$ with $\mathrm{Sq}^1(a) = 0$).

**1. Exact resolution of the $C_{4h}$ point-group test (`arXiv:2204.13558v2` Table I).**
Running our exact 4-stage $(d_2, d_3)$ Postnikov pipeline on all 10 abelian 3D point groups (`Ci, C2, Cs, C2h, D2, C2v, D2h, C4, S4, C4h`) reproduces `arXiv:2204.13558v2` Table I on 9/10 groups and yields for $C_{4h} = C_4 \times C_i$ (with $H^*(BC_{4h}; \mathbb{F}_2) = \mathbb{F}_2[a, b, t]/(a^2)$ where $\deg a = 1, \deg b = 2, t = w_1, \mathrm{Sq}^1 a = 0, \beta_4(\tilde a) = b$):
- Pre-$d_4$ layers: `ch = 0`, `KC = 0`, `CF = 1` ($b\cdot t$), `B = C_2` ($b\cdot t^3$), total order `4` ($C_4$), with $\ker(d_2 : H^1 \to H^3) = \langle a \rangle$ ($\mathrm{Sq}^1(a) = 0$).
- Why $\operatorname{Ext}_{\mathcal{A}(1)}$ also misses this drop: `scripts/verify_c4h_and_d4.py` confirms $\operatorname{Ext}_{\mathcal{A}(1)}^{s, s+4}(MT(\mathrm{Pin}^-) \wedge BC_4; \mathbb{F}_2)$ gives `[(0, 1), (1, 1)]` with $h_0$ link (`Z_4`), because mod-2 $\mathcal{A}(1)$ only sees $\mathrm{Sq}^1, \mathrm{Sq}^2$ and omits the $\mathbb{Z}_4$-Bockstein Adams differential $d_2^{\mathrm{Adams}}$. (This also explains why our earlier `proof.md` erroneously cited $\operatorname{Ext}_{\mathcal{A}(1)}$ as confirming pre-$d_4$ `Nos. 55, 83`.)
- Exact proof that $\Omega_4^{\mathrm{Pin}^-}(BC_4) = C_2$ and $d_4(a) = bt^3$: On the periodic resolution $F_*(C_4)$ ($d_1=0, d_2=4, d_3=0, d_4=4$) over $\mathbb{Z}_8$, $H_2(BC_4; \mathbb{Z}_8) = \ker(4 : \mathbb{Z}_8 \to \mathbb{Z}_8) = \{0, 2, 4, 6\} \cong \mathbb{Z}_4$, and $\iota : BC_2 \hookrightarrow BC_4$ sends the generator to $\iota_*(1) = 4 \neq 0$ (order 2). Equivalently, the Gysin sequence of $S^1 \to BC_4 \xrightarrow{\pi} \mathbb{C}P^\infty$ (Euler class $e = 4b$) yields
$$\Omega_4^{\mathrm{Pin}^-}(BC_4) = \ker(\times 4 : \mathbb{Z}_4 \to \mathbb{Z}_8) = 2\mathbb{Z}_4 \cong C_2$$
(whereas for $C_{8h}$, $e = 8b$ gives $\ker(\times 8 : \mathbb{Z}_4 \to \mathbb{Z}_8) = \mathbb{Z}_4$, so $d_4 = 0$ when $\beta_4 = 0$). Dualizing, $\pi^* : [(\mathbb{C}P^\infty \times BC_i)^L, \Sigma E] \cong C_4 \twoheadrightarrow [(BC_{4h})^L, \Sigma E] \cong C_2$ kills $2(bt) = bt^3$, forcing
$$d_4(a) = \beta_{\mathrm{tw}}\bigl(\beta_4(\tilde a) w_1^2\bigr) \equiv \beta_4(\tilde a) w_1^3 = b t^3 \neq 0,$$
reducing $C_{4h}$ from $C_4$ to **$C_2$** in exact agreement with `arXiv:2204.13558v2` Table I.

**2. Exact integral lift-independence modulo $\operatorname{im}(d_3)$.**
For any $a \in \ker(\mathrm{Sq}^1) \cap \ker(d_2 : H^1 \to H^3)$, changing the $\mathbb{Z}_4$ lift $\tilde a \mapsto \tilde a - 2z$ ($z \in H^1(B\Gamma; \mathbb{F}_2)$) shifts $\beta_4(\tilde a)$ by $\mathrm{Sq}^1(z) = z^2$, shifting $d_4(a)$ by $\beta_{\mathrm{tw}}(\mathrm{Sq}^1(z) w_1^2)$. By the twisted Bockstein exact identity $\widetilde{\mathrm{Sq}}^1(z w_1^2) = \mathrm{Sq}^1(z) w_1^2 + z w_1^3$ (so $\beta_{\mathrm{tw}}(\widetilde{\mathrm{Sq}}^1(z w_1^2)) = 0$ integrally in $H^5(\mathbb{Z}_{w_1})$) and $\widetilde{\mathrm{Sq}}^2(U z w_1) = U(z w_1^3)$, we have universally:
$$\beta_{\mathrm{tw}}(\mathrm{Sq}^1(z) w_1^2) = -\beta_{\mathrm{tw}}(z w_1^3) = -\beta\widetilde{\mathrm{Sq}}^2(U z w_1) \in \operatorname{im}(d_3),$$
verified integrally in $\mathbb{Z}^6$ on $\mathbb{RP}^\infty \times \mathbb{RP}^\infty$ inside `scripts/verify_c4h_and_d4.py`.

**3. Self-contained regeneration of `data/d4_audit.json` (`scripts/compute_d4_audit.py`).**
The entire 165/165 orientation-reversing $d_4$ table—including cubic Sylow-2 pullback (`Nos. 200–230`), exact integral $\beta_{\mathrm{tw}}(\beta_4(\tilde a) w_1^2)$ checks on 14 groups (`Nos. 55, 83–88, 100, 113, 127, 128, 135, 136, 138`), and **all four** subgroup restriction (naturality) proofs (`72 -> Pbam(55)` via exact lattice inclusion $\iota(q,x,y,z) = (q,x,y,2z)$, `124 -> C4h(83)`, `140 -> C4h(87)`, `226 -> C4h(87)`) plus the `res*(2*g_CF)` vs `d_4(a_H)` extension test in $H^5(H; \mathbb{F}_2)/\operatorname{im}(\widetilde{\mathrm{Sq}}^1\widetilde{\mathrm{Sq}}^2)$—is regenerated from scratch by:
```bash
python3 -B scripts/compute_d4_audit.py --all --out data/d4_audit.json
```
(Sharded equivalent: `--nos 1-88`, `--nos 99-194`, `--nos 200-230`, `--naturality`, then `--merge ... --nat-json ... --out data/d4_audit.json`.) Inside `./verify.sh`, `python3 -B scripts/compute_d4_audit.py --verify-key` live-recomputes `55, 83, 87, 127` (integral hits), `85, 100` (integral zero), and the naturality proofs `72->55, 124->83, 140->87`. Across all 165/165 orientation-reversing space groups (65 proper have `PROPER_W1_ZERO`), `d4_status` partitions all 230 groups as: `{dict(sorted(d4_cnt.items()))}`.

## 3. Highlighted Discrepancies vs `arXiv:2512.25069v1` Tables I–II

Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`) checks all 230 printed rows of `arXiv:2512.25069v1` Tables I–II (visually verified at 180 dpi), 17 rows of `arXiv:2310.19058v2` Table I (0 arithmetic mismatches; 17/17 $W\times\mathbb{Z}$ order-divisibility checks pass in `AUD-07`), 32 rows of `arXiv:2204.13558v2` Table I (0 arithmetic mismatches), and 165/165 orientation-reversing $d_4$ checks + upper-bound flag checks (`AUD-09`, unflagged).

### 3.1 Three Previously Blank Rows Filled (Footnote `a`)
| No. | HM | PG | Exact $H^1_{\mathrm{tor}}$ | KC | CF | $F_B$ | Stacking group ($h=0$) | Status |
|---:|---|---|---:|---:|---:|---|---|---|
| 210 | `F_41_3_2` | O | 0 | 1 | 1 | $C_2$ | $C_{8}$ | `PROVED_EXACT` |
| 219 | `F_-4_3_c` | Td | $C_2$ | 1 | 2 | $0$ | $C_{2}^{4}$ | `EXACT_UP_TO_HIDDEN_EXT` |
| 228 | `F_d_-3_c:1` | Oh | 0 | 1 | 1 | $0$ | $C_{2}^{2}$ | `PROVED_EXACT` |

- **No. 210 (`F4_132`):** $C_8$ (`PROVED_EXACT`), independently confirming `PCR-3879`.
- **No. 219 (`F-43c`):** $F_B = 0$, $F_{KC} = C_2^3$, plus surviving mirrorless-$T_d$ chiral torsion $C_2$ (total $C_2^4$ up to $2\beta U \in F_{KC}$, order `16` fixed).
- **No. 228 (`Fd-3c`):** $C_{2}^{2}$ (`PROVED_EXACT`; `K=1, QB=0`, $H^5 = [2, 2, 2]$, `FB2_ZERO`).

### 3.2 Twelve Arithmetic Mismatches (`AUD-02`: $|E_{2D}||E_{1D}||E_{0D}||E_b| \neq$ printed Total)
| No. | HM | Layer product (printed) | Printed Total | Our group / bound ($h=0$) | Status |
|---:|---|---|---|---|:---|
| 22 | `F_2_2_2` | 512 | 1024 | $C_{2}^{9}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 27 | `P_c_c_2` | 16 | 8 | $C_{2}^{5}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 31 | `P_m_n_21` | 8 | 64 | $\le C_{2} \oplus C_{4}$ | `UPPER_BOUND_D4_OPEN` |
| 37 | `C_c_c_2` | 32 | 16 | $C_{2}^{3} \oplus C_{8}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 58 | `P_n_n_m` | 64 | 16 | $C_{2}^{2} \oplus C_{4}^{2}$ | `PROVED_EXACT` |
| 63 | `C_m_c_m` | 16 | 8 | $C_{2}^{2} \oplus C_{4}$ | `PROVED_EXACT` |
| 82 | `I_-4` | 1024xZ | 256xZ | $\mathbb{Z} \oplus C_{2}^{4} \oplus C_{8}^{2}$ | `PROVED_EXACT_VIA_SPLITTING` |
| 83 | `P_4/m` | 8192xZ | 2048xZ | $\mathbb{Z} \oplus C_{2}^{3} \oplus C_{4}^{2} \oplus C_{8}^{2}$ | `PROVED_EXACT` |
| 85 | `P_4/n:1` | 256xZ | 64xZ | $\mathbb{Z} \oplus C_{2}^{2} \oplus C_{8}^{2}$ | `PROVED_EXACT` |
| 127 | `P_4/m_b_m` | 2048 | 1024 | $C_{2}^{8} \oplus C_{8}$ | `PROVED_EXACT` |
| 133 | `P_42/n_b_c:1` | 128 | 64 | $\le C_{2}^{7}$ | `UPPER_BOUND_D4_OPEN` |
| 142 | `I_41/a_c_d:1` | 16 | 16xZ | $\le C_{2}^{4}$ | `UPPER_BOUND_D4_OPEN` |

(`PCR-3879` previously flagged only No. 22; the remaining 11 include three $Z_4^2$-multiplied-as-4 errors at Nos. 82, 83, 85 and the spurious $\times\mathbb{Z}$ at No. 142 `I4_1/acd`, which has $H^1(\mathbb{Z}_{w_1}) = 0$.)

### 3.3 Retraction of the 10 Factor-of-2 $E_b$ Discrepancies & Remaining Layer Diffs (`AUD-06`, `AUD-08`, `AUD-09`)
- **Layer matches across non-blank rows (`AUD-06`):** **`194/227`** (matching exact post-$d_4$ orders on `Nos. 55, 72, 83, 87, 127, 140, 226` and upper-bound values on `UPPER_BOUND_D4_OPEN` rows incl. `124, 128, 135`; we do not equate upper bounds with proved equalities).
- **EXPLICIT RETRACTION:** Our initial submission (`4b0a19c6`) claimed 10 factor-of-2 $E_b$ discrepancies against `arXiv:2512.25069v1` (`Nos. 55, 72, 83, 87, 124, 127, 128, 135, 140, 226`), stated that subtracting chiral rank $z$ ruled out $d_4$ on `Nos. 83, 87`, and cited $\operatorname{Ext}_{\mathcal{A}(1)}$ as confirming pre-$d_4$ `Nos. 55, 83`. **All three statements are retracted.** Every one of those 10 factor-of-2 differences is caused by AHSS $d_4$:
  - **6/6 direct $\beta_4(\tilde a) w_1^3$ hits (`dim_kc = 0`, so $F_{KC} = F_{CF}$; integral $\beta_{\mathrm{tw}}(\beta_4(\tilde a) w_1^2)$ verified in `compute_d4_audit.py`; `0` false positives):**
    | No. | HM | $\dim\ker d_2$ | $\dim(\ker\mathrm{Sq}^1 \cap \ker d_2)$ | $F_B$: pre-$d_4 \to$ post-$d_4$ | $F_{CF}$: pre-$d_4 \to$ post-$d_4$ | Status |
    |---:|---|---:|---:|---|---|---|
    | 55 | `P_b_a_m` | 1 | 1 | `$C_2^4 \to C_2^3$` | `$C_2 \oplus C_4^3 \to C_2^2 \oplus C_4^2$` | `PROVED_EXACT` |
    | 83 | `P_4/m` | 1 | 1 | `$C_2^5 \oplus C_4^2 \to C_2^4 \oplus C_4^2$` | `$C_2^2 \oplus C_4^3 \oplus C_8^2 \to C_2^3 \oplus C_4^2 \oplus C_8^2$` | `PROVED_EXACT` |
    | 87 | `I_4/m` | 1 | 1 | `$C_2^3 \oplus C_4 \to C_2^2 \oplus C_4$` | `$C_2^2 \oplus C_4^2 \oplus C_8 \to C_2^3 \oplus C_4 \oplus C_8$` | `PROVED_EXACT` |
    | 127 | `P_4/m_b_m` | 1 | 1 | `$C_2^8 \oplus C_4 \to C_2^7 \oplus C_4$` | `$C_2^7 \oplus C_4 \oplus C_8 \to C_2^8 \oplus C_8$` | `PROVED_EXACT` |
    | 128 | `P_4/m_n_c` | 2 | 1 | `$C_2^4 \oplus C_4 \to \le C_2^3 \oplus C_4$` | `$C_2^4 \oplus C_4 \oplus C_8 \to \le C_2^5 \oplus C_8$` | `UPPER_BOUND_D4_OPEN` |
    | 135 | `P_42/m_b_c` | 2 | 1 | `$C_2^4 \to \le C_2^3$` | `$C_2^3 \oplus C_4^2 \to \le C_2^4 \oplus C_4$` | `UPPER_BOUND_D4_OPEN` |
  - **4/4 exact `res*` naturality proofs on the $\mathrm{Sq}^1(a) \neq 0$ branch (`NAT_NONZERO_SQ1_NZ`, all `dim_kc = 0`; post-$d_4$ rows NOW updated directly in §5, `sg230_results.json`, and `results_summary.tsv`!):**
    - **No. 72 (`I_b_a_m`) $\to$ `Pbam (#55)`:** exact $F_B = C_2^4$ (`32 -> 16`), exact order $|G| = 32$ (`C_2^5` or `C_2^3 + C_4`; `res*(2*g_CF) == d_4(a_H)` mod `(2, im d_3)` -> `UNRESOLVED_RES_EQ_D4`); printed $E_b = 16$; status `EXACT_UP_TO_HIDDEN_EXT`.
    - **No. 124 (`P_4/m_c_c`) $\to$ `P4/m (#83)`:** **upper bound** $|F_B| \le 128$ (`256 -> \in \{64, 128\}$`), $|G| \in \{256, 512\}$ (`<= C_2^5 + C_4^2` or `C_2^7 + C_4` if one $2g_{CF}$ killed); printed $E_b = 128$; status `UPPER_BOUND_D4_OPEN`.
    - **No. 140 (`I_4/m_c_m`) $\to$ `I4/m (#87)`:** exact $F_B = C_2^6$ (`128 -> 64`), exact order $|G| = 128$ (`C_2^7` or `C_2^5 + C_4`; `res*(2*g_CF) == d_4(a_H)` mod `(2, im d_3)` -> `UNRESOLVED_RES_EQ_D4`); printed $E_b = 64$; status `EXACT_UP_TO_HIDDEN_EXT`.
    - **No. 226 (`F_m_-3_c`) $\to$ `I4/m (#87)`:** exact $F_B = C_2^3$ (`16 -> 8`), exact order $|G| = 16$ (`C_2^4` or `C_2^2 + C_4`; `res*(2*g_CF) == d_4(a_H)` mod `(2, im d_3)` -> `NOT_TESTED`); printed $E_b = 8$; status `EXACT_UP_TO_HIDDEN_EXT`.
- **Chiral-torsion omissions (`29` non-blank rows):** `[7, 9, 27, 29, 30, 32, 33, 34, 37, 41, 43, 45, 103, 104, 106, 110, 112, 114, 116, 117, 118, 120, 122, 158, 159, 161, 184, 218, 220]` (20 glide groups from `PCR-3879`, plus 7 mirrorless $D_{2d}$ Nos. 112, 114, 116, 117, 118, 120, 122, and 2 mirrorless $T_d$ Nos. 218, 220; blank No. 219 also has surviving $C_2$).
- **Genuine remaining non-chiral layer discrepancies (`5` rows):**
  - **2 column-shift typos:** No. 1 `P1` (`Z_2^3, Z_2, Z_1` shifted right to `Z_1, Z_2^3, Z_2`) and No. 176 `P6_3/m` (`E_1D=Z_2^2, E_0D=Z_1` instead of `E_1D=Z_1, E_0D=Z_2^2`, visually verified in Table II).
  - **3 prior-confirmed discrepancies (`PCR-3879`):** No. 17 `P222_1` (KC=8 vs 2), No. 75 `P4` (CF=8 vs 4), No. 159 `P31c` ($F_B = C_3$ vs $C_2$).
- **Typography & text typos:** Plain `Z_1` at No. `68` (`Ccca`); Sec. V.1.1 writes $C_{2h}$ as Nos. 6–9 instead of 10–15 and states only $S_4$ has surviving torsion $p+ip$; Sec. V.1.2 writes No. 188 KC as $\mathbb{Z}_2^2$ then $\mathbb{Z}_2$ (exact: $\mathbb{Z}_2$, total $C_4 \oplus C_8$).

## 4. Honest Limitations and Open Extensions

- **`56` `UPPER_BOUND_D4_OPEN` groups (group/order is strictly an upper bound `<=`):** `[13, 15, 28, 31, 35, 40, 46, 48, 49, 50, 52, 53, 54, 57, 60, 61, 66, 68, 70, 81, 102, 108, 111, 112, 113, 115, 116, 117, 118, 119, 120, 121, 122, 124, 125, 126, 128, 130, 131, 132, 133, 134, 135, 137, 141, 142, 163, 165, 167, 188, 190, 192, 215, 222, 223, 230]`. For each row, `im(d_4)` is a subgroup of $F_B[2]$ generated by at most `n_sq1_nz` order-$\le 2$ classes, so `ord_fb_lower_bound = ord_fb_upper_bound / 2^{min(rem_sq1, len(fb_2))}` (exact bounds recorded in `data/sg230_results.json` and `data/results_summary.tsv`). This includes partial-hit groups `128, 135` (one `beta_4` hit already applied; one `Sq^1 != 0` class open) and `No. 124` (one factor of 2 already killed by `res*: 124 -> 83`; second `Sq^1 != 0` class open -> $|F_B| \in \{64, 128\}, |G| \in \{256, 512\}$). Note that the 6 `PCR-3879` glide groups `[30, 32, 34, 37, 41, 43]` are resolved independently by `PCR-3879`'s glide-splitting theorem (`PROVED_EXACT_VIA_SPLITTING`).
- **`12` `EXACT_UP_TO_HIDDEN_EXT` groups (exact order fixed, extension open):** `[14, 42, 64, 72, 100, 101, 114, 140, 218, 219, 220, 226]`. These have $d_4$ order fixed, with only: (i) hidden $KC \to B$ extensions ($K>0, Q_B>0$; full `K>0, Q_B>0` list across all statuses is `[14, 22, 42, 61, 64, 68, 90, 100, 101, 108, 113, 116, 117, 118, 120, 130, 142]`, with Nos. 22, 90 resolved by `PCR-3879`), (ii) non-glide mirrorless $D_{2d}/T_d$ chiral torsion $2\beta U$ (`114, 218, 219, 220` here; `112, 116, 117, 118, 120, 122` also in `UPPER_BOUND_D4_OPEN`; `No. 82` resolved by $S_4 \to C_4$), or (iii) $C_2$ vs $C_4$ extension inside $F_{CF}$ for naturality-resolved groups where `res*(2*g_CF) == d_4(a_H)` mod `(2, im d_3)`.

## 5. Complete 230-Space-Group Evaluated Table

Columns give ITVB No., HM symbol, point group, free chiral rank $z$, surviving chiral torsion $c_2$, layer dimensions $(KC, CF)$, bosonic torsion $F_B$ (**post-$d_4$ exact or `<=` upper bound**), resulting abelian stacking group (**post-$d_4$ exact, `C2^a/C2^{a-2}+C4` exact-order pair, or `<=` upper bound**), `d4_status`, and 4-way certification status.

| No. | HM | PG | $z$ | $c_2$ | KC | CF | $F_B$ | Stacking group | $d_4$ | Status |
|---:|---|---|---:|---:|---:|---:|---|---|---|---|
| 1† | `P_1` | C1 | 3 | 0 | 3 | 1 | `0` | `Z^3+C_2^4` | `w1=0` | `EXACT` |
| 2† | `P_-1` | Ci | 3 | 0 | 0 | 4 | `C2` | `Z^3+C_2^5` | `k1=0` | `EXACT` |
| 3† | `P_1_2_1` | C2 | 1 | 0 | 3 | 4 | `C2^4` | `Z+C_4+C_8^3` | `w1=0` | `EXACT` |
| 4† | `P_1_21_1` | C2 | 1 | 0 | 3 | 1 | `0` | `Z+C_2^4` | `w1=0` | `EXACT` |
| 5† | `C_1_2_1` | C2 | 1 | 0 | 2 | 2 | `C2^2` | `Z+C_2+C_4+C_8` | `w1=0` | `EXACT` |
| 6 | `P_1_m_1` | Cs | 1 | 0 | 1 | 2 | `C2^2` | `Z+C_4+C_8` | `b4=0` | `EXACT` |
| 7† | `P_1_c_1` | Cs | 1 | 1 | 3 | 1 | `0` | `Z+C_2^5` | `B2=0` | `EXACT*` |
| 8 | `C_1_m_1` | Cs | 1 | 0 | 1 | 1 | `C2` | `Z+C_2+C_4` | `b4=0` | `EXACT` |
| 9† | `C_1_c_1` | Cs | 1 | 1 | 2 | 1 | `0` | `Z+C_2^4` | `B2=0` | `EXACT*` |
| 10 | `P_1_2/m_1` | C2h | 1 | 0 | 0 | 5 | `C2^6` | `Z+C_2+C_4^5` | `k1=0` | `EXACT` |
| 11 | `P_1_21/m_1` | C2h | 1 | 0 | 0 | 2 | `C2` | `Z+C_2+C_4` | `k1=0` | `EXACT` |
| 12 | `C_1_2/m_1` | C2h | 1 | 0 | 0 | 3 | `C2^3` | `Z+C_2^2+C_4^2` | `k1=0` | `EXACT` |
| 13 | `P_1_2/c_1` | C2h | 1 | 0 | 1 | 3 | `<=C2^2` | `<=Z+C_2+C_4+C_8` | `sq1?` | `<=UB` |
| 14 | `P_1_21/c_1` | C2h | 1 | 0 | 1 | 2 | `C2` | `Z+C_2^4` | `b4=0` | `EXT?` |
| 15 | `C_1_2/c_1` | C2h | 1 | 0 | 0 | 3 | `<=C2` | `<=Z+C_2^2+C_4` | `sq1?` | `<=UB` |
| 16† | `P_2_2_2` | D2 | 0 | 0 | 0 | 0 | `C2^16` | `C_2^16` | `w1=0` | `EXACT` |
| 17† | `P_2_2_21` | D2 | 0 | 0 | 3 | 4 | `C2^4` | `C_4+C_8^3` | `w1=0` | `EXACT` |
| 18† | `P_21_21_2` | D2 | 0 | 0 | 2 | 2 | `C2^2` | `C_2+C_4+C_8` | `w1=0` | `EXACT` |
| 19† | `P_21_21_21` | D2 | 0 | 0 | 2 | 1 | `0` | `C_2^3` | `w1=0` | `EXACT` |
| 20† | `C_2_2_21` | D2 | 0 | 0 | 2 | 2 | `C2^2` | `C_2+C_4+C_8` | `w1=0` | `EXACT` |
| 21† | `C_2_2_2` | D2 | 0 | 0 | 1 | 1 | `C2^9` | `C_2^8+C_8` | `w1=0` | `EXACT` |
| 22† | `F_2_2_2` | D2 | 0 | 0 | 1 | 0 | `C2^8` | `C_2^9` | `w1=0` | `EXACT*` |
| 23† | `I_2_2_2` | D2 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | `w1=0` | `EXACT` |
| 24† | `I_21_21_21` | D2 | 0 | 0 | 2 | 3 | `C2^3` | `C_4+C_8^2` | `w1=0` | `EXACT` |
| 25 | `P_m_m_2` | C2v | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | `b4=0` | `EXACT` |
| 26 | `P_m_c_21` | C2v | 0 | 0 | 1 | 1 | `0` | `C_2^2` | `B2=0` | `EXACT` |
| 27† | `P_c_c_2` | C2v | 0 | 1 | 3 | 1 | `0` | `C_2^5` | `B2=0` | `EXACT*` |
| 28 | `P_m_a_2` | C2v | 0 | 0 | 2 | 3 | `<=C2^3` | `<=C_4+C_8^2` | `sq1?` | `<=UB` |
| 29† | `P_c_a_21` | C2v | 0 | 1 | 3 | 1 | `0` | `C_2^5` | `B2=0` | `EXACT*` |
| 30† | `P_n_c_2` | C2v | 0 | 1 | 2 | 2 | `C2^2` | `C_2^2+C_4+C_8` | `sq1?` | `EXACT*` |
| 31 | `P_m_n_21` | C2v | 0 | 0 | 1 | 1 | `<=C2` | `<=C_2+C_4` | `sq1?` | `<=UB` |
| 32† | `P_b_a_2` | C2v | 0 | 1 | 2 | 2 | `C2^2` | `C_2^2+C_4+C_8` | `sq1?` | `EXACT*` |
| 33† | `P_n_a_21` | C2v | 0 | 1 | 2 | 1 | `0` | `C_2^4` | `B2=0` | `EXACT*` |
| 34† | `P_n_n_2` | C2v | 0 | 1 | 2 | 2 | `C2^2` | `C_2^2+C_4+C_8` | `sq1?` | `EXACT*` |
| 35 | `C_m_m_2` | C2v | 0 | 0 | 1 | 1 | `<=C2^5` | `<=C_2^4+C_8` | `sq1?` | `<=UB` |
| 36 | `C_m_c_21` | C2v | 0 | 0 | 1 | 1 | `0` | `C_2^2` | `B2=0` | `EXACT` |
| 37† | `C_c_c_2` | C2v | 0 | 1 | 2 | 2 | `C2` | `C_2^3+C_8` | `sq1?` | `EXACT*` |
| 38 | `A_m_m_2` | C2v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `b4=0` | `EXACT` |
| 39 | `A_b_m_2` | C2v | 0 | 0 | 2 | 1 | `0` | `C_2^3` | `B2=0` | `EXACT` |
| 40 | `A_m_a_2` | C2v | 0 | 0 | 1 | 2 | `<=C2^2` | `<=C_4+C_8` | `sq1?` | `<=UB` |
| 41† | `A_b_a_2` | C2v | 0 | 1 | 2 | 1 | `C2` | `C_2^3+C_4` | `sq1?` | `EXACT*` |
| 42 | `F_m_m_2` | C2v | 0 | 0 | 1 | 0 | `C2^2` | `C_2^3` | `b4=0` | `EXT?` |
| 43† | `F_d_d_2` | C2v | 0 | 1 | 1 | 1 | `C2` | `C_2^2+C_4` | `sq1?` | `EXACT*` |
| 44 | `I_m_m_2` | C2v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `b4=0` | `EXACT` |
| 45† | `I_b_a_2` | C2v | 0 | 1 | 2 | 1 | `0` | `C_2^4` | `B2=0` | `EXACT*` |
| 46 | `I_m_a_2` | C2v | 0 | 0 | 1 | 2 | `<=C2` | `<=C_2+C_8` | `sq1?` | `<=UB` |
| 47 | `P_m_m_m` | D2h | 0 | 0 | 0 | 0 | `C2^24` | `C_2^24` | `k1=0` | `EXACT` |
| 48 | `P_n_n_n:1` | D2h | 0 | 0 | 0 | 0 | `<=C2^8` | `<=C_2^8` | `sq1?` | `<=UB` |
| 49 | `P_c_c_m` | D2h | 0 | 0 | 0 | 1 | `<=C2^9` | `<=C_2^8+C_4` | `sq1?` | `<=UB` |
| 50 | `P_b_a_n:1` | D2h | 0 | 0 | 0 | 0 | `<=C2^8` | `<=C_2^8` | `sq1?` | `<=UB` |
| 51 | `P_m_m_a` | D2h | 0 | 0 | 0 | 2 | `C2^6` | `C_2^4+C_4^2` | `k1=0` | `EXACT` |
| 52 | `P_n_n_a` | D2h | 0 | 0 | 1 | 3 | `<=C2^2` | `<=C_2+C_4+C_8` | `sq1?` | `<=UB` |
| 53 | `P_m_n_a` | D2h | 0 | 0 | 1 | 3 | `<=C2^4` | `<=C_2+C_4^2+C_8` | `sq1?` | `<=UB` |
| 54 | `P_c_c_a` | D2h | 0 | 0 | 2 | 2 | `<=C2` | `<=C_2^2+C_8` | `sq1?` | `<=UB` |
| 55 | `P_b_a_m` | D2h | 0 | 0 | 0 | 3 | `C2^3` | `C_2^2+C_4^2` | `b4/2` | `EXACT` |
| 56 | `P_c_c_n` | D2h | 0 | 0 | 1 | 2 | `0` | `C_2^3` | `B2=0` | `EXACT` |
| 57 | `P_b_c_m` | D2h | 0 | 0 | 1 | 2 | `<=C2` | `<=C_2+C_8` | `sq1?` | `<=UB` |
| 58 | `P_n_n_m` | D2h | 0 | 0 | 0 | 3 | `C2^3` | `C_2^2+C_4^2` | `b4=0` | `EXACT` |
| 59 | `P_m_m_n:1` | D2h | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `k1=0` | `EXACT` |
| 60 | `P_b_c_n` | D2h | 0 | 0 | 1 | 2 | `<=C2` | `<=C_2^2+C_4` | `sq1?` | `<=UB` |
| 61 | `P_b_c_a` | D2h | 0 | 0 | 2 | 1 | `<=C2` | `<=C_2^4` | `sq1?` | `<=UB` |
| 62 | `P_n_m_a` | D2h | 0 | 0 | 0 | 2 | `0` | `C_2^2` | `B2=0` | `EXACT` |
| 63 | `C_m_c_m` | D2h | 0 | 0 | 0 | 1 | `C2^3` | `C_2^2+C_4` | `k1=0` | `EXACT` |
| 64 | `C_m_c_a` | D2h | 0 | 0 | 1 | 1 | `C2^2` | `C_2^2+C_4` | `k1=0` | `EXT?` |
| 65 | `C_m_m_m` | D2h | 0 | 0 | 0 | 1 | `C2^13` | `C_2^12+C_4` | `k1=0` | `EXACT` |
| 66 | `C_c_c_m` | D2h | 0 | 0 | 0 | 2 | `<=C2^6` | `<=C_2^4+C_4^2` | `sq1?` | `<=UB` |
| 67 | `C_m_m_a` | D2h | 0 | 0 | 0 | 1 | `C2^6` | `C_2^7` | `k1=0` | `EXACT` |
| 68 | `C_c_c_a:1` | D2h | 0 | 0 | 1 | 0 | `<=C2^4` | `<=C_2^5` | `sq1?` | `<=UB` |
| 69 | `F_m_m_m` | D2h | 0 | 0 | 0 | 1 | `C2^8` | `C_2^9` | `k1=0` | `EXACT` |
| 70 | `F_d_d_d:1` | D2h | 0 | 0 | 0 | 1 | `<=C2^4` | `<=C_2^5` | `sq1?` | `<=UB` |
| 71 | `I_m_m_m` | D2h | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | `k1=0` | `EXACT` |
| 72 | `I_b_a_m` | D2h | 0 | 0 | 0 | 1 | `C2^4` | `C2^5|C2^3+C4 (|32|)` | `nat/2` | `EXT?` |
| 73 | `I_b_c_a` | D2h | 0 | 0 | 2 | 1 | `0` | `C_2^3` | `B2=0` | `EXACT` |
| 74 | `I_m_m_a` | D2h | 0 | 0 | 0 | 2 | `C2^4` | `C_2^2+C_4^2` | `k1=0` | `EXACT` |
| 75† | `P_4` | C4 | 1 | 0 | 2 | 3 | `C2+C4^2` | `Z+C_2+C_8^3` | `w1=0` | `EXACT` |
| 76† | `P_41` | C4 | 1 | 0 | 2 | 1 | `0` | `Z+C_2^3` | `w1=0` | `EXACT` |
| 77† | `P_42` | C4 | 1 | 0 | 2 | 3 | `C2^3` | `Z+C_4+C_8^2` | `w1=0` | `EXACT` |
| 78† | `P_43` | C4 | 1 | 0 | 2 | 1 | `0` | `Z+C_2^3` | `w1=0` | `EXACT` |
| 79† | `I_4` | C4 | 1 | 0 | 1 | 2 | `C2+C4` | `Z+C_8^2` | `w1=0` | `EXACT` |
| 80† | `I_41` | C4 | 1 | 0 | 1 | 1 | `C2` | `Z+C_2+C_4` | `w1=0` | `EXACT` |
| 81 | `P_-4` | S4 | 1 | 1 | 2 | 5 | `<=C2+C4^2` | `<=Z+C_2^4+C_8^3` | `sq1?` | `<=UB` |
| 82 | `I_-4` | S4 | 1 | 1 | 1 | 4 | `C4^2` | `Z+C_2^4+C_8^2` | `b4=0` | `EXACT*` |
| 83 | `P_4/m` | C4h | 1 | 0 | 0 | 5 | `C2^4+C4^2` | `Z+C_2^3+C_4^2+C_8^2` | `b4/2` | `EXACT` |
| 84 | `P_42/m` | C4h | 1 | 0 | 0 | 5 | `C2^4` | `Z+C_2+C_4^4` | `b4=0` | `EXACT` |
| 85 | `P_4/n:1` | C4h | 1 | 0 | 1 | 3 | `C4^2` | `Z+C_2^2+C_8^2` | `b4=0` | `EXACT` |
| 86 | `P_42/n:1` | C4h | 1 | 0 | 1 | 3 | `C2+C4` | `Z+C_2+C_8^2` | `b4=0` | `EXACT` |
| 87 | `I_4/m` | C4h | 1 | 0 | 0 | 4 | `C2^2+C4` | `Z+C_2^3+C_4+C_8` | `b4/2` | `EXACT` |
| 88 | `I_41/a:1` | C4h | 1 | 0 | 0 | 3 | `C4` | `Z+C_2^2+C_8` | `b4=0` | `EXACT` |
| 89† | `P_4_2_2` | D4 | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | `w1=0` | `EXACT` |
| 90† | `P_4_21_2` | D4 | 0 | 0 | 1 | 1 | `C2^4+C4` | `C_2^5+C_8` | `w1=0` | `EXACT*` |
| 91† | `P_41_2_2` | D4 | 0 | 0 | 2 | 3 | `C2^3` | `C_4+C_8^2` | `w1=0` | `EXACT` |
| 92† | `P_41_21_2` | D4 | 0 | 0 | 1 | 1 | `C2` | `C_2+C_4` | `w1=0` | `EXACT` |
| 93† | `P_42_2_2` | D4 | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | `w1=0` | `EXACT` |
| 94† | `P_42_21_2` | D4 | 0 | 0 | 1 | 1 | `C2^5` | `C_2^4+C_8` | `w1=0` | `EXACT` |
| 95† | `P_43_2_2` | D4 | 0 | 0 | 2 | 3 | `C2^3` | `C_4+C_8^2` | `w1=0` | `EXACT` |
| 96† | `P_43_21_2` | D4 | 0 | 0 | 1 | 1 | `C2` | `C_2+C_4` | `w1=0` | `EXACT` |
| 97† | `I_4_2_2` | D4 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | `w1=0` | `EXACT` |
| 98† | `I_41_2_2` | D4 | 0 | 0 | 1 | 1 | `C2^5` | `C_2^4+C_8` | `w1=0` | `EXACT` |
| 99 | `P_4_m_m` | C4v | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | `b4=0` | `EXACT` |
| 100 | `P_4_b_m` | C4v | 0 | 0 | 1 | 1 | `C2^2+C4` | `C_2^3+C_8` | `b4=0` | `EXT?` |
| 101 | `P_42_c_m` | C4v | 0 | 0 | 1 | 0 | `C2^2` | `C_2^3` | `b4=0` | `EXT?` |
| 102 | `P_42_n_m` | C4v | 0 | 0 | 1 | 1 | `<=C2^3` | `<=C_2^2+C_8` | `sq1?` | `<=UB` |
| 103† | `P_4_c_c` | C4v | 0 | 1 | 2 | 2 | `0` | `C_2^5` | `B2=0` | `EXACT*` |
| 104† | `P_4_n_c` | C4v | 0 | 1 | 1 | 2 | `C4` | `C_2+C_4+C_8` | `b4=0` | `EXACT*` |
| 105 | `P_42_m_c` | C4v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `b4=0` | `EXACT` |
| 106† | `P_42_b_c` | C4v | 0 | 1 | 1 | 2 | `C2` | `C_2^2+C_8` | `b4=0` | `EXACT*` |
| 107 | `I_4_m_m` | C4v | 0 | 0 | 0 | 0 | `C2^3` | `C_2^3` | `b4=0` | `EXACT` |
| 108 | `I_4_c_m` | C4v | 0 | 0 | 1 | 1 | `<=C2` | `<=C_2^3` | `sq1?` | `<=UB` |
| 109 | `I_41_m_d` | C4v | 0 | 0 | 0 | 0 | `C2^2` | `C_2^2` | `b4=0` | `EXACT` |
| 110† | `I_41_c_d` | C4v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | `B2=0` | `EXACT*` |
| 111 | `P_-4_2_m` | D2d | 0 | 0 | 0 | 0 | `<=C2^10` | `<=C_2^10` | `sq1?` | `<=UB` |
| 112 | `P_-4_2_c` | D2d | 0 | 1 | 0 | 2 | `<=C2^8` | `<=C_2^11` | `sq1?` | `<=UB` |
| 113 | `P_-4_21_m` | D2d | 0 | 0 | 1 | 2 | `<=C2^2+C4` | `<=C_2^4+C_8` | `sq1?` | `<=UB` |
| 114 | `P_-4_21_c` | D2d | 0 | 1 | 1 | 3 | `C4` | `C_2^2+C_4+C_8` | `b4=0` | `EXT?` |
| 115 | `P_-4_m_2` | D2d | 0 | 0 | 0 | 0 | `<=C2^8` | `<=C_2^8` | `sq1?` | `<=UB` |
| 116 | `P_-4_c_2` | D2d | 0 | 1 | 1 | 2 | `<=C2^4` | `<=C_2^8` | `sq1?` | `<=UB` |
| 117 | `P_-4_b_2` | D2d | 0 | 1 | 1 | 2 | `<=C2^4+C4` | `<=C_2^7+C_8` | `sq1?` | `<=UB` |
| 118 | `P_-4_n_2` | D2d | 0 | 1 | 1 | 2 | `<=C2^4+C4` | `<=C_2^7+C_8` | `sq1?` | `<=UB` |
| 119 | `I_-4_m_2` | D2d | 0 | 0 | 0 | 0 | `<=C2^6` | `<=C_2^6` | `sq1?` | `<=UB` |
| 120 | `I_-4_c_2` | D2d | 0 | 1 | 1 | 2 | `<=C2^4` | `<=C_2^8` | `sq1?` | `<=UB` |
| 121 | `I_-4_2_m` | D2d | 0 | 0 | 0 | 1 | `<=C2^5` | `<=C_2^6` | `sq1?` | `<=UB` |
| 122 | `I_-4_2_d` | D2d | 0 | 1 | 1 | 3 | `<=C2+C4` | `<=C_2^2+C_8^2` | `sq1?` | `<=UB` |
| 123 | `P_4/m_m_m` | D4h | 0 | 0 | 0 | 0 | `C2^18` | `C_2^18` | `k1=0` | `EXACT` |
| 124 | `P_4/m_c_c` | D4h | 0 | 0 | 0 | 2 | `<=C2^7` | `<=C2^5+C4^2 (256|512)` | `nat/2` | `<=UB` |
| 125 | `P_4/n_b_m:1` | D4h | 0 | 0 | 0 | 0 | `<=C2^7` | `<=C_2^7` | `sq1?` | `<=UB` |
| 126 | `P_4/n_n_c:1` | D4h | 0 | 0 | 0 | 1 | `<=C2^6` | `<=C_2^7` | `sq1?` | `<=UB` |
| 127 | `P_4/m_b_m` | D4h | 0 | 0 | 0 | 2 | `C2^7+C4` | `C_2^8+C_8` | `b4/2` | `EXACT` |
| 128 | `P_4/m_n_c` | D4h | 0 | 0 | 0 | 3 | `<=C2^3+C4` | `<=C_2^5+C_8` | `b4/2+sq1?` | `<=UB` |
| 129 | `P_4/n_m_m:1` | D4h | 0 | 0 | 0 | 0 | `C2^5` | `C_2^5` | `k1=0` | `EXACT` |
| 130 | `P_4/n_c_c:1` | D4h | 0 | 0 | 1 | 2 | `<=C2^2` | `<=C_2^5` | `sq1?` | `<=UB` |
| 131 | `P_42/m_m_c` | D4h | 0 | 0 | 0 | 0 | `<=C2^14` | `<=C_2^14` | `sq1?` | `<=UB` |
| 132 | `P_42/m_c_m` | D4h | 0 | 0 | 0 | 0 | `<=C2^10` | `<=C_2^10` | `sq1?` | `<=UB` |
| 133 | `P_42/n_b_c:1` | D4h | 0 | 0 | 0 | 1 | `<=C2^6` | `<=C_2^7` | `sq1?` | `<=UB` |
| 134 | `P_42/n_n_m:1` | D4h | 0 | 0 | 0 | 0 | `<=C2^7` | `<=C_2^7` | `sq1?` | `<=UB` |
| 135 | `P_42/m_b_c` | D4h | 0 | 0 | 0 | 3 | `<=C2^3` | `<=C_2^4+C_4` | `b4/2+sq1?` | `<=UB` |
| 136 | `P_42/m_n_m` | D4h | 0 | 0 | 0 | 2 | `C2^7` | `C_2^7+C_4` | `b4=0` | `EXACT` |
| 137 | `P_42/n_m_c:1` | D4h | 0 | 0 | 0 | 0 | `<=C2^4` | `<=C_2^4` | `sq1?` | `<=UB` |
| 138 | `P_42/n_c_m:1` | D4h | 0 | 0 | 0 | 2 | `C2^3` | `C_2^5` | `b4=0` | `EXACT` |
| 139 | `I_4/m_m_m` | D4h | 0 | 0 | 0 | 0 | `C2^10` | `C_2^10` | `k1=0` | `EXACT` |
| 140 | `I_4/m_c_m` | D4h | 0 | 0 | 0 | 1 | `C2^6` | `C2^7|C2^5+C4 (|128|)` | `nat/2` | `EXT?` |
| 141 | `I_41/a_m_d:1` | D4h | 0 | 0 | 0 | 1 | `<=C2^4` | `<=C_2^3+C_4` | `sq1?` | `<=UB` |
| 142 | `I_41/a_c_d:1` | D4h | 0 | 0 | 1 | 1 | `<=C2^2` | `<=C_2^4` | `sq1?` | `<=UB` |
| 143† | `P_3` | C3 | 1 | 0 | 1 | 1 | `C3^3` | `Z+C_2^2+C_3^3` | `w1=0` | `EXACT` |
| 144† | `P_31` | C3 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | `w1=0` | `EXACT` |
| 145† | `P_32` | C3 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | `w1=0` | `EXACT` |
| 146† | `R_3:h` | C3 | 1 | 0 | 1 | 1 | `C3` | `Z+C_2^2+C_3` | `w1=0` | `EXACT` |
| 147 | `P_-3` | S6 | 1 | 0 | 0 | 2 | `C2+C3^2` | `Z+C_2^3+C_3^2` | `k1=0` | `EXACT` |
| 148 | `R_-3:h` | S6 | 1 | 0 | 0 | 2 | `C2+C3` | `Z+C_2^3+C_3` | `k1=0` | `EXACT` |
| 149† | `P_3_1_2` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 150† | `P_3_2_1` | D3 | 0 | 0 | 1 | 2 | `C2^2+C3` | `C_3+C_4+C_8` | `w1=0` | `EXACT` |
| 151† | `P_31_1_2` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 152† | `P_31_2_1` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 153† | `P_32_1_2` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 154† | `P_32_2_1` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 155† | `R_3_2:h` | D3 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 156 | `P_3_m_1` | C3v | 0 | 0 | 0 | 1 | `C2` | `C_4` | `b4=0` | `EXACT` |
| 157 | `P_3_1_m` | C3v | 0 | 0 | 0 | 1 | `C2+C3` | `C_3+C_4` | `b4=0` | `EXACT` |
| 158† | `P_3_c_1` | C3v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | `B2=0` | `EXACT*` |
| 159† | `P_3_1_c` | C3v | 0 | 1 | 1 | 1 | `C3` | `C_2^3+C_3` | `B2=0` | `EXACT*` |
| 160 | `R_3_m:h` | C3v | 0 | 0 | 0 | 1 | `C2` | `C_4` | `b4=0` | `EXACT` |
| 161† | `R_3_c:h` | C3v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | `B2=0` | `EXACT*` |
| 162 | `P_-3_1_m` | D3d | 0 | 0 | 0 | 2 | `C2^3` | `C_2+C_4^2` | `k1=0` | `EXACT` |
| 163 | `P_-3_1_c` | D3d | 0 | 0 | 0 | 2 | `<=C2` | `<=C_2+C_4` | `sq1?` | `<=UB` |
| 164 | `P_-3_m_1` | D3d | 0 | 0 | 0 | 2 | `C2^3` | `C_2+C_4^2` | `k1=0` | `EXACT` |
| 165 | `P_-3_c_1` | D3d | 0 | 0 | 0 | 2 | `<=C2` | `<=C_2+C_4` | `sq1?` | `<=UB` |
| 166 | `R_-3_m:h` | D3d | 0 | 0 | 0 | 2 | `C2^3` | `C_2+C_4^2` | `k1=0` | `EXACT` |
| 167 | `R_-3_c:h` | D3d | 0 | 0 | 0 | 2 | `<=C2` | `<=C_2+C_4` | `sq1?` | `<=UB` |
| 168† | `P_6` | C6 | 1 | 0 | 1 | 2 | `C2^2+C3^2` | `Z+C_3^2+C_4+C_8` | `w1=0` | `EXACT` |
| 169† | `P_61` | C6 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | `w1=0` | `EXACT` |
| 170† | `P_65` | C6 | 1 | 0 | 1 | 1 | `0` | `Z+C_2^2` | `w1=0` | `EXACT` |
| 171† | `P_62` | C6 | 1 | 0 | 1 | 2 | `C2^2` | `Z+C_4+C_8` | `w1=0` | `EXACT` |
| 172† | `P_64` | C6 | 1 | 0 | 1 | 2 | `C2^2` | `Z+C_4+C_8` | `w1=0` | `EXACT` |
| 173† | `P_63` | C6 | 1 | 0 | 1 | 1 | `C3^2` | `Z+C_2^2+C_3^2` | `w1=0` | `EXACT` |
| 174 | `P_-6` | C3h | 1 | 0 | 1 | 2 | `C2^2+C3^3` | `Z+C_3^3+C_4+C_8` | `k1=0` | `EXACT` |
| 175 | `P_6/m` | C6h | 1 | 0 | 0 | 3 | `C2^4+C3^2` | `Z+C_2+C_3^2+C_4^3` | `k1=0` | `EXACT` |
| 176 | `P_63/m` | C6h | 1 | 0 | 0 | 2 | `C2+C3^2` | `Z+C_2+C_3^2+C_4` | `k1=0` | `EXACT` |
| 177† | `P_6_2_2` | D6 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | `w1=0` | `EXACT` |
| 178† | `P_61_2_2` | D6 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 179† | `P_65_2_2` | D6 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 180† | `P_62_2_2` | D6 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | `w1=0` | `EXACT` |
| 181† | `P_64_2_2` | D6 | 0 | 0 | 0 | 0 | `C2^8` | `C_2^8` | `w1=0` | `EXACT` |
| 182† | `P_63_2_2` | D6 | 0 | 0 | 1 | 2 | `C2^2` | `C_4+C_8` | `w1=0` | `EXACT` |
| 183 | `P_6_m_m` | C6v | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `b4=0` | `EXACT` |
| 184† | `P_6_c_c` | C6v | 0 | 1 | 1 | 1 | `0` | `C_2^3` | `B2=0` | `EXACT*` |
| 185 | `P_63_c_m` | C6v | 0 | 0 | 0 | 1 | `0` | `C_2` | `B2=0` | `EXACT` |
| 186 | `P_63_m_c` | C6v | 0 | 0 | 0 | 1 | `0` | `C_2` | `B2=0` | `EXACT` |
| 187 | `P_-6_m_2` | D3h | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `k1=0` | `EXACT` |
| 188 | `P_-6_c_2` | D3h | 0 | 0 | 1 | 2 | `<=C2^2` | `<=C_4+C_8` | `sq1?` | `<=UB` |
| 189 | `P_-6_2_m` | D3h | 0 | 0 | 0 | 0 | `C2^4+C3` | `C_2^4+C_3` | `k1=0` | `EXACT` |
| 190 | `P_-6_2_c` | D3h | 0 | 0 | 1 | 2 | `<=C2^2+C3` | `<=C_3+C_4+C_8` | `sq1?` | `<=UB` |
| 191 | `P_6/m_m_m` | D6h | 0 | 0 | 0 | 0 | `C2^12` | `C_2^12` | `k1=0` | `EXACT` |
| 192 | `P_6/m_c_c` | D6h | 0 | 0 | 0 | 1 | `<=C2^5` | `<=C_2^4+C_4` | `sq1?` | `<=UB` |
| 193 | `P_63/m_c_m` | D6h | 0 | 0 | 0 | 1 | `C2^3` | `C_2^2+C_4` | `k1=0` | `EXACT` |
| 194 | `P_63/m_m_c` | D6h | 0 | 0 | 0 | 1 | `C2^3` | `C_2^2+C_4` | `k1=0` | `EXACT` |
| 195† | `P_2_3` | T | 0 | 0 | 0 | 0 | `C2^4+C3` | `C_2^4+C_3` | `w1=0` | `EXACT` |
| 196† | `F_2_3` | T | 0 | 0 | 1 | 0 | `C3` | `C_2+C_3` | `w1=0` | `EXACT` |
| 197† | `I_2_3` | T | 0 | 0 | 0 | 0 | `C2^2+C3` | `C_2^2+C_3` | `w1=0` | `EXACT` |
| 198† | `P_21_3` | T | 0 | 0 | 0 | 1 | `C3` | `C_2+C_3` | `w1=0` | `EXACT` |
| 199† | `I_21_3` | T | 0 | 0 | 0 | 1 | `C2+C3` | `C_3+C_4` | `w1=0` | `EXACT` |
| 200 | `P_m_-3` | Th | 0 | 0 | 0 | 0 | `C2^8+C3` | `C_2^8+C_3` | `k1=0` | `EXACT` |
| 201 | `P_n_-3:1` | Th | 0 | 0 | 0 | 0 | `C2^2+C3` | `C_2^2+C_3` | `k1=0` | `EXACT` |
| 202 | `F_m_-3` | Th | 0 | 0 | 0 | 1 | `C2^2+C3` | `C_2^3+C_3` | `k1=0` | `EXACT` |
| 203 | `F_d_-3:1` | Th | 0 | 0 | 0 | 1 | `C3` | `C_2+C_3` | `B2=0` | `EXACT` |
| 204 | `I_m_-3` | Th | 0 | 0 | 0 | 0 | `C2^4+C3` | `C_2^4+C_3` | `k1=0` | `EXACT` |
| 205 | `P_a_-3` | Th | 0 | 0 | 0 | 1 | `C2+C3` | `C_2^2+C_3` | `k1=0` | `EXACT` |
| 206 | `I_a_-3` | Th | 0 | 0 | 0 | 1 | `C3` | `C_2+C_3` | `B2=0` | `EXACT` |
| 207† | `P_4_3_2` | O | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | `w1=0` | `EXACT` |
| 208† | `P_42_3_2` | O | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | `w1=0` | `EXACT` |
| 209† | `F_4_3_2` | O | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `w1=0` | `EXACT` |
| 210† | `F_41_3_2` | O | 0 | 0 | 1 | 1 | `C2` | `C_8` | `w1=0` | `EXACT` |
| 211† | `I_4_3_2` | O | 0 | 0 | 0 | 0 | `C2^5` | `C_2^5` | `w1=0` | `EXACT` |
| 212† | `P_43_3_2` | O | 0 | 0 | 0 | 1 | `C2` | `C_4` | `w1=0` | `EXACT` |
| 213† | `P_41_3_2` | O | 0 | 0 | 0 | 1 | `C2` | `C_4` | `w1=0` | `EXACT` |
| 214† | `I_41_3_2` | O | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `w1=0` | `EXACT` |
| 215 | `P_-4_3_m` | Td | 0 | 0 | 0 | 0 | `<=C2^4` | `<=C_2^4` | `sq1?` | `<=UB` |
| 216 | `F_-4_3_m` | Td | 0 | 0 | 0 | 0 | `C2^2` | `C_2^2` | `k1=0` | `EXACT` |
| 217 | `I_-4_3_m` | Td | 0 | 0 | 0 | 1 | `C2^2` | `C_2^3` | `b4=0` | `EXACT` |
| 218 | `P_-4_3_n` | Td | 0 | 1 | 0 | 2 | `C2^2` | `C_2^5` | `b4=0` | `EXT?` |
| 219 | `F_-4_3_c` | Td | 0 | 1 | 1 | 2 | `0` | `C_2^4` | `B2=0` | `EXT?` |
| 220 | `I_-4_3_d` | Td | 0 | 1 | 0 | 2 | `C4` | `C_2^2+C_8` | `b4=0` | `EXT?` |
| 221 | `P_m_-3_m` | Oh | 0 | 0 | 0 | 0 | `C2^10` | `C_2^10` | `k1=0` | `EXACT` |
| 222 | `P_n_-3_n:1` | Oh | 0 | 0 | 0 | 1 | `<=C2^3` | `<=C_2^4` | `sq1?` | `<=UB` |
| 223 | `P_m_-3_n` | Oh | 0 | 0 | 0 | 0 | `<=C2^6` | `<=C_2^6` | `sq1?` | `<=UB` |
| 224 | `P_n_-3_m:1` | Oh | 0 | 0 | 0 | 0 | `C2^4` | `C_2^4` | `k1=0` | `EXACT` |
| 225 | `F_m_-3_m` | Oh | 0 | 0 | 0 | 0 | `C2^7` | `C_2^7` | `k1=0` | `EXACT` |
| 226 | `F_m_-3_c` | Oh | 0 | 0 | 0 | 1 | `C2^3` | `C2^4|C2^2+C4 (|16|)` | `nat/2` | `EXT?` |
| 227 | `F_d_-3_m:1` | Oh | 0 | 0 | 0 | 1 | `C2^2` | `C_2+C_4` | `k1=0` | `EXACT` |
| 228 | `F_d_-3_c:1` | Oh | 0 | 0 | 1 | 1 | `0` | `C_2^2` | `B2=0` | `EXACT` |
| 229 | `I_m_-3_m` | Oh | 0 | 0 | 0 | 0 | `C2^6` | `C_2^6` | `k1=0` | `EXACT` |
| 230 | `I_a_-3_d` | Oh | 0 | 0 | 0 | 1 | `<=C2^2` | `<=C_2^3` | `sq1?` | `<=UB` |

Legend: `†` = in `PCR-3879` (86/86 exact match); `EXACT` = locally exact (`K=0` or `Q_B=0`, `c_2=0`, $d_4$ resolved); `EXACT*` = exact via `PCR-3879` proper/glide splitting or $S_4$ No. 82; `EXT?` = `EXACT_UP_TO_HIDDEN_EXT` (**order fixed**, hidden $KC \to B$, $D_{2d}/T_d$ $2\beta U$, or $F_{CF}$ $C_2/C_4$ extension open; e.g., `C2^5|C2^3+C4 (|32|)` means exact order `32`, either `C_2^5` or `C_2^3+C_4`); `<=UB` = `UPPER_BOUND_D4_OPEN` (**upper bound**: uncomputed $\mathrm{Sq}^1(a)\neq 0$ branch of $d_4$; see `ord_fb_lower_bound` and `ord_total_lower_bound` in `data/sg230_results.json` and `data/results_summary.tsv`). On No. 124, `<=C2^5+C4^2 (256|512)` means $|F_B| \in \{64, 128\}$ and $|G| \in \{256, 512\}$ (if a $2g_{CF}$ class is killed, `C_2^7+C_4` has the same order `512`).
