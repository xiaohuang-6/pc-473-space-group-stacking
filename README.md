# PC-473: Stacking Groups of Interacting 3D Crystalline Superconductors

Exact first-principles computation of the twisted spin-bordism stacking group
$[B\Gamma^L, \Sigma E]$ (where $E = \Sigma^5 F(M\mathrm{Spin}, I_{\mathbb Z})$ and $L$ is the determinant orientation line)
for three-dimensional crystallographic space groups $\Gamma$, together with a dynamic primary-source audit of
`arXiv:2512.25069v1` Tables I–II, `arXiv:2310.19058v2` Table I, and `arXiv:2204.13558v2` Table I.

- **Problem:** [Physics Commons PC-473](https://openrsi.foundation/openrsi-physics/commons/p/PC-000473/)
- **Prior accepted submission credited:** [Issue #3879 (`PCR-3879`, Yu & Qian 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/3879) (Grade B, 86/230 space groups: 65 orientation-preserving + 20 glide + $P\bar{1}$ No. 2; 144/230 left unevaluated).
- **Status:** Partial result (exact within the twisted spin-bordism classification model). All **230/230** space groups are partitioned strictly into four disjoint statuses: **`139` `PROVED_EXACT`**, **`23` `PROVED_EXACT_VIA_SPLITTING`**, **`12` `EXACT_UP_TO_HIDDEN_EXT`** (exact order fixed, abelian extension open), and **`56` `UPPER_BOUND_D4_OPEN`** (explicit `<=` upper bounds in `proof.md`, `data/sg230_results.json`, and `data/results_summary.tsv` where the $\mathrm{Sq}^1(a) \neq 0$ branch of AHSS $d_4$ is uncomputed).

## Key Method

1. **Exact Hall-symbol decoding (`scripts/sg_hall_230.py`):** Self-contained ITVB 2001 Table A1.4.2.7 decoder mapping all 230 standard space groups into exact primitive-cell Seitz matrices $(A \in GL_3(\mathbb{Z}), t \in \mathbb{Q}^3)$ with verified closure, point-group orders, and integral 2-cocycles $c(g,h) \in \mathbb{Z}^3$.
2. **Wall (1961) twisted-tensor resolutions (`scripts/wall_engine.py`, `scripts/wall_trig_hex.py`, `scripts/wall_cubic.py`):** Exact free $\mathbb{Z}[\Gamma]$-resolutions of $1 \to \mathbb{Z}^3 \to \Gamma \to Q \to 1$ for all 32 crystallographic point groups (checked by $\partial^2 = 0$ over $\mathbb{Z}[\Gamma]$ and exactness over $\mathbb{F}_2$).
3. **Steenrod operations, Postnikov 4-stage stacking & reproducible AHSS $d_4$ (`scripts/cohom_a1_engine.py`, `scripts/solve_all_142.py`, `scripts/solve_cubic_sylow2.py`, `scripts/fast_oh_solver.py`, `scripts/fast_oh_cf.py`, `scripts/solve_230_idx2.py`, `scripts/solve_228_d4h_idx2.py`, `scripts/compute_d4_audit.py`, `scripts/verify_c4h_and_d4.py`):** Computes exact $H^k(B\Gamma; \mathbb{Z}_{w_1})$ ($k \le 6$), $H^k(B\Gamma; \mathbb{F}_2)$ ($k \le 5$), $\mathrm{Sq}^1$, cup products, $\mathrm{Sq}^2$, exact $F_B$, $F_{CF}$, $s_1 : E_\infty^{KC} \to E_\infty^{CF}$, and the AHSS differential $d_4(a) = \beta_{\mathrm{tw}}(\beta_4(\tilde a) w_1^2)$ (mod 2: $\beta_4(\tilde a) w_1^3$) on $\ker(\mathrm{Sq}^1) \cap \ker(d_2 : H^1 \to H^3)$ across all 165/165 orientation-reversing space groups—including all four subgroup restriction (naturality) proofs (`72 -> Pbam(55)`, `124 -> C4h(83)`, `140 -> C4h(87)`, `226 -> C4h(87)`). Regenerate `data/d4_audit.json` from scratch via `python3 -B scripts/compute_d4_audit.py --all --out data/d4_audit.json` (or sharded `--nos` + `--naturality` + `--merge`). Also verifies the $C_{4h}$ point-group test ($C_4 \to C_2$ via Gysin sequence of $S^1 \to BC_4 \to \mathbb{C}P^\infty$ and $\mathbb{Z}_8$ chain complex) and integral lift-independence on $\mathbb{RP}^\infty \times \mathbb{RP}^\infty$.
4. **SymPy + 80-dps Arb proofs (`scripts/symbolic_and_arb_proofs.py`):** Symbolic Koszul SDR, $D_{2m}$ ($m=3,4,6$) chain identities, Poincaré series, and 80-dps `python-flint` Arb convergence and table-ratio certification.
5. **Independent zero-warning ISO C++17 cross-check (`cpp/verify_pc473.cpp`):** Re-implements $\mathcal{A}(1)$ axioms, minimal free resolutions, `Ext_{A(1)}` checks on $S^0, P\bar{1}, Pm, BC_2, S_4$, all 230 point-group closures and chiral ranks $z$, and order-consistency checks on the exported 230-group table.
6. **Dynamic literature audit (`scripts/audit_literature.py`):** Zero hardcoded booleans; dynamically checks all 230 rows of `arXiv:2512.25069v1` Tables I–II, 17 wallpaper groups of `arXiv:2310.19058v2` Table I, 32 point groups of `arXiv:2204.13558v2` Table I, and 165/165 orientation-reversing $d_4$ entries (`AUD-09`).

## Verification

```bash
./verify.sh
```

- Refuses `python3 -O` and `PYTHONOPTIMIZE=1` with exit code `2`.
- Checks `manifest.json` SHA-256 integrity, 230-group decoder, SymPy + 80-dps Arb proofs, dynamic literature audit, `-std=c++17 -O2 -Wall -Wextra -Werror` C++17 cross-check, 34 adversarial tamper tests (`tests/tamper_suite.py`), `PYC_COUNT=0`, `LEAK_HITS=0`, and zero redistributed PDFs/`.tex`.

## Files

- `proof.md` — self-contained proof, full evaluated space-group summary, discrepancies, and honest scope
- `log.md` — chronological derivation and bug-catch record
- `verify.sh` — end-to-end verification script
- `manifest.json` — SHA-256 integrity manifest
- `scripts/` — Python solver, SymPy/Arb proof, literature audit, manifest, and hygiene scripts
- `cpp/verify_pc473.cpp` — independent ISO C++17 cross-check
- `tests/tamper_suite.py` — 34 adversarial tamper tests
- `data/` — structured results, audit report, and compact published reference tables
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log
