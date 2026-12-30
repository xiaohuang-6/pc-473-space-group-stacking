#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Refuse optimized Python explicitly (must exit 2)
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is forbidden." >&2
  exit 2
fi

echo "[1/7] Verify manifest.json SHA-256..."
python3 -B scripts/check_manifest.py

echo "[2/7] Verify -O and PYTHONOPTIMIZE=1 refusal (exit 2)..."
for sc in scripts/sg_hall_230.py scripts/ext_a1_core.py scripts/audit_literature.py scripts/check_manifest.py scripts/fast_oh_solver.py scripts/verify_c4h_and_d4.py scripts/compute_d4_audit.py; do
  set +e
  python3 -O "$sc" >/dev/null 2>&1; rc1=$?
  PYTHONOPTIMIZE=1 python3 "$sc" >/dev/null 2>&1; rc2=$?
  set -e
  if [[ "$rc1" -ne 2 || "$rc2" -ne 2 ]]; then
    echo "ERROR: $sc failed to refuse -O/PYTHONOPTIMIZE with exit 2 (got $rc1, $rc2)" >&2
    exit 1
  fi
done
echo "  refusal OK (all exit 2)."

echo "[3/7] Decode & verify all 230 ITVB space groups in primitive basis..."
python3 -B scripts/sg_hall_230.py

echo "[4/7] Run A(1) algebra, SymPy exact proofs, 80-dps Arb, and C_4h/d_4 live verification..."
python3 -B scripts/ext_a1_core.py
python3 -B scripts/symbolic_and_arb_proofs.py
python3 -B scripts/verify_c4h_and_d4.py
python3 -B scripts/compute_d4_audit.py --verify-key

echo "[5/7] Run dynamic primary-source literature audit..."
python3 -B scripts/audit_literature.py

echo "[6/7] Compile & run zero-warning ISO C++17 cross-check..."
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/verify_pc473 cpp/verify_pc473.cpp
if [[ -f data/results_summary.tsv ]]; then
  ./cpp/verify_pc473 data/sg230_pg.tsv data/results_summary.tsv
else
  ./cpp/verify_pc473 data/sg230_pg.tsv
fi

echo "[7/7] Run adversarial tamper suite & hygiene check..."
python3 -B tests/tamper_suite.py
python3 -B scripts/check_md_hygiene.py

echo "VERIFY_ALL=PASS"
