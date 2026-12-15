#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

python examples/check_release_completeness.py --root .

python -m pytest test_npflow_agent_contracts.py test_practical_runtime.py -q

(
  cd "Network Pharmacology"
  python -m pytest modules/network_pharmacology/tests -q
)

(
  cd "Molecular Docking"
  python -m pytest modules/docking/tests -q
  python modules/docking/agent.py check-deps
  python modules/docking/agent.py validate-engine \
    --fixture modules/docking/tests/fixtures/smoke_vina
)

(
  cd "Reverse Design"
  python -m pytest modules/reverse_design_after_docking/tests -q
  python modules/reverse_design_after_docking/agent.py check-env \
    --out-dir results/reverse_design_environment
)

echo "CLI and fixture smoke checks completed."
