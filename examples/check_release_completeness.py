#!/usr/bin/env python3
"""Check that a SushanAIDD source snapshot contains the documented CLI surface."""
from __future__ import annotations

import argparse
from pathlib import Path

REQUIRED_PATHS = [
    "npflow_agent.py",
    "environment.yml",
    "environment-deepfrag2.yml",
    "requirements.txt",
    "DATA_AVAILABILITY.md",
    "MODEL_MANIFEST.md",
    "Network Pharmacology/config/params.yaml",
    "Network Pharmacology/modules/network_pharmacology/agent.py",
    "Network Pharmacology/modules/network_pharmacology/tests/test_audit_contracts.py",
    "Molecular Docking/modules/docking/agent.py",
    "Molecular Docking/modules/docking/tests/fixtures/smoke_vina/receptor.pdbqt",
    "Molecular Docking/modules/docking/tests/fixtures/smoke_vina/ligand.pdbqt",
    "Molecular Docking/modules/docking/tests/fixtures/smoke_vina/box.json",
    "Reverse Design/modules/reverse_design_after_docking/agent.py",
    "Reverse Design/modules/reverse_design_after_docking/scripts/select_seed_pairs.py",
    "Reverse Design/modules/reverse_design_after_docking/scripts/select_attachment_points.py",
    "Reverse Design/modules/reverse_design_after_docking/scripts/summarize_reverse_design.py",
    "Reverse Design/modules/reverse_design_after_docking/tests",
    "Reverse Design/modules/reverse_design_after_docking/tests/test_reverse_design_smoke.py",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=str(Path(__file__).resolve().parents[1]))
    args = parser.parse_args()
    root = Path(args.root).resolve()
    missing = []
    for relative in REQUIRED_PATHS:
        path = root / relative
        if path.exists():
            print(f"[OK] {relative}")
        else:
            print(f"[MISSING] {relative}")
            missing.append(relative)
    if missing:
        print(f"\nRelease completeness: FAIL ({len(missing)} missing paths)")
        raise SystemExit(1)
    print("\nRelease completeness: PASS")


if __name__ == "__main__":
    main()
