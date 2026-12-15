from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules.docking.scripts.common import DockingError
from modules.docking.scripts.network_ligand_contract import (
    DOCKING_LIGAND_CONTRACT_VERSION,
    SELECTED_EXCEPTION_STATUS,
    network_ligands_to_input,
)


def _write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def test_v2_contract_only_admits_selected_rows_before_limit(tmp_path: Path) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    fields = [
        "contract_version",
        "selection_status",
        "ligand_id",
        "source_ingredient_names",
        "canonical_smiles",
        "ligand_score",
    ]
    _write_csv(
        source,
        [
            {
                "contract_version": DOCKING_LIGAND_CONTRACT_VERSION,
                "selection_status": "rejected",
                "ligand_id": "rejected",
                "source_ingredient_names": "Rejected",
                "canonical_smiles": "CC",
                "ligand_score": 0.1,
            },
            {
                "contract_version": DOCKING_LIGAND_CONTRACT_VERSION,
                "selection_status": "selected",
                "ligand_id": "selected",
                "source_ingredient_names": "Selected",
                "canonical_smiles": "CCO",
                "ligand_score": 0.9,
            },
        ],
        fields,
    )
    out_csv = tmp_path / "bridge" / "network_ligands_input.csv"
    selected_csv = tmp_path / "bridge" / "selected_ligands.csv"

    network_ligands_to_input(tmp_path / "network", out_csv, selected_csv, max_ligands=1)

    selected = _read_csv(selected_csv)
    assert [row["ligand_id"] for row in selected] == ["selected"]
    assert selected[0]["contract_version"] == DOCKING_LIGAND_CONTRACT_VERSION
    assert selected[0]["selection_status"] == "selected"
    audit = json.loads((tmp_path / "bridge" / "docking_ligand_contract.json").read_text(encoding="utf-8"))
    assert audit["input_contract_mode"] == "versioned"
    assert audit["rows_rejected_by_selection_status"] == 1


def test_v2_contract_validates_rows_after_output_limit(tmp_path: Path) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    fields = ["contract_version", "selection_status", "ligand_id", "canonical_smiles"]
    _write_csv(
        source,
        [
            {
                "contract_version": DOCKING_LIGAND_CONTRACT_VERSION,
                "selection_status": "selected",
                "ligand_id": "L1",
                "canonical_smiles": "CCO",
            },
            {
                "contract_version": "docking_ligands.v999",
                "selection_status": "selected",
                "ligand_id": "L2",
                "canonical_smiles": "CCC",
            },
        ],
        fields,
    )

    with pytest.raises(DockingError, match="Unsupported docking ligand contract_version"):
        network_ligands_to_input(
            tmp_path / "network",
            tmp_path / "bridge" / "network_ligands_input.csv",
            tmp_path / "bridge" / "selected_ligands.csv",
            max_ligands=1,
        )


def test_unversioned_contract_is_rejected_in_production_bridge(tmp_path: Path) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    _write_csv(
        source,
        [{"ligand_id": "legacy", "canonical_smiles": "CCO", "compound_target_count": 3}],
        ["ligand_id", "canonical_smiles", "compound_target_count"],
    )
    with pytest.raises(DockingError, match="Unversioned docking ligand input is not accepted"):
        network_ligands_to_input(
            tmp_path / "network",
            tmp_path / "bridge" / "network_ligands_input.csv",
            tmp_path / "bridge" / "selected_ligands.csv",
        )


def test_v2_explicit_user_exception_requires_reason_and_real_structure(tmp_path: Path) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    fields = [
        "contract_version",
        "selection_status",
        "selection_reason",
        "ligand_id",
        "canonical_smiles",
    ]
    _write_csv(
        source,
        [{
            "contract_version": DOCKING_LIGAND_CONTRACT_VERSION,
            "selection_status": SELECTED_EXCEPTION_STATUS,
            "selection_reason": "explicit_user_request_not_score_qualified",
            "ligand_id": "USER-1",
            "canonical_smiles": "CCO",
        }],
        fields,
    )
    selected_csv = tmp_path / "bridge" / "selected_ligands.csv"

    network_ligands_to_input(
        tmp_path / "network",
        tmp_path / "bridge" / "network_ligands_input.csv",
        selected_csv,
    )

    selected = _read_csv(selected_csv)
    assert selected[0]["selection_status"] == SELECTED_EXCEPTION_STATUS
    assert selected[0]["selection_reason"] == "explicit_user_request_not_score_qualified"
    audit = json.loads((tmp_path / "bridge" / "docking_ligand_contract.json").read_text(encoding="utf-8"))
    assert audit["rows_selected_by_explicit_user_exception"] == 1


@pytest.mark.parametrize(
    ("selection_reason", "smiles", "message"),
    [
        ("", "CCO", "selection_reason must explicitly identify explicit_user_request"),
        ("manual_override", "CCO", "selection_reason must explicitly identify explicit_user_request"),
        ("explicit_user_request_not_score_qualified", "", "lacks ligand_id or SMILES"),
    ],
)
def test_v2_explicit_user_exception_fails_closed_without_reason_or_structure(
    tmp_path: Path,
    selection_reason: str,
    smiles: str,
    message: str,
) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    fields = [
        "contract_version",
        "selection_status",
        "selection_reason",
        "ligand_id",
        "canonical_smiles",
    ]
    _write_csv(
        source,
        [{
            "contract_version": DOCKING_LIGAND_CONTRACT_VERSION,
            "selection_status": SELECTED_EXCEPTION_STATUS,
            "selection_reason": selection_reason,
            "ligand_id": "USER-1",
            "canonical_smiles": smiles,
        }],
        fields,
    )

    with pytest.raises(DockingError, match=message):
        network_ligands_to_input(
            tmp_path / "network",
            tmp_path / "bridge" / "network_ligands_input.csv",
            tmp_path / "bridge" / "selected_ligands.csv",
        )


def test_mixed_file_rejects_legacy_row_in_production_bridge(tmp_path: Path) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    fields = [
        "contract_version",
        "selection_status",
        "selection_reason",
        "ligand_id",
        "canonical_smiles",
    ]
    _write_csv(
        source,
        [
            {
                "contract_version": "legacy_unversioned",
                "selection_status": "legacy_accepted",
                "selection_reason": "legacy_file_without_selection_contract",
                "ligand_id": "OLD-1",
                "canonical_smiles": "CC",
            },
            {
                "contract_version": DOCKING_LIGAND_CONTRACT_VERSION,
                "selection_status": SELECTED_EXCEPTION_STATUS,
                "selection_reason": "explicit_user_request_not_score_qualified",
                "ligand_id": "USER-1",
                "canonical_smiles": "CCO",
            },
        ],
        fields,
    )
    with pytest.raises(DockingError, match="Unsupported docking ligand contract_version"):
        network_ligands_to_input(
            tmp_path / "network",
            tmp_path / "bridge" / "network_ligands_input.csv",
            tmp_path / "bridge" / "selected_ligands.csv",
        )


@pytest.mark.parametrize(
    ("status", "reason"),
    [
        ("selected", "legacy_file_without_selection_contract"),
        ("legacy_accepted", "manual_override"),
    ],
)
def test_legacy_version_is_rejected_regardless_of_compatibility_markers(
    tmp_path: Path,
    status: str,
    reason: str,
) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    fields = [
        "contract_version",
        "selection_status",
        "selection_reason",
        "ligand_id",
        "canonical_smiles",
    ]
    _write_csv(
        source,
        [{
            "contract_version": "legacy_unversioned",
            "selection_status": status,
            "selection_reason": reason,
            "ligand_id": "OLD-1",
            "canonical_smiles": "CC",
        }],
        fields,
    )

    with pytest.raises(DockingError, match="Unsupported docking ligand contract_version"):
        network_ligands_to_input(
            tmp_path / "network",
            tmp_path / "bridge" / "network_ligands_input.csv",
            tmp_path / "bridge" / "selected_ligands.csv",
        )


@pytest.mark.parametrize(
    ("fields", "row", "message"),
    [
        (
            ["contract_version", "selection_status", "ligand_id", "canonical_smiles"],
            {
                "contract_version": "docking_ligands.v999",
                "selection_status": "selected",
                "ligand_id": "L1",
                "canonical_smiles": "CCO",
            },
            "Unsupported docking ligand contract_version",
        ),
        (
            ["selection_status", "ligand_id", "canonical_smiles"],
            {"selection_status": "selected", "ligand_id": "L1", "canonical_smiles": "CCO"},
            "contract_version and selection_status must appear together",
        ),
        (
            ["contract_version", "selection_status", "ligand_id", "canonical_smiles"],
            {
                "contract_version": DOCKING_LIGAND_CONTRACT_VERSION,
                "selection_status": "accepted",
                "ligand_id": "L1",
                "canonical_smiles": "CCO",
            },
            "Invalid selection_status",
        ),
    ],
)
def test_invalid_or_unsupported_contract_fails_closed(
    tmp_path: Path,
    fields: list[str],
    row: dict[str, object],
    message: str,
) -> None:
    source = tmp_path / "network" / "07_core_targets" / "docking_ligands.csv"
    _write_csv(source, [row], fields)

    with pytest.raises(DockingError, match=message):
        network_ligands_to_input(
            tmp_path / "network",
            tmp_path / "bridge" / "network_ligands_input.csv",
            tmp_path / "bridge" / "selected_ligands.csv",
        )
