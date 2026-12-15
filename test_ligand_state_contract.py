from __future__ import annotations

import math
from pathlib import Path

import pytest

from modules.docking.scripts.build_fixture_docking_manifest import build_fixture_docking_manifest
from modules.docking.scripts.common import write_rows
from modules.docking.scripts.ligand_state_contract import LigandPDBQTConversion, validate_ligand_ph


@pytest.mark.parametrize("value", [float("nan"), float("inf"), float("-inf"), -0.01, 14.01, True, "not-a-number"])
def test_validate_ligand_ph_rejects_non_finite_or_out_of_range(value: object) -> None:
    with pytest.raises(ValueError):
        validate_ligand_ph(value)


@pytest.mark.parametrize("value", [0, 2.0, "7.4", 14])
def test_validate_ligand_ph_accepts_supported_finite_values(value: object) -> None:
    result = validate_ligand_ph(value)
    assert result is not None
    assert math.isfinite(result)


def test_conversion_qc_reports_actual_fallback_instead_of_claiming_applied() -> None:
    conversion = LigandPDBQTConversion(
        pdbqt_text="REMARK prepared from input state",
        pdbqt_status="success",
        failure_reason="",
        ph_requested=7.4,
        ph_protonation_status="failed_fallback_input_state",
        ph_protonation_backend="none",
        ph_protonation_fallback_reason="openbabel_not_found",
        ligand_state_mode="input_state_fallback",
    )

    qc = conversion.qc_fields()
    assert qc["ph_protonation_status"] == "failed_fallback_input_state"
    assert qc["ph_protonation_fallback_reason"] == "openbabel_not_found"
    assert qc["protomer_enumeration"] is False
    assert "applied" not in qc["ph_protonation_status"]


def test_docking_manifest_retains_actual_ligand_ph_state(tmp_path: Path) -> None:
    receptor_qc = tmp_path / "receptor.csv"
    ligand_qc = tmp_path / "ligand.csv"
    boxes = tmp_path / "boxes.csv"
    receptor_pdbqt = tmp_path / "receptor.pdbqt"
    ligand_pdbqt = tmp_path / "ligand.pdbqt"
    receptor_pdbqt.write_text("REMARK receptor\n", encoding="utf-8")
    ligand_pdbqt.write_text("REMARK ligand\n", encoding="utf-8")
    write_rows(
        receptor_qc,
        [{"target_gene": "T", "pdb_id": "1ABC", "chain_id": "A", "preparation_status": "success", "prepared_receptor_pdbqt": str(receptor_pdbqt)}],
        ["target_gene", "pdb_id", "chain_id", "preparation_status", "prepared_receptor_pdbqt"],
    )
    write_rows(
        ligand_qc,
        [{
            "ligand_id": "L",
            "pdbqt_status": "success",
            "pdbqt_path": str(ligand_pdbqt),
            "ph_requested": 7.4,
            "ph_protonation_status": "failed_fallback_input_state",
            "ph_protonation_backend": "none",
            "ph_protonation_fallback_reason": "openbabel_not_found",
            "protomer_enumeration": False,
        }],
        [
            "ligand_id",
            "pdbqt_status",
            "pdbqt_path",
            "ph_requested",
            "ph_protonation_status",
            "ph_protonation_backend",
            "ph_protonation_fallback_reason",
            "protomer_enumeration",
        ],
    )
    write_rows(
        boxes,
        [{
            "target_gene": "T",
            "pdb_id": "1ABC",
            "chain_id": "A",
            "box_id": "box",
            "binding_site_status": "defined",
            "center_x": 0,
            "center_y": 0,
            "center_z": 0,
            "size_x": 18,
            "size_y": 18,
            "size_z": 18,
        }],
        [
            "target_gene",
            "pdb_id",
            "chain_id",
            "box_id",
            "binding_site_status",
            "center_x",
            "center_y",
            "center_z",
            "size_x",
            "size_y",
            "size_z",
        ],
    )

    manifest = build_fixture_docking_manifest(
        receptor_qc=receptor_qc,
        ligand_qc=ligand_qc,
        box_csv=boxes,
        out_manifest=tmp_path / "manifest.json",
    )

    flags = manifest["pairs"][0]["ligand_qc_flags"]
    assert flags["ph_protonation_status"] == "failed_fallback_input_state"
    assert flags["ph_protonation_fallback_reason"] == "openbabel_not_found"
    assert flags["protomer_enumeration"] == "False"
