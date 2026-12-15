from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import modules.docking.scripts.prepare_ligands as prepare_module
import modules.docking.scripts.standardize_ligands as standardize_module
from modules.docking.scripts.prepare_ligands import prepare_ligands


FIXTURE_DIR = Path(__file__).parent / "fixtures" / "ligands"


def test_prepare_ligands_from_smiles_generates_sdf_and_pdbqt(tmp_path: Path) -> None:
    rows = prepare_ligands(
        FIXTURE_DIR / "example_ligands.csv",
        out_dir=tmp_path,
        fetch_pubchem=False,
    )
    success_rows = [row for row in rows if row["pdbqt_status"] == "success"]
    assert success_rows
    assert (tmp_path / "ligand_preparation_qc.csv").exists()
    assert (tmp_path / "ligand_identity_map.csv").exists()
    assert (tmp_path / "ligands.sdf").exists()
    assert list((tmp_path / "pdbqt").glob("*.pdbqt"))
    assert success_rows[0]["sdf_source"] == "rdkit_generated"


def test_prepare_ligands_pubchem_failure_falls_back_to_rdkit(tmp_path: Path, monkeypatch) -> None:
    def fail_pubchem(_: str, timeout: int = 20) -> str:
        raise RuntimeError("offline")

    def no_identity(_: str, timeout: int = 10) -> dict[str, str]:
        raise RuntimeError("offline")

    monkeypatch.setattr(prepare_module, "fetch_pubchem_3d_sdf", fail_pubchem)
    monkeypatch.setattr(standardize_module, "fetch_pubchem_properties", no_identity)
    rows = prepare_ligands(
        FIXTURE_DIR / "example_ligands.csv",
        out_dir=tmp_path,
        fetch_pubchem=True,
    )
    acetic = next(row for row in rows if row["ligand_id"] == "acetic_acid_pubchem")
    assert acetic["pdbqt_status"] == "success"
    assert acetic["sdf_source"] == "rdkit_generated"
    assert "cannot_fetch_pubchem" in acetic["warning"]


def test_prepare_bad_ligands_records_qc_without_crashing(tmp_path: Path) -> None:
    rows = prepare_ligands(
        FIXTURE_DIR / "bad_ligands.csv",
        out_dir=tmp_path,
        fetch_pubchem=False,
    )
    by_id = {row["ligand_id"]: row for row in rows}
    assert by_id["invalid_smiles"]["pdbqt_status"] == "failed"
    assert by_id["invalid_smiles"]["failure_reason"] == "invalid_smiles"
    assert by_id["missing_structure"]["pdbqt_status"] == "skipped"
    assert by_id["missing_structure"]["failure_reason"] == "missing_structure"
    assert by_id["multi_fragment"]["failure_reason"] == "multiple_fragments"
    assert by_id["unsupported_metal"]["failure_reason"] == "unsupported_element"
    assert all(row["confidence_level"] == "not_applicable" for row in rows)


def test_missing_openbabel_reports_ph_fallback(monkeypatch) -> None:
    marker = object()
    monkeypatch.setattr(prepare_module, "_openbabel_executable", lambda: "")

    prepared, status, backend, reason, state_mode = prepare_module._apply_requested_ph(marker, 7.4)

    assert prepared is marker
    assert status == "failed_fallback_input_state"
    assert backend == "none"
    assert reason == "openbabel_not_found"
    assert state_mode == "input_state_fallback"


def test_mol_to_pdbqt_returns_actual_ph_state(monkeypatch) -> None:
    marker = object()
    monkeypatch.setattr(
        prepare_module,
        "_apply_requested_ph",
        lambda mol, ph: (mol, "failed_fallback_input_state", "none", "openbabel_not_found", "input_state_fallback"),
    )
    monkeypatch.setattr(
        prepare_module,
        "MoleculePreparation",
        lambda: SimpleNamespace(prepare=lambda mol: ["setup"]),
    )
    monkeypatch.setattr(
        prepare_module,
        "PDBQTWriterLegacy",
        SimpleNamespace(write_string=lambda setup: ("PDBQT", True, "")),
    )

    result = prepare_module.mol_to_pdbqt(marker, ph=7.4)

    assert result.pdbqt_status == "success"
    assert result.ph_protonation_status == "failed_fallback_input_state"
    assert result.ph_protonation_fallback_reason == "openbabel_not_found"
    assert result.protomer_enumeration is False
