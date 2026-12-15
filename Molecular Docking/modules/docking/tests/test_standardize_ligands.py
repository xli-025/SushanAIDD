from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.standardize_ligands import standardize_ligands


FIXTURE_DIR = Path(__file__).parent / "fixtures" / "ligands"


def test_standardize_valid_ligands_writes_identity_map(tmp_path: Path) -> None:
    rows = standardize_ligands(
        FIXTURE_DIR / "example_ligands.csv",
        out_dir=tmp_path,
        fetch_pubchem=False,
    )
    assert (tmp_path / "ligand_identity_map.csv").exists()
    ethanol = next(row for row in rows if row["ligand_id"] == "ethanol_smiles")
    assert ethanol["ligand_preparation_eligibility"] == "eligible"
    assert ethanol["heavy_atom_count"] == 3
    assert ethanol["rotatable_bonds"] == 0
    assert float(ethanol["molecular_weight"]) > 40


def test_standardize_bad_ligands_records_failures(tmp_path: Path) -> None:
    rows = standardize_ligands(
        FIXTURE_DIR / "bad_ligands.csv",
        out_dir=tmp_path,
        fetch_pubchem=False,
    )
    by_id = {row["ligand_id"]: row for row in rows}
    assert by_id["invalid_smiles"]["skip_reason"] == "invalid_smiles"
    assert by_id["missing_structure"]["skip_reason"] == "missing_structure"
    assert by_id["multi_fragment"]["skip_reason"] == "multiple_fragments"
    assert by_id["unsupported_metal"]["skip_reason"] == "unsupported_element"

