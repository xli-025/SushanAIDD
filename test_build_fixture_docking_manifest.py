from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.build_fixture_docking_manifest import build_fixture_docking_manifest
from modules.docking.scripts.define_binding_sites import define_binding_sites
from modules.docking.scripts.prepare_ligands import prepare_ligands
from modules.docking.scripts.prepare_receptors import prepare_receptors


FIXTURE_DIR = Path(__file__).parent / "fixtures"


def test_build_fixture_manifest_points_to_real_files(tmp_path: Path) -> None:
    ligand_dir = tmp_path / "ligands"
    receptor_dir = tmp_path / "receptors"
    box_dir = tmp_path / "boxes"
    prepare_ligands(FIXTURE_DIR / "ligands" / "example_ligands.csv", out_dir=ligand_dir, fetch_pubchem=False)
    prepare_receptors(FIXTURE_DIR / "receptors" / "example_receptors.csv", out_dir=receptor_dir)
    define_binding_sites(receptor_dir / "receptor_preparation_qc.csv", out_dir=box_dir)
    manifest_path = tmp_path / "manifest.json"
    manifest = build_fixture_docking_manifest(
        receptor_qc=receptor_dir / "receptor_preparation_qc.csv",
        ligand_qc=ligand_dir / "ligand_preparation_qc.csv",
        box_csv=box_dir / "binding_site_boxes.csv",
        out_manifest=manifest_path,
    )
    pair = manifest["pairs"][0]
    assert manifest_path.exists()
    assert Path(pair["receptor_pdbqt"]).exists()
    assert Path(pair["ligand_pdbqt"]).exists()
    assert pair["box"]["center_x"] != ""
    assert pair["box"]["size_x"] >= 18

