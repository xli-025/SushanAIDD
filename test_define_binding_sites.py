from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.define_binding_sites import define_binding_sites
from modules.docking.scripts.prepare_receptors import prepare_receptors


RECEPTOR_FIXTURE_DIR = Path(__file__).parent / "fixtures" / "receptors"
BINDING_FIXTURE_DIR = Path(__file__).parent / "fixtures" / "binding_sites"


def test_define_binding_site_from_ben_cocrystal(tmp_path: Path) -> None:
    receptor_dir = tmp_path / "receptors"
    prepare_receptors(RECEPTOR_FIXTURE_DIR / "example_receptors.csv", out_dir=receptor_dir)
    rows = define_binding_sites(
        receptor_dir / "receptor_preparation_qc.csv",
        out_dir=tmp_path / "boxes",
    )
    assert rows[0]["binding_site_status"] == "defined"
    assert rows[0]["box_source"] == "reference_pocket_ligand"
    assert rows[0]["box_defining_ligand_resname"] == "BEN"
    assert rows[0]["cocrystal_ligand_id"] == "BEN"
    assert float(rows[0]["size_x"]) >= 18
    assert float(rows[0]["size_y"]) >= 18
    assert float(rows[0]["size_z"]) >= 18
    assert (tmp_path / "boxes" / "binding_site_boxes.csv").exists()


def test_bad_binding_sites_record_failures(tmp_path: Path) -> None:
    empty_file = BINDING_FIXTURE_DIR / "empty_ligand.pdb"
    empty_file.write_text("", encoding="utf-8")
    rows = define_binding_sites(
        BINDING_FIXTURE_DIR / "bad_receptor_qc.csv",
        out_dir=tmp_path,
    )
    reasons = {row["failure_reason"] for row in rows}
    assert "missing_cocrystal_ligand_file" in reasons
    assert "empty_cocrystal_ligand_file" in reasons
    assert "no_ligand_coordinates" in reasons
    assert all(row["confidence_level"] == "not_applicable" for row in rows)
