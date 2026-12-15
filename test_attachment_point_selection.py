from __future__ import annotations

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, SDWriter

from modules.reverse_design_after_docking.scripts.select_attachment_points import select_attachment_points


def _write_ethanol_sdf(path: Path) -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    writer = SDWriter(str(path))
    try:
        writer.write(mol)
    finally:
        writer.close()


def test_attachment_point_selection_writes_top_atoms(tmp_path: Path) -> None:
    ligand = tmp_path / "ligand.sdf"
    receptor = tmp_path / "receptor.pdb"
    _write_ethanol_sdf(ligand)
    receptor.write_text(
        "ATOM      1  C   ALA A   1       3.000   0.000   0.000  1.00 20.00           C\n",
        encoding="utf-8",
    )

    rows = select_attachment_points(
        seed_pair_id="seed",
        parent_ligand_sdf=ligand,
        receptor_pdb=receptor,
        out_csv=tmp_path / "attachment_points.csv",
        top_k=2,
    )

    assert 1 <= len(rows) <= 2
    assert (tmp_path / "attachment_points.csv").exists()
    assert all(row["atom_name"] != "H" for row in rows)
