from __future__ import annotations

import json
from pathlib import Path

from modules.reverse_design_after_docking.scripts.common import ensure_dir, write_rows
from modules.reverse_design_after_docking.scripts.select_seed_pairs import select_seed_pairs


def test_select_seed_pairs_reads_existing_docking_contract(tmp_path: Path) -> None:
    dock_dir = tmp_path / "09_docking"
    ensure_dir(dock_dir / "00_input_manifest")
    ensure_dir(dock_dir / "06_scores")
    ensure_dir(dock_dir / "02_receptor_prepared")
    ensure_dir(dock_dir / "03_ligand_prepared" / "raw_sdf")
    receptor = dock_dir / "02_receptor_prepared" / "pdbqt" / "T_1ABC_A.pdbqt"
    ensure_dir(receptor.parent)
    receptor.write_text("REMARK receptor\n", encoding="utf-8")
    (dock_dir / "02_receptor_prepared" / "cleaned.pdb").write_text("ATOM\n", encoding="utf-8")
    ligand = dock_dir / "03_ligand_prepared" / "pdbqt" / "L1.pdbqt"
    ensure_dir(ligand.parent)
    ligand.write_text("REMARK ligand\n", encoding="utf-8")
    pose = dock_dir / "smoke_vina" / "T" / "L1" / "box" / "replicate_1" / "pose.pdbqt"
    ensure_dir(pose.parent)
    pose.write_text("REMARK pose\n", encoding="utf-8")
    (dock_dir / "03_ligand_prepared" / "raw_sdf" / "L1.sdf").write_text("$$$$\n", encoding="utf-8")
    manifest = {
        "pairs": [
            {
                "pair_id": "T__L1__box",
                "target_gene": "T",
                "pdb_id": "1ABC",
                "chain_id": "A",
                "ligand_id": "L1",
                "compound_name": "Ligand",
                "canonical_smiles": "CCO",
                "receptor_pdbqt": str(receptor),
                "ligand_pdbqt": str(ligand),
                "box_id": "box",
                "box": {"center_x": 0, "center_y": 0, "center_z": 0, "size_x": 18, "size_y": 18, "size_z": 18},
                "vina_params": {"exhaustiveness": 8, "num_modes": 9, "energy_range": 3},
            }
        ]
    }
    (dock_dir / "00_input_manifest" / "docking_input_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    write_rows(
        dock_dir / "06_scores" / "docking_scores_ranked.csv",
        [{"pair_id": "T__L1__box", "target_gene": "T", "ligand_id": "L1", "best_score": -6.5, "pose_file": str(pose), "status": "success", "usable_for_scientific_ranking": "True"}],
        ["pair_id", "target_gene", "ligand_id", "best_score", "pose_file", "status", "usable_for_scientific_ranking"],
    )
    write_rows(
        dock_dir / "02_receptor_prepared" / "receptor_preparation_qc.csv",
        [{"target_gene": "T", "pdb_id": "1ABC", "chain_id": "A", "prepared_receptor_pdbqt": str(receptor), "cleaned_receptor_pdb": str(dock_dir / "02_receptor_prepared" / "cleaned.pdb")}],
        ["target_gene", "pdb_id", "chain_id", "prepared_receptor_pdbqt", "cleaned_receptor_pdb"],
    )

    rows = select_seed_pairs(dock_dir, tmp_path / "out", vina_score_cutoff=-6.0)

    assert len(rows) == 1
    assert rows[0]["old_score"] == -6.5
    assert rows[0]["receptor_pdb"].endswith("cleaned.pdb")
