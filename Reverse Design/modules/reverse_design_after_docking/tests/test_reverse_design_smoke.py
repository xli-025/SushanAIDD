from __future__ import annotations

import argparse
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, SDWriter

from modules.reverse_design_after_docking.agent import run
from modules.reverse_design_after_docking.scripts.common import ensure_dir, read_json, write_rows


def _write_sdf(path: Path, smiles: str) -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=11)
    writer = SDWriter(str(path))
    try:
        writer.write(mol)
    finally:
        writer.close()


def test_reverse_design_smoke_dry_redock(tmp_path: Path) -> None:
    dock_dir = tmp_path / "09_docking"
    ensure_dir(dock_dir / "00_input_manifest")
    ensure_dir(dock_dir / "06_scores")
    ensure_dir(dock_dir / "02_receptor_prepared" / "pdbqt")
    ensure_dir(dock_dir / "03_ligand_prepared" / "pdbqt")
    ensure_dir(dock_dir / "03_ligand_prepared" / "raw_sdf")
    receptor_pdb = dock_dir / "02_receptor_prepared" / "receptor.pdb"
    receptor_pdb.write_text(
        "ATOM      1  C   ALA A   1       3.000   0.000   0.000  1.00 20.00           C\n",
        encoding="utf-8",
    )
    receptor_pdbqt = dock_dir / "02_receptor_prepared" / "pdbqt" / "T_1ABC_A.pdbqt"
    receptor_pdbqt.write_text("REMARK receptor\n", encoding="utf-8")
    ligand_pdbqt = dock_dir / "03_ligand_prepared" / "pdbqt" / "L1.pdbqt"
    ligand_pdbqt.write_text("REMARK ligand\n", encoding="utf-8")
    _write_sdf(dock_dir / "03_ligand_prepared" / "raw_sdf" / "L1.sdf", "CCO")
    pose = dock_dir / "smoke_vina" / "T" / "L1" / "box" / "replicate_1" / "pose.pdbqt"
    ensure_dir(pose.parent)
    pose.write_text("REMARK pose\n", encoding="utf-8")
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
                "receptor_pdbqt": str(receptor_pdbqt),
                "ligand_pdbqt": str(ligand_pdbqt),
                "box_id": "box",
                "box": {"center_x": 0, "center_y": 0, "center_z": 0, "size_x": 18, "size_y": 18, "size_z": 18},
                "vina_params": {"exhaustiveness": 1, "num_modes": 1, "energy_range": 3},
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
        [{"target_gene": "T", "pdb_id": "1ABC", "chain_id": "A", "prepared_receptor_pdbqt": str(receptor_pdbqt), "cleaned_receptor_pdb": str(receptor_pdb)}],
        ["target_gene", "pdb_id", "chain_id", "prepared_receptor_pdbqt", "cleaned_receptor_pdb"],
    )
    out_dir = tmp_path / "reverse"
    args = argparse.Namespace(
        dock_dir=str(dock_dir),
        out_dir=str(out_dir),
        backend="dry_run",
        redock_mode="dry_run",
        skip_deepfrag2_test=True,
        vina_score_cutoff=-6.0,
        max_seed_pairs=1,
        prefer_source="natural_compound",
        allow_low_confidence_seeds=False,
        fragments_per_attachment_point=4,
        top_k_attachment_points=2,
        vina_candidates_per_round=2,
        max_rounds=1,
        hard_max_rounds=4,
        max_vina_jobs_per_seed_pair=2,
        max_total_vina_jobs=2,
        improvement_margin_kcal=1.0,
        high_confidence_margin_kcal=1.5,
        qed_min=0.0,
        max_mw=650.0,
        min_parent_similarity=0.0,
        max_heavy_atom_delta=8,
        allow_pains=True,
        timeout_per_vina=30,
        stop_on_first_accepted_candidate=True,
    )

    run(args)

    qc = read_json(out_dir / "reverse_design_qc.json")
    assert qc["n_seed_pairs"] == 1
    assert qc["n_vina_jobs"] == 0
    assert qc["n_scoring_results"] >= 1
    assert qc["n_simulation_results"] == qc["n_scoring_results"]
    assert qc["status"] == "simulation_only"
    assert qc["valid_result"] is False
    assert qc["n_accepted"] == 0
    assert (out_dir / "reverse_design_report.html").exists()
