from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.run_vina_batch import build_ranked_scores, run_pairs


def test_missing_receptor_records_failure(tmp_path: Path) -> None:
    ligand = tmp_path / "ligand.pdbqt"
    ligand.write_text("ROOT\nENDROOT\nTORSDOF 0\n", encoding="utf-8")
    manifest = {
        "pairs": [
            {
                "pair_id": "missing_receptor",
                "target_gene": "T",
                "ligand_id": "L",
                "receptor_pdbqt": "missing.pdbqt",
                "ligand_pdbqt": "ligand.pdbqt",
                "box": {
                    "center_x": 0,
                    "center_y": 0,
                    "center_z": 0,
                    "size_x": 10,
                    "size_y": 10,
                    "size_z": 10,
                },
            }
        ]
    }
    rows, _ = run_pairs(manifest, output_dir=tmp_path / "out", manifest_base=tmp_path)
    assert rows[0]["status"] == "skipped"
    assert rows[0]["failure_reason"] == "missing_receptor_pdbqt"


def test_missing_box_records_failure(tmp_path: Path) -> None:
    receptor = tmp_path / "receptor.pdbqt"
    ligand = tmp_path / "ligand.pdbqt"
    receptor.write_text("END\n", encoding="utf-8")
    ligand.write_text("ROOT\nENDROOT\nTORSDOF 0\n", encoding="utf-8")
    manifest = {
        "pairs": [
            {
                "pair_id": "missing_box",
                "target_gene": "T",
                "ligand_id": "L",
                "receptor_pdbqt": "receptor.pdbqt",
                "ligand_pdbqt": "ligand.pdbqt",
                "box": {},
            }
        ]
    }
    rows, _ = run_pairs(manifest, output_dir=tmp_path / "out", manifest_base=tmp_path)
    assert rows[0]["status"] == "skipped"
    assert rows[0]["failure_reason"] == "missing_box"


def test_ranked_scores_separate_raw_and_scientific_ranks() -> None:
    rows = [
        {
            "pair_id": "low_confidence_raw_best",
            "replicate_id": 1,
            "target_gene": "T1",
            "ligand_id": "L1",
            "box_id": "box1",
            "status": "success",
            "best_score": "-10.0",
            "usable_for_scientific_ranking": "false",
            "backend_used": "openbabel",
            "charge_sanity_status": "zero_charge_warning",
        },
        {
            "pair_id": "scientific_usable_second_raw",
            "replicate_id": 1,
            "target_gene": "T2",
            "ligand_id": "L2",
            "box_id": "box1",
            "status": "success",
            "best_score": "-8.0",
            "usable_for_scientific_ranking": "true",
            "backend_used": "meeko",
            "charge_sanity_status": "ok",
        },
    ]
    ranked = build_ranked_scores(rows)
    scientific = ranked[0]
    low_confidence = ranked[1]

    assert scientific["pair_id"] == "scientific_usable_second_raw"
    assert scientific["raw_vina_rank"] == 2
    assert scientific["scientific_usable_rank"] == 1
    assert scientific["confidence_adjusted_rank"] == 1
    assert scientific["ranking_bucket"] == "scientific_usable"
    assert low_confidence["pair_id"] == "low_confidence_raw_best"
    assert low_confidence["raw_vina_rank"] == 1
    assert low_confidence["scientific_usable_rank"] == ""
    assert low_confidence["ranking_bucket"] == "workflow_validation_low_confidence"
