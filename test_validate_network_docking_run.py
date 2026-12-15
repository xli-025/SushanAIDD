from __future__ import annotations

import csv
import json
from pathlib import Path

from modules.docking.scripts.validate_network_docking_run import validate_network_docking_run


def write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, data: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def make_valid_dock_dir(tmp_path: Path) -> Path:
    root = tmp_path / "dock"
    pairs = [
        {
            "pair_id": "low_raw_best",
            "target_gene": "T1",
            "ligand_id": "L1",
            "receptor_pdbqt": "/tmp/receptor1.pdbqt",
            "ligand_pdbqt": "/tmp/ligand1.pdbqt",
            "box": {"center_x": 0, "center_y": 0, "center_z": 0, "size_x": 18, "size_y": 18, "size_z": 18},
        },
        {
            "pair_id": "scientific_best",
            "target_gene": "T2",
            "ligand_id": "L2",
            "receptor_pdbqt": "/tmp/receptor2.pdbqt",
            "ligand_pdbqt": "/tmp/ligand2.pdbqt",
            "box": {"center_x": 0, "center_y": 0, "center_z": 0, "size_x": 18, "size_y": 18, "size_z": 18},
        },
    ]
    write_json(root / "00_input_manifest" / "docking_input_manifest.json", {"pairs": pairs})
    write_json(root / "00_input_manifest" / "network_docking_manifest.json", {"pairs": pairs})
    write_csv(root / "00_input_manifest" / "selected_targets.csv", [{"target_gene": "T1"}, {"target_gene": "T2"}], ["target_gene"])
    write_csv(root / "00_input_manifest" / "selected_ligands.csv", [{"ligand_id": "L1"}, {"ligand_id": "L2"}], ["ligand_id"])
    write_csv(
        root / "01_target_structures" / "target_structure_selection.csv",
        [{"target_gene": "T2", "pdb_id": "GOOD", "chain_id": "A"}],
        ["target_gene", "pdb_id", "chain_id"],
    )
    write_csv(
        root / "01_target_structures" / "target_structure_selection_qc.csv",
        [
            {
                "target_gene": "T1",
                "pdb_id": "BAD",
                "selection_status": "candidate_has_reference_ligand",
                "selected_final": "False",
                "rejection_reason": "not_scientific_usable",
                "failure_reason": "",
            },
            {
                "target_gene": "T2",
                "pdb_id": "GOOD",
                "selection_status": "candidate_has_reference_ligand",
                "selected_final": "True",
                "rejection_reason": "",
                "failure_reason": "",
            },
        ],
        ["target_gene", "pdb_id", "selection_status", "selected_final", "rejection_reason", "failure_reason"],
    )
    write_csv(
        root / "02_receptor_prepared" / "receptor_preparation_qc.csv",
        [
            {
                "target_gene": "T2",
                "preparation_status": "success",
                "protonation_status": "success",
                "backend_used": "meeko",
                "charge_sanity_status": "ok",
                "usable_for_scientific_ranking": "True",
                "confidence_level": "high",
            }
        ],
        [
            "target_gene",
            "preparation_status",
            "protonation_status",
            "backend_used",
            "charge_sanity_status",
            "usable_for_scientific_ranking",
            "confidence_level",
        ],
    )
    write_csv(root / "03_ligand_prepared" / "ligand_preparation_qc.csv", [{"ligand_id": "L1"}, {"ligand_id": "L2"}], ["ligand_id"])
    write_csv(root / "04_binding_sites" / "binding_site_boxes.csv", [{"box_id": "box1", "binding_site_status": "defined"}], ["box_id", "binding_site_status"])

    pair_rows = []
    for pair in pairs:
        run_dir = root / "smoke_vina" / pair["target_gene"] / pair["ligand_id"] / "box1" / "replicate_1"
        run_dir.mkdir(parents=True, exist_ok=True)
        pose = run_dir / "pose.pdbqt"
        log = run_dir / "vina.log"
        config = run_dir / "config.txt"
        pose.write_text("MODEL 1\nENDMDL\n", encoding="utf-8")
        log.write_text("-----+------------\n   1        -8.0\n", encoding="utf-8")
        config.write_text("receptor = receptor.pdbqt\n", encoding="utf-8")
        pair_rows.append(
            {
                "pair_id": pair["pair_id"],
                "replicate_id": 1,
                "target_gene": pair["target_gene"],
                "ligand_id": pair["ligand_id"],
                "status": "success",
                "best_score": "-10.0" if pair["pair_id"] == "low_raw_best" else "-8.0",
                "pose_file": str(pose),
                "log_file": str(log),
                "backend_used": "openbabel" if pair["pair_id"] == "low_raw_best" else "meeko",
                "charge_sanity_status": "zero_charge_warning" if pair["pair_id"] == "low_raw_best" else "ok",
                "usable_for_scientific_ranking": "False" if pair["pair_id"] == "low_raw_best" else "True",
            }
        )
    pair_fields = [
        "pair_id",
        "replicate_id",
        "target_gene",
        "ligand_id",
        "status",
        "best_score",
        "pose_file",
        "log_file",
        "backend_used",
        "charge_sanity_status",
        "usable_for_scientific_ranking",
    ]
    write_csv(root / "06_scores" / "docking_pair_qc.csv", pair_rows, pair_fields)
    write_csv(root / "06_scores" / "docking_scores_raw.csv", pair_rows, pair_fields)
    write_csv(
        root / "06_scores" / "docking_scores_ranked.csv",
        [
            {
                **pair_rows[1],
                "raw_vina_rank": "2",
                "scientific_usable_rank": "1",
                "confidence_adjusted_rank": "1",
                "ranking_bucket": "scientific_usable",
            },
            {
                **pair_rows[0],
                "raw_vina_rank": "1",
                "scientific_usable_rank": "",
                "confidence_adjusted_rank": "2",
                "ranking_bucket": "workflow_validation_low_confidence",
            },
        ],
        pair_fields + ["raw_vina_rank", "scientific_usable_rank", "confidence_adjusted_rank", "ranking_bucket"],
    )
    write_json(
        root / "08_docking_report" / "docking_qc_report.json",
        {
            "scientific_usability": {
                "best_raw_pair": pair_rows[0],
                "best_scientific_pair": pair_rows[1],
                "usable_for_scientific_ranking_pairs": 1,
                "low_confidence_or_workflow_validation_pairs": 1,
            }
        },
    )
    (root / "08_docking_report" / "docking_report.html").write_text("<html>ok</html>", encoding="utf-8")
    return root


def failed_check_names(validation: dict[str, object]) -> set[str]:
    return {str(check["name"]) for check in validation["checks"] if not check["passed"]}


def test_valid_network_docking_run_passes_with_low_confidence_raw_best(tmp_path: Path) -> None:
    validation = validate_network_docking_run(make_valid_dock_dir(tmp_path))
    assert validation["status"] == "PASS"
    assert validation["summary"]["scientific_usable_ranked_pairs"] == 1
    assert (tmp_path / "dock" / "validation" / "validation_status.json").exists()
    assert (tmp_path / "dock" / "validation" / "validation_summary.txt").exists()


def test_missing_required_file_fails(tmp_path: Path) -> None:
    root = make_valid_dock_dir(tmp_path)
    (root / "00_input_manifest" / "network_docking_manifest.json").unlink()
    validation = validate_network_docking_run(root)
    assert validation["status"] == "FAIL"
    assert "required_file:00_input_manifest/network_docking_manifest.json" in failed_check_names(validation)


def test_manifest_pair_count_mismatch_fails(tmp_path: Path) -> None:
    root = make_valid_dock_dir(tmp_path)
    write_json(root / "00_input_manifest" / "docking_input_manifest.json", {"pairs": [{"pair_id": "only_one"}]})
    validation = validate_network_docking_run(root)
    assert validation["status"] == "FAIL"
    assert "manifest_pairs_match_pair_qc" in failed_check_names(validation)


def test_successful_artifact_count_mismatch_fails(tmp_path: Path) -> None:
    root = make_valid_dock_dir(tmp_path)
    next(root.glob("smoke_vina/**/pose.pdbqt")).unlink()
    validation = validate_network_docking_run(root)
    assert validation["status"] == "FAIL"
    assert "successful_pose_count" in failed_check_names(validation)


def test_missing_ranking_column_fails(tmp_path: Path) -> None:
    root = make_valid_dock_dir(tmp_path)
    rows = list(csv.DictReader((root / "06_scores" / "docking_scores_ranked.csv").open()))
    write_csv(root / "06_scores" / "docking_scores_ranked.csv", rows, ["pair_id", "ranking_bucket"])
    validation = validate_network_docking_run(root)
    assert validation["status"] == "FAIL"
    assert "ranking_columns" in failed_check_names(validation)


def test_no_scientific_usable_pair_fails(tmp_path: Path) -> None:
    root = make_valid_dock_dir(tmp_path)
    rows = read_ranked_rows(root)
    for row in rows:
        row["ranking_bucket"] = "workflow_validation_low_confidence"
        row["usable_for_scientific_ranking"] = "False"
        row["scientific_usable_rank"] = ""
    write_csv(root / "06_scores" / "docking_scores_ranked.csv", rows, list(rows[0].keys()))
    write_json(root / "08_docking_report" / "docking_qc_report.json", {"scientific_usability": {"best_scientific_pair": {}}})
    validation = validate_network_docking_run(root)
    assert validation["status"] == "FAIL"
    assert "scientific_usable_pair_exists" in failed_check_names(validation)


def test_rejected_candidate_without_reason_fails(tmp_path: Path) -> None:
    root = make_valid_dock_dir(tmp_path)
    write_csv(
        root / "01_target_structures" / "target_structure_selection_qc.csv",
        [{"target_gene": "T1", "selection_status": "rejected", "selected_final": "False", "rejection_reason": "", "failure_reason": ""}],
        ["target_gene", "selection_status", "selected_final", "rejection_reason", "failure_reason"],
    )
    validation = validate_network_docking_run(root)
    assert validation["status"] == "FAIL"
    assert "target_candidate_rejection_reasons" in failed_check_names(validation)


def read_ranked_rows(root: Path) -> list[dict[str, str]]:
    with (root / "06_scores" / "docking_scores_ranked.csv").open("r", encoding="utf-8", newline="") as f:
        return [dict(row) for row in csv.DictReader(f)]
