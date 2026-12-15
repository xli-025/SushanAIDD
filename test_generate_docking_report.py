from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.generate_docking_report import generate_report


def test_generate_report_contains_scientific_note(tmp_path: Path) -> None:
    rows = [
        {
            "pair_id": "T__L",
            "target_gene": "T",
            "ligand_id": "L",
            "status": "success",
            "best_score": -5.2,
            "failure_reason": "",
        }
    ]
    report = generate_report(rows, output_dir=tmp_path, project_name="test")
    html = (tmp_path / "08_docking_report" / "docking_report.html").read_text(encoding="utf-8")
    assert report["status"] == "passed"
    assert "not experimental binding affinity" in html
    assert (tmp_path / "08_docking_report" / "docking_qc_report.json").exists()

