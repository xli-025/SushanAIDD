from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.parse_vina_results import parse_vina_log


def test_parse_vina_log_success(tmp_path: Path) -> None:
    log = tmp_path / "vina.log"
    log.write_text(
        """
-----+------------+----------+----------
mode |   affinity | dist from best mode
     | (kcal/mol) | rmsd l.b.| rmsd u.b.
-----+------------+----------+----------
   1        -7.5      0.000      0.000
   2        -6.2      1.000      2.000
""",
        encoding="utf-8",
    )
    parsed = parse_vina_log(log)
    assert parsed["parse_status"] == "success"
    assert parsed["best_score"] == -7.5
    assert parsed["num_modes_found"] == 2


def test_parse_vina_log_empty(tmp_path: Path) -> None:
    log = tmp_path / "vina.log"
    log.write_text("", encoding="utf-8")
    parsed = parse_vina_log(log)
    assert parsed["parse_status"] == "failed"
    assert parsed["failure_reason"] == "empty_log"


def test_parse_vina_log_score_missing(tmp_path: Path) -> None:
    log = tmp_path / "vina.log"
    log.write_text("Vina completed without a score table", encoding="utf-8")
    parsed = parse_vina_log(log)
    assert parsed["parse_status"] == "failed"
    assert parsed["failure_reason"] == "score_missing"

