from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.prepare_receptors import prepare_receptors


FIXTURE_DIR = Path(__file__).parent / "fixtures" / "receptors"


def test_prepare_receptor_fixture_generates_outputs(tmp_path: Path) -> None:
    rows = prepare_receptors(
        FIXTURE_DIR / "example_receptors.csv",
        out_dir=tmp_path,
        receptor_prep_backend="auto",
    )
    assert rows[0]["preparation_status"] == "success"
    assert rows[0]["confidence_level"] == "high"
    assert rows[0]["protonation_status"] == "success"
    assert Path(rows[0]["protonated_receptor_pqr"]).exists()
    assert rows[0]["receptor_prep_backend_requested"] == "auto"
    assert rows[0]["backend_attempt_order"] == "meeko>autodocktools>openbabel"
    assert rows[0]["backend_used"] == "meeko"
    assert rows[0]["meeko_attempted"] is True
    assert rows[0]["meeko_success"] is True
    assert rows[0]["meeko_exit_code"] != ""
    assert rows[0]["autodocktools_attempted"] is False
    assert rows[0]["fallback_attempted"] is False
    assert rows[0]["pdbqt_file_size_bytes"] > 0
    assert rows[0]["pdbqt_atom_count"] > 0
    assert rows[0]["charge_zero_fraction"] == 0.0
    assert rows[0]["charge_sanity_status"] == "ok"
    assert rows[0]["pdbqt_sanity_status"] == "ok"
    assert rows[0]["usable_for_scientific_ranking"] is True
    assert rows[0]["box_defining_ligands_selected"] == "BEN:A:1"
    assert Path(rows[0]["reference_ligand_files"]).exists()
    assert Path(rows[0]["meeko_stdout_log"]).exists()
    assert Path(rows[0]["meeko_stderr_log"]).exists()
    cleaned = Path(rows[0]["cleaned_receptor_pdb"])
    pdbqt = Path(rows[0]["prepared_receptor_pdbqt"])
    ligand = Path(rows[0]["cocrystal_ligand_file"])
    assert cleaned.exists()
    assert pdbqt.exists()
    assert ligand.exists()
    cleaned_text = cleaned.read_text(encoding="utf-8")
    assert " BEN " not in cleaned_text
    assert " HOH " not in cleaned_text
    assert rows[0]["removed_waters_count"] > 0
    assert rows[0]["removed_hetero_count"] > 0


def test_bad_receptors_record_failures_without_crashing(tmp_path: Path) -> None:
    rows = prepare_receptors(
        FIXTURE_DIR / "bad_receptors.csv",
        out_dir=tmp_path,
    )
    by_id = {row["target_gene"]: row for row in rows}
    assert by_id["MISSING_FILE"]["failure_reason"] == "missing_structure_file"
    assert by_id["MISSING_CHAIN"]["failure_reason"] == "missing_chain"
    assert by_id["INVALID_CHAIN"]["failure_reason"] == "invalid_chain_id"
    assert by_id["NO_CHAIN"]["failure_reason"] == "no_selected_chain"
    assert by_id["TOO_SHORT"]["failure_reason"] == "chain_too_short"
    assert all(row["confidence_level"] == "not_applicable" for row in rows)


def test_requested_unavailable_autodocktools_backend_does_not_fallback(tmp_path: Path, monkeypatch) -> None:
    import modules.docking.scripts.prepare_receptors as prepare_receptors_module

    monkeypatch.setattr(prepare_receptors_module, "get_prepare_receptor4", lambda: None)
    rows = prepare_receptors(
        FIXTURE_DIR / "example_receptors.csv",
        out_dir=tmp_path,
        receptor_prep_backend="autodocktools",
    )
    assert rows[0]["preparation_status"] == "failed"
    assert rows[0]["failure_reason"] == "requested_backend_not_available"
    assert rows[0]["backend_attempt_order"] == "autodocktools"
    assert rows[0]["autodocktools_attempted"] is False
    assert rows[0]["fallback_attempted"] is False
    assert rows[0]["confidence_level"] == "not_applicable"


def test_requested_meeko_backend_failure_does_not_fallback(tmp_path: Path, monkeypatch) -> None:
    import modules.docking.scripts.prepare_receptors as prepare_receptors_module

    monkeypatch.setattr(prepare_receptors_module, "get_mk_prepare_receptor", lambda: "/bin/false")
    rows = prepare_receptors(
        FIXTURE_DIR / "example_receptors.csv",
        out_dir=tmp_path,
        receptor_prep_backend="meeko",
    )
    assert rows[0]["preparation_status"] == "failed"
    assert rows[0]["failure_reason"] == "meeko_receptor_conversion_failed"
    assert rows[0]["backend_attempt_order"] == "meeko"
    assert rows[0]["backend_used"] == ""
    assert rows[0]["meeko_attempted"] is True
    assert rows[0]["meeko_success"] is False
    assert rows[0]["meeko_exit_code"] != 0
    assert rows[0]["fallback_attempted"] is False
    assert rows[0]["confidence_level"] == "not_applicable"
