from __future__ import annotations

import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from modules.reverse_design_after_docking.scripts.common import ReverseDesignError, read_rows, write_rows
from modules.reverse_design_after_docking.scripts.compare_and_accept import compare_and_accept
from modules.reverse_design_after_docking.scripts.redock_candidates import (
    SIMULATION_SCORING_ENGINE,
    count_vina_jobs,
    count_vina_jobs_in_tree,
    load_vina_job_manifest,
    redock_candidates,
    remaining_vina_job_budget,
)
from modules.reverse_design_after_docking.scripts.summarize_reverse_design import summarize_reverse_design


SELECTED_FIELDS = [
    "candidate_id",
    "seed_pair_id",
    "round",
    "generation_backend",
    "scoring_engine",
    "execution_mode",
    "fallback_reason",
    "candidate_pdbqt",
    "canonical_smiles",
    "vina_preparation_status",
    "ligand_ph_requested", "ligand_protonation_status",
]


def _case(tmp_path: Path, generation_backend: str = "deepfrag2", count: int = 1):
    pair_dir = tmp_path / "pair_seed"
    round_dir = pair_dir / "round_1"
    round_dir.mkdir(parents=True)
    selected = round_dir / "selected_for_vina.csv"
    rows = []
    for index in range(1, count + 1):
        candidate_pdbqt = round_dir / f"cand_{index}.pdbqt"
        candidate_pdbqt.write_text("REMARK ligand\n", encoding="utf-8")
        rows.append(
            {
                "candidate_id": f"cand_{index}",
                "seed_pair_id": "seed",
                "round": 1,
                "generation_backend": generation_backend,
                "scoring_engine": "",
                "execution_mode": "production" if generation_backend == "deepfrag2" else "simulation",
                "fallback_reason": "" if generation_backend == "deepfrag2" else "deepfrag2_runtime_failure",
                "candidate_pdbqt": str(candidate_pdbqt),
                "canonical_smiles": "CCO",
                "vina_preparation_status": "success",
                "ligand_ph_requested": 7.4, "ligand_protonation_status": "applied",
            }
        )
    write_rows(selected, rows, SELECTED_FIELDS)
    box_path = pair_dir / "box.json"
    box_path.write_text(
        json.dumps({"center_x": 0, "center_y": 0, "center_z": 0, "size_x": 18, "size_y": 18, "size_z": 18}),
        encoding="utf-8",
    )
    receptor = pair_dir / "receptor.pdbqt"
    receptor.write_text("REMARK receptor\n", encoding="utf-8")
    seed = {
        "seed_pair_id": "seed",
        "target_id": "T",
        "ligand_id": "L",
        "ligand_name": "Parent",
        "smiles": "CCO",
        "old_score": -6.0,
        "prepared_pocket_box_json": str(box_path),
        "prepared_receptor_pdbqt": str(receptor),
        "random_seed": 17, "ligand_ph_requested": 7.4,
    }
    # This positive contract fixture represents a verified same-protocol parent;
    # a separate regression covers missing legacy protocol evidence.
    from npflow_chemistry import docking_protocol
    from modules.reverse_design_after_docking.scripts.redock_candidates import get_vina_cpu_limit
    seed["comparison_protocol_id"], _ = docking_protocol(receptor, json.loads(box_path.read_text()), "vina",
        {"exhaustiveness": 8, "num_modes": 9, "energy_range": 3, "cpu": get_vina_cpu_limit(), "seed": 17}, 7.4, "applied")
    return seed, pair_dir, round_dir, selected


def _successful_vina(counter: list[int]):
    def run(cmd, *, text, stdout, stderr, timeout):
        counter.append(1)
        config_path = Path(cmd[2])
        out_line = next(line for line in config_path.read_text(encoding="utf-8").splitlines() if line.startswith("out = "))
        Path(out_line.split("=", 1)[1].strip()).write_text("REMARK VINA RESULT\n", encoding="utf-8")
        stdout.write("    1       -7.500      0.000      0.000\n")
        stdout.flush()
        return SimpleNamespace(returncode=0)

    return run


def test_auto_mode_without_vina_fails_closed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path)
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "")

    with pytest.raises(ReverseDesignError, match="Vina executable is required"):
        redock_candidates(
            seed=seed,
            selected_for_vina_csv=selected,
            out_csv=round_dir / "redocking_results.csv",
            out_dir=round_dir / "redocking",
            mode="auto",
            job_manifest_path=pair_dir / "vina_job_manifest.json",
        )

    assert not (pair_dir / "vina_job_manifest.json").exists()


def test_parent_reference_is_real_scoring_but_not_a_generated_candidate(tmp_path, monkeypatch):
    seed, pair_dir, round_dir, selected = _case(tmp_path, generation_backend="parent_reference")
    selected_rows = read_rows(selected)
    selected_rows[0]["job_role"] = "parent_baseline"
    write_rows(selected, selected_rows, SELECTED_FIELDS + ["job_role"])
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "vina")
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run", _successful_vina([]))
    rows = redock_candidates(seed=seed, selected_for_vina_csv=selected, out_csv=round_dir / "result.csv",
        out_dir=round_dir / "redocking", mode="vina", job_manifest_path=pair_dir / "vina_job_manifest.json")
    assert rows[0]["job_status"] == "success" and rows[0]["new_score"] == -7.5
    assert rows[0]["execution_mode"] == "reference" and rows[0]["status"] == "reference_only"
    assert not rows[0]["accepted"]
    assert count_vina_jobs(load_vina_job_manifest(pair_dir / "vina_job_manifest.json")) == 1


def test_simulated_scoring_is_isolated_and_never_accepted(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path, generation_backend="deepfrag2")
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "")
    output = round_dir / "simulation_redocking_results.csv"
    rows = redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=output,
        out_dir=round_dir / "simulation_redocking",
        mode="dry_run",
        improvement_margin_kcal=0.1,
        job_manifest_path=pair_dir / "vina_job_manifest.json",
    )
    _, accepted = compare_and_accept(
        redocking_csv=output,
        accepted_csv=round_dir / "accepted_candidates.csv",
        improvement_margin_kcal=0.1,
    )

    assert rows[0]["generation_backend"] == "deepfrag2"
    assert rows[0]["scoring_engine"] == SIMULATION_SCORING_ENGINE
    assert rows[0]["execution_mode"] == "simulation"
    assert rows[0]["status"] == "simulation_only"
    assert rows[0]["vina_pose_file"] == ""
    assert rows[0]["simulation_artifact_file"]
    assert not accepted
    assert read_rows(round_dir / "accepted_candidates.csv") == []
    assert count_vina_jobs(load_vina_job_manifest(pair_dir / "vina_job_manifest.json")) == 0


def test_simulated_generation_with_real_vina_is_not_accepted(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path, generation_backend="dry_run")
    calls: list[int] = []
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "vina")
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run", _successful_vina(calls))
    output = round_dir / "redocking_results.csv"
    rows = redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=output,
        out_dir=round_dir / "redocking",
        mode="vina",
        improvement_margin_kcal=0.1,
        job_manifest_path=pair_dir / "vina_job_manifest.json",
    )
    _, accepted = compare_and_accept(
        redocking_csv=output,
        accepted_csv=round_dir / "accepted_candidates.csv",
        improvement_margin_kcal=0.1,
    )

    assert len(calls) == 1
    assert rows[0]["scoring_engine"] == "vina"
    assert rows[0]["execution_mode"] == "simulation"
    assert rows[0]["fallback_reason"] == "deepfrag2_runtime_failure"
    assert not accepted


def test_production_vina_job_is_accepted_and_resumed_from_manifest(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path, generation_backend="deepfrag2", count=2)
    calls: list[int] = []
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "vina")
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run", _successful_vina(calls))
    output = round_dir / "redocking_results.csv"
    first = redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=output,
        out_dir=round_dir / "redocking",
        mode="vina",
        max_jobs=2,
        improvement_margin_kcal=0.8,
        job_manifest_path=pair_dir / "vina_job_manifest.json",
    )
    second = redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=output,
        out_dir=round_dir / "redocking",
        mode="vina",
        max_jobs=0,
        improvement_margin_kcal=0.8,
        job_manifest_path=pair_dir / "vina_job_manifest.json",
    )
    _, accepted = compare_and_accept(
        redocking_csv=output,
        accepted_csv=round_dir / "accepted_candidates.csv",
        improvement_margin_kcal=0.8,
    )
    manifest = load_vina_job_manifest(pair_dir / "vina_job_manifest.json")

    assert len(calls) == 2
    assert len(first) == len(second) == 2
    assert count_vina_jobs(manifest) == 2
    assert all(row["execution_mode"] == "production" for row in second)
    assert len(accepted) == 2
    assert remaining_vina_job_budget(
        max_per_seed_pair=3,
        max_total=10,
        used_for_seed_pair=count_vina_jobs(manifest),
        used_total=2,
        requested=2,
    ) == 1


def test_failed_and_timed_out_vina_attempts_still_consume_budget(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path, count=2)
    calls: list[int] = []

    def fail_then_timeout(cmd, *, text, stdout, stderr, timeout):
        calls.append(1)
        if len(calls) == 1:
            return SimpleNamespace(returncode=2)
        raise subprocess.TimeoutExpired(cmd=cmd, timeout=timeout)

    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "vina")
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run", fail_then_timeout)
    rows = redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=round_dir / "redocking_results.csv",
        out_dir=round_dir / "redocking",
        mode="vina",
        max_jobs=2,
        job_manifest_path=pair_dir / "vina_job_manifest.json",
    )
    manifest = load_vina_job_manifest(pair_dir / "vina_job_manifest.json")

    assert [row["job_status"] for row in rows] == ["failed", "timeout"]
    assert count_vina_jobs(manifest) == 2
    assert remaining_vina_job_budget(
        max_per_seed_pair=2,
        max_total=10,
        used_for_seed_pair=2,
        used_total=2,
        requested=2,
    ) == 0
    seed["pair_dir"] = str(pair_dir)
    qc = summarize_reverse_design(
        out_dir=tmp_path,
        environment={"deepfrag2_env_ok": True},
        selected_seeds=[seed],
        improvement_margin_kcal=1.0,
        max_seed_pairs=1,
        max_rounds=1,
        backend_name="deepfrag2",
    )
    assert qc["status"] == "failed"
    assert qc["stage_complete"] is False
    assert qc["valid_result"] is False


def test_running_manifest_job_recovers_as_interrupted_without_duplicate_attempt(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path)
    manifest_path = pair_dir / "vina_job_manifest.json"
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "vina")

    def crash_after_reservation(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(
        "modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run",
        crash_after_reservation,
    )
    with pytest.raises(KeyboardInterrupt):
        redock_candidates(
            seed=seed,
            selected_for_vina_csv=selected,
            out_csv=round_dir / "redocking_results.csv",
            out_dir=round_dir / "redocking",
            mode="vina",
            max_jobs=1,
            job_manifest_path=manifest_path,
        )

    def unexpected_run(*args, **kwargs):
        raise AssertionError("recovery must not duplicate a previously reserved Vina attempt")

    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run", unexpected_run)
    rows = redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=round_dir / "redocking_results.csv",
        out_dir=round_dir / "redocking",
        mode="vina",
        max_jobs=1,
        job_manifest_path=manifest_path,
    )

    assert rows[0]["job_status"] == "interrupted"
    assert rows[0]["status"] == "failed"
    assert count_vina_jobs(load_vina_job_manifest(manifest_path)) == 1


def test_changed_vina_inputs_get_new_fingerprint_and_do_not_reuse_old_score(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path)
    calls: list[int] = []
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "vina")
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run", _successful_vina(calls))
    arguments = {
        "seed": seed,
        "selected_for_vina_csv": selected,
        "out_csv": round_dir / "redocking_results.csv",
        "out_dir": round_dir / "redocking",
        "mode": "vina",
        "max_jobs": 1,
        "job_manifest_path": pair_dir / "vina_job_manifest.json",
    }

    results = [redock_candidates(**arguments)[0]]
    candidate_path = Path(read_rows(selected)[0]["candidate_pdbqt"])
    candidate_path.write_text("REMARK changed ligand\n", encoding="utf-8")
    results.append(redock_candidates(**arguments)[0])
    Path(seed["prepared_receptor_pdbqt"]).write_text("REMARK changed receptor\n", encoding="utf-8")
    results.append(redock_candidates(**arguments)[0])
    box_path = Path(seed["prepared_pocket_box_json"])
    box = json.loads(box_path.read_text(encoding="utf-8"))
    box["center_x"] = 1
    box_path.write_text(json.dumps(box), encoding="utf-8")
    results.append(redock_candidates(**arguments)[0])
    seed["exhaustiveness"] = 12
    results.append(redock_candidates(**arguments)[0])

    manifest = load_vina_job_manifest(pair_dir / "vina_job_manifest.json")
    assert len(calls) == 5
    assert count_vina_jobs(manifest) == 5
    assert len({row["job_id"] for row in results}) == 5
    assert len({row["input_fingerprint"] for row in results}) == 5
    assert all("|fp:" in row["job_id"] for row in results)
    assert len({row["vina_pose_file"] for row in results}) == 5


def test_global_manifest_count_and_budget_apply_across_seed_pairs(tmp_path: Path) -> None:
    for pair_index, job_count in ((1, 2), (2, 1)):
        pair_dir = tmp_path / f"pair_{pair_index}"
        pair_dir.mkdir()
        (pair_dir / "vina_job_manifest.json").write_text(
            json.dumps({
                "contract_version": "vina_jobs.v1",
                "seed_pair_id": f"seed-{pair_index}",
                "jobs": [
                    {
                        "job_id": f"seed-{pair_index}|r1|cand-{job_index}|vina",
                        "counts_toward_vina_budget": True,
                    }
                    for job_index in range(job_count)
                ],
            }),
            encoding="utf-8",
        )

    used_total = count_vina_jobs_in_tree(tmp_path)
    assert used_total == 3
    assert remaining_vina_job_budget(
        max_per_seed_pair=3,
        max_total=4,
        used_for_seed_pair=1,
        used_total=used_total,
        requested=2,
    ) == 1


def test_summary_marks_simulation_invalid_and_keeps_accepted_file_empty(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path, generation_backend="deepfrag2")
    seed["pair_dir"] = str(pair_dir)
    write_rows(
        round_dir / "generated_raw.csv",
        [{"candidate_id": "cand_1", "seed_pair_id": "seed", "generation_backend": "deepfrag2", "execution_mode": "production", "fallback_reason": ""}],
        ["candidate_id", "seed_pair_id", "generation_backend", "execution_mode", "fallback_reason"],
    )
    write_rows(
        round_dir / "generated_filtered.csv",
        [{"candidate_id": "cand_1", "filter_status": "pass", "canonical_smiles": "CCO", "generation_backend": "deepfrag2", "execution_mode": "production", "fallback_reason": ""}],
        ["candidate_id", "filter_status", "canonical_smiles", "generation_backend", "execution_mode", "fallback_reason"],
    )
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "")
    simulation_csv = round_dir / "simulation_redocking_results.csv"
    redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=simulation_csv,
        out_dir=round_dir / "simulation_redocking",
        mode="dry_run",
        max_jobs=1,
        job_manifest_path=pair_dir / "vina_job_manifest.json",
    )
    compare_and_accept(
        redocking_csv=simulation_csv,
        accepted_csv=round_dir / "accepted_candidates.csv",
    )
    qc = summarize_reverse_design(
        out_dir=tmp_path,
        environment={"deepfrag2_env_ok": True},
        selected_seeds=[seed],
        improvement_margin_kcal=1.0,
        max_seed_pairs=1,
        max_rounds=1,
        backend_name="deepfrag2",
    )

    assert qc["status"] == "simulation_only"
    assert qc["execution_mode"] == "simulation"
    assert qc["valid_result"] is False
    assert qc["n_accepted"] == 0
    assert read_rows(tmp_path / "reverse_design_accepted_candidates.csv") == []
    assert read_rows(tmp_path / "reverse_design_simulation_candidates.csv")


def test_summary_no_scored_candidate_uses_explicit_no_result(tmp_path: Path) -> None:
    pair_dir = tmp_path / "pair_seed"
    pair_dir.mkdir()
    qc = summarize_reverse_design(
        out_dir=tmp_path,
        environment={"deepfrag2_env_ok": True},
        selected_seeds=[{"seed_pair_id": "seed", "pair_dir": str(pair_dir)}],
        improvement_margin_kcal=1.0,
        max_seed_pairs=1,
        max_rounds=1,
        backend_name="deepfrag2",
    )

    assert qc["status"] == "no_result"
    assert qc["terminal_state"] == "completed"
    assert qc["valid_result"] is False


def test_summary_formal_score_below_threshold_is_valid_no_result(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seed, pair_dir, round_dir, selected = _case(tmp_path)
    seed["pair_dir"] = str(pair_dir)
    calls: list[int] = []
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.find_executable", lambda _: "vina")
    monkeypatch.setattr("modules.reverse_design_after_docking.scripts.redock_candidates.subprocess.run", _successful_vina(calls))
    output = round_dir / "redocking_results.csv"
    redock_candidates(
        seed=seed,
        selected_for_vina_csv=selected,
        out_csv=output,
        out_dir=round_dir / "redocking",
        mode="vina",
        improvement_margin_kcal=2.0,
        job_manifest_path=pair_dir / "vina_job_manifest.json",
    )
    compare_and_accept(
        redocking_csv=output,
        accepted_csv=round_dir / "accepted_candidates.csv",
        improvement_margin_kcal=2.0,
    )
    qc = summarize_reverse_design(
        out_dir=tmp_path,
        environment={"deepfrag2_env_ok": True},
        selected_seeds=[seed],
        improvement_margin_kcal=2.0,
        max_seed_pairs=1,
        max_rounds=1,
        backend_name="deepfrag2",
    )

    assert qc["status"] == "no_result"
    assert qc["terminal_state"] == "completed"
    assert qc["stage_complete"] is True
    assert qc["valid_result"] is True
    assert qc["n_accepted"] == 0
