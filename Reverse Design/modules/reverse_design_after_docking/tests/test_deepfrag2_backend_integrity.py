from __future__ import annotations

import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from modules.reverse_design_after_docking.backends.deepfrag2_backend import DeepFrag2Backend


def _inputs(tmp_path: Path) -> tuple[dict[str, str], Path]:
    receptor = tmp_path / "receptor.pdb"
    ligand = tmp_path / "ligand.sdf"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligand.write_text("MOL\n", encoding="utf-8")
    return {
        "seed_pair_id": "seed",
        "prepared_receptor_pdb": str(receptor),
        "parent_best_pose_sdf": str(ligand),
    }, tmp_path / "output"


def _patch_backend(monkeypatch: pytest.MonkeyPatch, run) -> DeepFrag2Backend:
    backend = DeepFrag2Backend()
    monkeypatch.setattr(backend, "_find_python_and_script", lambda: (Path("python"), Path("deepfrag2")))
    monkeypatch.setattr("modules.reverse_design_after_docking.backends.deepfrag2_backend.subprocess.run", run)
    return backend


def test_nonzero_deepfrag2_does_not_parse_stale_fixed_tsv(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seed, out_dir = _inputs(tmp_path)
    out_dir.mkdir()
    stale = out_dir / "df2_seed_att_r1.tsv"
    stale.write_text("SMILES\tScore\nCC\t0.9\n", encoding="utf-8")
    attempted_outputs: list[Path] = []

    def nonzero(cmd, **kwargs):
        attempted_outputs.append(Path(cmd[cmd.index("--out") + 1]))
        return SimpleNamespace(returncode=2, stderr="failed")

    backend = _patch_backend(monkeypatch, nonzero)
    rows = backend.generate_fragments(
        seed=seed,
        round_id=1,
        attachment_points=[{"attachment_id": "att", "attachment_xyz": "1,2,3"}],
        out_dir=out_dir,
    )

    assert rows == []
    assert attempted_outputs[0] != stale.resolve()
    assert stale.exists()
    assert not attempted_outputs[0].exists()


@pytest.mark.parametrize("behavior", ["missing", "empty", "no_valid_rows", "timeout"])
def test_deepfrag2_rejects_non_current_or_invalid_output(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    behavior: str,
) -> None:
    seed, out_dir = _inputs(tmp_path)

    def run(cmd, **kwargs):
        output = Path(cmd[cmd.index("--out") + 1])
        if behavior == "timeout":
            output.write_text("SMILES\tScore\nCC\t0.9\n", encoding="utf-8")
            raise subprocess.TimeoutExpired(cmd=cmd, timeout=600)
        if behavior == "empty":
            output.touch()
        elif behavior == "no_valid_rows":
            output.write_text("SMILES\tScore\n\t0.9\n", encoding="utf-8")
        return SimpleNamespace(returncode=0, stderr="")

    backend = _patch_backend(monkeypatch, run)
    rows = backend.generate_fragments(
        seed=seed,
        round_id=1,
        attachment_points=[{"attachment_id": "att", "attachment_xyz": "1,2,3"}],
        out_dir=out_dir,
    )

    assert rows == []
    assert not list(out_dir.glob("*.tsv"))


def test_successful_deepfrag2_parses_only_unique_current_output(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seed, out_dir = _inputs(tmp_path)
    output_paths: list[Path] = []

    def success(cmd, **kwargs):
        output = Path(cmd[cmd.index("--out") + 1])
        output_paths.append(output)
        output.write_text("SMILES\tScore\nCCO\t0.9\n", encoding="utf-8")
        return SimpleNamespace(returncode=0, stderr="")

    backend = _patch_backend(monkeypatch, success)
    rows = backend.generate_fragments(
        seed=seed,
        round_id=1,
        attachment_points=[{"attachment_id": "att", "attachment_xyz": "1,2,3"}],
        out_dir=out_dir,
    )

    assert len(rows) == 1
    assert rows[0]["fragment_smiles"] == "CCO"
    assert Path(rows[0]["raw_output_path"]) == output_paths[0]
    assert output_paths[0].name.startswith("df2_seed_att_r1_")
