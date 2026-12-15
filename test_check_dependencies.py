from __future__ import annotations

from pathlib import Path

from modules.docking.scripts.check_dependencies import diagnose


def test_dependency_diagnostic_fields(tmp_path: Path) -> None:
    diagnostic = diagnose(output_dir=tmp_path, write=True)
    assert (tmp_path / "dependency_diagnostic.json").exists()
    for field in [
        "python_version",
        "platform",
        "rdkit_import_ok",
        "meeko_import_ok",
        "vina_cli_ok",
        "pandas_import_ok",
        "requests_import_ok",
        "biopython_import_ok",
        "mk_prepare_receptor_cli_ok",
        "pdb2pqr_cli_ok",
        "propka_available",
        "protonation_backend_available",
        "prepare_receptor4_cli_ok",
        "autodocktools_available",
        "mgltools_available",
        "adfr_available",
        "blocking_missing_dependencies",
        "optional_missing_dependencies",
        "install_suggestions",
    ]:
        assert field in diagnostic
    assert not any("prepare_receptor4.py" in item for item in diagnostic["blocking_missing_dependencies"])
    assert not any("ADFR" in item for item in diagnostic["blocking_missing_dependencies"])
