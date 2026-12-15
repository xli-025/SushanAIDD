from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from modules.reverse_design_after_docking.scripts.atom_mapping import pose_to_parent
from modules.reverse_design_after_docking.scripts.assemble_candidates import attach_fragment_details
from modules.reverse_design_after_docking.scripts.prepare_candidates_for_vina import _embed
from modules.reverse_design_after_docking.scripts.compare_and_accept import compare_and_accept
from modules.reverse_design_after_docking.scripts.common import write_rows
import pytest


def test_pose_reordering_maps_back_to_smiles(tmp_path):
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(mol, randomSeed=17) == 0
    mol = Chem.RenumberAtoms(mol, [2, 0, 1] + list(range(3, mol.GetNumAtoms())))
    path = tmp_path / "pose.sdf"
    writer = Chem.SDWriter(str(path)); writer.write(mol); writer.close()
    mapping, status, reason = pose_to_parent({"smiles": "CCO", "pose_sdf_source": "obabel_pose_pdbqt_to_sdf", "parent_best_pose_sdf": str(path)})
    assert mapping[0] == 2 and status.startswith("verified")
    smiles, parent_atom, fragment_atom = attach_fragment_details("CCO", mapping[0], "C", strict=True)
    assert parent_atom == 2 and fragment_atom == 0
    assert Chem.MolToSmiles(Chem.MolFromSmiles(smiles)) == "CCOC"


def test_legacy_switch_is_independent_and_labelled(monkeypatch):
    monkeypatch.setenv("NPFLOW_ATOM_MAPPING_MODE", "legacy")
    mapping, status, reason = pose_to_parent({})
    assert not mapping and status == "legacy_disabled" and reason


def test_strict_attachment_does_not_silently_change_parent():
    with pytest.raises(ValueError, match="no_attachable_atom"):
        attach_fragment_details("CC(=O)O", 1, "C", strict=True)
    assert attach_fragment_details("CC(=O)O", 1, "C", strict=False)[1] != 1


def test_optimization_result_is_recorded():
    mol = _embed("CCO", "test")
    assert mol.GetProp("optimization_status") in {"converged", "not_converged", "exception"}


def test_unverified_legacy_baseline_cannot_claim_improvement(tmp_path):
    row = {"candidate_id": "x", "status": "success", "generation_backend": "deepfrag2", "scoring_engine": "vina",
           "execution_mode": "production", "old_score": -6, "new_score": -9, "comparison_status": "unverified_legacy_protocol"}
    write_rows(tmp_path / "scores.csv", [row], list(row))
    result, accepted = compare_and_accept(redocking_csv=tmp_path / "scores.csv", accepted_csv=tmp_path / "accepted.csv")
    assert not accepted and not result[0]["accepted"] and result[0]["score_improvement"] == ""
