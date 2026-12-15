import pytest
from rdkit import Chem
from modules.docking.scripts import receptor_identity as identity
from modules.docking.scripts.prepare_receptors import COFACTOR_NAMES
from modules.docking.scripts.standardize_ligands import standardize_ligand_row


def test_pparg_uses_author_D_not_label_B_or_rxra_A(tmp_path, monkeypatch):
    def data(kind, key, cache):
        if kind == "entry":
            return {"rcsb_entry_container_identifiers": {"polymer_entity_ids": ["1", "2"]}}
        if kind == "polymer_entity":
            target = key.endswith("/2")
            return {"rcsb_polymer_entity_container_identifiers": {
                "reference_sequence_identifiers": [{"database_name": "UniProt", "database_accession": "P37231" if target else "P19793"}],
                "asym_ids": ["B" if target else "A"], "auth_asym_ids": ["D" if target else "A"]}}
        return {"rcsb_polymer_entity_instance_container_identifiers": {"entity_id": "2", "auth_asym_id": "D"}}
    monkeypatch.setattr(identity, "_data", data)
    result = identity.target_chains("1FM9", "P37231", tmp_path)
    assert set(result) == {"D"}
    assert result["D"]["label_asym_id"] == "B"


def test_explicit_cofactor_and_known_mutant(tmp_path):
    assert "COH" in COFACTOR_NAMES
    with pytest.raises(ValueError, match="not_wild_type"):
        identity.target_chains("1PME", "P28482", tmp_path)


def test_identity_conflict_is_not_name_based():
    row = standardize_ligand_row({"ligand_id": "x", "compound_name": "Quercetin", "canonical_smiles": "CCO",
        "inchikey": "REFJWTPEDVJJIY-UHFFFAOYSA-N"}, fetch_pubchem=False)
    assert row["identity_status"] == "conflict" and row["ligand_preparation_eligibility"] == "skipped"
    alias = standardize_ligand_row({"ligand_id": "x", "compound_name": "arbitrary alias", "canonical_smiles": "CCO",
        "inchikey": Chem.MolToInchiKey(Chem.MolFromSmiles("CCO"))}, fetch_pubchem=False)
    assert alias["ligand_preparation_eligibility"] == "eligible"


def test_missing_tool_is_failure_not_legal_empty(tmp_path, monkeypatch):
    from modules.docking.scripts import run_from_network as bridge
    monkeypatch.setattr(bridge, "diagnose", lambda **kwargs: {"blocking_missing_dependencies": ["vina missing"]})
    with pytest.raises(bridge.DockingError, match="docking_dependency_failure"):
        bridge.run_from_network(network_run_dir=tmp_path, out_dir=tmp_path / "dock")
    assert not (tmp_path / "dock" / "docking_no_result.json").exists()
