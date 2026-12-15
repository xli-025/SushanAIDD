from __future__ import annotations

import csv
from pathlib import Path

from modules.docking.scripts.run_from_network import (
    network_ligands_to_input,
    select_scientific_receptors_from_candidates,
    write_selected_targets,
)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return [{key: value for key, value in row.items()} for row in csv.DictReader(f)]


def write_csv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def test_network_bridge_writes_selected_tracking_files(tmp_path: Path) -> None:
    core_dir = tmp_path / "network" / "07_core_targets"
    write_csv(
        core_dir / "docking_ligands.csv",
        [
            {
                "contract_version": "docking_ligands.v2",
                "selection_status": "selected",
                "ligand_id": "lig1",
                "source_ingredient_names": "Ligand One",
                "pubchem_cid": "123",
                "canonical_smiles": "CCO",
                "isomeric_smiles": "CCO",
                "inchikey": "IK1",
                "compound_target_count": "9",
            },
            {
                "contract_version": "docking_ligands.v2",
                "selection_status": "selected",
                "ligand_id": "lig2",
                "source_ingredient_names": "Ligand Two",
                "pubchem_cid": "456",
                "canonical_smiles": "c1ccccc1",
                "isomeric_smiles": "c1ccccc1",
                "inchikey": "IK2",
                "compound_target_count": "8",
            },
        ],
        ["contract_version", "selection_status", "ligand_id", "source_ingredient_names", "pubchem_cid", "canonical_smiles", "isomeric_smiles", "inchikey", "compound_target_count"],
    )
    write_csv(
        core_dir / "docking_targets.csv",
        [
            {
                "target_gene": "ESR1",
                "uniprot_id": "P03372",
                "recommended_for_docking": "true",
                "core_rank": "1",
                "disease_association_score": "0.91",
            }
        ],
        ["target_gene", "uniprot_id", "recommended_for_docking", "core_rank", "disease_association_score"],
    )

    manifest_dir = tmp_path / "bridge" / "00_input_manifest"
    network_ligands_to_input(
        tmp_path / "network",
        manifest_dir / "network_ligands_input.csv",
        manifest_dir / "selected_ligands.csv",
        max_ligands=1,
    )
    write_selected_targets(
        tmp_path / "network",
        manifest_dir / "selected_targets.csv",
        max_targets=1,
        max_candidates_per_target=3,
    )

    selected_ligands = read_rows(manifest_dir / "selected_ligands.csv")
    selected_targets = read_rows(manifest_dir / "selected_targets.csv")
    assert len(selected_ligands) == 1
    assert selected_ligands[0]["ligand_id"] == "lig1"
    assert selected_ligands[0]["original_rank"] == "1"
    assert selected_ligands[0]["selected_for_docking"] == "True"
    assert selected_ligands[0]["contract_version"] == "docking_ligands.v2"
    assert selected_ligands[0]["selection_status"] == "selected"
    assert selected_targets[0]["target_gene"] == "ESR1"
    assert selected_targets[0]["original_score"] == "0.91"
    assert selected_targets[0]["max_candidates_per_target"] == "3"


def test_multi_pdb_retry_selects_second_scientific_candidate(tmp_path: Path, monkeypatch) -> None:
    structure_qc = tmp_path / "target_structure_selection_qc.csv"
    write_csv(
        structure_qc,
        [
            {
                "target_gene": "TGT",
                "uniprot_id": "P00001",
                "original_rank": "1",
                "original_score": "0.9",
                "candidate_index": "1",
                "pdb_id": "BAD1",
                "chain_id": "A",
                "candidate_source": "rcsb",
                "local_structure_file": "/tmp/bad1.pdb",
                "reference_ligand_id": "LIG",
                "reference_ligand_count": "1",
                "selection_status": "candidate_has_reference_ligand",
            },
            {
                "target_gene": "TGT",
                "uniprot_id": "P00001",
                "original_rank": "1",
                "original_score": "0.9",
                "candidate_index": "2",
                "pdb_id": "GOOD2",
                "chain_id": "A",
                "candidate_source": "rcsb",
                "local_structure_file": "/tmp/good2.pdb",
                "reference_ligand_id": "LIG",
                "reference_ligand_count": "1",
                "selection_status": "candidate_has_reference_ligand",
            },
        ],
        [
            "target_gene",
            "uniprot_id",
            "original_rank",
            "original_score",
            "candidate_index",
            "pdb_id",
            "chain_id",
            "candidate_source",
            "local_structure_file",
            "reference_ligand_id",
            "reference_ligand_count",
            "selection_status",
        ],
    )

    def fake_prepare_candidate_receptor(*, candidate: dict[str, str], out_dir: Path, ph: float = 7.4) -> dict[str, object]:
        if candidate["pdb_id"] == "GOOD2":
            return {
                "receptor": {
                    "preparation_status": "success",
                    "protonation_status": "success",
                    "backend_used": "meeko",
                    "charge_sanity_status": "ok",
                    "usable_for_scientific_ranking": "true",
                },
                "boxes": [{"binding_site_status": "defined"}],
                "binding_site_status": "defined",
                "usable_for_scientific_ranking": True,
            }
        return {
            "receptor": {
                "preparation_status": "success",
                "protonation_status": "success",
                "backend_used": "openbabel",
                "charge_sanity_status": "zero_charge_warning",
                "usable_for_scientific_ranking": "false",
            },
            "boxes": [{"binding_site_status": "defined"}],
            "binding_site_status": "defined",
            "usable_for_scientific_ranking": False,
        }

    monkeypatch.setattr(
        "modules.docking.scripts.run_from_network.prepare_candidate_receptor",
        fake_prepare_candidate_receptor,
    )
    selected = select_scientific_receptors_from_candidates(
        structure_qc=structure_qc,
        out_dir=tmp_path / "bridge",
        max_candidates_per_target=3,
    )

    assert selected[0]["pdb_id"] == "GOOD2"
    qc_rows = read_rows(tmp_path / "bridge" / "01_target_structures" / "target_structure_selection_qc.csv")
    first = next(row for row in qc_rows if row["pdb_id"] == "BAD1")
    second = next(row for row in qc_rows if row["pdb_id"] == "GOOD2")
    assert first["rejection_reason"] == "not_scientific_usable"
    assert first["selected_final"] == "False"
    assert second["selected_final"] == "True"
    assert second["usable_for_scientific_ranking"] == "true"
