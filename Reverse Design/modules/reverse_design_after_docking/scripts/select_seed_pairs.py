from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .common import (
    ensure_dir,
    parse_box,
    read_json,
    read_rows,
    resolve_path,
    slugify,
    to_float,
    truthy,
    write_json,
    write_rows,
)


SEED_FIELDS = [
    "seed_pair_id",
    "pair_id",
    "target_id",
    "gene_symbol",
    "ligand_id",
    "ligand_name",
    "smiles",
    "old_score",
    "receptor_pdb",
    "receptor_pdbqt",
    "parent_ligand_pdbqt",
    "best_pose_sdf",
    "best_pose_pdbqt",
    "box_json",
    "box_id",
    "exhaustiveness",
    "num_modes",
    "energy_range",
    "scoring_function",
    "random_seed",
    "usable_for_scientific_ranking",
    "source",
    "selection_reason",
    "docking_run_dir",
    "comparison_protocol_id", "comparison_protocol", "ligand_ph_requested", "parent_protonation_status",
]


def _load_manifest(dock_dir: Path) -> dict[str, Any]:
    for name in [
        "00_input_manifest/docking_input_manifest.json",
        "00_input_manifest/network_docking_manifest.json",
        "docking_input_manifest.json",
    ]:
        path = dock_dir / name
        if path.exists():
            return read_json(path)
    return {"pairs": []}


def _map_by(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row.get(key, ""): row for row in rows if row.get(key, "")}


def _match_receptor_pdb(dock_dir: Path, pair: dict[str, Any]) -> str:
    receptor_qc = read_rows(dock_dir / "02_receptor_prepared" / "receptor_preparation_qc.csv")
    receptor_pdbqt = str(pair.get("receptor_pdbqt", ""))
    resolved_pdbqt = str(resolve_path(receptor_pdbqt, dock_dir=dock_dir)) if receptor_pdbqt else ""
    for row in receptor_qc:
        prepared = str(resolve_path(row.get("prepared_receptor_pdbqt", ""), dock_dir=dock_dir))
        same_path = resolved_pdbqt and prepared == resolved_pdbqt
        same_target = row.get("target_gene", "") == str(pair.get("target_gene", ""))
        same_pdb = row.get("pdb_id", "") == str(pair.get("pdb_id", ""))
        same_chain = row.get("chain_id", "") == str(pair.get("chain_id", ""))
        if same_path or (same_target and same_pdb and same_chain):
            if not row.get("cleaned_receptor_pdb"):
                continue
            candidate = resolve_path(row.get("cleaned_receptor_pdb", ""), dock_dir=dock_dir)
            if candidate.exists():
                return str(candidate)
    pdbqt = resolve_path(receptor_pdbqt, dock_dir=dock_dir)
    guessed = pdbqt.parent.parent / "cleaned_pdb" / f"{pdbqt.stem}.pdb" if pdbqt else Path("")
    return str(guessed) if guessed.exists() else ""


def _match_ligand_sdf(dock_dir: Path, ligand_id: str) -> str:
    raw = dock_dir / "03_ligand_prepared" / "raw_sdf" / f"{slugify(ligand_id)}.sdf"
    if raw.exists():
        return str(raw.resolve())
    combined = dock_dir / "03_ligand_prepared" / "ligands.sdf"
    return str(combined.resolve()) if combined.exists() else ""


def _score_rows(dock_dir: Path) -> list[dict[str, str]]:
    for name in [
        "08_docking/docking_results.csv",
        "docking_results.csv",
        "06_scores/docking_scores_ranked.csv",
        "06_scores/docking_pair_qc.csv",
    ]:
        rows = read_rows(dock_dir / name)
        if rows:
            return rows
    return []


def _best_score(row: dict[str, str]) -> float | None:
    return to_float(row.get("vina_score") or row.get("best_score") or row.get("score"))


def _selected_pose(row: dict[str, str]) -> str:
    return row.get("best_pose_pdbqt") or row.get("pose_file") or ""


def select_seed_pairs(
    dock_dir: Path,
    out_dir: Path,
    *,
    vina_score_cutoff: float = -6.0,
    max_seed_pairs: int = 3,
    require_usable_for_scientific_ranking: bool = True,
    prefer_source: str = "natural_compound",
) -> list[dict[str, Any]]:
    dock_dir = dock_dir.resolve()
    out_dir = ensure_dir(out_dir)
    manifest = _load_manifest(dock_dir)
    manifest_by_pair = {str(pair.get("pair_id") or pair.get("job_id", "")): pair for pair in manifest.get("pairs", [])}
    score_rows = _score_rows(dock_dir)
    pair_qc = _map_by(read_rows(dock_dir / "06_scores" / "docking_pair_qc.csv"), "pair_id")

    seed_candidates: list[dict[str, Any]] = []
    for row in score_rows:
        pair_id = row.get("pair_id") or row.get("job_id") or ""
        pair = manifest_by_pair.get(pair_id, {})
        merged = {**pair, **pair_qc.get(pair_id, {}), **row}
        score = _best_score(merged)
        if str(merged.get("status") or "").lower() in {"failed", "error", "skipped", "timeout"}:
            continue
        if score is None or score > vina_score_cutoff:
            continue
        if require_usable_for_scientific_ranking and "usable_for_scientific_ranking" in merged:
            if not truthy(merged.get("usable_for_scientific_ranking")):
                continue
        source = str(merged.get("source", "")).strip()
        source_preferred = not source or source == prefer_source
        seed_candidates.append({"row": merged, "pair": pair, "score": score, "source_preferred": source_preferred})

    seed_candidates.sort(key=lambda item: (not item["source_preferred"], item["score"]))
    selected: list[dict[str, Any]] = []
    box_dir = ensure_dir(out_dir / "box_json")
    for index, item in enumerate(seed_candidates[:max_seed_pairs], start=1):
        merged = item["row"]
        pair = item["pair"]
        pair_id = str(merged.get("pair_id") or pair.get("pair_id") or f"{merged.get('target_gene')}__{merged.get('ligand_id')}")
        target = str(merged.get("target_id") or merged.get("target_gene") or merged.get("gene_symbol") or "target")
        ligand_id = str(merged.get("ligand_id") or "ligand")
        seed_id = f"seed_{index:03d}_{slugify(target, 'target', 36)}_{slugify(ligand_id, 'ligand', 48)}"
        box = parse_box(pair.get("box") or merged.get("box_json"))
        if not box and merged.get("box_id"):
            box = {"box_id": merged.get("box_id")}
        box_json = box_dir / f"{seed_id}_box.json"
        write_json(box_json, box)
        vina_params = pair.get("vina_params") or {}
        if merged.get("effective_vina_params"):
            vina_params = json.loads(merged["effective_vina_params"])
        best_pose_pdbqt = resolve_path(_selected_pose(merged), dock_dir=dock_dir)
        ligand_sdf = _match_ligand_sdf(dock_dir, ligand_id)
        selected.append(
            {
                "seed_pair_id": seed_id,
                "pair_id": pair_id,
                "target_id": target,
                "gene_symbol": str(merged.get("gene_symbol") or merged.get("target_gene") or target),
                "ligand_id": ligand_id,
                "ligand_name": str(merged.get("ligand_name") or merged.get("compound_name") or ligand_id),
                "smiles": str(
                    merged.get("smiles")
                    or merged.get("isomeric_smiles")
                    or merged.get("canonical_smiles")
                    or ""
                ),
                "old_score": item["score"],
                "comparison_protocol_id": merged.get("comparison_protocol_id", ""),
                "comparison_protocol": merged.get("comparison_protocol", ""),
                "ligand_ph_requested": (pair.get("ligand_qc_flags") or {}).get("ph_requested", ""),
                "parent_protonation_status": (pair.get("ligand_qc_flags") or {}).get("ph_protonation_status", "unknown"),
                "receptor_pdb": _match_receptor_pdb(dock_dir, pair or merged),
                "receptor_pdbqt": str(resolve_path(merged.get("receptor_pdbqt") or pair.get("receptor_pdbqt", ""), dock_dir=dock_dir)),
                "parent_ligand_pdbqt": str(resolve_path(merged.get("ligand_pdbqt") or pair.get("ligand_pdbqt", ""), dock_dir=dock_dir)),
                "best_pose_sdf": ligand_sdf,
                "best_pose_pdbqt": str(best_pose_pdbqt),
                "box_json": str(box_json),
                "box_id": str(merged.get("box_id") or pair.get("box_id") or box.get("box_id", "")),
                "exhaustiveness": vina_params.get("exhaustiveness") or merged.get("exhaustiveness") or 8,
                "num_modes": vina_params.get("num_modes") or merged.get("num_modes") or 9,
                "energy_range": vina_params.get("energy_range") or merged.get("energy_range") or 3,
                "scoring_function": merged.get("scoring_function") or "vina",
                "random_seed": vina_params.get("seed") or merged.get("random_seed") or "",
                "usable_for_scientific_ranking": merged.get("usable_for_scientific_ranking", ""),
                "source": merged.get("source") or "natural_compound",
                "selection_reason": f"vina_score <= {vina_score_cutoff}; selected by best score rank",
                "docking_run_dir": str(dock_dir),
            }
        )

    write_rows(out_dir / "selected_seed_pairs.csv", selected, SEED_FIELDS)
    if not selected:
        (out_dir / "skipped_no_seed_pairs.txt").write_text(
            f"No docking seed pairs met vina_score <= {vina_score_cutoff}.\n",
            encoding="utf-8",
        )
    (out_dir / "seed_pair_selection_context.json").write_text(
        json.dumps(
            {
                "dock_dir": str(dock_dir),
                "score_rows": len(score_rows),
                "candidate_seed_pairs": len(seed_candidates),
                "selected_seed_pairs": len(selected),
                "vina_score_cutoff": vina_score_cutoff,
                "max_seed_pairs": max_seed_pairs,
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    return selected
