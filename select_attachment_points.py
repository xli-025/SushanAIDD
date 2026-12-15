from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from rdkit import Chem

from .common import ensure_dir, write_rows


ATTACHMENT_FIELDS = [
    "seed_pair_id",
    "attachment_id",
    "atom_index",
    "atom_name",
    "x",
    "y",
    "z",
    "attachment_xyz",
    "selection_score",
    "selection_reason",
    "is_fallback",
]


def _load_first_mol(path: Path) -> Chem.Mol | None:
    if not path.exists():
        return None
    supplier = Chem.SDMolSupplier(str(path), removeHs=False)
    for mol in supplier:
        if mol is not None and mol.GetNumConformers() > 0:
            return mol
    return None


def _receptor_coords(path: Path) -> list[tuple[float, float, float]]:
    coords: list[tuple[float, float, float]] = []
    if not path.exists():
        return coords
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip() if len(line) >= 78 else line[12:16].strip()[0]
        if element.upper().startswith("H"):
            continue
        try:
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            continue
    return coords


def _min_distance(point: tuple[float, float, float], coords: list[tuple[float, float, float]]) -> float | None:
    if not coords:
        return None
    x, y, z = point
    return min(math.sqrt((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2) for cx, cy, cz in coords)


def select_attachment_points(
    *,
    seed_pair_id: str,
    parent_ligand_sdf: Path,
    receptor_pdb: Path,
    out_csv: Path,
    top_k: int = 3,
    exclude_ring_atoms: bool = True,
    fallback_allow_ring_atoms: bool = True,
    min_receptor_distance: float = 2.5,
    max_receptor_distance: float = 6.0,
) -> list[dict[str, Any]]:
    ensure_dir(out_csv.parent)
    mol = _load_first_mol(parent_ligand_sdf)
    if mol is None:
        write_rows(out_csv, [], ATTACHMENT_FIELDS)
        return []
    conf = mol.GetConformer()
    receptor = _receptor_coords(receptor_pdb)
    ring_info = mol.GetRingInfo()

    def build_candidates(allow_ring: bool) -> list[dict[str, Any]]:
        candidates: list[dict[str, Any]] = []
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 1:
                continue
            atom_index = atom.GetIdx()
            is_ring = ring_info.NumAtomRings(atom_index) > 0
            if is_ring and exclude_ring_atoms and not allow_ring:
                continue
            if atom.GetDegree() >= 4 or abs(atom.GetFormalCharge()) > 1:
                continue
            pos = conf.GetAtomPosition(atom_index)
            point = (float(pos.x), float(pos.y), float(pos.z))
            distance = _min_distance(point, receptor)
            distance_score = 0.0
            reason = []
            if distance is None:
                reason.append("no_receptor_coords")
            elif min_receptor_distance <= distance <= max_receptor_distance:
                distance_score = 3.0 - abs(distance - 4.0) * 0.3
                reason.append(f"distance_in_window={distance:.2f}")
            else:
                distance_score = -min(abs(distance - min_receptor_distance), abs(distance - max_receptor_distance)) * 0.2
                reason.append(f"distance_outside_window={distance:.2f}")
            terminal_score = 1.0 if atom.GetDegree() <= 1 else 0.0
            non_ring_score = 1.0 if not is_ring else -0.5
            hetero_penalty = -0.2 if atom.GetAtomicNum() not in {6, 7, 8, 16} else 0.0
            score = round(distance_score + terminal_score + non_ring_score + hetero_penalty, 4)
            if atom.GetDegree() <= 1:
                reason.append("terminal_or_side_chain_like")
            if is_ring:
                reason.append("ring_fallback")
            candidates.append(
                {
                    "seed_pair_id": seed_pair_id,
                    "atom_index": atom_index,
                    "atom_name": atom.GetSymbol(),
                    "x": round(point[0], 4),
                    "y": round(point[1], 4),
                    "z": round(point[2], 4),
                    "selection_score": score,
                    "selection_reason": ";".join(reason),
                    "is_fallback": bool(allow_ring and is_ring),
                }
            )
        return candidates

    candidates = build_candidates(False)
    if not candidates and fallback_allow_ring_atoms:
        candidates = build_candidates(True)
    candidates.sort(key=lambda row: float(row["selection_score"]), reverse=True)
    rows = []
    for index, row in enumerate(candidates[:top_k], start=1):
        xyz_str = f"{row['x']},{row['y']},{row['z']}"
        rows.append({**row, "attachment_id": f"att_{index:02d}", "attachment_xyz": xyz_str})
    write_rows(out_csv, rows, ATTACHMENT_FIELDS)
    return rows
