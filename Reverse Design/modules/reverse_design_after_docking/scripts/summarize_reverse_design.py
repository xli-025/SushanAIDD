from __future__ import annotations

import html
from pathlib import Path
from typing import Any

from .common import ensure_dir, read_rows, to_float, truthy, write_json, write_rows
from .provenance import formal_result_eligible, join_fallback_reasons
from .redock_candidates import count_vina_jobs_in_tree
from .redock_candidates import COMPARISON_TRACE_FIELDS
from .atom_mapping import TRACE_FIELDS


RESULT_CONTRACT_VERSION = "reverse_design_result.v2"

ALL_FIELDS = [
    "candidate_id",
    "input_fingerprint",
    "seed_pair_id",
    "target_id",
    "ligand_id",
    "parent_ligand_name",
    "parent_smiles",
    "candidate_smiles",
    "generation_backend",
    "scoring_engine",
    "execution_mode",
    "fallback_reason",
    "round",
    "attachment_id",
    "fragment_smiles",
    "filter_status",
    "old_score",
    "new_score",
    "score_improvement",
    "score_threshold_met",
    "accepted",
    "confidence_level",
    "status",
    "stop_reason",
    "failure_reason",
]

ACCEPTED_FIELDS = [
    "candidate_id",
    "input_fingerprint",
    "target_id",
    "gene_symbol",
    "parent_ligand_id",
    "parent_ligand_name",
    "parent_smiles",
    "candidate_smiles",
    "generation_backend",
    "scoring_engine",
    "execution_mode",
    "fallback_reason",
    "old_score",
    "improvement_margin_kcal",
    "pass_score_cutoff",
    "new_score",
    "score_improvement",
    "qed",
    "parent_similarity",
    "heavy_atom_delta",
    "round",
    "backend",
    "accepted",
    "confidence_level",
    "stop_reason",
]

COMPARISON_FIELDS = [
    "target_id",
    "parent_ligand",
    "best_natural_score",
    "best_optimized_candidate",
    "best_optimized_score",
    "score_delta",
    "generation_backend",
    "scoring_engine",
    "execution_mode",
    "confidence_level",
    "conclusion",
]

ALL_FIELDS += TRACE_FIELDS + COMPARISON_TRACE_FIELDS
ACCEPTED_FIELDS += TRACE_FIELDS + COMPARISON_TRACE_FIELDS
COMPARISON_FIELDS += COMPARISON_TRACE_FIELDS


def _index_by(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row.get(key, ""): row for row in rows if row.get(key)}


def _best_improvement_summary(rows: list[dict[str, Any]], improvement_margin_kcal: float) -> dict[str, Any]:
    scored: list[tuple[float, dict[str, Any]]] = []
    for row in rows:
        if not formal_result_eligible(row):
            continue
        value = to_float(row.get("score_improvement"))
        if value is not None:
            scored.append((value, row))
    if not scored:
        return {
            "best_improvement_kcal": None,
            "best_improvement_status": "no_formal_redocking_result",
            "best_improvement_candidate": "",
            "best_improvement_target_id": "",
            "best_improvement_parent_ligand": "",
            "best_improvement_old_score": "",
            "best_improvement_new_score": "",
        }

    best_value, best_row = max(scored, key=lambda item: item[0])
    if truthy(best_row.get("accepted")):
        status = "accepted"
    elif best_value >= improvement_margin_kcal:
        status = "not_accepted"
    elif best_value >= 0:
        status = "below_acceptance_threshold"
    else:
        status = "worse_than_parent"

    return {
        "best_improvement_kcal": round(best_value, 4),
        "best_improvement_status": status,
        "best_improvement_candidate": best_row.get("candidate_id", ""),
        "best_improvement_target_id": best_row.get("target_id", ""),
        "best_improvement_parent_ligand": best_row.get("parent_ligand_name", ""),
        "best_improvement_old_score": best_row.get("old_score", ""),
        "best_improvement_new_score": best_row.get("new_score", ""),
    }


def _execution_mode(rows: list[dict[str, Any]]) -> str:
    modes = {str(row.get("execution_mode", "")).strip() for row in rows}
    modes.discard("")
    if not modes:
        return "not_run"
    if len(modes) == 1:
        return next(iter(modes))
    if modes <= {"production", "simulation"}:
        return "mixed"
    return "unknown"


def _terminal_contract(
    *,
    rows: list[dict[str, Any]],
    accepted_rows: list[dict[str, Any]],
    errors: list[str],
) -> dict[str, Any]:
    production_rows = [row for row in rows if formal_result_eligible(row)]
    simulation_rows = [row for row in rows if str(row.get("execution_mode", "")).strip() == "simulation"]
    failed_rows = [row for row in rows if str(row.get("status", "")).strip() == "failed"]
    valid_result = bool(production_rows)
    if errors and not valid_result:
        status = "failed"
        terminal_state = "failed"
        terminal_reason = "stage_errors_without_valid_formal_result"
    elif failed_rows and not valid_result:
        status = "failed"
        terminal_state = "failed"
        terminal_reason = "all_formal_redocking_jobs_failed"
    elif errors or failed_rows:
        status = "completed_with_failures"
        terminal_state = "partial"
        terminal_reason = "valid_formal_result_with_partial_failures"
    elif valid_result and accepted_rows:
        status = "completed"
        terminal_state = "completed"
        terminal_reason = "formal_candidate_accepted"
    elif valid_result:
        status = "no_result"
        terminal_state = "completed"
        terminal_reason = "no_candidate_met_acceptance_threshold"
    elif simulation_rows:
        status = "simulation_only"
        terminal_state = "skipped"
        terminal_reason = "simulation_not_eligible_as_formal_result"
    else:
        status = "no_result"
        terminal_state = "completed"
        terminal_reason = "no_candidate_reached_formal_redocking"
    return {
        "status": status,
        "terminal_state": terminal_state,
        "terminal_reason": terminal_reason,
        "stage_complete": terminal_state == "completed",
        "valid_result": valid_result,
        "execution_mode": _execution_mode(rows),
        "n_production_results": len(production_rows),
        "n_simulation_results": len(simulation_rows),
        "n_failed_results": len(failed_rows),
    }


def _empty_outputs(out_dir: Path) -> None:
    write_rows(out_dir / "reverse_design_all_candidates.csv", [], ALL_FIELDS)
    write_rows(out_dir / "reverse_design_accepted_candidates.csv", [], ACCEPTED_FIELDS)
    write_rows(out_dir / "reverse_design_simulation_candidates.csv", [], ALL_FIELDS)
    write_rows(out_dir / "natural_vs_optimized_comparison.csv", [], COMPARISON_FIELDS)


def summarize_reverse_design(
    *,
    out_dir: Path,
    environment: dict[str, Any],
    selected_seeds: list[dict[str, Any]],
    improvement_margin_kcal: float,
    max_seed_pairs: int,
    max_rounds: int,
    backend_name: str,
    warnings: list[str] | None = None,
    errors: list[str] | None = None,
) -> dict[str, Any]:
    out_dir = ensure_dir(out_dir)
    warnings = warnings or []
    errors = errors or []
    if not selected_seeds:
        _empty_outputs(out_dir)
        qc = {
            "contract_version": RESULT_CONTRACT_VERSION,
            "module": "reverse_design_after_docking",
            "enabled": True,
            "status": "skipped_no_seed_pairs",
            "terminal_state": "skipped",
            "terminal_reason": "no_seed_pairs_met_selection_contract",
            "stage_complete": False,
            "valid_result": False,
            "execution_mode": "not_run",
            "requested_generation_backend": backend_name,
            "generation_backends": [],
            "scoring_engines": [],
            "deepfrag2_env_ok": bool(environment.get("deepfrag2_env_ok")),
            "no_training": True,
            "vina_score_cutoff": -6.0,
            "improvement_margin_kcal": improvement_margin_kcal,
            "max_seed_pairs": max_seed_pairs,
            "max_rounds": max_rounds,
            "n_seed_pairs": 0,
            "n_raw_candidates": 0,
            "n_filtered_candidates": 0,
            "n_scoring_results": 0,
            "n_vina_jobs": 0,
            "n_production_results": 0,
            "n_simulation_results": 0,
            "n_failed_results": 0,
            "n_accepted": 0,
            "best_improvement_kcal": None,
            "best_improvement_status": "no_formal_redocking_result",
            "best_improvement_candidate": "",
            "best_improvement_target_id": "",
            "best_improvement_parent_ligand": "",
            "best_improvement_old_score": "",
            "best_improvement_new_score": "",
            "warnings": warnings,
            "errors": errors,
        }
        write_json(out_dir / "reverse_design_qc.json", qc)
        write_report(out_dir, qc, selected_seeds, [], [])
        return qc

    raw_by_id: dict[str, dict[str, str]] = {}
    filtered_by_id: dict[str, dict[str, str]] = {}
    selected_by_id: dict[str, dict[str, str]] = {}
    all_rows: list[dict[str, Any]] = []
    accepted_rows: list[dict[str, Any]] = []
    comparison: list[dict[str, Any]] = []
    raw_count = filtered_count = 0

    for seed in selected_seeds:
        seed_id = str(seed.get("seed_pair_id", ""))
        if seed.get("pair_dir"):
            pair_dir = Path(str(seed["pair_dir"]))
        else:
            ligand_id = str(seed.get("ligand_id") or "")
            pair_dirs = sorted(path for path in out_dir.glob("pair_*") if path.is_dir() and ligand_id in path.name)
            pair_dir = pair_dirs[0] if pair_dirs else out_dir
        seed_redocking: list[dict[str, str]] = []
        for raw_csv in sorted(pair_dir.glob("round_*/generated_raw.csv")):
            for row in read_rows(raw_csv):
                raw_by_id[row.get("candidate_id", "")] = row
                raw_count += 1
        for filtered_csv in sorted(pair_dir.glob("round_*/generated_filtered.csv")):
            for row in read_rows(filtered_csv):
                filtered_by_id[row.get("candidate_id", "")] = row
                if row.get("filter_status") == "pass":
                    filtered_count += 1
        for selected_csv in sorted(pair_dir.glob("round_*/selected_for_vina.csv")):
            for row in read_rows(selected_csv):
                selected_by_id[row.get("candidate_id", "")] = row

        redock_paths = sorted(pair_dir.glob("round_*/redocking_results.csv"))
        redock_paths.extend(sorted(pair_dir.glob("round_*/simulation_redocking_results.csv")))
        for redock_csv in redock_paths:
            rows = read_rows(redock_csv)
            seed_redocking.extend(rows)
            for row in rows:
                candidate_id = row.get("candidate_id", "")
                raw = raw_by_id.get(candidate_id, {})
                filtered = filtered_by_id.get(candidate_id, {})
                selected = selected_by_id.get(candidate_id, {})
                generation_backend = (
                    row.get("generation_backend")
                    or selected.get("generation_backend")
                    or filtered.get("generation_backend")
                    or raw.get("generation_backend", "")
                )
                scoring_engine = row.get("scoring_engine", "")
                execution_mode = row.get("execution_mode", "") or "unknown"
                fallback_reason = join_fallback_reasons(
                    raw.get("fallback_reason"),
                    filtered.get("fallback_reason"),
                    selected.get("fallback_reason"),
                    row.get("fallback_reason"),
                )
                merged = {
                    "candidate_id": candidate_id,
                    "input_fingerprint": row.get("input_fingerprint", ""),
                    "seed_pair_id": seed_id,
                    "target_id": seed.get("target_id", ""),
                    "ligand_id": seed.get("ligand_id", ""),
                    "parent_ligand_name": seed.get("ligand_name", ""),
                    "parent_smiles": seed.get("smiles", ""),
                    "candidate_smiles": selected.get("canonical_smiles") or filtered.get("canonical_smiles", ""),
                    "generation_backend": generation_backend,
                    "scoring_engine": scoring_engine,
                    "execution_mode": execution_mode,
                    "fallback_reason": fallback_reason,
                    "round": row.get("round", ""),
                    "attachment_id": raw.get("attachment_id", ""),
                    "fragment_smiles": raw.get("fragment_smiles", ""),
                    "filter_status": filtered.get("filter_status", ""),
                    "old_score": row.get("old_score", ""),
                    "new_score": row.get("new_score", ""),
                    "score_improvement": row.get("score_improvement", ""),
                    "score_threshold_met": row.get("score_threshold_met", ""),
                    "accepted": row.get("accepted", ""),
                    "confidence_level": row.get("confidence_level", ""),
                    "status": row.get("status", ""),
                    "stop_reason": row.get("stop_reason", ""),
                    "failure_reason": row.get("failure_reason", ""),
                }
                merged.update({key: row.get(key, selected.get(key, raw.get(key, ""))) for key in TRACE_FIELDS + COMPARISON_TRACE_FIELDS})
                all_rows.append(merged)
                if truthy(row.get("accepted")) and formal_result_eligible(merged):
                    accepted_rows.append(
                        {
                            **{key: merged.get(key, "") for key in TRACE_FIELDS + COMPARISON_TRACE_FIELDS},
                            "candidate_id": candidate_id,
                            "input_fingerprint": row.get("input_fingerprint", ""),
                            "target_id": seed.get("target_id", ""),
                            "gene_symbol": seed.get("gene_symbol", ""),
                            "parent_ligand_id": seed.get("ligand_id", ""),
                            "parent_ligand_name": seed.get("ligand_name", ""),
                            "parent_smiles": seed.get("smiles", ""),
                            "candidate_smiles": merged["candidate_smiles"],
                            "generation_backend": generation_backend,
                            "scoring_engine": scoring_engine,
                            "execution_mode": execution_mode,
                            "fallback_reason": fallback_reason,
                            "old_score": row.get("old_score", ""),
                            "improvement_margin_kcal": improvement_margin_kcal,
                            "pass_score_cutoff": row.get("pass_score_cutoff", ""),
                            "new_score": row.get("new_score", ""),
                            "score_improvement": row.get("score_improvement", ""),
                            "qed": filtered.get("qed", ""),
                            "parent_similarity": filtered.get("parent_similarity", ""),
                            "heavy_atom_delta": filtered.get("heavy_atom_delta", ""),
                            "round": row.get("round", ""),
                            "backend": generation_backend,
                            "accepted": row.get("accepted", ""),
                            "confidence_level": row.get("confidence_level", ""),
                            "stop_reason": row.get("stop_reason", ""),
                        }
                    )

        formal_seed_rows = [row for row in seed_redocking if formal_result_eligible(row)]
        display_rows = formal_seed_rows or [
            row for row in seed_redocking if str(row.get("execution_mode", "")).strip() == "simulation"
        ]
        best = sorted(
            [row for row in display_rows if to_float(row.get("new_score")) is not None],
            key=lambda item: float(item.get("new_score") or 999999),
        )
        best_row = best[0] if best else {}
        best_delta = to_float(best_row.get("score_improvement"))
        if best_row and str(best_row.get("execution_mode", "")) == "simulation":
            conclusion = "simulation_only"
        elif truthy(best_row.get("accepted")) and formal_result_eligible(best_row):
            conclusion = "accepted"
        elif best_row.get("comparison_status") and best_row["comparison_status"] != "matched_parent_protocol":
            conclusion = "raw_score_only_protocol_unconfirmed"
        elif best_row:
            conclusion = "not_enough_improvement"
        else:
            conclusion = "no_redocking_result"
        comparison.append(
            {
                **{key: best_row.get(key, "") for key in COMPARISON_TRACE_FIELDS},
                "target_id": seed.get("target_id", ""),
                "parent_ligand": seed.get("ligand_name", ""),
                "best_natural_score": seed.get("old_score", ""),
                "best_optimized_candidate": best_row.get("candidate_id", ""),
                "best_optimized_score": best_row.get("new_score", ""),
                "score_delta": "" if best_delta is None else best_delta,
                "generation_backend": best_row.get("generation_backend", ""),
                "scoring_engine": best_row.get("scoring_engine", ""),
                "execution_mode": best_row.get("execution_mode", ""),
                "confidence_level": best_row.get("confidence_level", ""),
                "conclusion": conclusion,
            }
        )

    simulation_rows = [row for row in all_rows if str(row.get("execution_mode", "")).strip() == "simulation"]
    write_rows(out_dir / "reverse_design_all_candidates.csv", all_rows, ALL_FIELDS)
    write_rows(out_dir / "reverse_design_accepted_candidates.csv", accepted_rows, ACCEPTED_FIELDS)
    write_rows(out_dir / "reverse_design_simulation_candidates.csv", simulation_rows, ALL_FIELDS)
    write_rows(out_dir / "natural_vs_optimized_comparison.csv", comparison, COMPARISON_FIELDS)

    terminal = _terminal_contract(rows=all_rows, accepted_rows=accepted_rows, errors=errors)
    best_improvement = _best_improvement_summary(all_rows, improvement_margin_kcal)
    generation_backends = sorted({str(row.get("generation_backend", "")) for row in all_rows if row.get("generation_backend")})
    scoring_engines = sorted({str(row.get("scoring_engine", "")) for row in all_rows if row.get("scoring_engine")})
    qc = {
        "contract_version": RESULT_CONTRACT_VERSION,
        "module": "reverse_design_after_docking",
        "enabled": True,
        **terminal,
        "requested_generation_backend": backend_name,
        "generation_backends": generation_backends,
        "scoring_engines": scoring_engines,
        "deepfrag2_env_ok": bool(environment.get("deepfrag2_env_ok")),
        "no_training": True,
        "vina_score_cutoff": -6.0,
        "improvement_margin_kcal": improvement_margin_kcal,
        "max_seed_pairs": max_seed_pairs,
        "max_rounds": max_rounds,
        "n_seed_pairs": len(selected_seeds),
        "n_raw_candidates": raw_count,
        "n_filtered_candidates": filtered_count,
        "n_scoring_results": len(all_rows),
        "n_vina_jobs": count_vina_jobs_in_tree(out_dir),
        "n_accepted": len(accepted_rows),
        **best_improvement,
        "simulation_output": str(out_dir / "reverse_design_simulation_candidates.csv") if simulation_rows else "",
        "warnings": warnings,
        "errors": errors,
    }
    write_json(out_dir / "reverse_design_qc.json", qc)
    write_report(out_dir, qc, selected_seeds, comparison, accepted_rows)
    return qc


def write_report(
    out_dir: Path,
    qc: dict[str, Any],
    selected_seeds: list[dict[str, Any]],
    comparison: list[dict[str, Any]],
    accepted_rows: list[dict[str, Any]],
) -> None:
    best_value = qc.get("best_improvement_kcal")
    if best_value is None or best_value == "":
        best_improvement_text = "no formal redocking result"
    else:
        best_improvement_text = f"{best_value} kcal/mol ({qc.get('best_improvement_status', '')})"
    seed_rows = "\n".join(
        f"<tr><td>{html.escape(str(seed.get('target_id', '')))}</td><td>{html.escape(str(seed.get('ligand_name', '')))}</td><td>{seed.get('old_score', '')}</td><td>{html.escape(str(seed.get('selection_reason', '')))}</td></tr>"
        for seed in selected_seeds
    )
    comparison_rows = "\n".join(
        "<tr>"
        f"<td>{html.escape(str(row.get('target_id', '')))}</td>"
        f"<td>{html.escape(str(row.get('parent_ligand', '')))}</td>"
        f"<td>{row.get('best_natural_score', '')}</td>"
        f"<td>{html.escape(str(row.get('best_optimized_candidate', '')))}</td>"
        f"<td>{row.get('best_optimized_score', '')}</td>"
        f"<td>{row.get('score_delta', '')}</td>"
        f"<td>{html.escape(str(row.get('generation_backend', '')))}</td>"
        f"<td>{html.escape(str(row.get('scoring_engine', '')))}</td>"
        f"<td>{html.escape(str(row.get('execution_mode', '')))}</td>"
        f"<td>{html.escape(str(row.get('confidence_level', '')))}</td>"
        "</tr>"
        for row in comparison
    )
    simulation_notice = ""
    if qc.get("n_simulation_results"):
        simulation_notice = (
            '<p class="simulation"><strong>SIMULATION ONLY:</strong> simulated generation or scoring rows '
            "are isolated, are not accepted candidates, and are not formal Vina/DeepFrag2 results.</p>"
        )
    html_text = f"""<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <title>Reverse Design After Docking Report</title>
  <style>
    body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; margin: 32px; color: #1f2933; }}
    table {{ border-collapse: collapse; width: 100%; margin: 16px 0 28px; }}
    th, td {{ border: 1px solid #ccd3dd; padding: 8px 10px; font-size: 13px; text-align: left; }}
    th {{ background: #edf2f7; }}
    .metric {{ display: inline-block; margin-right: 18px; }}
    .simulation {{ padding: 12px; border: 2px solid #b45309; background: #fff7ed; }}
  </style>
</head>
<body>
  <h1>分子反向设计与重对接筛选</h1>
  <p>模块状态：<strong>{html.escape(str(qc.get('status', '')))}</strong>；valid result：{qc.get('valid_result')}；execution mode：{html.escape(str(qc.get('execution_mode', '')))}。</p>
  <p>generation backends：{html.escape(', '.join(qc.get('generation_backends', [])) or 'not run')}；scoring engines：{html.escape(', '.join(qc.get('scoring_engines', [])) or 'not run')}；DeepFrag2 环境：{qc.get('deepfrag2_env_ok')}；训练：未启用。</p>
  {simulation_notice}
  <p>
    <span class="metric">seed pairs: {qc.get('n_seed_pairs')}</span>
    <span class="metric">raw candidates: {qc.get('n_raw_candidates')}</span>
    <span class="metric">filtered candidates: {qc.get('n_filtered_candidates')}</span>
    <span class="metric">Vina jobs: {qc.get('n_vina_jobs')}</span>
    <span class="metric">accepted: {qc.get('n_accepted')}</span>
    <span class="metric">best formal improvement: {html.escape(str(best_improvement_text))}</span>
  </p>
  <h2>Seed pairs</h2>
  <table><thead><tr><th>Target</th><th>Parent ligand</th><th>Old score</th><th>Selection reason</th></tr></thead><tbody>{seed_rows}</tbody></table>
  <h2>Natural vs optimized</h2>
  <table><thead><tr><th>Target</th><th>Parent ligand</th><th>Old score</th><th>Best candidate</th><th>New score</th><th>Improvement</th><th>Generation</th><th>Scoring</th><th>Mode</th><th>Confidence</th></tr></thead><tbody>{comparison_rows}</tbody></table>
  <h2>科学限制</h2>
  <p>本模块输出的是候选分子假设。Vina score 只适合同一 receptor、同一 pocket box、同一参数下的相对比较，不等同于实验亲和力或疗效证明；结果需要后续更高精度计算或实验验证。</p>
</body>
</html>
"""
    (out_dir / "reverse_design_report.html").write_text(html_text, encoding="utf-8")
