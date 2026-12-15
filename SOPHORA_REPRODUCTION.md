# Reproducing the retained *Sophora flavescens*–liver disease case

## Scope and reproducibility boundary

This guide reproduces the three-stage command-line workflow for the retained case: *Sophora flavescens* (苦参), `liver disease`, pH 7.4, network pharmacology, molecular docking, and DeepFrag2-based reverse design.

The archived manuscript run is the numerical reference. A fresh run is not guaranteed to return identical values because TCMSP/SymMap/HerbiV snapshots and live OpenTargets, PubChem, RCSB PDB, STRING, and g:Profiler records can change. Exact historical reproduction requires the source snapshots used for the archived run. Do not silently substitute a dry-run reverse-design result for the production DeepFrag2 result.

The command-line examples and the small docking fixture are included in this repository under `examples/`. The archived input/output tables for the retained case are in `examples/manuscript_case/`. The pretrained DeepFrag2 model files are distributed inside `SushanAIDD_reproducibility_candidate.zip`; see `MODEL_MANIFEST.md` for their checksums.

## 1. Obtain and preflight the source snapshot

The commands below assume that this guide and the supplied `examples/` directory are in the SushanAIDD source root, as they are in the current `main` branch. Use the reference Ubuntu 20.04 environment (or an equivalent Linux environment); a native Windows/Python 3.12 run is not a substitute for reference-environment validation.

```bash
git clone https://github.com/xli-025/SushanAIDD.git
cd SushanAIDD
python examples/check_release_completeness.py --root .
```

The command must end with `Release completeness: PASS`.

If an older checkout (for example, the archived tag `v1.0.0`) reports missing docking fixtures or reverse-design modules but contains `SushanAIDD_reproducibility_candidate.zip`, extract that complete archive and repeat the preflight from the extracted root:

```bash
python -c "import zipfile; zipfile.ZipFile('SushanAIDD_reproducibility_candidate.zip').extractall('SushanAIDD_complete')"
cp -R examples SushanAIDD_complete/
cp SOPHORA_REPRODUCTION.md SushanAIDD_complete/
cd SushanAIDD_complete
python examples/check_release_completeness.py --root .
```

Use this extracted root for all subsequent commands. If neither the source tree nor the bundled candidate archive passes, stop and obtain a complete source snapshot; continuing would not reproduce the documented workflow.

## 2. Create the core environment

The reference deployment used Ubuntu 20.04, Python 3.11.7, AutoDock Vina 1.2.5, and DeepFrag2 2.0.0 in a separate Python 3.9 environment.

```bash
conda env create -f environment.yml
conda activate sushanaidd
```

Create and test the separate DeepFrag2 environment:

```bash
conda env create -f environment-deepfrag2.yml
conda activate sushanaidd-deepfrag2
deepfrag2_test
conda deactivate
conda activate sushanaidd
```

Verify the bundled model checksums as described in `MODEL_MANIFEST.md`. AutoDock Vina and Open Babel must be discoverable on `PATH`.

## 3. Run the public CLI and fixture smoke checks

From the repository root:

```bash
bash examples/cli_smoke_test.sh
```

This checks release completeness, runs the unit/contract tests, validates the bundled Vina fixture, and checks the reverse-design environment. Each module test suite is run from its own module root so that its `modules` imports resolve correctly.

The following three copy-paste checks require no external database access:

```bash
# 1. Network-pharmacology contracts and offline fixture-based transformations.
(cd "Network Pharmacology" && python -m pytest modules/network_pharmacology/tests -q)

# 2. Real Vina execution on the bundled receptor/ligand/box fixture.
(cd "Molecular Docking" && python modules/docking/agent.py validate-engine --fixture modules/docking/tests/fixtures/smoke_vina)

# 3. Reverse-design orchestration on a generated one-pair fixture, explicitly labelled dry-run.
(cd "Reverse Design" && python -m pytest modules/reverse_design_after_docking/tests/test_reverse_design_smoke.py -q)
```

The docking fixture is stored under `Molecular Docking/modules/docking/tests/fixtures/smoke_vina/`; the network and reverse-design tests construct their small fixtures locally. The first and third checks are contract/orchestration tests, not substitutes for a production network run or DeepFrag2/Vina optimization. In particular, the reverse-design smoke test must retain `simulation_only` status and must not be reported as scientific candidate validation. The full production commands are given in Sections 5–7.

## 4. Prepare the network-pharmacology data

Follow `DATA_AVAILABILITY.md` and the source manifests to obtain the third-party inputs lawfully.

For a local TCMSP-compatible snapshot, the repository provides:

```bash
cd "Network Pharmacology"
python modules/network_pharmacology/scripts/build_tcmsp_snapshot.py
```

The default snapshot location is `data/tcmsp/tcmsp.sqlite`. Prepare the HerbiV and SymMap inputs described by the source manifests if those sources are to be included. Record the snapshot versions, access dates, and checksums. If a source is unavailable, report the fallback or warning; do not describe the result as an exact reproduction of the archived multi-source run.

Copy the case configuration into the working configuration directory:

```bash
cp ../examples/sophora_liver_disease/params.yaml config/params.sophora.yaml
```

A template for an additional, non-liver pair (*Coptis chinensis*–type 2 diabetes) is provided at `examples/coptis_type2_diabetes/params.yaml`. It was not executed for the present revision and no results are reported for it.

## 5. Stage 1 — network pharmacology

From `Network Pharmacology/`:

```bash
python modules/network_pharmacology/agent.py run \
  --config config/params.sophora.yaml \
  --herb-name "苦参" \
  --disease-name "liver disease" \
  --project-name "sophora_liver_disease"
```

Inspect the completed run:

```bash
python modules/network_pharmacology/agent.py summarize \
  --results results/network_pharmacology
python modules/network_pharmacology/agent.py qc \
  --results results/network_pharmacology
```

Required outputs include:

- `results/network_pharmacology/08_report/qc_report.json`
- `results/network_pharmacology/07_core_targets/docking_ligands.csv`
- `results/network_pharmacology/07_core_targets/docking_targets.csv`

Archived-run reference signature: 62 compound records, 157 disease-intersection targets, 20 exported ligands, and 20 exported targets. Treat these as comparison values, not guaranteed outputs for updated sources.

## 6. Stage 2 — molecular docking

From `Molecular Docking/`:

```bash
python modules/docking/agent.py check-deps
python modules/docking/agent.py validate-engine \
  --fixture modules/docking/tests/fixtures/smoke_vina
```

Run docking from the Stage 1 contracts:

```bash
python modules/docking/agent.py run-from-network \
  --network-run-dir "../Network Pharmacology/results/network_pharmacology" \
  --out-dir "../Network Pharmacology/results/network_pharmacology/09_docking" \
  --max-targets 3 \
  --max-ligands 5 \
  --max-candidates-per-target 15 \
  --ph 7.4
```

Validate the output:

```bash
python modules/docking/agent.py validate-network-run \
  --dock-dir "../Network Pharmacology/results/network_pharmacology/09_docking"
```

The validation command must print `Validation status: PASS`. Inspect `06_scores/docking_scores_ranked.csv`, the pair-level QC records, and `validation/validation_summary.txt`.

Archived-run reference signature: 10 scored pairs, 10 scientifically usable pairs, and 24/24 docking audit checks passed. Receptor availability can change the number of usable pairs in a fresh run.

## 7. Stage 3 — production reverse design

From `Reverse Design/`:

```bash
python modules/reverse_design_after_docking/agent.py check-env \
  --out-dir results/reverse_design_environment
```

Run DeepFrag2 with Vina redocking and the manuscript acceptance margin:

```bash
python modules/reverse_design_after_docking/agent.py run \
  --dock-dir "../Network Pharmacology/results/network_pharmacology/09_docking" \
  --out-dir "../Network Pharmacology/results/network_pharmacology/09_docking/09_reverse_design_after_docking" \
  --backend deepfrag2 \
  --redock-mode vina \
  --max-seed-pairs 3 \
  --max-rounds 3 \
  --hard-max-rounds 4 \
  --max-vina-jobs-per-seed-pair 30 \
  --max-total-vina-jobs 90 \
  --improvement-margin-kcal 0.8
```

Required outputs include `reverse_design_qc.json`, the all-candidate and accepted-candidate tables, the matched parent-comparison table, and the HTML report. Confirm that the run metadata identifies `deepfrag2`, not `dry_run`, as the generation backend.

Archived-run reference signature: 150 raw candidates, 30 candidates passing chemical filters and rescored under matched parent protocols, and zero candidates meeting the −0.8 kcal/mol acceptance margin. An empty accepted-candidate table is a valid negative result, not a reason to relax the threshold.

## 8. Archived case tables

`examples/manuscript_case/` contains the retained-case tables used for the manuscript: the exported docking ligands and targets, the network QC report and manifest, the ranked docking scores and pair-level QC, and the reverse-design comparison and QC records. `examples/manuscript_case/checksums.sha256` records their checksums. These files document the archived run; they are not a substitute for re-running the pipeline.

## 9. Final verification checklist

1. Release completeness preflight passed before execution.
2. All core and module tests passed; the Vina fixture validation passed.
3. Network QC reports the requested herb, disease concept, organism, thresholds, and source fallbacks.
4. Docking validation is `PASS`, and pair-level QC is available.
5. Reverse-design metadata confirms production DeepFrag2 and Vina execution.
6. Candidate scores were compared with their own parents under matched receptor, box, protonation, and Vina settings.
7. Any numerical differences from the archived run are explained by recorded source/version or receptor-availability differences.
8. No missing source, fallback, warning, or negative result was converted into a claimed successful validation.
