# NPFlow Molecular Docking MVP

Fixture-first molecular docking automation module for NPFlow-Agent.

This first pass validates the local AutoDock Vina execution loop:

```bash
python modules/docking/agent.py check-deps
python modules/docking/agent.py validate-engine --fixture modules/docking/tests/fixtures/smoke_vina
python modules/docking/agent.py run --input-manifest modules/docking/tests/fixtures/mock_manifest/docking_input_manifest.json --pocket-mode fixture --num-replicates 1
```

Outputs are written under `results/docking_validation/`.

This MVP validates Vina execution and standalone ligand preparation. It does not yet perform RCSB receptor preparation, P2Rank pocket prediction, Manager Agent integration, or network pharmacology run validation.

## Prepare Real Ligands

MVP v1.2 adds a standalone ligand preparation command. It accepts a CSV with:

```text
ligand_id,compound_name,pubchem_cid,canonical_smiles,isomeric_smiles,inchikey
```

Run the fixture:

```bash
python modules/docking/agent.py prepare-ligands \
  --input-csv modules/docking/tests/fixtures/ligands/example_ligands.csv \
  --out-dir results/docking_validation/03_ligand_prepared
```

Outputs:

- `ligand_identity_map.csv`
- `ligand_preparation_qc.csv`
- `raw_sdf/*.sdf`
- `ligands.sdf`
- `pdbqt/*.pdbqt`

If PubChem 3D lookup is unavailable but SMILES is present, the module falls back to RDKit ETKDG 3D generation and MMFF/UFF minimization. This stage still does not prepare receptors or run real ligand-target docking.

## Prepare Receptors

MVP v1.3 adds a standalone receptor preparation command for local PDB fixtures with explicit chains:

```bash
python modules/docking/agent.py prepare-receptors \
  --input-csv modules/docking/tests/fixtures/receptors/example_receptors.csv \
  --out-dir results/docking_validation/02_receptor_prepared
```

The receptor CSV uses:

```text
target_gene,pdb_id,chain_id,structure_source,local_structure_file,cocrystal_ligand_id,notes
```

Outputs:

- `receptor_preparation_qc.csv`
- `cleaned_pdb/*.pdb`
- `cocrystal_ligands/*.pdb`
- `pdbqt/*.pdbqt`

The first receptor fixture uses local RCSB `3PTB` chain `A` with benzamidine `BEN`. The module saves the cocrystal ligand before cleaning the receptor. It tries Meeko receptor preparation first; if the current Meeko receptor path fails for the fixture, it falls back to OpenBabel and records that fallback in `warning`.

## Define Cocrystal Binding Sites And Dock A Fixture

MVP v1.4 defines a docking box from the saved cocrystal ligand and builds a manifest for one real fixture docking job:

```bash
python modules/docking/agent.py define-binding-sites \
  --receptor-qc results/docking_validation/02_receptor_prepared/receptor_preparation_qc.csv \
  --out-dir results/docking_validation/04_binding_sites

python modules/docking/agent.py build-fixture-manifest \
  --receptor-qc results/docking_validation/02_receptor_prepared/receptor_preparation_qc.csv \
  --ligand-qc results/docking_validation/03_ligand_prepared/ligand_preparation_qc.csv \
  --box-csv results/docking_validation/04_binding_sites/binding_site_boxes.csv \
  --out-manifest results/docking_validation/00_input_manifest/real_fixture_docking_manifest.json

python modules/docking/agent.py run \
  --input-manifest results/docking_validation/00_input_manifest/real_fixture_docking_manifest.json \
  --engine vina \
  --pocket-mode cocrystal \
  --num-replicates 1
```

The current 3PTB receptor fixture uses OpenBabel fallback because Meeko receptor conversion fails on the cleaned PDB in this environment. `receptor_preparation_qc.csv` records Meeko logs, fallback usage, and charge sanity. A receptor PDBQT with mostly zero charges is allowed for this fixture pass but marked with `receptor_pdbqt_zero_charge_warning`.

## Receptor Backend And PDBQT QC

MVP v1.5 keeps Meeko as the preferred receptor preparation backend, adds optional backend selection, and makes fallback receptor quality explicit:

```bash
python modules/docking/agent.py prepare-receptors \
  --input-csv modules/docking/tests/fixtures/receptors/example_receptors.csv \
  --out-dir results/docking_validation/02_receptor_prepared \
  --receptor-prep-backend auto
```

Backend choices:

- `auto`: Meeko, optional AutoDockTools if available, then OpenBabel fallback.
- `meeko`: Meeko only; failure does not fall back.
- `autodocktools`: `prepare_receptor4.py` only; unavailable tools are reported as `requested_backend_not_available`.
- `openbabel`: OpenBabel only; output is marked as fallback-style and cannot be high confidence by default.

`check-deps` now reports optional receptor backend availability for `mk_prepare_receptor.py`, `prepare_receptor4.py`, MGLTools, and ADFR. `receptor_preparation_qc.csv` includes backend attempt order, command logs, exit codes, PDBQT atom/charge sanity, and `usable_for_scientific_ranking`. OpenBabel fallback with mostly zero charges remains usable for fixture workflow validation, but is marked `usable_for_scientific_ranking=False`.

MVP v1.6 adds the default scientific preprocessing profile `npflow_docking_default_v1`:

- receptor cleaning classifies waters, salts/buffers/solvents, metals, cofactors, reference pocket ligands, and unknown HETATM records;
- selected reference pocket ligands are saved first and then removed from the cleaned receptor;
- PDB2PQR/PROPKA runs at pH 7.4 with AMBER before Meeko receptor PDBQT generation;
- Meeko reads PQR charges with `--read_pqr --charge_model read` when protonation succeeds;
- binding boxes are generated from one or more reference pocket ligands, with a default maximum of 3 boxes per receptor;
- Vina configs include deterministic seeds, `cpu = 0`, `exhaustiveness = 8`, `num_modes = 9`, and `energy_range = 3`.

Run docking from a completed Network Pharmacology run directory:

```bash
python modules/docking/agent.py run-from-network \
  --network-run-dir "${REPO_ROOT}/Network Pharmacology/results/network_pharmacology" \
  --out-dir results/docking_validation/kushen_liver_disease_bridge \
  --max-targets 3 \
  --max-ligands 5
```
