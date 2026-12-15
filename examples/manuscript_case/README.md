# Manuscript-case contract and output samples

These files are derived, de-identified examples from the retained *Sophora flavescens*-liver disease run reported in the manuscript. They are intended for the public SushanAIDD repository under `examples/manuscript_case/`.

They provide representative intermediate contracts, outputs, and quality-control records. They are not a substitute for the third-party database snapshots required to reproduce the historical network-retrieval stage exactly. Absolute server paths in the original records have been replaced by `<run>` or `<AIDD>` placeholders; scientific values and identifiers are unchanged.

## Contents

| Path | Contents |
|---|---|
| `network/docking_ligands.csv` | 20 prioritized ligand records with component scores |
| `network/docking_targets.csv` | 20 prioritized target records with component scores |
| `network/qc_report.json` | network-stage quality-control and provenance record |
| `network/network_run_manifest.json` | network-stage run manifest |
| `docking/docking_scores_ranked.csv` | 10 scored docking pairs and ranked results |
| `docking/docking_pair_qc.csv` | pair-level docking quality-control records |
| `docking/docking_qc_report.json` | docking quality-control report, including the 24-item audit |
| `reverse_design/comparison.csv` | matched parent-versus-candidate comparison summary |
| `reverse_design/qc_report.json` | reverse-design quality-control summary |
| `reverse_design/accepted_candidates.csv` | header-only accepted-candidate contract; zero candidates were accepted |
| `checksums.sha256` | SHA-256 checksums for all supplied data files |

## Expected reference values

- Network stage: 62 compound records, 157 disease-intersection targets, 20 ligands and 20 targets exported for docking.
- Docking stage: 10 scored pairs, 10 scientifically usable pairs, and 24/24 docking audit checks passed.
- Reverse design: no candidate met the acceptance margin; the accepted-candidate table therefore contains only its header.

## Repository integration

Copy the `network`, `docking`, and `reverse_design` directories into `examples/manuscript_case/` in the repository, together with this README and `checksums.sha256`. Link that directory from the main README and `REPRODUCIBILITY.md`. These samples can be used to inspect file contracts and downstream parsing without access to the institutional Web application.

Third-party source databases remain subject to their own access and licensing terms. No raw third-party database snapshot, user data, credential, private key, server log, or deployment configuration is included.
