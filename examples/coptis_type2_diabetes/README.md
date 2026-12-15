# Coptis chinensis - type 2 diabetes (template only)

This directory contains a configuration template for an additional, non-liver
herb-disease pair. It follows the same schema and thresholds as the retained
*Sophora flavescens*-liver disease case.

**Status: not executed.** This configuration was not run for the present
revision, and no numerical results are reported for it. It is included so that
the workflow can be exercised on a second disease concept with the documented
command line:

```bash
cd "Network Pharmacology"
cp ../examples/coptis_type2_diabetes/params.yaml config/params.coptis_t2d.yaml
python modules/network_pharmacology/agent.py run \
  --config config/params.coptis_t2d.yaml \
  --herb-name "黄连" \
  --disease-name "type 2 diabetes" \
  --project-name "coptis_type2_diabetes"
```

A live run depends on TCMSP, OpenTargets, PubChem, STRING, and g:Profiler
availability. Results must be reported as a fresh run, not as a reproduction of
the archived *Sophora flavescens* numbers.
