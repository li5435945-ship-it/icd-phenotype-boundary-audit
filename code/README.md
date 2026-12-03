# IJMI experiment extension

This directory contains the complete MIMIC-IV experiments and the eICU-CRD external-validation workflow used in the IJMI manuscript.

## Frozen design

- Unit: hospital admission (`hadm_id`)
- Dataset: MIMIC-IV v3.1
- Phenotypes: 19, frozen in `phenotypes_ijmi.json`
- Cohort paths: native, GEM-forward, GEM bidirectional union (GEM-BU), phecodeX, and CCSR. The frozen software key `gem_fbm` implements native | forward | backward membership union, not reciprocal matching.
- Downstream focus: ischemic stroke and COPD, with AMI, CKD, and heart failure as stable controls
- Jaccard uncertainty: 2,000-replicate admission-level nonparametric bootstrap, implemented through the equivalent four-cell multinomial resampling

## Run

```bash
cd /path/to/ijmi_extensions
export IJMI_MIMIC_DIR=/path/to/mimic-iv-3.1
export IJMI_MAPS_DIR=/path/to/icd-maps
python3 run_all.py
```

The scripts use the frozen configuration and named local source files. Optional `IJMI_RESULTS_DIR` and `IJMI_CACHE_DIR` environment variables override the default output locations. Cached patient-level features are written under `cache/` and must not be redistributed; reportable aggregate results are written under `results/`.

External validation is implemented in `eicu_external/run_eicu_external.py`; its required paths are explicit command-line arguments documented in `eicu_external/README.md`. The full-token sensitivity is implemented in `eicu_external/run_eicu_token_sensitivity.py`.

## Main outputs

- `results/phenotype_summary.csv`
- `results/pairwise_mapping_metrics.csv`
- `results/downstream_estimates.csv`
- `results/downstream_pairwise_effects.csv`
- `results/downstream_smd_vs_native.csv`
- `results/disagreement_taxonomy.csv`
- `results/taxonomy_instability_association.csv`
- `results/provenance/*.json`
- `results/EXPERIMENT_SUMMARY.md`
- `results/validation_report.json`
- `results/revision_additions_validation.json`
- `eicu_external/results/`
- `eicu_external/token_sensitivity/results/`

The code-level taxonomy labels structural mapping classes separately from semantic consequences. `granularity_change_candidate` is an operational screening flag and is not presented as manual clinical adjudication.

## Post hoc scope and clustering revision

The original configuration and original results are unchanged. `run_stroke_boundary_sensitivity.py` reconstructs original memberships and evaluates exact-code stroke variants. `validate_stroke_boundary_sensitivity.py` validates aggregate identities and writes the 100,000-permutation rank sensitivity. `run_pre_submission_sensitivity.py` audits all 19 definitions, calculates alternative one-way patient/hospital clustered intervals for five focus phenotypes, and evaluates named COPD and fibrillation/flutter variants. See the accompanying Supplementary Software README for execution order, cache prerequisites, recorded environments, and output layout. The exploratory I63/I64 scenario's historical key contains `aligned`; this does not establish clinical harmonization or validation.
