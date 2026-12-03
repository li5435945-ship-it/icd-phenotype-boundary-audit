# eICU-CRD v2.0 external validation

This package tests whether phenotype-specific sensitivity to ICD crosswalks found
in MIMIC-IV replicates in the independent, multicenter eICU-CRD v2.0 database.

## Prespecified design

- Primary unit: adult `patientHealthSystemStayID` (hospitalization).
- Sensitivity unit: `patientUnitStayID` (ICU stay).
- Frozen definitions: parent `phenotypes_ijmi.json` (19 phenotypes), unchanged.
- Primary comparison: native ICD-9 prefix membership vs the same CMS GEM-forward mapping.
- Secondary comparison: native ICD-9 membership vs phecodeX.
- Site analysis: hospital-level Jaccard for phenotype unions with at least 50 hospitalizations.
- Cross-dataset endpoint: Spearman concordance of `1 - Jaccard` across phenotypes.
- Downstream endpoints: hospital mortality, hospital LOS, diagnosis count, and Charlson score for ischemic stroke, COPD, and AMI.

GEM-BU (historical software key `gem_fbm`), CCSR, and 30-day readmission are excluded from the core
external validation because eICU's source structure does not support direct
comparability with those MIMIC-IV paths/endpoints.

The eICU `diagnosis` table contains ICU clinician-entered active diagnoses rather
than a complete hospital billing record. The first comma-delimited token of
`diagnosis.ICD9Code` is treated as the documented ICD-9 source, as prespecified.

## Run

```bash
python run_eicu_external.py \
  --root /path/to/eicu-csv \
  --maps /path/to/icd-maps \
  --mimic-results ../results \
  --phenotypes ../phenotypes_ijmi.json \
  --charlson-mapping ../vendor/comorbidipy/mapping.py
```

The primary results are written to `results/`. Run `run_eicu_token_sensitivity.py`
with the corresponding paths to retain every valid comma-delimited ICD-9-CM token;
those outputs are written under `token_sensitivity/results/`.
