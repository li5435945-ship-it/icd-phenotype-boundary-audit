# Ischemic-stroke sensitivity analysis: excluding ICD-9-CM 433.10

## Reproducibility metadata

- diagnoses: `<LOCAL_MIMIC_IV_ROOT>/hosp/diagnoses_icd.csv.gz`
- diagnoses SHA-256: `47665a41b2a3ad990d6f314062d5bd6d29d467b0fd402dd94662044ec8b073d2`
- GEM: `<LOCAL_MAPPING_ROOT>/icd9toicd10cmgem.csv`
- GEM SHA-256: `a4da8e8a59b3f7c69e7310f3da44a38cf28c0fd01fd3e35dd66bd2f46e711f7f`
- phecodeX: `<LOCAL_MAPPING_ROOT>/phecodeX_unrolled_ICD_CM.csv`
- phecodeX SHA-256: `31705ab956267abee83bc363a5c8a0f7c1489daad8cc6f347facb1443dc6ffd5`
- unit: hospital admission (`hadm_id`)
- exclusion: exact normalized ICD-9-CM code `43310` only

## Baseline consistency gate

- expected and observed counts match: `{'native_baseline': 12017, 'gem_forward': 9022, 'phecode': 13874}`

## Exclusion effect

- admissions containing ICD-9-CM 433.10: **2,892**
- admissions removed from the native stroke cohort: **1,914**
- native baseline: **12,017**
- native excluding 433.10: **10,103**

## Overall comparisons

| analysis | era | path_a | path_b | n_a | n_b | n_inter | n_union | jaccard | only_a | only_b |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| definition_change | overall | native_baseline | native_excluding_43310 | 12017 | 10103 | 10103 | 12017 | 0.840726 | 1914 | 0 |
| reviewer_sensitivity | overall | native_excluding_43310 | gem_forward | 10103 | 9022 | 9022 | 10103 | 0.893002 | 1081 | 0 |
| reviewer_sensitivity | overall | native_excluding_43310 | phecode | 10103 | 13874 | 9022 | 14955 | 0.603276 | 1081 | 4852 |
| baseline_reference | overall | native_baseline | gem_forward | 12017 | 9022 | 9022 | 12017 | 0.750770 | 2995 | 0 |
| baseline_reference | overall | native_baseline | phecode | 12017 | 13874 | 9022 | 16869 | 0.534827 | 2995 | 4852 |
