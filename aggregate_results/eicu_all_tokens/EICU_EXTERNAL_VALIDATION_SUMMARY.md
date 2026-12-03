# eICU-CRD external validation summary

Primary unit: adult `patientHealthSystemStayID`; primary contrast: frozen native ICD-9 prefixes versus CMS GEM-forward.

## Cross-dataset rank concordance

- Like-for-like MIMIC ICD-9-era vs eICU: Spearman rho = 0.588, p = 0.00814.
- MIMIC overall vs eICU: Spearman rho = 0.588, p = 0.00814.
- Sensitivity excluding phenotypes with zero native eICU cases (n = 18): rho = 0.508, p = 0.0315.

## Focus phenotypes

| phenotype | n_a | n_b | jaccard | jaccard_ci_low | jaccard_ci_high | only_a | only_b |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Cerebral infarction (ischemic stroke) | 7148 | 3752 | 0.525 | 0.513 | 0.536 | 3396 | 0 |
| Heart failure | 15206 | 15357 | 0.990 | 0.989 | 0.992 | 0 | 151 |
| Chronic obstructive pulmonary disease | 12664 | 12719 | 0.996 | 0.995 | 0.997 | 0 | 55 |
| Chronic kidney disease | 13792 | 13792 | 1.000 | 1.000 | 1.000 | 0 | 0 |
| Acute myocardial infarction | 9212 | 9212 | 1.000 | 1.000 | 1.000 | 0 | 0 |

## Site-level heterogeneity (union >= 50 hospitalizations)

| phenotype | eligible_hospitals | median_site_jaccard | q1_site_jaccard | q3_site_jaccard | proportion_hospitals_below_0_90 |
| --- | --- | --- | --- | --- | --- |
| Acute myocardial infarction | 64 | 1.000 | 1.000 | 1.000 | 0.000 |
| Chronic kidney disease | 71 | 1.000 | 1.000 | 1.000 | 0.000 |
| Chronic obstructive pulmonary disease | 91 | 1.000 | 0.993 | 1.000 | 0.000 |
| Heart failure | 97 | 1.000 | 0.989 | 1.000 | 0.000 |
| Cerebral infarction (ischemic stroke) | 41 | 0.512 | 0.422 | 0.690 | 0.976 |

## Interpretation guardrails

- eICU active diagnoses are clinician-entered ICU diagnoses, not a complete hospital billing diagnosis table.
- eICU external validation tests phenotype-specific vulnerability ranking, not equality of cohort counts or Jaccard values across databases.
- GEM-FBM, CCSR, and 30-day readmission are intentionally not used as core eICU endpoints.
- Downstream contrasts are observed cohort-level estimate shifts, not causal effects on patient outcomes.
