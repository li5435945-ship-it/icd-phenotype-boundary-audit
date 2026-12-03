# IJMI experiment summary

Frozen panel: **19 phenotypes**; paths: **5**; unit: hospital admission (`hadm_id`).

## Expanded mapping panel

| Phenotype | Native N | GEM-forward N / J (95% CI) | phecodeX N / J (95% CI) | CCSR N / J (95% CI) |
|---|---:|---:|---:|---:|
| Heart failure | 80,758 | 80,762 / 1.000 (1.000–1.000) | 80,933 / 0.998 (0.998–0.998) | 80,965 / 0.997 (0.997–0.998) |
| Diabetes mellitus | 132,877 | 133,640 / 0.994 (0.994–0.995) | 135,157 / 0.983 (0.982–0.984) | 136,037 / 0.977 (0.976–0.978) |
| Chronic obstructive pulmonary disease | 45,379 | 50,902 / 0.891 (0.889–0.894) | 49,145 / 0.888 (0.885–0.891) | 50,901 / 0.891 (0.889–0.894) |
| Acute myocardial infarction | 16,537 | 16,537 / 1.000 (1.000–1.000) | 16,509 / 0.998 (0.998–0.999) | 16,537 / 1.000 (1.000–1.000) |
| Atrial fibrillation | 79,779 | 80,989 / 0.985 (0.984–0.986) | 78,437 / 0.983 (0.982–0.984) | 97,197 / 0.821 (0.818–0.823) |
| Chronic kidney disease | 82,860 | 82,860 / 1.000 (1.000–1.000) | 83,436 / 0.993 (0.993–0.994) | 83,442 / 0.993 (0.992–0.994) |
| Sepsis | 22,363 | 22,363 / 1.000 (1.000–1.000) | 22,639 / 0.988 (0.986–0.989) | 22,787 / 0.981 (0.980–0.983) |
| Cerebral infarction (ischemic stroke) | 12,017 | 9,022 / 0.751 (0.743–0.758) | 13,874 / 0.535 (0.527–0.542) | 9,967 / 0.697 (0.689–0.705) |
| Essential hypertension | 190,069 | 190,069 / 1.000 (1.000–1.000) | 190,653 / 0.997 (0.997–0.997) | 192,236 / 0.989 (0.988–0.989) |
| Asthma | 50,195 | 45,417 / 0.905 (0.902–0.907) | 45,452 / 0.905 (0.902–0.907) | 45,417 / 0.905 (0.902–0.907) |
| Pneumonia excluding tuberculosis | 29,180 | 29,898 / 0.965 (0.963–0.967) | 32,701 / 0.889 (0.885–0.892) | 31,752 / 0.914 (0.911–0.917) |
| Acute kidney injury | 73,202 | 73,203 / 1.000 (1.000–1.000) | 73,286 / 0.999 (0.999–0.999) | 74,876 / 0.978 (0.977–0.979) |
| Epilepsy | 20,332 | 20,332 / 1.000 (1.000–1.000) | 13,109 / 0.645 (0.638–0.651) | 26,402 / 0.770 (0.765–0.775) |
| Gastrointestinal hemorrhage | 10,583 | 10,583 / 1.000 (1.000–1.000) | 16,502 / 0.641 (0.634–0.649) | 19,974 / 0.530 (0.523–0.537) |
| Cirrhosis and hepatic fibrosis | 23,440 | 23,483 / 0.998 (0.998–0.999) | 22,751 / 0.970 (0.967–0.972) | 37,025 / 0.633 (0.629–0.638) |
| Urinary tract infection | 37,080 | 37,080 / 1.000 (1.000–1.000) | 40,941 / 0.906 (0.903–0.909) | 44,088 / 0.841 (0.838–0.844) |
| Major depressive disorder | 53,750 | 90,124 / 0.596 (0.593–0.599) | 49,396 / 0.919 (0.917–0.921) | 96,119 / 0.559 (0.555–0.562) |
| Colorectal cancer | 3,858 | 3,762 / 0.975 (0.970–0.980) | 9,803 / 0.380 (0.370–0.389) | 3,779 / 0.971 (0.966–0.976) |
| Pulmonary embolism | 6,752 | 6,759 / 0.999 (0.998–1.000) | 20,192 / 0.334 (0.328–0.341) | 6,759 / 0.999 (0.998–1.000) |

## Downstream clinical-impact contrasts versus native

Differences use path minus native. Mortality/readmission are absolute proportions; LOS is days.

| Phenotype | Path | Mortality difference (95% CI) | LOS difference (95% CI) | 30-day readmission difference (95% CI) | Maximum absolute SMD |
|---|---|---:|---:|---:|---:|
| i_stroke | gem_forward | +0.020 (+0.018 to +0.022) | +1.099 (+1.013 to +1.186) | -0.010 (-0.014 to -0.006) | 0.111 |
| i_stroke | gem_fbm | -0.013 (-0.014 to -0.011) | -0.539 (-0.611 to -0.466) | +0.005 (+0.001 to +0.008) | 0.069 |
| i_stroke | phecode | -0.002 (-0.004 to +0.001) | +0.347 (+0.236 to +0.457) | +0.019 (+0.013 to +0.025) | 0.175 |
| i_stroke | ccsr | +0.024 (+0.021 to +0.027) | +1.208 (+1.101 to +1.316) | -0.008 (-0.013 to -0.003) | 0.163 |
| copd | gem_forward | -0.002 (-0.002 to -0.001) | -0.102 (-0.123 to -0.081) | +0.000 (-0.001 to +0.002) | 0.031 |
| copd | gem_fbm | -0.002 (-0.002 to -0.001) | -0.102 (-0.123 to -0.081) | +0.000 (-0.001 to +0.002) | 0.031 |
| copd | phecode | -0.002 (-0.002 to -0.001) | -0.118 (-0.140 to -0.096) | +0.001 (-0.000 to +0.003) | 0.027 |
| copd | ccsr | -0.002 (-0.002 to -0.001) | -0.102 (-0.123 to -0.081) | +0.000 (-0.001 to +0.002) | 0.031 |
| ami | gem_forward | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | 0.000 |
| ami | gem_fbm | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | 0.000 |
| ami | phecode | +0.000 (-0.000 to +0.000) | +0.005 (+0.001 to +0.008) | -0.000 (-0.001 to +0.000) | 0.001 |
| ami | ccsr | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | 0.000 |
| ckd | gem_forward | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | 0.000 |
| ckd | gem_fbm | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | +0.000 (+0.000 to +0.000) | 0.000 |
| ckd | phecode | +0.000 (+0.000 to +0.000) | +0.018 (+0.011 to +0.026) | +0.000 (-0.000 to +0.000) | 0.003 |
| ckd | ccsr | +0.000 (+0.000 to +0.000) | +0.018 (+0.011 to +0.026) | +0.000 (-0.000 to +0.000) | 0.003 |
| hf | gem_forward | +0.000 (-0.000 to +0.000) | +0.000 (-0.000 to +0.000) | +0.000 (-0.000 to +0.000) | 0.000 |
| hf | gem_fbm | +0.000 (-0.000 to +0.000) | +0.000 (-0.000 to +0.000) | +0.000 (-0.000 to +0.000) | 0.000 |
| hf | phecode | +0.000 (-0.000 to +0.000) | +0.001 (-0.001 to +0.004) | +0.000 (-0.000 to +0.000) | 0.001 |
| hf | ccsr | +0.000 (-0.000 to +0.000) | +0.000 (-0.002 to +0.003) | +0.000 (-0.000 to +0.000) | 0.001 |

## Mechanism–instability association

Exploratory Spearman associations across the 19 phenotypes:

| Resource | Predictor | rho | p |
|---|---|---:|---:|
| gem_forward | branching_or_unmapped_rate | 0.350 | 0.141 |
| gem_forward | out_degree_weighted_mean | 0.346 | 0.146 |
| gem_forward | semantic_change_rate | 0.873 | 1.04e-06 |
| phecode | branching_or_unmapped_rate | -0.351 | 0.141 |
| phecode | out_degree_weighted_mean | -0.058 | 0.814 |
| phecode | semantic_change_rate | 0.811 | 2.58e-05 |
| ccsr | branching_or_unmapped_rate | -0.070 | 0.775 |
| ccsr | out_degree_weighted_mean | -0.135 | 0.581 |
| ccsr | semantic_change_rate | 0.744 | 0.000261 |

## Data-quality notes

- 546,028 admissions were available; none had calculated age <18 years.
- 175 admissions with missing/negative hospital LOS were excluded only from LOS summaries.
- ICU mortality denotes death timestamped within the ICU interval; 30-day readmission is restricted to live discharges.
- Structural complexity and semantic consequence are separate outputs; granularity-change flags are candidates, not manual semantic adjudications.
- eICU-CRD external validation is not included because the data are not yet present on the server.
