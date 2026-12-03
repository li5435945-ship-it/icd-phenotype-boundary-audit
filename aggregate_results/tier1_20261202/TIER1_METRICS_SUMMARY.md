# Tier-1 IJMI Revision Aggregate Metrics Summary (2026-12-02)

- **Provenance**: Executed with `code/tier1_20261202/run_tier1_revision_analyses.py` (Python 3.10.12, pandas 2.3.3, NumPy 2.2.6; 136/136 built-in reproduction & consistency assertions passed; runtime 165.97 s).
- **Data Governance**: Strictly aggregate, non-patient-level outputs only. Zero `subject_id`, `hadm_id`, `uniquepid`, `patientunitstayid`, or `patienthealthsystemstayid` values appear in any output file. Frozen run outputs were not overwritten.
- **Output Directory**: `aggregate_results/tier1_20261202/`
- **Manifest**: `tier1_manifest.json` (contains SHA-256 checksums of script, frozen maps, official CMS FY2018 GEM files, and all 136 assertion results).

---

## 1. Baseline Cohort & RECORD Table Numbers

Source: `task1_baseline_cohort_record.json`

### MIMIC-IV v3.1 (Hospital Admissions)

| Metric | Value | Notes |
| --- | ---: | --- |
| Total hospital admissions (`admissions.csv.gz`) | 546,028 | Primary analysis frame (`admission_features.parquet`) |
| Admissions with $\ge 1$ diagnosis row (`diagnoses_icd.csv.gz`) | 545,497 (99.90%) | 531 admissions (0.10%) have zero diagnosis rows |
| Unique patients (`subject_id`), overall admitted | 223,452 | `patients.csv.gz` contains 364,627 total patients (including non-admitted) |
| Unique patients (`subject_id`), with $\ge 1$ diagnosis | 223,291 | — |
| Admissions per patient, overall admitted | Median 1 (IQR 1–3; IQR width 2), Mean 2.44 (SD 3.57) | Range 1–238 |
| Admissions per patient, with $\ge 1$ diagnosis | Median 1 (IQR 1–3; IQR width 2), Mean 2.44 (SD 3.57) | Range 1–238 |
| ICD-9-only admissions | 291,120 (53.32% of all; 53.37% of coded) | 2,908,625 diagnosis rows |
| ICD-10-only admissions | 254,367 (46.58% of all; 46.63% of coded) | 3,455,614 diagnosis rows |
| Mixed-version admissions (both ICD-9 and ICD-10 rows) | 10 (0.0018% of all/coded) | 249 diagnosis rows (116 ICD-9 + 133 ICD-10) |
| Total diagnosis rows | 6,364,488 | 2,908,741 ICD-9 rows + 3,455,747 ICD-10 rows |
| Age, years (all 546,028 admissions) | Mean 59.2 (SD 19.1); Median 61 (IQR 45–74) | — |
| Female sex (%) | 52.03% | — |
| Hospital mortality (%) | 2.16% | — |
| Hospital LOS, days | Mean 4.76; Median 2.82 (IQR 1.13–5.62) | 175 missing/negative LOS excluded |
| ICU admission (%) | 15.61% | — |
| Diagnosis count per admission | Median 10 (IQR 6–16) | — |

### eICU-CRD v2.0 (Adult Hospital Encounters)

| Metric | Value | Notes |
| --- | ---: | --- |
| Total adult hospital encounters (`patienthealthsystemstayid`) | 165,795 | From 200,234 adult ICU stays (raw: 166,355 hospitalizations / 200,859 stays) |
| Coded adult encounters ($\ge 1$ valid first-token ICD-9 code) | 140,536 (84.76%) | 549,445 unit–code deduplicated rows (504,445 hospitalization–code rows) from 2,710,672 raw rows |
| Unique patients (`uniquepid`), adult overall | 138,868 | 0 missing `uniquepid` |
| Unique patients (`uniquepid`), adult coded | 118,461 | — |
| Encounters per patient, adult overall | Median 1 (IQR 1–1; IQR width 0), Mean 1.19 (SD 0.63) | Range 1–24 |
| Encounters per patient, adult coded | Median 1 (IQR 1–1; IQR width 0), Mean 1.19 (SD 0.62) | Range 1–24 |
| Total unique hospitals (`hospitalid`) | 208 | 208 in `hospital.csv.gz` and adult encounters; 207 with $\ge 1$ coded encounter |
| Eligible hospitals (native/GEM-forward union $\ge 50$) | Stroke: 41; COPD: 91; AMI: 64; CKD: 71; HF: 97 | AFib: 94; Sepsis: 110; Pneumonia: 107; AKI: 103; HTN: 98; GI bleed: 63; DM: 41; Epilepsy: 38; UTI: 19; Asthma: 10; PE: 8; Cirrhosis: 2; MDD: 11 (native=0) |
| Age, years (165,795 adult encounters) | Mean 63.1 (SD 17.2); Median 65 (IQR 53–76) | `> 89` encoded as 90 |
| Female sex (%) | 46.18% | — |
| Hospital mortality (%) | 8.81% | — |
| Hospital LOS, days | Mean 7.47; Median 5.07 (IQR 2.72–9.04) | 13 missing/negative LOS excluded |

---

## 2. Infarction-Specific Stroke Residual Grouper Drivers & Patient-Clustered Endpoints

Sources: `task2_infarction_stroke_grouper_drivers.csv`, `task2_grouper_driver_class_summary.json`, `task2_infarction_stroke_grouper_endpoints.csv`

Under the infarction-specific native stroke definition (9 exact ICD-9 codes `433.01–433.91`, `434.01–434.91` + ICD-10 prefix `I63`; MIMIC-IV $n=9{,}022$), native vs GEM-forward achieves exact membership equivalence ($J=1.0000$, zero endpoint contrasts). However, substantial residual disagreement persists for both grouping vocabularies — with large, opposing, patient-clustered endpoint shifts:

### 2a. Residual Grouper Membership & Top Qualifying Code Drivers

1. **Infarction-specific stroke: `phecodeX`-only (`CV_431.11`, $n=13{,}874$, $J=0.6503$, $+4{,}852$ admissions, $0$ native-only)**:
   - **Era split**: 0 ICD-9-only admissions; **4,852 (100.0%) ICD-10-only admissions**.
   - **Clinical class**: **100.0% (4,852/4,852)** are ICD-10 **cerebral infarction sequelae (`I69.3x`)** across 36 distinct codes (`phecodeX` merges `I69.3x` chronic late effects into `CV_431.11` in ICD-10 while excluding ICD-9 `438.x` sequelae).
   - **Top codes** (non-exclusive admissions / % of 4,852 / exclusive admissions):
     - `I69.354` (Hemiplegia & hemiparesis following cerebral infarction, left non-dominant side): **1,582 (32.6%, excl. 1,082)**
     - `I69.351` (Hemiplegia & hemiparesis following cerebral infarction, right dominant side): **1,214 (25.0%, excl. 690)**
     - `I69.398` (Other sequelae of cerebral infarction): **1,194 (24.6%, excl. 714)**
     - `I69.320` (Aphasia following cerebral infarction): **632 (13.0%, excl. 184)**
     - `I69.392` (Facial weakness following cerebral infarction): **385 (7.9%, excl. 109)**
     - `I69.322` (Dysarthria following cerebral infarction): **350 (7.2%, excl. 70)**
     - `I69.391` (Dysphagia following cerebral infarction): **327 (6.7%, excl. 65)**
     - Top 10 `I69.3x` codes cumulatively explain **92.3%** of all 4,852 extra admissions.

2. **Infarction-specific stroke: `CCSR`-only (`CIR020`, $n=9{,}967$, $J=0.9052$, $+945$ admissions, $0$ native-only)**:
   - **Era split**: 123 ICD-9-only admissions; 822 ICD-10-only admissions (46 distinct qualifying codes).
   - **Clinical classes**:
     - **83.6% (790/945)**: ICD-10 **NIH Stroke Scale (`R29.7xx`) severity-score codes** billed on admissions without an `I63` cerebral infarction diagnosis (e.g., stroke mimics, TIAs, hemorrhagic strokes, or negative workups). Top codes: `R29.700` NIHSS 0 (**103, 10.9%**), `R29.702` NIHSS 2 (**76, 8.0%**), `R29.701` NIHSS 1 (**69, 7.3%**), `R29.704` NIHSS 4 (**54, 5.7%**), `R29.703` NIHSS 3 (**50, 5.3%**), `R29.705` NIHSS 5 (**43, 4.6%**).
     - **16.8% (159/945)**: **Intraoperative / postprocedural / iatrogenic cerebrovascular infarction** — ICD-9 `997.02` (*Iatrogenic cerebrovascular infarction or hemorrhage*, mapped via GEM to `I97.81x/I97.82x`, **123 admissions, 13.0%**, accounting for 100% of the 123 ICD-9-only CCSR-only admissions) plus ICD-10 `I97.821`/`I97.81x` (**36 admissions**; top `I97.821`, **26, 2.8%**).

3. **Aligned AFib (`427.31` + `427.32` + `I48`, $n=80{,}989$): `CCSR`-only (`CIR017`, $n=97{,}197$, $J=0.8332$, $+16{,}208$ admissions, $0$ native-only)**:
   - **Era split**: 9,760 ICD-9-only admissions; 6,448 ICD-10-only admissions (20 distinct qualifying codes).
   - **Clinical classes** (non-AFib cardiac dysrhythmias absorbed by broader CCSR category `CIR017` *Cardiac dysrhythmias*):
     - Other / unspecified cardiac dysrhythmias: **7,915 (48.8%)** — led by ICD-9 `427.89` (**7,062, 43.6%, excl. 6,849**) and ICD-10 `I49.8` (**475, 2.9%**)
     - Ventricular tachycardia / fibrillation / flutter: **3,525 (21.7%)** — led by ICD-10 `I47.2` (**1,892, 11.7%**) and ICD-9 `427.1` (**1,630, 10.1%**)
     - Supraventricular tachycardia (SVT): **3,185 (19.7%)** — led by ICD-10 `I47.1` (**2,757, 17.0%**) and ICD-9 `427.0` (**327, 2.0%**)
     - Premature beats / ectopic depolarization (PAC/PVC): **1,285 (7.9%)** — led by ICD-10 `I49.3` (**718, 4.4%**) and ICD-9 `427.69` (**326, 2.0%**)
     - Sick sinus syndrome / SA node dysfunction: **970 (6.0%)** — led by ICD-10 `I49.5` (**558, 3.4%**) and ICD-9 `427.81` (**412, 2.5%**)

### 2b. Patient-Clustered Downstream Contrasts (MIMIC-IV, Supplementary Methods S1 Formula, $G=223{,}452$ patient clusters)

| Contrast (vs Infarction-Specific Native, $n=9{,}022$) | Outcome | Native Mean | Alt Mean | Difference (95% CI) |
| --- | --- | ---: | ---: | ---: |
| `phecodeX` ($n=13{,}874$, $J=0.6503$) | Hospital mortality (pp) | 10.29% | 8.07% | **$-2.213$ ($-2.523$, $-1.904$)** |
| `phecodeX` | Hospital LOS (days) | 9.24 | 8.49 | **$-0.753$ ($-0.894$, $-0.612$)** |
| `phecodeX` | 30-day readmission (pp) | 14.23% | 17.12% | **$+2.891$ ($+2.172$, $+3.611$)** |
| `phecodeX` | Diagnosis count | 17.24 | 18.14 | **$+0.900$ ($+0.768$, $+1.031$)** |
| `phecodeX` | Quan Charlson score | 2.29 | 2.33 | **$+0.041$ ($+0.004$, $+0.077$)** |
| `CCSR` ($n=9{,}967$, $J=0.9052$) | Hospital mortality (pp) | 10.29% | 10.70% | **$+0.409$ ($+0.187$, $+0.632$)** |
| `CCSR` | Hospital LOS (days) | 9.24 | 9.35 | **$+0.109$ ($+0.025$, $+0.193$)** |
| `CCSR` | 30-day readmission (pp) | 14.23% | 14.40% | $+0.170$ ($-0.071$, $+0.411$) |
| `CCSR` | Diagnosis count | 17.24 | 17.43 | **$+0.193$ ($+0.136$, $+0.250$)** |
| `CCSR` | Quan Charlson score | 2.29 | 2.28 | $-0.014$ ($-0.027$, $-0.0004$) |

*Key takeaway*: Even when infarction-specific alignment makes native vs GEM-forward exact ($J=1.000$), `phecodeX` dilutes acute mortality by **$-2.21$ pp** (larger in magnitude than the original broad-prefix GEM-forward shift of $+2.01$ pp) and inflates 30-day readmission by **$+2.89$ pp**, while `CCSR` shifts mortality in the **opposite direction** ($+0.41$ pp) via postprocedural infarctions and NIHSS-coded encounters.

---

## 3. Official CMS FY2018 GEM Sensitivity + Combination-Flag & CCSR Unmapped Audit

Sources: `task3_fy2018_gem_sensitivity_mimic.csv`, `task3_fy2018_gem_sensitivity_eicu.csv`, `task3_gem_flags_and_ccsr_unmapped_audit.json`, `task3_ccsr_unmapped_top_codes.csv`

### 3a. Official CMS FY2018 GEM Provenance & Comparison vs Frozen NBER GEM Snapshot
- **Official CMS FY2018 archive**: `https://www.cms.gov/Medicare/Coding/ICD10/Downloads/2018-ICD-10-CM-General-Equivalence-Mappings.zip` (SHA-256 `1c5e5f14026ace48437a0d1c485d282fb5d171c357c6ab4f7798fc0a1e3624a2`).
  - `2018_I9gem.txt`: 24,860 rows, SHA-256 `44f4079c698efa2c0a8cc159f70075cf6cf23277fdd35ae3416b2bc516652ce3`.
  - `2018_I10gem.txt`: 81,593 rows, SHA-256 `fe679ddbdc2d3e2275574299ca8c2a5e21e0143136a6ae6290cc7dcec1042f2b`.
- **Frozen NBER GEM snapshot**:
  - `icd9toicd10cmgem.csv`: 23,912 rows, SHA-256 `a4da8e8a59b3f7c69e7310f3da44a38cf28c0fd01fd3e35dd66bd2f46e711f7f` (pre-2018 NBER snapshot; 23,021 shared active source–target pairs with FY2018, 464 frozen-only, 1,407 FY2018-only).
  - `icd10cmtoicd9gem.csv`: 78,838 rows, SHA-256 `59e4027fa087e9ca9113a00fa70314ecabd3b4f66fbf99ea225c6c07e30420ec`.

### 3b. 19-Phenotype Native-vs-GEM-Forward Sensitivity (Frozen NBER GEM vs Official CMS FY2018 GEM)
- **eICU-CRD (all 19 phenotypes + infarction-specific stroke)**: **$\max |\Delta J| = 0.000000$** — exact invariance across **19/19 phenotypes** (0 encounters changed in any phenotype).
- **MIMIC-IV overall (all 19 phenotypes)**: **$\max |\Delta J| = 0.000073$ ($7.28\times10^{-5}$)**; **ICD-9-only era**: **$\max |\Delta J| = 0.000029$ ($2.88\times10^{-5}$)**.
  - **18/19 phenotypes are 100% EXACTLY INVARIANT ($\Delta J = 0.000000$, 0 admissions changed)**, including **stroke (broad $J=0.7508$ and infarction-specific $J=1.0000$), COPD ($J=0.8915$), AFib ($J=0.9851$), AMI ($J=1.0000$), CKD ($J=1.0000$), HF ($J=0.99995$)**, DM, sepsis, HTN, asthma, pneumonia, AKI, epilepsy, GI bleed, cirrhosis, UTI, CRC, and PE.
  - Only **MDD** changes by $+11$ admissions out of 90,124 ($J=0.596401 \to 0.596328$, $\Delta J = -0.000073$).
- *Secondary paths in MIMIC-IV under FY2018 GEM*: `GEM-BU` (`gem_fbm`) $\max |\Delta J| = 0.00859$ (HTN $1.0000 \to 0.9914$, $+1{,}647$ via backward FY2018 updates; MDD $-0.000073$; 17/19 unchanged); `CCSR` $\max |\Delta J| = 0.01383$ (CRC $0.9708 \to 0.9570$, $+56$; MDD $-0.000064$; 17/19 unchanged).

### 3c. GEM Flag Handling & Combination-Flag Audit
- **Implementation (`common.py:load_gem`)**: Excludes `no_map == 1`; retains `approximate == 1`; retains `combination == 1` rows as flat individual source$\to$target edges without requiring multi-code scenario/choice-list conjunction.
- **Frozen NBER `icd9toicd10cmgem.csv` (23,912 rows; 14,567 unique ICD-9 codes)**:
  - `no_map = 1`: **425 rows (1.78%)** excluded.
  - `approximate = 1`: **20,379 rows (85.22% of all; 84.96% of 23,487 retained rows)**.
  - `combination = 1`: **2,260 rows (9.45% of all rows; 9.62% of retained rows; 645 unique ICD-9 codes)**. (Comparable in CMS FY2018 `2018_I9gem.txt`: 2,338/24,860 = 9.40%.)
  - **Observed MIMIC-IV ICD-9 rows carrying a `combination = 1` source code**: **12,586 / 2,908,741 rows (0.433%)**.

### 3d. ICD-9 $\to$ GEM $\to$ CCSR v2025.1 Unmapped Diagnosis-Row Audit (MIMIC-IV)
- Total MIMIC-IV ICD-9 diagnosis rows: **2,908,741**.
- Unmapped at the GEM step (frozen GEM): **50,101 rows (1.722%)**, comprising **37,659 rows (1.295%)** flagged `no_map = 1` (led by therapeutic adverse-drug E-codes `E933.1`, `E934.2`, `E932.0` and pressure-ulcer stage codes `707.22`) plus **12,442 rows (0.428%)** of older/deleted 4-digit ICD-9 codes absent from GEM (e.g., `041.4`, `284.1`, `997.4`).
- Mapped by GEM to $\ge 1$ ICD-10 target, yet reaching zero CCSR v2025.1 categories: **0 rows (0.000%)** under both frozen GEM and CMS FY2018 GEM.
- **Total ICD-9 $\to$ GEM $\to$ CCSR unmapped diagnosis-row rate**: **1.722% (50,101 / 2,908,741)** under frozen GEM, and **1.683% (48,961 / 2,908,741)** under CMS FY2018 GEM (e.g., `V64.41` gained target `Z53.31`). Direct ICD-10 $\to$ CCSR v2025.1 unmapped rate: **31 / 3,455,747 rows (0.0009%)**.

---

## 4. MDD Boundary (`+311`) & Downstream Contrasts + eICU `436` `diagnosisstring` Audit

Sources: `task4_mdd_downstream_clustered.csv`, `task4_mdd_plus_311_boundary.csv`, `task4_eicu_436_diagnosisstring_audit.csv`, `task4_eicu_436_summary.json`

### 4a. Original MDD (`296.2/296.3` + `F32/F33`, $n=53{,}750$) Patient-Clustered Contrasts in MIMIC-IV

| Alternative (vs Native, $n=53{,}750$) | Mortality (pp, 95% CI) | LOS (days, 95% CI) | 30-day Readm. (pp, 95% CI) | Diag. Count (95% CI) | Quan Charlson (95% CI) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `GEM-forward` ($n=90{,}124$, $J=0.5964$) | **$-0.103$ ($-0.168$, $-0.038$)** | **$-0.603$ ($-0.647$, $-0.558$)** | **$+0.400$ ($+0.078$, $+0.723$)** | **$-0.954$ ($-1.016$, $-0.891$)** | **$-0.067$ ($-0.086$, $-0.049$)** |
| `phecodeX` ($n=49{,}396$, $J=0.9190$) | **$-0.046$ ($-0.082$, $-0.010$)** | **$-0.129$ ($-0.157$, $-0.100$)** | **$+0.290$ ($+0.170$, $+0.410$)** | **$-0.278$ ($-0.306$, $-0.250$)** | **$-0.037$ ($-0.045$, $-0.029$)** |
| `CCSR` ($n=96{,}119$, $J=0.5586$) | **$-0.115$ ($-0.183$, $-0.047$)** | **$-0.612$ ($-0.660$, $-0.564$)** | **$+0.445$ ($+0.099$, $+0.791$)** | **$-1.071$ ($-1.137$, $-1.004$)** | **$-0.076$ ($-0.096$, $-0.056$)** |

*Native MDD baseline means*: mortality 1.64%, LOS 5.83 days, 30-day readmission 23.76%, diagnosis count 15.32, Quan Charlson 1.76.

### 4b. MDD Boundary Sensitivity: Adding ICD-9 `311` (*Depressive disorder, NEC*) to Native ICD-9 MDD

| Dataset / Scope | Definition | Native $n$ | `GEM-forward` $J$ | `phecodeX` $J$ | `CCSR` $J$ |
| --- | --- | ---: | ---: | ---: | ---: |
| MIMIC-IV Overall | Original (`296.2/296.3` + `F32/F33`) | 53,750 | 0.5964 | 0.9190 | 0.5586 |
| MIMIC-IV Overall | Expanded (`+311`) | 90,089 | **0.9996** (only 35 GEM-only) | **0.5483** (40,693 native-only) | **0.9365** (+6,067 CCSR-only) |
| MIMIC-IV ICD-9-only | Original (`296.2/296.3`) | 4,333 | 0.1064 | 1.0000 | 0.0930 |
| MIMIC-IV ICD-9-only | Expanded (`+311`) | 40,672 | **0.9991** (35 GEM-only) | **0.1065** (36,339 native-only) | **0.8736** (+5,881 CCSR-only) |
| eICU-CRD Hosp. | Original (`296.2/296.3`) | 0 | 0.0000 (not evaluable) | — (0 vs 0) | — |
| eICU-CRD Hosp. | Expanded (`+311`) | 2,933 | **1.0000** (2,933 vs 2,933) | **0.0000** (0 phecodeX) | — |

*Key insight*: Adding `311` eliminates virtually all native-vs-GEM-forward MDD disagreement ($J: 0.5964 \to 0.9996$ in MIMIC-IV; $J=1.0000$ in eICU), **but flips `phecodeX` from high agreement ($0.9190$) to severe disagreement ($0.5483$, ICD-9-only $0.1065$)** because `phecodeX` (`MB_286.2`) does not map `311`.

### 4c. eICU `436` `diagnosisstring` Audit
- Among eICU's **3,396** native-only stroke encounters (7,148 native vs 3,752 GEM-forward):
  - **3,389 / 3,396 (99.79%)** carry ICD-9 `436`, and **100.0% (3,389/3,389 encounters; 8,334 diagnosis rows; 1 unique string)** carry the single clinical `diagnosisstring`: **`neurologic|disorders of vasculature|stroke`**.
  - The remaining **7 / 3,396 (0.21%)** carry ICD-9 `434.90` with `diagnosisstring`: **`cardiovascular|vascular disorders|arterial thromboembolism|CNS`**.
- *Clinical contrast with MIMIC-IV*: Whereas MIMIC-IV native-only stroke was dominated by non-infarction carotid stenosis (`433.10`, 63.9%), eICU native-only stroke consists **almost exclusively (99.8%) of bedside-documented ICU strokes** mapped to `436` by eICU's interface and subsequently dropped by GEM-forward (`436 -> I67.89`).

---

## 5. Leave-One-Phenotype-Out Cross-Database Rank Correlation ($n=17$) + Consistent Permutation $P$

Source: `task5_loo_rank_correlation.csv` (100,000 Monte Carlo permutations, two-sided $P = (b+1)/100{,}001$, average ranks for ties; identical values for MIMIC-IV overall and ICD-9-only instability ranks)

- **Full evaluable panel ($n=18$, excluding eICU MDD with native $n=0$)**: **$\rho = 0.508$ ($0.5077$), permutation $P = 0.033$ ($0.0332$)** (consistent with Table S5; replaces asymptotic $P=0.031$).
- **Leave-stroke-out ($n=17$, dropping `i_stroke`)**: **$\rho = 0.404$ ($0.4042$), permutation $P = 0.109$ ($0.1094$)**.
- **Full leave-one-out range across all 18 subsets ($n=17$)**:
  - Lowest (dropping `i_stroke`): $\rho = 0.404$, $P = 0.109$.
  - Highest (dropping `sepsis`): $\rho = 0.670$, $P = 0.0045$ (followed by dropping `asthma`: $\rho = 0.615$, $P = 0.011$).
  - Dropping any of the 6 tied-zero phenotypes (`ami`, `ckd`, `htn`, `epilepsy`, `gi_bleed`, `uti`): $\rho = 0.470$, $P = 0.057\text{--}0.059$.
  - Dropping `copd` or `dm`: $\rho = 0.500$, $P = 0.043\text{--}0.045$; `afib` or `crc`: $\rho = 0.498$, $P = 0.044\text{--}0.046$; `hf` or `pe`: $\rho = 0.533$, $P = 0.030\text{--}0.031$; `cirrhosis`: $\rho = 0.535$, $P = 0.028$; `pneumonia`: $\rho = 0.525$, $P = 0.032$; `aki`: $\rho = 0.492$, $P = 0.047$.

---

## 6. Non-Circular Temporal Discontinuity Check (`anchor_year_group` & Within-Epoch Era Split)

Sources: `task6_temporal_discontinuity_anchor_year_group.csv`, `task6_temporal_discontinuity_summary.json`, `task6_anchor_year_group_by_era.csv`

### 6a. Stroke Prevalence Across MIMIC-IV `anchor_year_group` Strata (All 546,028 Admissions)

| `anchor_year_group` | Total Adm. | ICD-10-only Share (%) | (a) Broad Native (%) | (b) Infarction-Specific Native (%) | (c) GEM-Forward (%) | (d) `phecodeX` (%) | (e) `CCSR` (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2008 - 2010` | 227,719 | 22.42% | 1.95% (4,431) | 1.17% (2,659) | 1.17% (2,659) | 1.72% (3,927) | 1.23% (2,803) |
| `2011 - 2013` | 114,880 | 28.97% | 2.21% (2,544) | 1.55% (1,776) | 1.55% (1,776) | 2.18% (2,506) | 1.64% (1,881) |
| `2014 - 2016` | 91,088 | 63.47% | 2.40% (2,187) | 1.90% (1,732) | 1.90% (1,732) | 3.08% (2,801) | 2.01% (1,835) |
| `2017 - 2019` | 69,850 | 99.93% | 2.34% (1,634) | 2.34% (1,634) | 2.34% (1,634) | 4.03% (2,817) | 2.76% (1,925) |
| `2020 - 2022` | 42,491 | 99.81% | 2.87% (1,221) | 2.87% (1,221) | 2.87% (1,221) | 4.29% (1,823) | 3.58% (1,523) |
| **$\Delta$ (`2017–2019` vs `2011–2013`)** | — | $+70.96$ pp | $+0.12$ pp ($+5.6\%$) | $+0.79$ pp ($+51.3\%$) | $+0.79$ pp ($+51.3\%$) | **$+1.85$ pp ($+84.9\%$)** | **$+1.12$ pp ($+68.3\%$)** |

### 6b. Within-Cohort ICD-9-Only vs ICD-10-Only Discontinuity Check (Controlling for Patient Enrollment Cohort)

Because early `anchor_year_group` cohorts include longitudinal follow-up admissions spanning into the ICD-10 era (22–63% ICD-10-only), comparing ICD-9-only vs ICD-10-only admissions **within the same `anchor_year_group`** isolates coding-transition discontinuities from cohort-aging/follow-up confounding:

| Stratum (Coded Admissions) | Era | $n$ | Broad Native (%) | Infarction-Specific / GEM-Fwd (%) | `phecodeX` (%) | `CCSR` (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| **All Coded MIMIC-IV** | ICD-9-only | 291,120 | 2.376% | 1.347% | 1.347% | 1.389% |
| **All Coded MIMIC-IV** | ICD-10-only | 254,367 | 2.005% ($-15.6\%$) | 2.005% ($+48.9\%$) | **3.913% ($+190.5\%$, $2.91\times$)** | 2.329% ($+67.7\%$) |
| **`2011 - 2013`** | ICD-9-only | 81,560 | 2.505% | 1.563% | 1.563% | 1.612% |
| **`2011 - 2013`** | ICD-10-only | 33,279 | 1.505% (**$-39.9\%$**) | **1.505% ($-3.7\%$)** | **3.699% ($+136.6\%$, $2.37\times$)** | 1.701% ($+5.5\%$) |
| **`2014 - 2016` (Transition)** | ICD-9-only | 33,219 | 3.465% | 2.095% | 2.095% | 2.201% |
| **`2014 - 2016` (Transition)** | ICD-10-only | 57,816 | 1.792% (**$-48.3\%$**) | **1.792% ($-14.5\%$)** | **3.641% ($+73.8\%$, $1.74\times$)** | 1.910% ($-13.2\%$) |
| **`2017 - 2019`** | ICD-10-only | 69,803 | 2.341% | 2.341% | 4.036% | 2.758% |
| **`2020 - 2022`** | ICD-10-only | 42,411 | 2.879% | 2.879% | 4.298% | **3.591%** ($+24.7\%$ above `I63`) |

*Chart-free temporal interpretation*:
1. **Broad native (`433/434/436` + `I63`)** exhibits an abrupt **downward cliff** across the ICD-9 $\to$ ICD-10 boundary within the same patient cohorts ($-39.9\%$ in `2011–2013`; $-48.3\%$ in `2014–2016`), reflecting the drop-off of non-infarction carotid stenosis (`433.10`).
2. **Infarction-specific native and GEM-forward** provide the **tightest cross-transition continuity** ($1.563\% \to 1.505\%$ in `2011–2013`, $-3.7\%$; $2.095\% \to 1.792\%$ in `2014–2016`, $-14.5\%$).
3. **`phecodeX` (`CV_431.11`)** produces a massive **upward discontinuity** ($2.91\times$ overall, $1.347\% \to 3.913\%$; $2.37\times$ in `2011–2013`; $1.74\times$ in `2014–2016`) driven exclusively by asymmetric inclusion of ICD-10 `I69.3x` sequelae.
4. **`CCSR` (`CIR020`)** remains close to infarction-specific in `2011–2016`, then diverges sharply upward in `2017–2019` ($2.758\%$ vs $2.341\%$) and `2020–2022` ($3.591\%$ vs $2.879\%$, $+0.71$ pp / $+24.7\%$ excess) following post-October-2016 adoption of ICD-10-CM NIHSS severity codes (`R29.7xx`).

---

## File Manifest (`aggregate_results/tier1_20261202/`)

- `TIER1_METRICS_SUMMARY.md` — this human-readable verified summary
- `code/tier1_20261202/run_tier1_revision_analyses.py` — analysis script (parameterized for portable local execution)
- `tier1_manifest.json` — SHA-256 provenance manifest & 136/136 passed assertion log
- `task1_baseline_cohort_record.json` — Task 1 MIMIC-IV & eICU RECORD baseline metrics
- `task2_infarction_stroke_grouper_drivers.csv` — Task 2 top 25 qualifying code drivers for stroke `phecodeX`-only, stroke `CCSR`-only, and aligned AFib `CCSR`-only
- `task2_grouper_driver_class_summary.json` — Task 2 clinical class aggregation
- `task2_infarction_stroke_grouper_endpoints.csv` — Task 2 patient-clustered & iid contrasts for infarction-specific stroke vs `gem_forward`/`phecodeX`/`CCSR`
- `task3_fy2018_gem_sensitivity_mimic.csv` — Task 3 19-phenotype FY2018 vs frozen GEM comparison in MIMIC-IV (`gem_forward`, `gem_fbm`, `ccsr`; overall & ICD-9-only)
- `task3_fy2018_gem_sensitivity_eicu.csv` — Task 3 19-phenotype FY2018 vs frozen GEM comparison in eICU-CRD
- `task3_gem_flags_and_ccsr_unmapped_audit.json` — Task 3 GEM flag statistics (`combination=1`, `approximate=1`, `no_map=1`) and ICD-9$\to$GEM$\to$CCSR unmapped diagnosis-row audit
- `task3_ccsr_unmapped_top_codes.csv` — Task 3 top 25 unmapped ICD-9 codes in MIMIC-IV
- `task4_mdd_downstream_clustered.csv` — Task 4 patient-clustered & iid downstream contrasts for original MDD
- `task4_mdd_plus_311_boundary.csv` — Task 4 MDD `+311` boundary sensitivity in MIMIC-IV & eICU-CRD
- `task4_eicu_436_diagnosisstring_audit.csv` & `task4_eicu_436_summary.json` — Task 4 eICU `436` `diagnosisstring` audit
- `task5_loo_rank_correlation.csv` — Task 5 full ($n=18$) and all 18 leave-one-phenotype-out ($n=17$) Spearman $\rho$ and 100,000-permutation two-sided $P$
- `task6_temporal_discontinuity_anchor_year_group.csv` & `task6_temporal_discontinuity_summary.json` — Task 6 stroke prevalence across MIMIC-IV `anchor_year_group`
- `task6_anchor_year_group_by_era.csv` — Task 6 within-cohort ICD-9-only vs ICD-10-only discontinuity table
