# ICD Phenotype Boundary & Resource Audit

Reproducible analysis code, frozen 19-phenotype definitions, aggregate (non-patient-level) results, figure source data, plotting scripts, validation reports, and checksum-pinned provenance records accompanying the manuscript:

> **Joint Effects of Phenotype Boundaries and ICD Mapping or Grouping Resources on EHR Cohorts: Cross-Database Replication and Downstream Clinical Impact**
>
> **Authors:** Xiangmin Liu, Qian Wang, Ling Yun Chen, and An Fang\*
>
> **Affiliation:** Institute of Medical Information / Medical Library, Chinese Academy of Medical Sciences & Peking Union Medical College, Beijing 100020, China
>
> \*Corresponding author: An Fang (`fang.an@imicams.ac.cn`)

---

## Overview

Diagnosis-code transformations across International Classification of Diseases (ICD) versions and clinical grouping vocabularies can materially alter electronic health record (EHR) cohorts, reflecting the joint effects of phenotype boundary definitions and resource design. This repository provides the complete codebase and aggregate outputs supporting our evaluation across:

- **Primary database:** MIMIC-IV v3.1 (2008--2022; 546,028 hospital admissions; 545,497 coded admissions; 223,452 unique admitted patients; 6,364,488 diagnosis rows).
- **External cross-database replication:** eICU Collaborative Research Database (eICU-CRD) v2.0 (2014--2015; 165,795 adult hospital encounters across 208 hospitals; 140,536 coded encounters; 138,868 unique patients).
- **Phenotype panel & cohort construction paths:** 19 clinical phenotypes frozen in [`code/phenotypes_ijmi.json`](code/phenotypes_ijmi.json), comparing native ICD-9-CM / ICD-10-CM prefix definitions against CMS General Equivalence Mappings (GEM) forward crosswalk (`gem_forward`), GEM bidirectional union (`GEM-BU`; historical software key `gem_fbm`, implementing native | forward | backward union rather than reciprocal matching), phecodeX v1.1 (`phecode`), and AHRQ Clinical Classifications Software Refined (CCSR) v2025.1 (`ccsr`).
- **Targeted boundary, grouping, and temporal sensitivity audits:** Infarction-specific stroke, COPD, atrial fibrillation/flutter, and major depressive disorder (MDD) boundary sensitivities; residual phecodeX (`I69.3x` sequelae) and CCSR (`R29.7xx` NIHSS severity scores and `997.02`/`I97.8xx` postprocedural infarction) code-driver dissections with patient-clustered and hospital-clustered influence-function endpoint contrasts; CMS FY2018 vs. primary NBER FY2013 GEM sensitivity; leave-one-phenotype-out cross-database concordance (100,000 permutations); eICU `436` `diagnosisstring` audit; and MIMIC-IV `anchor_year_group` temporal continuity audits.

---

## Data Governance & Exclusions

This repository strictly complies with PhysioNet credentialed-access data-use agreements and third-party vocabulary redistribution terms:

- **Zero patient-level data:** No raw MIMIC-IV or eICU-CRD tables, no patient or encounter identifiers (`subject_id`, `hadm_id`, `stay_id`, `uniquepid`, `patientunitstayid`, `patienthealthsystemstayid`), and no patient-level derived `.parquet` / `.db` / `.sqlite` caches are included.
- **Zero redistributed third-party mapping tables:** CMS GEM tables (NBER FY2013 and official CMS FY2018), phecodeX v1.1, and AHRQ CCSR v2025.1 files are not redistributed here; users must download them directly from their cited public distributors (instructions and SHA-256 verification hashes below).
- **Strictly aggregate outputs:** All CSV and JSON artifacts under `aggregate_results/` and `figure_source_data/` contain cohort-level, code-level, or hospital-level aggregate statistics only.

---

## Repository Structure

```text
icd-phenotype-boundary-audit/
├── README.md                                  # Project documentation and reproducibility guide
├── LICENSE                                    # MIT License (vendored comorbidipy retains MIT in code/vendor/)
├── .gitignore                                 # Blocks restricted data, caches, mapping tables, and secrets
├── artifact_manifest.json                     # Machine-readable file inventory and SHA-256 hashes
├── figure_manifest.csv                        # Manuscript figure inventory and input mapping
├── SHA256SUMS.txt                             # SHA-256 checksums for all tracked repository files
├── code/
│   ├── README.md                              # MIMIC-IV workflow documentation
│   ├── phenotypes_ijmi.json                   # Frozen 19-phenotype operational definitions
│   ├── common.py                              # Shared normalization, loaders, and cohort-path builders
│   ├── run_all.py                             # Primary MIMIC-IV pipeline entry point
│   ├── run_mapping_panel.py                   # 19-phenotype pairwise agreement & bootstrap CIs
│   ├── run_taxonomy.py                        # Code-level structural/semantic disagreement taxonomy
│   ├── apply_mechanism_bh_fdr.py              # Benjamini-Hochberg FDR adjustment across mechanism tests
│   ├── run_downstream.py                      # Downstream clinical endpoints and standardized differences
│   ├── run_stroke_43310_sensitivity.py        # Original stroke 433.10 sensitivity
│   ├── run_mdd_mapping_drivers.py             # Original MDD GEM-forward code-driver dissection
│   ├── run_stroke_boundary_sensitivity.py     # Exact-code stroke boundary & grouper sensitivity
│   ├── validate_stroke_boundary_sensitivity.py# Stroke boundary validation & 100,000-permutation rank tests
│   ├── run_pre_submission_sensitivity.py      # 19-phenotype scope audit, COPD/AFib variants, clustered CIs
│   ├── build_provenance.py                    # Per-phenotype JSON provenance builder
│   ├── summarize_results.py                   # Aggregate markdown summary generator
│   ├── validate_results.py                    # Core MIMIC-IV automated integrity validator
│   ├── validate_revision_additions.py         # Revision additions validator
│   ├── requirements.txt                       # Core MIMIC-IV / eICU runtime pins
│   ├── requirements_boundary_runtime.txt      # Boundary & clustered sensitivity runtime pins
│   ├── requirements_rank_plot_runtime.txt     # Permutation validation & figure rendering pins
│   ├── eicu_external/
│   │   ├── README.md                          # eICU-CRD v2.0 external validation guide
│   │   ├── run_eicu_external.py               # Primary eICU cross-database replication pipeline
│   │   ├── run_eicu_token_sensitivity.py      # All-valid-token comma-delimited ICD-9 sensitivity
│   │   └── validate_eicu_results.py           # eICU aggregate validation suite
│   ├── tier1_20261202/
│   │   └── run_tier1_revision_analyses.py     # Portable Tier-1 analyses (RECORD, grouper drivers/endpoints,
│   │                                          # FY2018 GEM, MDD +311, eICU 436, LOO rank, temporal audit)
│   └── vendor/
│       ├── COMORBIDIPY_LICENSE.txt            # MIT license for vendored comorbidipy 0.5.0
│       └── comorbidipy/                       # Quan Charlson comorbidity mapping implementation
├── aggregate_results/
│   ├── mimic/                                 # Core MIMIC-IV metrics, taxonomy, endpoints, provenance (19 JSONs)
│   ├── eicu/                                  # Primary eICU-CRD v2.0 replication & site-level metrics
│   ├── eicu_all_tokens/                       # All-valid-token eICU sensitivity outputs
│   ├── legacy/                                # Original stroke defining-code dissection
│   ├── stroke_boundary/                       # Infarction-specific stroke boundary, site & rank outputs
│   ├── scope_cluster/                         # 19-phenotype scope audit, COPD/AFib variants, 450-row clustered CIs
│   └── tier1_20261202/                        # Tier-1 revision aggregate outputs, 136/136 assertions & summary
├── figure_code/
│   ├── plot_ijmi_figures.py                   # Submission-grade figure renderer (Figures 1-5, S1-S2)
│   ├── revision_panels.py                     # Boundary-aware Figure 4 and Figure 5 panel module
│   └── build_revision_tables.py               # Supplementary LaTeX scope & clustered-effect table builder
└── figure_source_data/                        # Exact CSV source data backing Figures 1-5 and S1-S2
```

---

## Obtaining Required Source Data & Mapping Resources

No restricted data or third-party mapping tables are required to inspect `aggregate_results/` or to regenerate the manuscript figures from `aggregate_results/`. To re-execute the cohort-building scripts from scratch, obtain the following datasets and vocabularies independently:

### 1. Credentialed EHR Databases (PhysioNet)

Access requires PhysioNet credentialing, completion of required human-subjects research training (CITI Program), and acceptance of each dataset's Data Use Agreement:

- **MIMIC-IV v3.1:** <https://doi.org/10.13026/kpb9-mt58>
  Place hospital module tables (`admissions.csv.gz`, `patients.csv.gz`, `diagnoses_icd.csv.gz`, `d_icd_diagnoses.csv.gz`) under `<IJMI_MIMIC_DIR>/hosp/` and ICU stays (`icustays.csv.gz`) under `<IJMI_MIMIC_DIR>/icu/`.
- **eICU-CRD v2.0:** <https://doi.org/10.13026/C2WM1R>
  Place `patient.csv.gz`, `diagnosis.csv.gz`, `hospital.csv.gz`, and `SHA256SUMS.txt` under `<EICU_ROOT>/data/` (and set `IJMI_EICU_DIR` to that folder when running Tier-1 analyses).

### 2. Public ICD Mapping & Grouping Resources

Place the downloaded tables in a local directory `<IJMI_MAPS_DIR>` (with official CMS FY2018 files in `<IJMI_MAPS_DIR>/cms_fy2018/`):

- **CMS General Equivalence Mappings (primary NBER-hosted FY2013 CSV snapshot):**
  <https://www.nber.org/research/data/icd-9-cm-and-icd-10-cm-and-icd-10-pcs-crosswalk-or-general-equivalence-mappings>
  Expected filenames: `icd9toicd10cmgem.csv`, `icd10cmtoicd9gem.csv`.
- **CMS General Equivalence Mappings (official CMS FY2018 sensitivity TXT release):**
  Obtain the official FY2018 ICD-9-CM / ICD-10-CM GEM release from CMS (`2018_I9gem.txt`, `2018_I10gem.txt`) and place under `<IJMI_MAPS_DIR>/cms_fy2018/`.
- **phecodeX Vocabulary v1.1:**
  <https://github.com/PheWAS/PhecodeXVocabulary>
  Expected filename: `phecodeX_unrolled_ICD_CM.csv`.
- **AHRQ CCSR for ICD-10-CM Diagnoses v2025.1:**
  <https://hcup-us.ahrq.gov/toolssoftware/ccsr/ccsr_archive.jsp>
  Expected filename: `DXCCSR_v2025-1.csv`.

### 3. Input Resource SHA-256 Verification Checksums

Verify local source files against the exact SHA-256 digests recorded in `aggregate_results/mimic/run_manifest.json`, `aggregate_results/eicu/eicu_run_manifest.json`, and `aggregate_results/tier1_20261202/tier1_manifest.json`:

| Resource / File | Expected SHA-256 |
| --- | --- |
| `code/phenotypes_ijmi.json` | `1dd1235a4c56002f3f9e38f79b265fdb82fdbda5e42904467573f03f50c42e35` |
| `icd9toicd10cmgem.csv` (NBER FY2013 GEM) | `a4da8e8a59b3f7c69e7310f3da44a38cf28c0fd01fd3e35dd66bd2f46e711f7f` |
| `icd10cmtoicd9gem.csv` (NBER FY2013 GEM) | `59e4027fa087e9ca9113a00fa70314ecabd3b4f66fbf99ea225c6c07e30420ec` |
| `2018_I9gem.txt` (CMS FY2018 GEM) | `44f4079c698efa2c0a8cc159f70075cf6cf23277fdd35ae3416b2bc516652ce3` |
| `2018_I10gem.txt` (CMS FY2018 GEM) | `fe679ddbdc2d3e2275574299ca8c2a5e21e0143136a6ae6290cc7dcec1042f2b` |
| `phecodeX_unrolled_ICD_CM.csv` (v1.1) | `31705ab956267abee83bc363a5c8a0f7c1489daad8cc6f347facb1443dc6ffd5` |
| `DXCCSR_v2025-1.csv` (v2025.1) | `5c458b82496e56baea12bd086edeb12fafb1a85b636d5c508c3216fd02f5c804` |
| MIMIC-IV `hosp/diagnoses_icd.csv.gz` | `47665a41b2a3ad990d6f314062d5bd6d29d467b0fd402dd94662044ec8b073d2` |
| MIMIC-IV `hosp/admissions.csv.gz` | `a9584ed88e9ed664a2f66f86a5cf9fd175c8bb0af50e3b6115598b19e978384e` |
| MIMIC-IV `hosp/patients.csv.gz` | `4c7507de7ecad8c5ba7647ea4d26018e88ff6672c5fc22ab59c2a5697d687cdd` |
| MIMIC-IV `icu/icustays.csv.gz` | `3c590ed37f1fb7a77a128f2f6961f836001512ba81adcd0dfeced2702f96bc5f` |
| eICU-CRD `patient.csv.gz` | `2acf25f75144c5fc8a2a5b68c6741edac2dc7ca51021127f73e12f7428dc392b` |
| eICU-CRD `diagnosis.csv.gz` | `1bc15709cfe9b376ef1da8b1ea47f61993e3d7dcc942f7c1eccbf162e5f2e0c8` |
| eICU-CRD `hospital.csv.gz` | `16684f45680921fb263fdd057ac9217093a9e81fc663228480e0d6a4665390a6` |

---

## Environment Setup

Recorded execution environments across the workflow stages:

- **Core MIMIC-IV & eICU-CRD pipelines:** Python 3.12.9 (`code/requirements.txt`: pandas 3.0.3, NumPy 2.1.2).
- **Boundary, clustered-endpoint, and Tier-1 analyses:** Python 3.10.12 (`code/requirements_boundary_runtime.txt`: pandas 2.3.3, NumPy 2.2.6, pyarrow 23.0.1).
- **Permutation validation and figure generation:** Python 3.13.7 (`code/requirements_rank_plot_runtime.txt`: pandas 2.3.2, NumPy 2.4.6, SciPy 1.18.0, matplotlib 3.10.9, Pillow 12.2.0).

Install dependencies into an isolated virtual environment matching your target stage:

```bash
# Core cohort analysis
python -m pip install -r code/requirements.txt

# Boundary, clustered-endpoint & Tier-1 analyses
python -m pip install -r code/requirements_boundary_runtime.txt

# Figure regeneration & permutation validation
python -m pip install -r code/requirements_rank_plot_runtime.txt
```

---

## Reproducibility Workflow

### 1. Regenerate Manuscript Figures & Supplementary Tables (No Restricted Data Required)

All main figures (Figures 1--5), supplementary figures (Figures S1--S2), figure source CSVs, and supplementary scope/clustered-effect LaTeX tables can be regenerated directly from the included aggregate outputs:

```bash
python figure_code/plot_ijmi_figures.py \
  --results aggregate_results/mimic \
  --legacy-results aggregate_results/legacy \
  --eicu-results aggregate_results/eicu \
  --boundary-results aggregate_results/stroke_boundary \
  --audit-results aggregate_results/scope_cluster \
  --output regenerated_figures

python figure_code/build_revision_tables.py \
  --results aggregate_results/scope_cluster \
  --paper regenerated_figures
```

Outputs are written to `regenerated_figures/generated/` (editable PDF/SVG, 600-dpi TIFF, 300-dpi PNG previews) and `regenerated_figures/source_data/`.

### 2. Re-execute Core MIMIC-IV v3.1 Workflow

```bash
cd code
export IJMI_MIMIC_DIR=/path/to/mimic-iv-3.1
export IJMI_MAPS_DIR=/path/to/icd-maps
python run_all.py
```

Optional overrides: `IJMI_RESULTS_DIR` and `IJMI_CACHE_DIR`. Keep the local `cache/` directory private—it stores derived patient-level cohort memberships and admission features required by downstream sensitivity scripts and must never be committed or shared.

### 3. Re-execute eICU-CRD v2.0 Cross-Database Replication

Place credentialed eICU tables under `<EICU_ROOT>/data/` (`patient.csv.gz`, `diagnosis.csv.gz`, `hospital.csv.gz`, and `SHA256SUMS.txt`), then run:

```bash
cd code/eicu_external
python run_eicu_external.py \
  --root /path/to/eicu-workdir \
  --maps /path/to/icd-maps \
  --mimic-results ../results \
  --phenotypes ../phenotypes_ijmi.json \
  --charlson-mapping ../vendor/comorbidipy/mapping.py

python run_eicu_token_sensitivity.py \
  --root /path/to/eicu-workdir \
  --maps /path/to/icd-maps \
  --mimic-results ../results \
  --phenotypes ../phenotypes_ijmi.json \
  --charlson-mapping ../vendor/comorbidipy/mapping.py
```

### 4. Re-execute Boundary, Scope, and Clustered-Endpoint Sensitivities

After Stages 2 and 3 have built the local private caches under `code/cache/` and `code/eicu_external/`, run from `code/`:

```bash
python run_stroke_boundary_sensitivity.py --self-test
python run_pre_submission_sensitivity.py --self-test

python run_stroke_boundary_sensitivity.py \
  --project . \
  --mimic /path/to/mimic-iv-3.1 \
  --maps /path/to/icd-maps \
  --out stroke_boundary_rerun

python validate_stroke_boundary_sensitivity.py \
  --results stroke_boundary_rerun \
  --concordance eicu_external/results/cross_dataset_concordance.csv

python run_pre_submission_sensitivity.py \
  --project . \
  --mimic /path/to/mimic-iv-3.1 \
  --maps /path/to/icd-maps \
  --out scope_cluster_rerun
```

### 5. Re-execute Tier-1 Revision Aggregate Analyses

Set environment variables pointing to your local credentialed datasets, mapping directories, and local caches from Stages 2--3, then run from the repository root:

```bash
export IJMI_MIMIC_DIR=/path/to/mimic-iv-3.1
export IJMI_EICU_DIR=/path/to/eicu-crd-2.0
export IJMI_MAPS_DIR=/path/to/icd-maps
export IJMI_CMS_FY2018_DIR=/path/to/icd-maps/cms_fy2018
export IJMI_CODE_DIR="$(pwd)/code"
export IJMI_CACHE_DIR="$(pwd)/code/cache"
export IJMI_RESULTS_DIR="$(pwd)/code/results"
export IJMI_EICU_RESULTS_DIR="$(pwd)/code/eicu_external/results"
export IJMI_TIER1_OUT_DIR="$(pwd)/aggregate_results/tier1_20261202_rerun"

python code/tier1_20261202/run_tier1_revision_analyses.py
```

This script executes all six Tier-1 analyses (RECORD baseline cohort metrics, infarction-specific stroke and aligned AFib grouper code drivers and patient-clustered endpoints, CMS FY2018 GEM sensitivity and GEM-flag/CCSR unmapped audit, MDD `+311` and eICU `436` `diagnosisstring` audits, 100,000-permutation leave-one-phenotype-out rank concordance, and MIMIC-IV `anchor_year_group` temporal continuity) and enforces 136 built-in reproduction and consistency assertions.

> **Portability note:** For public release, path constants in `code/tier1_20261202/run_tier1_revision_analyses.py` were parameterized via environment variables with all analytical logic preserved verbatim. `aggregate_results/tier1_20261202/tier1_manifest.json` retains the original executed-script SHA-256 (`06309350...`) and all input-file checksums.

---

## Verification & Provenance Integrity

Verify repository file integrity with:

```bash
sha256sum -c SHA256SUMS.txt
```

Automated validation logs included in this repository:

- `aggregate_results/mimic/validation_report.json` & `revision_additions_validation.json`
- `aggregate_results/stroke_boundary/stroke_boundary_validation.json`
- `aggregate_results/scope_cluster/pre_submission_validation.json` (276 checks passed)
- `aggregate_results/tier1_20261202/tier1_manifest.json` (136/136 assertions passed)

### Methodological Boundaries

- Exact-code stroke, COPD, atrial fibrillation/flutter, and MDD variants are operational sensitivity diagnostics rather than chart-validated clinical reference standards.
- The historical software key `gem_fbm` denotes GEM bidirectional union (`GEM-BU`), not a reciprocal-matching algorithm.
- One-way patient-clustered and hospital-clustered influence-function variances are reported as separate alternatives rather than simultaneous two-way clustering.

---

## Funding & License

This work was supported by the 2025 National Science and Technology Library Special Project "Medical Domain Normative Data Processing and Enrichment" (`2025XM1801`).

Repository code and documentation are released under the [MIT License](LICENSE). The vendored `comorbidipy` 0.5.0 implementation in `code/vendor/comorbidipy/` retains its original MIT License ([`code/vendor/COMORBIDIPY_LICENSE.txt`](code/vendor/COMORBIDIPY_LICENSE.txt)).
