#!/usr/bin/env python3
"""External validation of phenotype-specific crosswalk sensitivity in eICU-CRD v2.0.

Primary validation:
  * adult hospitalizations (patientHealthSystemStayID)
  * the first code in diagnosis.ICD9Code as the documented ICD-9 source
  * frozen native ICD-9 prefixes versus the same CMS GEM-forward resource

Secondary analyses:
  * phecodeX mapping from the same ICD-9 source
  * patientUnitStayID sensitivity analysis
  * hospital-level heterogeneity (union >= 50 hospitalizations)
  * mortality/LOS contrasts for stroke, COPD, and AMI

The script deliberately does not construct GEM-FBM, CCSR, or 30-day readmission
endpoints in eICU because they are not structurally comparable to the MIMIC-IV
primary analysis.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import platform
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


SEED = 20260909
BOOTSTRAP_REPLICATES = 2000
SITE_MIN_UNION = 50
PRIMARY_PATH = "gem_forward"
SECONDARY_PATH = "phecode"
PATHS = ["native", PRIMARY_PATH, SECONDARY_PATH]
DOWNSTREAM_FOCUS = ["i_stroke", "copd", "ami"]
CONTINUOUS = ["age", "diagnosis_count", "charlson_quan", "hospital_los_days"]
BINARY = ["female", "hospital_mortality"]
RACE_LEVELS = ["White", "Black", "Hispanic_or_Latino", "Asian", "Other_or_unknown"]
ICD9_PATTERN = re.compile(r"^(?:\d{3,5}|E\d{3,4}|V\d{2,4})$")


def nodot(value: object) -> str:
    if pd.isna(value):
        return ""
    return re.sub(r"[^A-Z0-9]", "", str(value).strip().upper())


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_expected_hashes(path: Path) -> dict[str, str]:
    output: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        match = re.match(r"^([0-9a-f]{64})\s+(.+)$", line.strip())
        if match:
            output[match.group(2)] = match.group(1)
    return output


def load_gem(path: Path) -> dict[str, list[str]]:
    frame = pd.read_csv(path, dtype=str)
    frame["no_map"] = frame["no_map"].fillna("0")
    frame = frame[frame["no_map"] != "1"]
    mapping: dict[str, list[str]] = defaultdict(list)
    for source, target in zip(frame["icd9cm"].map(nodot), frame["icd10cm"].map(nodot)):
        if source and target and target not in mapping[source]:
            mapping[source].append(target)
    return dict(mapping)


def load_phecode(path: Path) -> dict[str, set[str]]:
    frame = pd.read_csv(path, dtype=str)
    frame = frame[frame["vocabulary_id"].astype(str).str.upper() == "ICD9CM"]
    mapping: dict[str, set[str]] = defaultdict(set)
    for code, phecode in zip(frame["icd"].map(nodot), frame["phecode"].astype(str)):
        if code and phecode and phecode.lower() not in {"nan", "none"}:
            mapping[code].add(phecode)
    return dict(mapping)


def starts_any(code: str, prefixes: list[str]) -> bool:
    return any(code.startswith(prefix) for prefix in prefixes)


def parse_age(value: object) -> float:
    text = str(value).strip()
    if text == "> 89":
        return 90.0
    try:
        return float(text)
    except (TypeError, ValueError):
        return np.nan


def collapse_race(value: object) -> str:
    text = str(value).strip().upper()
    if "CAUCASIAN" in text or "WHITE" in text:
        return "White"
    if "AFRICAN" in text or "BLACK" in text:
        return "Black"
    if "HISPANIC" in text or "LATINO" in text:
        return "Hispanic_or_Latino"
    if "ASIAN" in text:
        return "Asian"
    return "Other_or_unknown"


def bootstrap_jaccard(
    both: int, only_left: int, only_right: int, neither: int, seed: int
) -> tuple[float, float]:
    total = both + only_left + only_right + neither
    if total == 0:
        return 1.0, 1.0
    rng = np.random.default_rng(seed)
    probabilities = np.array([both, only_left, only_right, neither], dtype=float) / total
    samples = rng.multinomial(total, probabilities, size=BOOTSTRAP_REPLICATES)
    unions = samples[:, 0] + samples[:, 1] + samples[:, 2]
    values = np.divide(samples[:, 0], unions, out=np.ones(len(samples)), where=unions > 0)
    return tuple(np.quantile(values, [0.025, 0.975]))


def mean_ci(values: np.ndarray) -> tuple[float, float, float]:
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return np.nan, np.nan, np.nan
    mean = float(np.mean(values))
    if len(values) == 1:
        return mean, np.nan, np.nan
    half = 1.96 * float(np.std(values, ddof=1)) / math.sqrt(len(values))
    return mean, mean - half, mean + half


def wilson_ci(values: np.ndarray) -> tuple[float, float, float]:
    values = values[np.isfinite(values)]
    n = len(values)
    if n == 0:
        return np.nan, np.nan, np.nan
    proportion = float(np.mean(values))
    z = 1.96
    denominator = 1 + z * z / n
    center = (proportion + z * z / (2 * n)) / denominator
    half = z * math.sqrt(proportion * (1 - proportion) / n + z * z / (4 * n * n)) / denominator
    return proportion, center - half, center + half


def standardized_difference(left: np.ndarray, right: np.ndarray, binary: bool = False) -> float:
    left = left[np.isfinite(left)]
    right = right[np.isfinite(right)]
    if len(left) == 0 or len(right) == 0:
        return np.nan
    if binary:
        p_left, p_right = float(left.mean()), float(right.mean())
        denominator = math.sqrt((p_left * (1 - p_left) + p_right * (1 - p_right)) / 2)
    else:
        denominator = math.sqrt((np.var(left, ddof=1) + np.var(right, ddof=1)) / 2)
    return (float(right.mean()) - float(left.mean())) / denominator if denominator else 0.0


def influence_difference(
    frame: pd.DataFrame, left_ids: set[int], right_ids: set[int], variable: str
) -> tuple[float, float, float, float]:
    values = frame[variable].to_numpy(dtype=float)
    valid = np.isfinite(values)
    left = frame["hospitalization_id"].isin(left_ids).to_numpy() & valid
    right = frame["hospitalization_id"].isin(right_ids).to_numpy() & valid
    if left.sum() == 0 or right.sum() == 0:
        return np.nan, np.nan, np.nan, np.nan
    mean_left = float(values[left].mean())
    mean_right = float(values[right].mean())
    p_left, p_right = float(left.mean()), float(right.mean())
    safe_values = np.where(valid, values, 0.0)
    influence = right * (safe_values - mean_right) / p_right - left * (safe_values - mean_left) / p_left
    estimate = mean_right - mean_left
    se = float(np.std(influence, ddof=1) / math.sqrt(len(frame)))
    return estimate, se, estimate - 1.96 * se, estimate + 1.96 * se


def parse_diagnoses(data_dir: Path, patient_link: pd.DataFrame, out_dir: Path) -> tuple[pd.DataFrame, dict]:
    source = pd.read_csv(
        data_dir / "diagnosis.csv.gz",
        usecols=["diagnosisid", "patientunitstayid", "icd9code"],
        dtype={"diagnosisid": "int64", "patientunitstayid": "int64", "icd9code": str},
    )
    raw = source["icd9code"].fillna("").astype(str).str.strip()
    first = raw.str.split(",", n=1).str[0].map(nodot)
    source["source_code"] = first
    source["has_multiple_codes"] = raw.str.contains(",", regex=False)
    source["valid_icd9_format"] = source["source_code"].map(lambda x: bool(ICD9_PATTERN.fullmatch(x)))
    merged = source.merge(patient_link, on="patientunitstayid", how="left", validate="many_to_one")

    profile = {
        "diagnosis_rows": int(len(source)),
        "coded_rows": int(raw.ne("").sum()),
        "coded_fraction": float(raw.ne("").mean()),
        "rows_with_multiple_codes": int(source["has_multiple_codes"].sum()),
        "multiple_code_fraction_among_coded": float(source.loc[raw.ne(""), "has_multiple_codes"].mean()),
        "unique_first_codes": int(source.loc[source.source_code.ne(""), "source_code"].nunique()),
        "valid_icd9_format_rows": int(source["valid_icd9_format"].sum()),
        "nonstandard_or_non_icd9_first_code_rows": int((raw.ne("") & ~source["valid_icd9_format"]).sum()),
        "v_code_rows": int(source.source_code.str.startswith("V").sum()),
        "e_code_rows": int(source.source_code.str.startswith("E").sum()),
        "missing_patient_link_rows": int(merged.patienthealthsystemstayid.isna().sum()),
    }
    valid = merged[
        merged["valid_icd9_format"]
        & merged["patienthealthsystemstayid"].notna()
        & merged["adult_eligible"]
    ].copy()
    valid["patienthealthsystemstayid"] = valid["patienthealthsystemstayid"].astype("int64")
    valid = valid.drop_duplicates(["patienthealthsystemstayid", "patientunitstayid", "source_code"])
    valid[["patienthealthsystemstayid", "patientunitstayid", "hospitalid", "source_code"]].to_parquet(
        out_dir / "cleaned_icd9_source.parquet", index=False
    )
    profile["adult_valid_icd9_rows_after_unit_code_dedup"] = int(len(valid))
    profile["adult_hospitalizations_with_valid_icd9"] = int(valid.patienthealthsystemstayid.nunique())
    profile["adult_unit_stays_with_valid_icd9"] = int(valid.patientunitstayid.nunique())
    return valid, profile


def build_patient_tables(data_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    patient = pd.read_csv(data_dir / "patient.csv.gz", dtype=str)
    integer_columns = ["patientunitstayid", "patienthealthsystemstayid", "hospitalid"]
    for column in integer_columns:
        patient[column] = pd.to_numeric(patient[column], errors="raise").astype("int64")
    patient["age_numeric"] = patient["age"].map(parse_age)
    patient["adult_eligible"] = patient["age_numeric"].ge(18) & patient["age_numeric"].notna()
    patient["female"] = patient["gender"].astype(str).str.upper().eq("FEMALE").astype(float)
    patient["race_group"] = patient["ethnicity"].map(collapse_race)
    patient["hospital_mortality"] = patient["hospitaldischargestatus"].astype(str).str.upper().eq("EXPIRED").astype(float)
    admit_offset = pd.to_numeric(patient["hospitaladmitoffset"], errors="coerce")
    discharge_offset = pd.to_numeric(patient["hospitaldischargeoffset"], errors="coerce")
    patient["hospital_los_days"] = (discharge_offset - admit_offset) / 1440.0
    patient.loc[patient.hospital_los_days < 0, "hospital_los_days"] = np.nan

    link = patient[["patientunitstayid", "patienthealthsystemstayid", "hospitalid", "adult_eligible"]].copy()
    if link.patientunitstayid.duplicated().any():
        raise ValueError("patientUnitStayID must be unique in patient.csv.gz")

    adults = patient[patient.adult_eligible].copy()
    hosp = adults.groupby("patienthealthsystemstayid", as_index=False).agg(
        hospitalid=("hospitalid", "first"),
        age=("age_numeric", "median"),
        female=("female", "first"),
        race_group=("race_group", "first"),
        hospital_mortality=("hospital_mortality", "max"),
        hospital_los_days=("hospital_los_days", "median"),
        n_unit_stays=("patientunitstayid", "nunique"),
    ).rename(columns={"patienthealthsystemstayid": "hospitalization_id"})

    hospital_inconsistency = adults.groupby("patienthealthsystemstayid")["hospitalid"].nunique().gt(1).sum()
    profile = {
        "patient_rows": int(len(patient)),
        "unique_unit_stays": int(patient.patientunitstayid.nunique()),
        "unique_hospitalizations": int(patient.patienthealthsystemstayid.nunique()),
        "adult_unit_stays": int(adults.patientunitstayid.nunique()),
        "adult_hospitalizations": int(hosp.hospitalization_id.nunique()),
        "age_missing_rows": int(patient.age_numeric.isna().sum()),
        "pediatric_rows_excluded": int(patient.age_numeric.lt(18).sum()),
        "age_over_89_rows_encoded_as_90": int(patient.age.astype(str).str.strip().eq("> 89").sum()),
        "hospital_los_missing_or_negative_adult_hospitalizations": int(hosp.hospital_los_days.isna().sum()),
        "hospital_id_inconsistent_within_hospitalization": int(hospital_inconsistency),
    }
    return patient, hosp, profile


def construct_cohorts(
    diagnoses: pd.DataFrame,
    phenotypes: list[dict],
    gem: dict[str, list[str]],
    phecode: dict[str, set[str]],
) -> dict[str, dict[str, dict[str, set[int]]]]:
    output: dict[str, dict[str, dict[str, set[int]]]] = {
        "hospitalization": {},
        "unit_stay": {},
    }
    unit_columns = {"hospitalization": "patienthealthsystemstayid", "unit_stay": "patientunitstayid"}
    codes = diagnoses["source_code"]

    for phenotype in phenotypes:
        pid = phenotype["id"]
        p9 = [nodot(x) for x in phenotype["icd9_prefixes"]]
        p10 = [nodot(x) for x in phenotype["icd10_prefixes"]]
        phe_prefixes = phenotype["phecode_prefixes"]
        native_mask = codes.map(lambda code: starts_any(code, p9))
        gem_source_codes = {
            source for source, targets in gem.items() if any(starts_any(target, p10) for target in targets)
        }
        gem_mask = codes.isin(gem_source_codes)
        phe_source_codes = {
            source
            for source, mapped in phecode.items()
            if any(any(value == prefix or value.startswith(prefix) for prefix in phe_prefixes) for value in mapped)
        }
        phe_mask = codes.isin(phe_source_codes)
        for unit_name, id_column in unit_columns.items():
            output[unit_name][pid] = {
                "native": set(diagnoses.loc[native_mask, id_column].astype(int).unique()),
                "gem_forward": set(diagnoses.loc[gem_mask, id_column].astype(int).unique()),
                "phecode": set(diagnoses.loc[phe_mask, id_column].astype(int).unique()),
            }
    return output


def cohort_outputs(
    cohorts: dict[str, dict[str, dict[str, set[int]]]],
    phenotypes: list[dict],
    universes: dict[str, set[int]],
    out_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    names = {x["id"]: x["name"] for x in phenotypes}
    summaries: list[dict] = []
    comparisons: list[dict] = []
    memberships: list[pd.DataFrame] = []
    for unit_index, unit_name in enumerate(["hospitalization", "unit_stay"]):
        universe = universes[unit_name]
        for phenotype_index, (pid, paths) in enumerate(cohorts[unit_name].items()):
            native = paths["native"]
            for path, ids in paths.items():
                summaries.append({
                    "analysis_unit": unit_name,
                    "phenotype_id": pid,
                    "phenotype": names[pid],
                    "path": path,
                    "n": len(ids),
                    "prevalence": len(ids) / len(universe),
                    "absolute_difference_vs_native": len(ids) - len(native),
                    "relative_difference_vs_native": (len(ids) - len(native)) / len(native) if native else np.nan,
                    "jaccard_vs_native": len(native & ids) / len(native | ids) if native | ids else 1.0,
                })
                memberships.append(pd.DataFrame({
                    "analysis_unit": unit_name,
                    "phenotype_id": pid,
                    "path": path,
                    "entity_id": sorted(ids),
                }))
            for path_index, path in enumerate([PRIMARY_PATH, SECONDARY_PATH]):
                right = paths[path]
                both = len(native & right)
                only_native = len(native - right)
                only_path = len(right - native)
                union = both + only_native + only_path
                neither = len(universe) - union
                low, high = bootstrap_jaccard(
                    both, only_native, only_path, neither,
                    SEED + unit_index * 100000 + phenotype_index * 100 + path_index,
                )
                comparisons.append({
                    "analysis_unit": unit_name,
                    "phenotype_id": pid,
                    "phenotype": names[pid],
                    "path_a": "native",
                    "path_b": path,
                    "n_a": len(native),
                    "n_b": len(right),
                    "intersection": both,
                    "union": union,
                    "only_a": only_native,
                    "only_b": only_path,
                    "absolute_cohort_difference": len(right) - len(native),
                    "relative_cohort_difference": (len(right) - len(native)) / len(native) if native else np.nan,
                    "disagreement_rate_all_admissions": (only_native + only_path) / len(universe),
                    "disagreement_rate_within_union": (only_native + only_path) / union if union else 0.0,
                    "jaccard": both / union if union else 1.0,
                    "jaccard_ci_low": low,
                    "jaccard_ci_high": high,
                    "bootstrap_replicates": BOOTSTRAP_REPLICATES,
                })
    summary_df = pd.DataFrame(summaries)
    comparison_df = pd.DataFrame(comparisons)
    membership_df = pd.concat(memberships, ignore_index=True)
    summary_df.to_csv(out_dir / "eicu_phenotype_summary.csv", index=False)
    comparison_df.to_csv(out_dir / "eicu_cohort_metrics.csv", index=False)
    membership_df.to_parquet(out_dir / "eicu_cohort_membership.parquet", index=False)
    return summary_df, comparison_df, membership_df


def site_outputs(
    cohorts: dict[str, dict[str, dict[str, set[int]]]],
    hospital_features: pd.DataFrame,
    phenotypes: list[dict],
    out_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    site_lookup = hospital_features.set_index("hospitalization_id")["hospitalid"].to_dict()
    all_sites = sorted(hospital_features.hospitalid.unique())
    names = {x["id"]: x["name"] for x in phenotypes}
    rows: list[dict] = []
    for pid, paths in cohorts["hospitalization"].items():
        native = paths["native"]
        gem = paths[PRIMARY_PATH]
        for site in all_sites:
            site_native = {x for x in native if site_lookup.get(x) == site}
            site_gem = {x for x in gem if site_lookup.get(x) == site}
            both = len(site_native & site_gem)
            only_native = len(site_native - site_gem)
            only_gem = len(site_gem - site_native)
            union = both + only_native + only_gem
            if union < SITE_MIN_UNION:
                continue
            rows.append({
                "phenotype_id": pid,
                "phenotype": names[pid],
                "hospitalid": int(site),
                "native_n": len(site_native),
                "gem_forward_n": len(site_gem),
                "intersection": both,
                "union": union,
                "only_native": only_native,
                "only_gem_forward": only_gem,
                "jaccard": both / union,
                "below_0_90": both / union < 0.90,
            })
    site = pd.DataFrame(rows)
    site.to_csv(out_dir / "eicu_site_metrics.csv", index=False)
    summary_rows = []
    for pid, group in site.groupby("phenotype_id"):
        summary_rows.append({
            "phenotype_id": pid,
            "phenotype": names[pid],
            "eligible_hospitals": int(len(group)),
            "median_site_jaccard": float(group.jaccard.median()),
            "q1_site_jaccard": float(group.jaccard.quantile(0.25)),
            "q3_site_jaccard": float(group.jaccard.quantile(0.75)),
            "min_site_jaccard": float(group.jaccard.min()),
            "max_site_jaccard": float(group.jaccard.max()),
            "hospitals_below_0_90": int(group.below_0_90.sum()),
            "proportion_hospitals_below_0_90": float(group.below_0_90.mean()),
        })
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(out_dir / "eicu_site_summary.csv", index=False)
    return site, summary


def cross_dataset_outputs(eicu_metrics: pd.DataFrame, mimic_metrics_path: Path, out_dir: Path) -> tuple[pd.DataFrame, dict]:
    eicu = eicu_metrics[
        (eicu_metrics.analysis_unit == "hospitalization") & (eicu_metrics.path_b == PRIMARY_PATH)
    ][["phenotype_id", "phenotype", "n_a", "jaccard"]].rename(
        columns={"n_a": "eicu_native_n", "jaccard": "eicu_jaccard"}
    )
    mimic = pd.read_csv(mimic_metrics_path)
    mimic = mimic[(mimic.path_a == "native") & (mimic.path_b == PRIMARY_PATH) & mimic.stratum.isin(["overall", "icd9"])]
    wide = mimic.pivot(index="phenotype_id", columns="stratum", values="jaccard").reset_index().rename(
        columns={"overall": "mimic_overall_jaccard", "icd9": "mimic_icd9_jaccard"}
    )
    comparison = eicu.merge(wide, on="phenotype_id", how="left", validate="one_to_one")
    for column in ["eicu_jaccard", "mimic_overall_jaccard", "mimic_icd9_jaccard"]:
        comparison[column.replace("jaccard", "instability")] = 1 - comparison[column]
        comparison[column.replace("jaccard", "instability_rank")] = comparison[
            column.replace("jaccard", "instability")
        ].rank(method="min", ascending=False).astype(int)
    comparison.to_csv(out_dir / "cross_dataset_concordance.csv", index=False)

    statistics: dict[str, object] = {"n_phenotypes": int(len(comparison)), "primary_path": PRIMARY_PATH}
    for label, column in [("like_for_like_icd9", "mimic_icd9_instability"), ("main_mimic_overall", "mimic_overall_instability")]:
        result = spearmanr(comparison[column], comparison["eicu_instability"])
        statistics[label] = {"spearman_rho": float(result.statistic), "p_value": float(result.pvalue)}
    evaluable = comparison[comparison.eicu_native_n > 0]
    sensitivity: dict[str, object] = {"n_phenotypes": int(len(evaluable)), "exclusion_rule": "eICU native cohort n = 0"}
    for label, column in [("like_for_like_icd9", "mimic_icd9_instability"), ("main_mimic_overall", "mimic_overall_instability")]:
        result = spearmanr(evaluable[column], evaluable["eicu_instability"])
        sensitivity[label] = {"spearman_rho": float(result.statistic), "p_value": float(result.pvalue)}
    statistics["sensitivity_excluding_zero_native_eicu"] = sensitivity
    with (out_dir / "cross_dataset_statistics.json").open("w", encoding="utf-8") as handle:
        json.dump(statistics, handle, indent=2)
    return comparison, statistics


def load_charlson_mapping(path: Path) -> dict:
    spec = importlib.util.spec_from_file_location("comorbidipy_mapping", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module.mapping["charlson_icd9_quan"]


def add_hospital_features(
    hospital_features: pd.DataFrame,
    diagnoses: pd.DataFrame,
    charlson_mapping_path: Path,
) -> pd.DataFrame:
    unique_codes = diagnoses[["patienthealthsystemstayid", "source_code"]].drop_duplicates()
    diagnosis_count = unique_codes.groupby("patienthealthsystemstayid").size().rename("diagnosis_count")
    features = hospital_features.merge(
        diagnosis_count, left_on="hospitalization_id", right_index=True, how="left"
    )
    features["diagnosis_count"] = features.diagnosis_count.fillna(0).astype(float)

    condition_map = load_charlson_mapping(charlson_mapping_path)
    condition_frames = []
    for condition, prefixes in condition_map.items():
        mask = unique_codes.source_code.str.startswith(tuple(prefixes))
        if mask.any():
            temp = unique_codes.loc[mask, ["patienthealthsystemstayid"]].drop_duplicates()
            temp["condition"] = condition
            condition_frames.append(temp)
    long = pd.concat(condition_frames, ignore_index=True).drop_duplicates()
    wide = long.assign(value=1).pivot(index="patienthealthsystemstayid", columns="condition", values="value").fillna(0)
    columns = ["ami", "chf", "pvd", "cevd", "dementia", "copd", "rheumd", "pud", "mld", "diab", "diabwc", "hp", "rend", "canc", "msld", "metacanc", "aids"]
    weights = {"ami": 0, "chf": 2, "pvd": 0, "cevd": 0, "dementia": 2, "copd": 1, "rheumd": 1, "pud": 0, "mld": 2, "diab": 0, "diabwc": 1, "hp": 2, "rend": 1, "canc": 2, "msld": 4, "metacanc": 6, "aids": 2}
    wide = wide.reindex(columns=columns, fill_value=0)
    wide.loc[wide.msld == 1, "mld"] = 0
    wide.loc[wide.diabwc == 1, "diab"] = 0
    wide.loc[wide.metacanc == 1, "canc"] = 0
    wide["charlson_quan"] = sum(wide[c] * weights[c] for c in columns)
    features = features.merge(wide[["charlson_quan"]], left_on="hospitalization_id", right_index=True, how="left")
    features["charlson_quan"] = features.charlson_quan.fillna(0).astype(float)
    return features


def downstream_outputs(
    cohorts: dict[str, dict[str, dict[str, set[int]]]],
    features: pd.DataFrame,
    phenotypes: list[dict],
    out_dir: Path,
) -> None:
    names = {x["id"]: x["name"] for x in phenotypes}
    estimates, effects, smd_rows, race_rows = [], [], [], []
    for pid in DOWNSTREAM_FOCUS:
        native_ids = cohorts["hospitalization"][pid]["native"]
        native = features[features.hospitalization_id.isin(native_ids)]
        for path in PATHS:
            ids = cohorts["hospitalization"][pid][path]
            cohort = features[features.hospitalization_id.isin(ids)]
            base = {"phenotype_id": pid, "phenotype": names[pid], "path": path, "cohort_n": len(cohort)}
            for variable in CONTINUOUS:
                values = cohort[variable].to_numpy(dtype=float)
                estimate, low, high = mean_ci(values)
                estimates.append(base | {"measure": variable, "measure_type": "continuous_mean", "denominator": int(np.isfinite(values).sum()), "estimate": estimate, "ci_low": low, "ci_high": high})
                smd_rows.append(base | {"measure": variable, "level": "", "smd_vs_native": standardized_difference(native[variable].to_numpy(float), values)})
            for variable in BINARY:
                values = cohort[variable].to_numpy(dtype=float)
                estimate, low, high = wilson_ci(values)
                estimates.append(base | {"measure": variable, "measure_type": "binary_proportion", "denominator": int(np.isfinite(values).sum()), "estimate": estimate, "ci_low": low, "ci_high": high})
                smd_rows.append(base | {"measure": variable, "level": "", "smd_vs_native": standardized_difference(native[variable].to_numpy(float), values, binary=True)})
            for level in RACE_LEVELS:
                values = (cohort.race_group == level).to_numpy(float)
                estimate, low, high = wilson_ci(values)
                race_rows.append(base | {"race_group": level, "n": int(values.sum()), "proportion": estimate, "ci_low": low, "ci_high": high})
                native_values = (native.race_group == level).to_numpy(float)
                smd_rows.append(base | {"measure": "race_group", "level": level, "smd_vs_native": standardized_difference(native_values, values, binary=True)})
            if path != "native":
                for variable in CONTINUOUS + BINARY:
                    estimate, se, low, high = influence_difference(features, native_ids, ids, variable)
                    effects.append(base | {"comparator": "native", "measure": variable, "difference_path_minus_native": estimate, "standard_error": se, "ci_low": low, "ci_high": high, "ci_method": "overlap-aware influence-function normal CI"})
    pd.DataFrame(estimates).to_csv(out_dir / "eicu_downstream_estimates.csv", index=False)
    pd.DataFrame(effects).to_csv(out_dir / "eicu_downstream_effects.csv", index=False)
    pd.DataFrame(smd_rows).to_csv(out_dir / "eicu_downstream_smd.csv", index=False)
    pd.DataFrame(race_rows).to_csv(out_dir / "eicu_race_distribution.csv", index=False)


def write_summary(
    metrics: pd.DataFrame,
    site_summary: pd.DataFrame,
    concordance: pd.DataFrame,
    statistics: dict,
    out_dir: Path,
) -> None:
    def markdown_table(frame: pd.DataFrame, float_columns: set[str]) -> str:
        columns = list(frame.columns)
        header = "| " + " | ".join(columns) + " |"
        separator = "| " + " | ".join(["---"] * len(columns)) + " |"
        rows = []
        for record in frame.itertuples(index=False, name=None):
            values = []
            for column, value in zip(columns, record):
                if pd.isna(value):
                    values.append("")
                elif column in float_columns:
                    values.append(f"{float(value):.3f}")
                else:
                    values.append(str(value))
            rows.append("| " + " | ".join(values) + " |")
        return "\n".join([header, separator, *rows])

    main = metrics[(metrics.analysis_unit == "hospitalization") & (metrics.path_b == PRIMARY_PATH)].copy()
    main = main.sort_values("jaccard")
    focus = main[main.phenotype_id.isin(["i_stroke", "copd", "ami", "ckd", "hf"])]
    site_focus = site_summary[site_summary.phenotype_id.isin(["i_stroke", "copd", "ami", "ckd", "hf"])]
    lines = [
        "# eICU-CRD external validation summary",
        "",
        "Primary unit: adult `patientHealthSystemStayID`; primary contrast: frozen native ICD-9 prefixes versus CMS GEM-forward.",
        "",
        "## Cross-dataset rank concordance",
        "",
        f"- Like-for-like MIMIC ICD-9-era vs eICU: Spearman rho = {statistics['like_for_like_icd9']['spearman_rho']:.3f}, p = {statistics['like_for_like_icd9']['p_value']:.3g}.",
        f"- MIMIC overall vs eICU: Spearman rho = {statistics['main_mimic_overall']['spearman_rho']:.3f}, p = {statistics['main_mimic_overall']['p_value']:.3g}.",
        f"- Sensitivity excluding phenotypes with zero native eICU cases (n = {statistics['sensitivity_excluding_zero_native_eicu']['n_phenotypes']}): rho = {statistics['sensitivity_excluding_zero_native_eicu']['like_for_like_icd9']['spearman_rho']:.3f}, p = {statistics['sensitivity_excluding_zero_native_eicu']['like_for_like_icd9']['p_value']:.3g}.",
        "",
        "## Focus phenotypes",
        "",
        markdown_table(
            focus[["phenotype", "n_a", "n_b", "jaccard", "jaccard_ci_low", "jaccard_ci_high", "only_a", "only_b"]],
            {"jaccard", "jaccard_ci_low", "jaccard_ci_high"},
        ),
        "",
        "## Site-level heterogeneity (union >= 50 hospitalizations)",
        "",
        markdown_table(
            site_focus[["phenotype", "eligible_hospitals", "median_site_jaccard", "q1_site_jaccard", "q3_site_jaccard", "proportion_hospitals_below_0_90"]],
            {"median_site_jaccard", "q1_site_jaccard", "q3_site_jaccard", "proportion_hospitals_below_0_90"},
        ),
        "",
        "## Interpretation guardrails",
        "",
        "- eICU active diagnoses are clinician-entered ICU diagnoses, not a complete hospital billing diagnosis table.",
        "- eICU external validation tests phenotype-specific vulnerability ranking, not equality of cohort counts or Jaccard values across databases.",
        "- GEM-FBM, CCSR, and 30-day readmission are intentionally not used as core eICU endpoints.",
        "- Downstream contrasts are observed cohort-level estimate shifts, not causal effects on patient outcomes.",
    ]
    (out_dir / "EICU_EXTERNAL_VALIDATION_SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--maps", type=Path, required=True)
    parser.add_argument("--mimic-results", type=Path, required=True)
    parser.add_argument("--phenotypes", type=Path, required=True)
    parser.add_argument("--charlson-mapping", type=Path, required=True)
    args = parser.parse_args()

    data_dir = args.root / "data"
    out_dir = args.root / "results"
    cache_dir = args.root / "cache"
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)

    with args.phenotypes.open(encoding="utf-8") as handle:
        config = json.load(handle)
    phenotypes = config["phenotypes"]
    if len(phenotypes) != 19:
        raise ValueError("The frozen IJMI configuration must contain exactly 19 phenotypes")

    expected_hashes = load_expected_hashes(data_dir / "SHA256SUMS.txt")
    input_hashes = {}
    for name in ["patient.csv.gz", "diagnosis.csv.gz", "hospital.csv.gz"]:
        actual = file_sha256(data_dir / name)
        if actual != expected_hashes.get(name):
            raise ValueError(f"Checksum mismatch for {name}")
        input_hashes[name] = actual

    patient, hospital_features, patient_profile = build_patient_tables(data_dir)
    patient_link = patient[["patientunitstayid", "patienthealthsystemstayid", "hospitalid", "adult_eligible"]]
    diagnoses, code_profile = parse_diagnoses(data_dir, patient_link, cache_dir)
    profile = {"patient": patient_profile, "diagnosis": code_profile}
    with (out_dir / "eicu_data_profile.json").open("w", encoding="utf-8") as handle:
        json.dump(profile, handle, indent=2)

    gem_path = args.maps / "icd9toicd10cmgem.csv"
    phecode_path = args.maps / "phecodeX_unrolled_ICD_CM.csv"
    gem = load_gem(gem_path)
    phecode = load_phecode(phecode_path)
    cohorts = construct_cohorts(diagnoses, phenotypes, gem, phecode)
    adult_patient = patient[patient.adult_eligible]
    universes = {
        "hospitalization": set(hospital_features.hospitalization_id.astype(int)),
        "unit_stay": set(adult_patient.patientunitstayid.astype(int)),
    }
    _, metrics, _ = cohort_outputs(cohorts, phenotypes, universes, out_dir)
    _, site_summary = site_outputs(cohorts, hospital_features, phenotypes, out_dir)
    concordance, statistics = cross_dataset_outputs(metrics, args.mimic_results / "pairwise_mapping_metrics.csv", out_dir)

    hospital_features = add_hospital_features(hospital_features, diagnoses, args.charlson_mapping)
    hospital_features.to_parquet(cache_dir / "eicu_hospital_features.parquet", index=False)
    downstream_outputs(cohorts, hospital_features, phenotypes, out_dir)
    write_summary(metrics, site_summary, concordance, statistics, out_dir)

    manifest = {
        "dataset": "eICU Collaborative Research Database v2.0",
        "purpose": "independent multicenter external validation of phenotype-specific crosswalk sensitivity",
        "frozen_phenotype_config": str(args.phenotypes),
        "primary_analysis_unit": "patientHealthSystemStayID",
        "sensitivity_analysis_unit": "patientUnitStayID",
        "adult_definition": "parsed age >=18 years; > 89 encoded as 90",
        "source_code_definition": "first comma-delimited token of diagnosis.ICD9Code, normalized by uppercase and punctuation removal",
        "primary_comparison": "native ICD-9 prefixes vs CMS GEM-forward",
        "secondary_comparison": "native ICD-9 prefixes vs phecodeX",
        "site_minimum_union": SITE_MIN_UNION,
        "bootstrap_seed": SEED,
        "bootstrap_replicates": BOOTSTRAP_REPLICATES,
        "excluded_core_paths": {"gem_fbm": "not structurally comparable", "ccsr": "compound GEM-to-CCSR path", "readmission_30d": "not reliably observable"},
        "software": {"python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__},
        "input_sha256": input_hashes | {
            "phenotype_config": file_sha256(args.phenotypes),
            "gem_forward": file_sha256(gem_path),
            "phecodeX": file_sha256(phecode_path),
            "charlson_mapping": file_sha256(args.charlson_mapping),
        },
    }
    with (out_dir / "eicu_run_manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)
    print(f"Completed eICU validation: {len(phenotypes)} phenotypes, {len(hospital_features):,} adult hospitalizations")


if __name__ == "__main__":
    main()
