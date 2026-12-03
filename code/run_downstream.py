#!/usr/bin/env python3
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import CACHE, MIMIC, OUT, ROOT, frame_to_cohorts, load_config, load_diagnoses


CHARLSON_COLUMNS = [
    "ami", "chf", "pvd", "cevd", "dementia", "copd", "rheumd", "pud",
    "mld", "diab", "diabwc", "hp", "rend", "canc", "msld", "metacanc", "aids",
]
CHARLSON_QUAN_WEIGHTS = {
    "ami": 0, "chf": 2, "pvd": 0, "cevd": 0, "dementia": 2,
    "copd": 1, "rheumd": 1, "pud": 0, "mld": 2, "diab": 0,
    "diabwc": 1, "hp": 2, "rend": 1, "canc": 2, "msld": 4,
    "metacanc": 6, "aids": 2,
}
CONTINUOUS = ["age", "diagnosis_count", "charlson_quan", "hospital_los_days"]
BINARY = ["female", "icu_admission", "hospital_mortality", "icu_mortality", "readmission_30d"]


def load_comorbidity_mapping() -> dict:
    path = ROOT / "vendor/comorbidipy/mapping.py"
    spec = importlib.util.spec_from_file_location("comorbidipy_mapping", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module.mapping


def charlson_features(diagnoses: pd.DataFrame, all_admissions: pd.Index) -> pd.DataFrame:
    cache_path = CACHE / "charlson_quan.parquet"
    if cache_path.exists():
        return pd.read_parquet(cache_path)
    mappings = load_comorbidity_mapping()
    pieces = []
    for version, key in (("9", "charlson_icd9_quan"), ("10", "charlson_icd10_quan")):
        condition_map = mappings[key]
        reverse = []
        subset = diagnoses.loc[diagnoses.icd_version == version, ["hadm_id", "code"]]
        for condition, prefixes in condition_map.items():
            mask = subset.code.str.startswith(tuple(prefixes))
            if mask.any():
                frame = subset.loc[mask, ["hadm_id"]].drop_duplicates()
                frame["condition"] = condition
                reverse.append(frame)
        long = pd.concat(reverse, ignore_index=True).drop_duplicates()
        wide = (
            long.assign(value=1)
            .pivot(index="hadm_id", columns="condition", values="value")
            .fillna(0)
            .astype("int8")
        )
        pieces.append(wide)

    combined = pieces[0].combine(pieces[1], np.maximum, fill_value=0).reindex(
        columns=CHARLSON_COLUMNS, fill_value=0
    ).fillna(0)
    combined = combined.reindex(all_admissions, fill_value=0).fillna(0)
    # Assign-zero hierarchy before applying Quan 2011 weights.
    combined.loc[combined.msld == 1, "mld"] = 0
    combined.loc[combined.diabwc == 1, "diab"] = 0
    combined.loc[combined.metacanc == 1, "canc"] = 0
    combined["charlson_quan"] = sum(
        combined[column] * weight for column, weight in CHARLSON_QUAN_WEIGHTS.items()
    )
    result = combined[["charlson_quan"]].reset_index(names="hadm_id")
    result.to_parquet(cache_path, index=False)
    return result


def collapse_race(value: object) -> str:
    text = str(value).upper()
    if "WHITE" in text:
        return "White"
    if "BLACK" in text or "AFRICAN" in text:
        return "Black"
    if "HISPANIC" in text or "LATINO" in text:
        return "Hispanic_or_Latino"
    if "ASIAN" in text:
        return "Asian"
    return "Other_or_unknown"


def build_features(diagnoses: pd.DataFrame) -> pd.DataFrame:
    cache_path = CACHE / "admission_features.parquet"
    if cache_path.exists():
        features = pd.read_parquet(cache_path)
        features.loc[features.hospital_los_days < 0, "hospital_los_days"] = np.nan
        features.loc[features.icu_los_days < 0, "icu_los_days"] = np.nan
        features.to_parquet(cache_path, index=False)
        return features
    admissions = pd.read_csv(
        MIMIC / "hosp/admissions.csv.gz",
        usecols=[
            "subject_id", "hadm_id", "admittime", "dischtime", "deathtime",
            "race", "hospital_expire_flag",
        ],
        parse_dates=["admittime", "dischtime", "deathtime"],
    )
    patients = pd.read_csv(
        MIMIC / "hosp/patients.csv.gz",
        usecols=["subject_id", "gender", "anchor_age", "anchor_year"],
    )
    icu = pd.read_csv(
        MIMIC / "icu/icustays.csv.gz",
        usecols=["hadm_id", "intime", "outtime", "los"],
        parse_dates=["intime", "outtime"],
    )
    diagnosis_count = diagnoses.groupby("hadm_id").size().rename("diagnosis_count")
    features = admissions.merge(patients, on="subject_id", how="left")
    features["age"] = features.anchor_age + features.admittime.dt.year - features.anchor_year
    features["female"] = (features.gender == "F").astype(float)
    features["race_group"] = features.race.map(collapse_race)
    features["hospital_los_days"] = (
        features.dischtime - features.admittime
    ).dt.total_seconds() / 86400.0
    features.loc[features.hospital_los_days < 0, "hospital_los_days"] = np.nan
    features["hospital_mortality"] = features.hospital_expire_flag.astype(float)
    features = features.merge(diagnosis_count, on="hadm_id", how="left")
    features["diagnosis_count"] = features.diagnosis_count.fillna(0)

    icu_summary = icu.groupby("hadm_id").agg(
        icu_los_days=("los", "sum"),
        first_icu_intime=("intime", "min"),
        last_icu_outtime=("outtime", "max"),
    )
    features = features.merge(icu_summary, on="hadm_id", how="left")
    features.loc[features.icu_los_days < 0, "icu_los_days"] = np.nan
    features["icu_admission"] = features.first_icu_intime.notna().astype(float)
    death_in_icu = (
        features.deathtime.notna()
        & features.first_icu_intime.notna()
        & (features.deathtime >= features.first_icu_intime)
        & (features.deathtime <= features.last_icu_outtime)
    )
    features["icu_mortality"] = np.where(
        features.icu_admission == 1, death_in_icu.astype(float), np.nan
    )

    # First subsequent hospital admission starting >0 and <=30 days after discharge.
    features = features.sort_values(["subject_id", "admittime", "hadm_id"])
    features["next_admittime"] = features.groupby("subject_id").admittime.shift(-1)
    gap_days = (features.next_admittime - features.dischtime).dt.total_seconds() / 86400.0
    eligible = features.hospital_mortality == 0
    features["readmission_30d"] = np.where(
        eligible, ((gap_days > 0) & (gap_days <= 30)).astype(float), np.nan
    )

    charlson = charlson_features(diagnoses, pd.Index(features.hadm_id.unique()))
    features = features.merge(charlson, on="hadm_id", how="left")
    features["charlson_quan"] = features.charlson_quan.fillna(0)
    features = features.sort_values("hadm_id").reset_index(drop=True)
    features.to_parquet(cache_path, index=False)
    return features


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
    p = float(np.mean(values))
    z = 1.96
    denominator = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denominator
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denominator
    return p, center - half, center + half


def smd(left: np.ndarray, right: np.ndarray, binary: bool = False) -> float:
    left = left[np.isfinite(left)]
    right = right[np.isfinite(right)]
    if len(left) == 0 or len(right) == 0:
        return np.nan
    if binary:
        p1, p2 = float(np.mean(left)), float(np.mean(right))
        denominator = math.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
    else:
        denominator = math.sqrt((np.var(left, ddof=1) + np.var(right, ddof=1)) / 2)
    return (float(np.mean(right)) - float(np.mean(left))) / denominator if denominator else 0.0


def influence_difference(
    frame: pd.DataFrame, left_ids: set[int], right_ids: set[int], variable: str
) -> tuple[float, float, float, float]:
    values = frame[variable].to_numpy(dtype=float)
    valid = np.isfinite(values)
    left = frame.hadm_id.isin(left_ids).to_numpy() & valid
    right = frame.hadm_id.isin(right_ids).to_numpy() & valid
    n = len(frame)
    if left.sum() == 0 or right.sum() == 0:
        return np.nan, np.nan, np.nan, np.nan
    mean_left = float(values[left].mean())
    mean_right = float(values[right].mean())
    p_left = left.mean()
    p_right = right.mean()
    safe_values = np.where(valid, values, 0.0)
    influence = (
        right * (safe_values - mean_right) / p_right
        - left * (safe_values - mean_left) / p_left
    )
    estimate = mean_right - mean_left
    se = float(np.std(influence, ddof=1) / math.sqrt(n))
    return estimate, se, estimate - 1.96 * se, estimate + 1.96 * se


def main() -> None:
    config = load_config()
    membership = pd.read_parquet(CACHE / "cohort_membership.parquet")
    cohorts = frame_to_cohorts(membership)
    diagnoses = load_diagnoses()
    print("Building admission-level clinical features...", flush=True)
    features = build_features(diagnoses)
    focus = config["downstream_focus"]
    paths = config["paths"]
    phenotype_lookup = {item["id"]: item["name"] for item in config["phenotypes"]}

    estimates = []
    race_rows = []
    smd_rows = []
    effect_rows = []
    for pid in focus:
        print(f"Summarizing downstream outcomes for {pid}...", flush=True)
        native_ids = cohorts[pid]["native"]
        native_frame = features[features.hadm_id.isin(native_ids)]
        for path in paths:
            ids = cohorts[pid][path]
            cohort = features[features.hadm_id.isin(ids)]
            base = {
                "phenotype_id": pid,
                "phenotype": phenotype_lookup[pid],
                "path": path,
                "cohort_n": len(cohort),
            }
            for variable in CONTINUOUS:
                values = cohort[variable].to_numpy(dtype=float)
                estimate, low, high = mean_ci(values)
                estimates.append(
                    base | {
                        "measure": variable,
                        "measure_type": "continuous_mean",
                        "denominator": int(np.isfinite(values).sum()),
                        "estimate": estimate,
                        "ci_low": low,
                        "ci_high": high,
                        "median": float(np.nanmedian(values)),
                        "q1": float(np.nanquantile(values, 0.25)),
                        "q3": float(np.nanquantile(values, 0.75)),
                    }
                )
                smd_rows.append(
                    base | {
                        "measure": variable,
                        "level": "",
                        "smd_vs_native": smd(
                            native_frame[variable].to_numpy(dtype=float), values
                        ),
                    }
                )
            for variable in BINARY:
                values = cohort[variable].to_numpy(dtype=float)
                estimate, low, high = wilson_ci(values)
                estimates.append(
                    base | {
                        "measure": variable,
                        "measure_type": "binary_proportion",
                        "denominator": int(np.isfinite(values).sum()),
                        "estimate": estimate,
                        "ci_low": low,
                        "ci_high": high,
                        "median": np.nan,
                        "q1": np.nan,
                        "q3": np.nan,
                    }
                )
                smd_rows.append(
                    base | {
                        "measure": variable,
                        "level": "",
                        "smd_vs_native": smd(
                            native_frame[variable].to_numpy(dtype=float), values, binary=True
                        ),
                    }
                )
            levels = ["White", "Black", "Hispanic_or_Latino", "Asian", "Other_or_unknown"]
            for level in levels:
                values = (cohort.race_group == level).to_numpy(dtype=float)
                estimate, low, high = wilson_ci(values)
                race_rows.append(
                    base | {
                        "race_group": level,
                        "n": int(values.sum()),
                        "proportion": estimate,
                        "ci_low": low,
                        "ci_high": high,
                    }
                )
                native_values = (native_frame.race_group == level).to_numpy(dtype=float)
                smd_rows.append(
                    base | {
                        "measure": "race_group",
                        "level": level,
                        "smd_vs_native": smd(native_values, values, binary=True),
                    }
                )

            if path != "native":
                for variable in CONTINUOUS + BINARY:
                    difference, se, low, high = influence_difference(
                        features, native_ids, ids, variable
                    )
                    effect_rows.append(
                        base | {
                            "comparator": "native",
                            "measure": variable,
                            "difference_path_minus_native": difference,
                            "standard_error": se,
                            "ci_low": low,
                            "ci_high": high,
                            "ci_method": "overlap-aware influence-function normal CI",
                        }
                    )

    pd.DataFrame(estimates).to_csv(OUT / "downstream_estimates.csv", index=False)
    pd.DataFrame(race_rows).to_csv(OUT / "race_distribution.csv", index=False)
    pd.DataFrame(smd_rows).to_csv(OUT / "downstream_smd_vs_native.csv", index=False)
    pd.DataFrame(effect_rows).to_csv(OUT / "downstream_pairwise_effects.csv", index=False)
    metadata = {
        "focus_phenotypes": focus,
        "stable_controls": ["ami", "ckd", "hf"],
        "high_instability": ["i_stroke", "copd"],
        "charlson_method": "Quan ICD-9/ICD-10 algorithms with Quan 2011 weights; comorbidipy 0.5.0 mapping tables",
        "age_definition": "anchor_age + admission year - anchor_year",
        "icu_mortality_definition": "death timestamp occurring between first ICU intime and last ICU outtime within the admission; denominator ICU admissions",
        "readmission_definition": "next hospital admission starts >0 and <=30 days after discharge; denominator live hospital discharges",
        "continuous_ci": "normal 95% CI for mean",
        "binary_ci": "Wilson 95% CI",
        "pairwise_ci": "overlap-aware influence-function normal 95% CI",
        "race_collapse": ["White", "Black", "Hispanic_or_Latino", "Asian", "Other_or_unknown"],
        "data_quality": {
            "admissions": int(len(features)),
            "age_below_18": int((features.age < 18).sum()),
            "hospital_los_missing_or_negative_excluded": int(features.hospital_los_days.isna().sum()),
            "icu_los_missing_including_non_icu": int(features.icu_los_days.isna().sum()),
        },
    }
    with (OUT / "downstream_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2)
    print("Wrote downstream clinical-impact outputs.")


if __name__ == "__main__":
    main()
