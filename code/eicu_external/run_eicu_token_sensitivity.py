#!/usr/bin/env python3
"""Sensitivity analysis retaining every syntactically valid ICD-9-CM token."""

from __future__ import annotations

import argparse
import json
import platform
import re
from pathlib import Path

import pandas as pd

import run_eicu_external as base


RAW_ICD9_PATTERN = re.compile(
    r"^(?:\d{3,5}|\d{3}\.\d{1,2}|E\d{3,4}|E\d{3}\.\d|V\d{2,4}|V\d{2}\.\d{1,2})$",
    re.IGNORECASE,
)


def parse_all_icd9_tokens(
    data_dir: Path, patient_link: pd.DataFrame, cache_dir: Path
) -> tuple[pd.DataFrame, dict]:
    source = pd.read_csv(
        data_dir / "diagnosis.csv.gz",
        usecols=["diagnosisid", "patientunitstayid", "icd9code"],
        dtype={"diagnosisid": "int64", "patientunitstayid": "int64", "icd9code": str},
    )
    source["raw_code"] = source["icd9code"].fillna("").astype(str).str.strip()
    source["has_multiple_codes"] = source["raw_code"].str.contains(",", regex=False)
    exploded = source.assign(raw_token=source["raw_code"].str.split(",")).explode("raw_token")
    exploded["token_position"] = exploded.groupby("diagnosisid").cumcount() + 1
    exploded["raw_token"] = exploded["raw_token"].fillna("").astype(str).str.strip().str.upper()
    exploded["source_code"] = exploded["raw_token"].map(base.nodot)
    primary_valid = exploded["source_code"].map(
        lambda value: bool(base.ICD9_PATTERN.fullmatch(value))
    )
    additional_valid = exploded["raw_token"].map(
        lambda value: bool(RAW_ICD9_PATTERN.fullmatch(value))
    )
    # Preserve the primary first-token normalization exactly (including known
    # eICU punctuation anomalies such as 31.1 -> 311), then add only strictly
    # formatted ICD-9-CM tokens from subsequent comma-delimited positions.
    exploded["valid_icd9_format"] = (
        (exploded["token_position"] == 1) & primary_valid
    ) | ((exploded["token_position"] > 1) & additional_valid)
    merged = exploded.merge(patient_link, on="patientunitstayid", how="left", validate="many_to_one")

    coded = source["raw_code"].ne("")
    valid_tokens = exploded[exploded["valid_icd9_format"]]
    gained_rows = valid_tokens.loc[valid_tokens["token_position"] > 1, "diagnosisid"].nunique()
    profile = {
        "diagnosis_rows": int(len(source)),
        "coded_rows": int(coded.sum()),
        "coded_fraction": float(coded.mean()),
        "rows_with_multiple_codes": int(source["has_multiple_codes"].sum()),
        "multiple_code_fraction_among_coded": float(source.loc[coded, "has_multiple_codes"].mean()),
        "valid_icd9_token_occurrences": int(len(valid_tokens)),
        "additional_valid_icd9_token_occurrences": int((valid_tokens["token_position"] > 1).sum()),
        "diagnosis_rows_with_additional_valid_icd9_token": int(gained_rows),
        "unique_valid_icd9_codes_all_positions": int(valid_tokens["source_code"].nunique()),
        "missing_patient_link_token_rows": int(merged["patienthealthsystemstayid"].isna().sum()),
        "token_rule": "primary first-token normalization preserved; additional comma-delimited tokens require explicit ICD-9-CM numeric, E-code, or V-code syntax",
    }
    valid = merged[
        merged["valid_icd9_format"]
        & merged["patienthealthsystemstayid"].notna()
        & merged["adult_eligible"]
    ].copy()
    valid["patienthealthsystemstayid"] = valid["patienthealthsystemstayid"].astype("int64")
    valid = valid.drop_duplicates(["patienthealthsystemstayid", "patientunitstayid", "source_code"])
    valid[["patienthealthsystemstayid", "patientunitstayid", "hospitalid", "source_code"]].to_parquet(
        cache_dir / "cleaned_icd9_source_all_tokens.parquet", index=False
    )
    profile["adult_valid_icd9_rows_after_unit_code_dedup"] = int(len(valid))
    profile["adult_hospitalizations_with_valid_icd9"] = int(valid["patienthealthsystemstayid"].nunique())
    profile["adult_unit_stays_with_valid_icd9"] = int(valid["patientunitstayid"].nunique())
    return valid, profile


def write_comparison(root: Path, out_dir: Path) -> dict:
    primary_dir = root / "results"
    primary_metrics = pd.read_csv(primary_dir / "eicu_cohort_metrics.csv")
    sensitivity_metrics = pd.read_csv(out_dir / "eicu_cohort_metrics.csv")
    keys = ["analysis_unit", "phenotype_id", "path_a", "path_b"]
    comparison = primary_metrics.merge(
        sensitivity_metrics,
        on=keys,
        suffixes=("_first_token", "_all_tokens"),
        validate="one_to_one",
    )
    for column in ["n_a", "n_b", "intersection", "union", "only_a", "only_b", "jaccard"]:
        comparison[f"delta_{column}"] = comparison[f"{column}_all_tokens"] - comparison[f"{column}_first_token"]
    comparison.to_csv(out_dir / "token_sensitivity_comparison.csv", index=False)

    statistics = json.loads((out_dir / "cross_dataset_statistics.json").read_text(encoding="utf-8"))
    primary_statistics = json.loads((primary_dir / "cross_dataset_statistics.json").read_text(encoding="utf-8"))
    site = pd.read_csv(out_dir / "eicu_site_summary.csv").set_index("phenotype_id")
    primary_site = pd.read_csv(primary_dir / "eicu_site_summary.csv").set_index("phenotype_id")
    metrics = sensitivity_metrics[
        (sensitivity_metrics["analysis_unit"] == "hospitalization")
        & (sensitivity_metrics["path_b"] == base.PRIMARY_PATH)
    ].set_index("phenotype_id")
    primary_focus = primary_metrics[
        (primary_metrics["analysis_unit"] == "hospitalization")
        & (primary_metrics["path_b"] == base.PRIMARY_PATH)
    ].set_index("phenotype_id")
    effects = pd.read_csv(out_dir / "eicu_downstream_effects.csv")
    primary_effects = pd.read_csv(primary_dir / "eicu_downstream_effects.csv")

    def effect_record(frame: pd.DataFrame, measure: str) -> dict:
        row = frame[
            (frame["phenotype_id"] == "i_stroke")
            & (frame["path"] == base.PRIMARY_PATH)
            & (frame["measure"] == measure)
        ].iloc[0]
        return {
            "difference": float(row["difference_path_minus_native"]),
            "ci_low": float(row["ci_low"]),
            "ci_high": float(row["ci_high"]),
        }

    summary = {
        "primary_evaluable_cross_database": primary_statistics["sensitivity_excluding_zero_native_eicu"]["like_for_like_icd9"],
        "all_token_evaluable_cross_database": statistics["sensitivity_excluding_zero_native_eicu"]["like_for_like_icd9"],
        "max_absolute_jaccard_change_all_phenotypes": float(comparison["delta_jaccard"].abs().max()),
        "stroke": {
            "first_token": {
                "native_n": int(primary_focus.loc["i_stroke", "n_a"]),
                "gem_forward_n": int(primary_focus.loc["i_stroke", "n_b"]),
                "jaccard": float(primary_focus.loc["i_stroke", "jaccard"]),
                "eligible_hospitals": int(primary_site.loc["i_stroke", "eligible_hospitals"]),
                "median_site_jaccard": float(primary_site.loc["i_stroke", "median_site_jaccard"]),
                "hospitals_below_0_90": int(primary_site.loc["i_stroke", "hospitals_below_0_90"]),
                "mortality": effect_record(primary_effects, "hospital_mortality"),
                "los": effect_record(primary_effects, "hospital_los_days"),
            },
            "all_tokens": {
                "native_n": int(metrics.loc["i_stroke", "n_a"]),
                "gem_forward_n": int(metrics.loc["i_stroke", "n_b"]),
                "jaccard": float(metrics.loc["i_stroke", "jaccard"]),
                "eligible_hospitals": int(site.loc["i_stroke", "eligible_hospitals"]),
                "median_site_jaccard": float(site.loc["i_stroke", "median_site_jaccard"]),
                "hospitals_below_0_90": int(site.loc["i_stroke", "hospitals_below_0_90"]),
                "mortality": effect_record(effects, "hospital_mortality"),
                "los": effect_record(effects, "hospital_los_days"),
            },
        },
    }
    with (out_dir / "token_sensitivity_summary.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--maps", type=Path, required=True)
    parser.add_argument("--mimic-results", type=Path, required=True)
    parser.add_argument("--phenotypes", type=Path, required=True)
    parser.add_argument("--charlson-mapping", type=Path, required=True)
    args = parser.parse_args()

    data_dir = args.root / "data"
    analysis_dir = args.root / "token_sensitivity"
    out_dir = analysis_dir / "results"
    cache_dir = analysis_dir / "cache"
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)

    with args.phenotypes.open(encoding="utf-8") as handle:
        phenotypes = json.load(handle)["phenotypes"]
    if len(phenotypes) != 19:
        raise ValueError("The frozen IJMI configuration must contain exactly 19 phenotypes")

    expected_hashes = base.load_expected_hashes(data_dir / "SHA256SUMS.txt")
    input_hashes = {}
    for name in ["patient.csv.gz", "diagnosis.csv.gz", "hospital.csv.gz"]:
        actual = base.file_sha256(data_dir / name)
        if actual != expected_hashes.get(name):
            raise ValueError(f"Checksum mismatch for {name}")
        input_hashes[name] = actual

    patient, hospital_features, patient_profile = base.build_patient_tables(data_dir)
    patient_link = patient[["patientunitstayid", "patienthealthsystemstayid", "hospitalid", "adult_eligible"]]
    diagnoses, code_profile = parse_all_icd9_tokens(data_dir, patient_link, cache_dir)
    with (out_dir / "eicu_data_profile.json").open("w", encoding="utf-8") as handle:
        json.dump({"patient": patient_profile, "diagnosis": code_profile}, handle, indent=2)

    gem_path = args.maps / "icd9toicd10cmgem.csv"
    phecode_path = args.maps / "phecodeX_unrolled_ICD_CM.csv"
    gem = base.load_gem(gem_path)
    phecode = base.load_phecode(phecode_path)
    cohorts = base.construct_cohorts(diagnoses, phenotypes, gem, phecode)
    adult_patient = patient[patient["adult_eligible"]]
    universes = {
        "hospitalization": set(hospital_features["hospitalization_id"].astype(int)),
        "unit_stay": set(adult_patient["patientunitstayid"].astype(int)),
    }
    _, metrics, _ = base.cohort_outputs(cohorts, phenotypes, universes, out_dir)
    _, site_summary = base.site_outputs(cohorts, hospital_features, phenotypes, out_dir)
    concordance, statistics = base.cross_dataset_outputs(
        metrics, args.mimic_results / "pairwise_mapping_metrics.csv", out_dir
    )
    hospital_features = base.add_hospital_features(hospital_features, diagnoses, args.charlson_mapping)
    hospital_features.to_parquet(cache_dir / "eicu_hospital_features_all_tokens.parquet", index=False)
    base.downstream_outputs(cohorts, hospital_features, phenotypes, out_dir)
    base.write_summary(metrics, site_summary, concordance, statistics, out_dir)

    manifest = {
        "dataset": "eICU Collaborative Research Database v2.0",
        "analysis": "comma-delimited all-valid-ICD-9-CM-token sensitivity",
        "source_code_definition": "primary first-token normalization preserved; all additional comma-delimited tokens matching explicit ICD-9-CM numeric, E-code, or V-code syntax retained",
        "primary_comparison": "native ICD-9 prefixes vs CMS GEM-forward",
        "site_minimum_union": base.SITE_MIN_UNION,
        "bootstrap_seed": base.SEED,
        "bootstrap_replicates": base.BOOTSTRAP_REPLICATES,
        "software": {"python": platform.python_version(), "pandas": pd.__version__},
        "input_sha256": input_hashes
        | {
            "phenotype_config": base.file_sha256(args.phenotypes),
            "gem_forward": base.file_sha256(gem_path),
            "phecodeX": base.file_sha256(phecode_path),
            "charlson_mapping": base.file_sha256(args.charlson_mapping),
        },
    }
    with (out_dir / "eicu_run_manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)
    summary = write_comparison(args.root, out_dir)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
