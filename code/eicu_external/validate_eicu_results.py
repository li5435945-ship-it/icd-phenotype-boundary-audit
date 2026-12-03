#!/usr/bin/env python3
"""Deterministic validation of eICU external-validation artifacts."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def check(condition: bool, message: str, failures: list[str]) -> None:
    if not condition:
        failures.append(message)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    root = args.results
    failures: list[str] = []
    required = [
        "eicu_data_profile.json",
        "eicu_phenotype_summary.csv",
        "eicu_cohort_metrics.csv",
        "eicu_cohort_membership.parquet",
        "eicu_site_metrics.csv",
        "eicu_site_summary.csv",
        "cross_dataset_concordance.csv",
        "cross_dataset_statistics.json",
        "eicu_downstream_estimates.csv",
        "eicu_downstream_effects.csv",
        "eicu_downstream_smd.csv",
        "eicu_race_distribution.csv",
        "eicu_run_manifest.json",
        "EICU_EXTERNAL_VALIDATION_SUMMARY.md",
    ]
    for name in required:
        check((root / name).exists(), f"missing {name}", failures)
    if failures:
        raise SystemExit("FAIL\n" + "\n".join(failures))

    summary = pd.read_csv(root / "eicu_phenotype_summary.csv")
    metrics = pd.read_csv(root / "eicu_cohort_metrics.csv")
    membership = pd.read_parquet(root / "eicu_cohort_membership.parquet")
    sites = pd.read_csv(root / "eicu_site_metrics.csv")
    site_summary = pd.read_csv(root / "eicu_site_summary.csv")
    concordance = pd.read_csv(root / "cross_dataset_concordance.csv")
    effects = pd.read_csv(root / "eicu_downstream_effects.csv")
    estimates = pd.read_csv(root / "eicu_downstream_estimates.csv")
    with (root / "cross_dataset_statistics.json").open() as handle:
        statistics = json.load(handle)
    with (root / "eicu_run_manifest.json").open() as handle:
        manifest = json.load(handle)

    check(summary.shape[0] == 19 * 3 * 2, "summary must be 19 phenotypes x 3 paths x 2 units", failures)
    check(metrics.shape[0] == 19 * 2 * 2, "metrics must be 19 phenotypes x 2 comparisons x 2 units", failures)
    check(concordance.shape[0] == 19, "cross-dataset concordance must contain 19 phenotypes", failures)
    check(metrics.jaccard.between(0, 1).all(), "Jaccard outside [0,1]", failures)
    check((metrics.jaccard_ci_low <= metrics.jaccard).all(), "CI low above estimate", failures)
    check((metrics.jaccard_ci_high >= metrics.jaccard).all(), "CI high below estimate", failures)
    check((metrics.union == metrics.intersection + metrics.only_a + metrics.only_b).all(), "union identity failed", failures)
    check((sites.union >= int(manifest["site_minimum_union"])).all(), "site inclusion threshold failed", failures)
    check(sites.jaccard.between(0, 1).all(), "site Jaccard outside [0,1]", failures)
    check(site_summary.phenotype_id.nunique() >= 15, "too few phenotypes have eligible sites", failures)
    check(membership.entity_id.notna().all(), "null membership entity", failures)
    check(not membership.duplicated(["analysis_unit", "phenotype_id", "path", "entity_id"]).any(), "duplicate membership row", failures)
    check(estimates.shape[0] == 3 * 3 * 6, "downstream estimates cardinality failed", failures)
    check(effects.shape[0] == 3 * 2 * 6, "downstream effects cardinality failed", failures)
    check(set(statistics) >= {"n_phenotypes", "primary_path", "like_for_like_icd9", "main_mimic_overall"}, "statistics keys missing", failures)
    check(manifest["primary_analysis_unit"] == "patientHealthSystemStayID", "wrong primary unit", failures)
    check(manifest["primary_comparison"] == "native ICD-9 prefixes vs CMS GEM-forward", "wrong primary comparison", failures)
    check(len(manifest["input_sha256"]) >= 7, "incomplete provenance hashes", failures)

    if failures:
        raise SystemExit("FAIL\n" + "\n".join(failures))
    print("PASS")
    print(f"phenotypes={concordance.phenotype_id.nunique()}")
    print(f"cohort_metric_rows={len(metrics)}")
    print(f"eligible_site_rows={len(sites)}")
    print(f"membership_rows={len(membership)}")
    print(f"downstream_estimates={len(estimates)} effects={len(effects)}")


if __name__ == "__main__":
    main()
