#!/usr/bin/env python3
"""Validate the three analyses added for the IJMI pre-submission revision."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
TOKEN_RESULTS = ROOT / "eicu_external" / "token_sensitivity" / "results"


def check(condition: bool, label: str, checks: dict[str, bool]) -> None:
    checks[label] = bool(condition)
    if not condition:
        raise AssertionError(label)


def main() -> None:
    checks: dict[str, bool] = {}

    mdd_summary = json.loads(
        (RESULTS / "mdd_gem_forward_code_drivers_summary.json").read_text(encoding="utf-8")
    )
    mdd_drivers = pd.read_csv(RESULTS / "mdd_gem_forward_code_drivers.csv")
    check(mdd_summary["native_n"] == 4333, "MDD native ICD-9 regression", checks)
    check(mdd_summary["gem_forward_n"] == 40707, "MDD GEM-forward ICD-9 regression", checks)
    check(np.isclose(mdd_summary["jaccard"], 4333 / 40707), "MDD Jaccard regression", checks)
    check(str(mdd_drivers.iloc[0]["source_icd9cm"]) == "311", "MDD leading source code is 311", checks)
    check(
        float(mdd_drivers.iloc[0]["share_of_all_gem_only_admissions"]) > 0.99,
        "MDD code 311 covers more than 99% of GEM-only admissions",
        checks,
    )

    fdr = pd.read_csv(RESULTS / "taxonomy_instability_association_bh_fdr.csv")
    check(len(fdr) == 9, "BH family contains all 9 reported tests", checks)
    semantic = fdr[fdr["predictor"] == "semantic_change_rate"]
    nonsemantic = fdr[fdr["predictor"] != "semantic_change_rate"]
    check(len(semantic) == 3 and semantic["significant_bh_0_05"].all(), "All semantic associations survive BH-FDR", checks)
    check(not nonsemantic["significant_bh_0_05"].any(), "No structural association survives BH-FDR", checks)

    token_summary = json.loads(
        (TOKEN_RESULTS / "token_sensitivity_summary.json").read_text(encoding="utf-8")
    )
    primary_profile = json.loads(
        (ROOT / "eicu_external" / "results" / "eicu_data_profile.json").read_text(encoding="utf-8")
    )["diagnosis"]
    token_profile = json.loads(
        (TOKEN_RESULTS / "eicu_data_profile.json").read_text(encoding="utf-8")
    )["diagnosis"]
    comparison = pd.read_csv(TOKEN_RESULTS / "token_sensitivity_comparison.csv")
    primary = token_summary["primary_evaluable_cross_database"]
    all_tokens = token_summary["all_token_evaluable_cross_database"]
    check(np.isclose(primary["spearman_rho"], all_tokens["spearman_rho"]), "Cross-database rho unchanged", checks)
    check(np.isclose(primary["p_value"], all_tokens["p_value"]), "Cross-database P unchanged", checks)
    check(token_summary["max_absolute_jaccard_change_all_phenotypes"] < 0.005, "All phenotype Jaccard changes below 0.005", checks)
    stroke_first = token_summary["stroke"]["first_token"]
    stroke_all = token_summary["stroke"]["all_tokens"]
    check(stroke_first == stroke_all, "Stroke pooled, site, mortality, and LOS results unchanged", checks)
    check(
        token_profile["adult_valid_icd9_rows_after_unit_code_dedup"]
        >= primary_profile["adult_valid_icd9_rows_after_unit_code_dedup"],
        "All-token diagnosis records are a superset after deduplication",
        checks,
    )
    check(
        token_profile["adult_hospitalizations_with_valid_icd9"]
        >= primary_profile["adult_hospitalizations_with_valid_icd9"],
        "All-token valid-code hospitalizations are a superset or equal",
        checks,
    )
    for column in ["n_a", "n_b"]:
        check(
            (comparison[f"{column}_all_tokens"] >= comparison[f"{column}_first_token"]).all(),
            f"All-token {column} cohorts are supersets or equal",
            checks,
        )

    report = {
        "status": "PASS",
        "n_checks": len(checks),
        "checks": checks,
        "key_results": {
            "mdd_code_311_gem_only_coverage": float(mdd_drivers.iloc[0]["share_of_all_gem_only_admissions"]),
            "semantic_bh_q_values": {
                row.resource: float(row.p_value_bh) for row in semantic.itertuples(index=False)
            },
            "all_token_max_absolute_jaccard_change": token_summary["max_absolute_jaccard_change_all_phenotypes"],
            "all_token_cross_database_rho": all_tokens["spearman_rho"],
            "all_token_cross_database_p": all_tokens["p_value"],
        },
    }
    with (RESULTS / "revision_additions_validation.json").open("w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
