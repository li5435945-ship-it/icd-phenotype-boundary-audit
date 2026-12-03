#!/usr/bin/env python3
"""Quantify ICD-9-CM source codes driving MDD GEM-forward expansion."""

from __future__ import annotations

import json
from collections import Counter

import pandas as pd

from common import CACHE, MAPS, MIMIC, OUT, load_config, load_diagnoses, load_gem, nodot, starts_any


def main() -> None:
    config = load_config()
    phenotype = next(item for item in config["phenotypes"] if item["id"] == "mdd")
    p9 = [nodot(value) for value in phenotype["icd9_prefixes"]]
    p10 = [nodot(value) for value in phenotype["icd10_prefixes"]]

    diagnoses = load_diagnoses()
    era = pd.read_parquet(CACHE / "admission_era.parquet")["era"]
    icd9_eligible = set(era.index[era == "9"].astype(int))
    d9 = diagnoses[
        diagnoses["hadm_id"].isin(icd9_eligible) & diagnoses["icd_version"].eq("9")
    ].copy()

    gem = load_gem(MAPS / "icd9toicd10cmgem.csv", "icd9cm", "icd10cm")
    qualifying_targets = {
        source: sorted(target for target in targets if starts_any(target, p10))
        for source, targets in gem.items()
    }
    qualifying_targets = {source: targets for source, targets in qualifying_targets.items() if targets}

    native_ids = set(d9.loc[d9["code"].map(lambda value: starts_any(value, p9)), "hadm_id"].unique())
    gem_rows = d9[d9["code"].isin(qualifying_targets)].copy()
    gem_ids = set(gem_rows["hadm_id"].unique())
    gem_only_ids = gem_ids - native_ids

    code_to_admissions = {
        str(code): set(group["hadm_id"].astype(int))
        for code, group in gem_rows.groupby("code")
    }
    qualifying_code_count = Counter()
    for admission_id, group in gem_rows[gem_rows["hadm_id"].isin(gem_only_ids)].groupby("hadm_id"):
        qualifying_code_count[int(admission_id)] = int(group["code"].nunique())

    dictionary_path = MIMIC / "hosp/d_icd_diagnoses.csv.gz"
    descriptions: dict[str, str] = {}
    if dictionary_path.exists():
        dictionary = pd.read_csv(dictionary_path, dtype=str)
        dictionary = dictionary[dictionary["icd_version"].astype(str).eq("9")].copy()
        dictionary["code"] = dictionary["icd_code"].map(nodot)
        descriptions = dictionary.drop_duplicates("code").set_index("code")["long_title"].fillna("").to_dict()

    rows = []
    for code, admissions in code_to_admissions.items():
        contributed = admissions & gem_only_ids
        rows.append(
            {
                "source_icd9cm": code,
                "source_description": descriptions.get(code, ""),
                "mdd_matching_icd10cm_targets": "|".join(qualifying_targets[code]),
                "native_mdd_source_code": starts_any(code, p9),
                "diagnosis_rows_icd9_era": int((gem_rows["code"] == code).sum()),
                "admissions_with_source_code": len(admissions),
                "gem_only_admissions_covered": len(contributed),
                "exclusive_gem_only_admissions": sum(
                    qualifying_code_count[admission_id] == 1 for admission_id in contributed
                ),
                "share_of_all_gem_only_admissions": len(contributed) / len(gem_only_ids) if gem_only_ids else 0.0,
            }
        )

    drivers = pd.DataFrame(rows).sort_values(
        ["gem_only_admissions_covered", "exclusive_gem_only_admissions", "source_icd9cm"],
        ascending=[False, False, True],
    ).reset_index(drop=True)

    cumulative: set[int] = set()
    cumulative_values = []
    for code in drivers["source_icd9cm"]:
        cumulative |= code_to_admissions[str(code)] & gem_only_ids
        cumulative_values.append(len(cumulative) / len(gem_only_ids) if gem_only_ids else 0.0)
    drivers["cumulative_gem_only_coverage"] = cumulative_values

    output_path = OUT / "mdd_gem_forward_code_drivers.csv"
    drivers.to_csv(output_path, index=False)
    drivers.head(20).to_csv(OUT / "mdd_gem_forward_code_drivers_top20.csv", index=False)

    intersection = len(native_ids & gem_ids)
    union = len(native_ids | gem_ids)
    summary = {
        "phenotype": "major depressive disorder",
        "stratum": "icd9",
        "native_n": len(native_ids),
        "gem_forward_n": len(gem_ids),
        "intersection": intersection,
        "native_only": len(native_ids - gem_ids),
        "gem_only": len(gem_only_ids),
        "jaccard": intersection / union if union else 1.0,
        "qualifying_source_codes": int(len(drivers)),
        "top_10_cumulative_gem_only_coverage": float(drivers.iloc[min(9, len(drivers) - 1)]["cumulative_gem_only_coverage"]),
        "output": str(output_path),
    }
    with (OUT / "mdd_gem_forward_code_drivers_summary.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    expected = (4333, 40707)
    if (len(native_ids), len(gem_ids)) != expected:
        raise AssertionError(
            f"MDD ICD-9 cohort regression failed: got {(len(native_ids), len(gem_ids))}, expected {expected}"
        )
    print(json.dumps(summary, indent=2))
    print(drivers.head(15).to_string(index=False))


if __name__ == "__main__":
    main()
