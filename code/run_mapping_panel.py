#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import platform
from itertools import combinations

import numpy as np
import pandas as pd

from common import (
    CACHE,
    MAPS,
    MIMIC,
    OUT,
    ROOT,
    cohort_paths,
    cohorts_to_frame,
    jaccard,
    load_ccsr,
    load_config,
    load_diagnoses,
    load_gem,
    load_phecode,
)


SEED = 20260907
BOOTSTRAP_REPLICATES = 2000


def file_sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def bootstrap_jaccard(
    both: int, only_left: int, only_right: int, neither: int, seed: int
) -> tuple[float, float]:
    total = both + only_left + only_right + neither
    if total == 0:
        return 1.0, 1.0
    rng = np.random.default_rng(seed)
    samples = rng.multinomial(
        total,
        np.array([both, only_left, only_right, neither], dtype=float) / total,
        size=BOOTSTRAP_REPLICATES,
    )
    union = samples[:, 0] + samples[:, 1] + samples[:, 2]
    values = np.divide(
        samples[:, 0], union, out=np.ones(len(samples), dtype=float), where=union > 0
    )
    return tuple(np.quantile(values, [0.025, 0.975]))


def main() -> None:
    config = load_config()
    print("Loading diagnoses and mapping resources...", flush=True)
    diagnoses = load_diagnoses()
    admissions = pd.read_csv(
        MIMIC / "hosp/admissions.csv.gz", usecols=["hadm_id"], dtype={"hadm_id": "int64"}
    )
    universe = set(admissions.hadm_id)
    n_universe = len(universe)
    gem_forward = load_gem(
        MAPS / "icd9toicd10cmgem.csv", "icd9cm", "icd10cm"
    )
    gem_backward = load_gem(
        MAPS / "icd10cmtoicd9gem.csv", "icd10cm", "icd9cm"
    )
    phecode = load_phecode()
    ccsr, _ = load_ccsr()

    print(f"Building 5 paths for {len(config['phenotypes'])} frozen phenotypes...", flush=True)
    cohorts = cohort_paths(
        diagnoses,
        config["phenotypes"],
        gem_forward,
        gem_backward,
        phecode,
        ccsr,
    )
    membership = cohorts_to_frame(cohorts)
    membership.to_parquet(CACHE / "cohort_membership.parquet", index=False)

    # Coding era follows the existing analysis: all-9, all-10, or mixed.
    version_sets = diagnoses.groupby("hadm_id")["icd_version"].agg(lambda x: frozenset(x))
    era = version_sets.map(
        lambda values: "9" if values == {"9"} else ("10" if values == {"10"} else "mixed")
    )
    era.to_frame("era").to_parquet(CACHE / "admission_era.parquet")

    phenotype_lookup = {item["id"]: item for item in config["phenotypes"]}
    summary_rows = []
    pair_rows = []
    paths = config["paths"]
    for pid, path_sets in cohorts.items():
        native_n = len(path_sets["native"])
        for path in paths:
            current = path_sets[path]
            summary_rows.append(
                {
                    "phenotype_id": pid,
                    "phenotype": phenotype_lookup[pid]["name"],
                    "system": phenotype_lookup[pid]["system"],
                    "path": path,
                    "n": len(current),
                    "prevalence": len(current) / n_universe,
                    "absolute_difference_vs_native": len(current) - native_n,
                    "relative_difference_vs_native": (
                        (len(current) - native_n) / native_n if native_n else np.nan
                    ),
                    "prevalence_difference_vs_native": (
                        len(current) - native_n
                    ) / n_universe,
                    "jaccard_vs_native": jaccard(path_sets["native"], current),
                }
            )

        for pair_index, (left_name, right_name) in enumerate(combinations(paths, 2)):
            left = path_sets[left_name]
            right = path_sets[right_name]
            both = len(left & right)
            only_left = len(left - right)
            only_right = len(right - left)
            neither = n_universe - both - only_left - only_right
            low, high = bootstrap_jaccard(
                both,
                only_left,
                only_right,
                neither,
                SEED + 1000 * list(cohorts).index(pid) + pair_index,
            )
            pair_rows.append(
                {
                    "phenotype_id": pid,
                    "phenotype": phenotype_lookup[pid]["name"],
                    "system": phenotype_lookup[pid]["system"],
                    "stratum": "overall",
                    "path_a": left_name,
                    "path_b": right_name,
                    "n_a": len(left),
                    "n_b": len(right),
                    "intersection": both,
                    "union": both + only_left + only_right,
                    "only_a": only_left,
                    "only_b": only_right,
                    "absolute_cohort_difference": len(right) - len(left),
                    "relative_cohort_difference": (
                        (len(right) - len(left)) / len(left) if left else np.nan
                    ),
                    "prevalence_difference": (len(right) - len(left)) / n_universe,
                    "disagreement_rate_all_admissions": (only_left + only_right)
                    / n_universe,
                    "disagreement_rate_within_union": (
                        (only_left + only_right) / (both + only_left + only_right)
                        if both + only_left + only_right
                        else 0.0
                    ),
                    "jaccard": jaccard(left, right),
                    "jaccard_ci_low": low,
                    "jaccard_ci_high": high,
                    "bootstrap_replicates": BOOTSTRAP_REPLICATES,
                }
            )

        # Era-specific native comparisons; mixed admissions are intentionally excluded.
        for era_value in ("9", "10"):
            eligible = set(era.index[era == era_value].astype(int))
            n_eligible = len(eligible)
            native = path_sets["native"] & eligible
            for comparison_index, path in enumerate(paths[1:]):
                current = path_sets[path] & eligible
                both = len(native & current)
                only_left = len(native - current)
                only_right = len(current - native)
                neither = n_eligible - both - only_left - only_right
                low, high = bootstrap_jaccard(
                    both,
                    only_left,
                    only_right,
                    neither,
                    SEED
                    + 50000
                    + 1000 * list(cohorts).index(pid)
                    + 10 * int(era_value)
                    + comparison_index,
                )
                pair_rows.append(
                    {
                        "phenotype_id": pid,
                        "phenotype": phenotype_lookup[pid]["name"],
                        "system": phenotype_lookup[pid]["system"],
                        "stratum": f"icd{era_value}",
                        "path_a": "native",
                        "path_b": path,
                        "n_a": len(native),
                        "n_b": len(current),
                        "intersection": both,
                        "union": both + only_left + only_right,
                        "only_a": only_left,
                        "only_b": only_right,
                        "absolute_cohort_difference": len(current) - len(native),
                        "relative_cohort_difference": (
                            (len(current) - len(native)) / len(native)
                            if native
                            else np.nan
                        ),
                        "prevalence_difference": (
                            len(current) - len(native)
                        ) / n_eligible,
                        "disagreement_rate_all_admissions": (
                            only_left + only_right
                        ) / n_eligible,
                        "disagreement_rate_within_union": (
                            (only_left + only_right) / (both + only_left + only_right)
                            if both + only_left + only_right
                            else 0.0
                        ),
                        "jaccard": jaccard(native, current),
                        "jaccard_ci_low": low,
                        "jaccard_ci_high": high,
                        "bootstrap_replicates": BOOTSTRAP_REPLICATES,
                    }
                )

    summary = pd.DataFrame(summary_rows)
    pairs = pd.DataFrame(pair_rows)
    summary.to_csv(OUT / "phenotype_summary.csv", index=False)
    pairs.to_csv(OUT / "pairwise_mapping_metrics.csv", index=False)

    manifest = {
        "dataset": config["dataset"],
        "n_admissions": n_universe,
        "n_admissions_with_diagnoses": int(diagnoses.hadm_id.nunique()),
        "n_diagnosis_rows": len(diagnoses),
        "n_phenotypes": len(config["phenotypes"]),
        "paths": paths,
        "bootstrap_seed": SEED,
        "bootstrap_replicates": BOOTSTRAP_REPLICATES,
        "software": {
            "python": platform.python_version(),
            "pandas": pd.__version__,
            "numpy": np.__version__,
        },
        "input_sha256": {
            "phenotype_config": file_sha256(ROOT / "phenotypes_ijmi.json"),
            "gem_forward": file_sha256(MAPS / "icd9toicd10cmgem.csv"),
            "gem_backward": file_sha256(MAPS / "icd10cmtoicd9gem.csv"),
            "phecodeX": file_sha256(MAPS / "phecodeX_unrolled_ICD_CM.csv"),
            "ccsr": file_sha256(MAPS / "DXCCSR_v2025-1.csv"),
            "diagnoses": file_sha256(MIMIC / "hosp/diagnoses_icd.csv.gz"),
            "admissions": file_sha256(MIMIC / "hosp/admissions.csv.gz"),
            "patients": file_sha256(MIMIC / "hosp/patients.csv.gz"),
            "icustays": file_sha256(MIMIC / "icu/icustays.csv.gz"),
            "charlson_mapping": file_sha256(ROOT / "vendor/comorbidipy/mapping.py"),
        },
    }
    with (OUT / "run_manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)
    print(f"Wrote {len(summary):,} summary rows and {len(pairs):,} pair rows.")


if __name__ == "__main__":
    main()
