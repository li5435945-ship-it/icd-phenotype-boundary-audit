#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from common import CACHE, OUT, PROVENANCE, load_config


EXPECTED_OUTPUTS = [
    "phenotype_summary.csv",
    "pairwise_mapping_metrics.csv",
    "downstream_estimates.csv",
    "race_distribution.csv",
    "downstream_smd_vs_native.csv",
    "downstream_pairwise_effects.csv",
    "disagreement_taxonomy.csv",
    "taxonomy_top_drivers.csv",
    "taxonomy_instability_data.csv",
    "taxonomy_instability_association.csv",
    "mapping_taxonomy_code_level.parquet",
    "run_manifest.json",
    "downstream_metadata.json",
    "provenance_index.csv",
    "provenance_manifest.json",
    "stroke_43310_sensitivity.csv",
    "EXPERIMENT_SUMMARY.md",
]


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def main() -> None:
    config = load_config()
    n_phenotypes = len(config["phenotypes"])
    paths = config["paths"]
    for name in EXPECTED_OUTPUTS:
        require((OUT / name).exists(), f"missing output: {name}")

    summary = pd.read_csv(OUT / "phenotype_summary.csv")
    pairs = pd.read_csv(OUT / "pairwise_mapping_metrics.csv")
    downstream = pd.read_csv(OUT / "downstream_estimates.csv")
    effects = pd.read_csv(OUT / "downstream_pairwise_effects.csv")
    provenance = pd.read_csv(OUT / "provenance_index.csv")
    require(len(summary) == n_phenotypes * len(paths), "summary row count mismatch")
    require(set(summary.path) == set(paths), "path mismatch")
    require(summary.n.ge(0).all(), "negative cohort count")
    require(summary.prevalence.between(0, 1).all(), "invalid prevalence")
    require(summary.jaccard_vs_native.between(0, 1).all(), "invalid Jaccard")
    require(pairs.jaccard.between(0, 1).all(), "invalid pairwise Jaccard")
    require((pairs.jaccard_ci_low <= pairs.jaccard).all(), "Jaccard below CI")
    require((pairs.jaccard <= pairs.jaccard_ci_high).all(), "Jaccard above CI")
    require(np.isfinite(downstream.estimate.dropna()).all(), "invalid downstream estimate")
    require(np.isfinite(effects.standard_error.dropna()).all(), "invalid effect SE")
    require(len(provenance) == n_phenotypes, "provenance record count mismatch")
    for pid in summary.phenotype_id.unique():
        require((PROVENANCE / f"{pid}.json").exists(), f"missing provenance {pid}")

    # Regression checks for the original eight-phenotype analysis.
    expected_original = {
        "hf": {"native": 80758, "gem_forward": 80762, "phecode": 80933, "ccsr": 80965},
        "dm": {"native": 132877, "gem_forward": 133640, "phecode": 135157, "ccsr": 136037},
        "copd": {"native": 45379, "gem_forward": 50902, "phecode": 49145, "ccsr": 50901},
        "ami": {"native": 16537, "gem_forward": 16537, "phecode": 16509, "ccsr": 16537},
        "afib": {"native": 79779, "gem_forward": 80989, "phecode": 78437, "ccsr": 97197},
        "ckd": {"native": 82860, "gem_forward": 82860, "phecode": 83436, "ccsr": 83442},
        "sepsis": {"native": 22363, "gem_forward": 22363, "phecode": 22639, "ccsr": 22787},
        "i_stroke": {"native": 12017, "gem_forward": 9022, "phecode": 13874, "ccsr": 9967},
    }
    for pid, path_counts in expected_original.items():
        for path, expected in path_counts.items():
            observed = int(
                summary[(summary.phenotype_id == pid) & (summary.path == path)].n.iloc[0]
            )
            require(
                observed == expected,
                f"regression mismatch {pid}/{path}: {observed} != {expected}",
            )
    stroke_gem = summary[(summary.phenotype_id == "i_stroke") & (summary.path == "gem_forward")]
    require(int(stroke_gem.n.iloc[0]) == 9022, "stroke GEM count regression mismatch")
    require(abs(float(stroke_gem.jaccard_vs_native.iloc[0]) - 0.750769743) < 1e-6, "stroke GEM Jaccard regression mismatch")
    sensitivity = pd.read_csv(OUT / "stroke_43310_sensitivity.csv")
    exclusion = sensitivity[
        (sensitivity.analysis == "reviewer_sensitivity")
        & (sensitivity.era == "overall")
        & (sensitivity.path_b == "gem_forward")
    ]
    require(int(exclusion.n_a.iloc[0]) == 10103, "stroke 433.10 exclusion count mismatch")
    require(abs(float(exclusion.jaccard.iloc[0]) - 0.893002079) < 1e-9, "stroke 433.10 sensitivity Jaccard mismatch")

    report = {
        "status": "PASS",
        "n_phenotypes": n_phenotypes,
        "n_paths": len(paths),
        "summary_rows": len(summary),
        "pairwise_metric_rows": len(pairs),
        "downstream_estimate_rows": len(downstream),
        "downstream_effect_rows": len(effects),
        "provenance_records": len(provenance),
        "regression_checks": expected_original,
    }
    (OUT / "validation_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
