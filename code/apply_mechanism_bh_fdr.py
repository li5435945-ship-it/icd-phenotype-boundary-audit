#!/usr/bin/env python3
"""Add Benjamini-Hochberg FDR correction to the full mechanism-test family."""

from __future__ import annotations

import numpy as np
import pandas as pd

from common import OUT


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    values = np.asarray(p_values, dtype=float)
    if np.any(~np.isfinite(values)) or np.any((values < 0) | (values > 1)):
        raise ValueError("All p-values must be finite and lie in [0, 1]")
    n = len(values)
    order = np.argsort(values)
    ranked = values[order]
    adjusted_ranked = ranked * n / np.arange(1, n + 1)
    adjusted_ranked = np.minimum.accumulate(adjusted_ranked[::-1])[::-1]
    adjusted = np.empty(n, dtype=float)
    adjusted[order] = np.minimum(adjusted_ranked, 1.0)
    return adjusted


def main() -> None:
    path = OUT / "taxonomy_instability_association.csv"
    frame = pd.read_csv(path)
    required = {"resource", "predictor", "p_value", "spearman_rho", "n_phenotypes"}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    frame["fdr_family"] = "all reported mechanism-resource associations"
    frame["fdr_family_size"] = len(frame)
    frame["p_value_bh"] = benjamini_hochberg(frame["p_value"].to_numpy())
    frame["significant_bh_0_05"] = frame["p_value_bh"] < 0.05
    frame.to_csv(path, index=False)
    frame.to_csv(OUT / "taxonomy_instability_association_bh_fdr.csv", index=False)

    if len(frame) != 9:
        raise AssertionError(f"Expected 9 reported tests, found {len(frame)}")
    print(frame.sort_values("p_value").to_string(index=False))


if __name__ == "__main__":
    main()
