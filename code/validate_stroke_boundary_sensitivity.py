"""Validate aggregate boundary results and recompute targeted rank sensitivity."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--concordance", type=Path, required=True)
    args = parser.parse_args()
    metrics = pd.read_csv(args.results / "stroke_boundary_metrics.csv")
    sites = pd.read_csv(args.results / "stroke_boundary_site_metrics.csv")
    effects = pd.read_csv(args.results / "stroke_boundary_downstream.csv")
    tests = []

    def check(label: str, condition: bool) -> None:
        tests.append({"check": label, "passed": bool(condition)})
        if not condition:
            raise AssertionError(label)

    check("set arithmetic", bool(((metrics.n_native == metrics.intersection + metrics.only_native)
                                  & (metrics.n_alternative == metrics.intersection + metrics.only_alternative)
                                  & (metrics.union == metrics.intersection + metrics.only_native + metrics.only_alternative)).all()))
    nonempty = metrics.union.gt(0)
    check("Jaccard arithmetic", np.allclose(metrics.loc[nonempty, "jaccard"],
                                            metrics.loc[nonempty, "intersection"] / metrics.loc[nonempty, "union"]))
    strict = metrics[metrics.definition.eq("infarction_specific") & metrics.alternative.eq("gem_forward") & nonempty]
    check("specific infarction GEM membership identical", strict.jaccard.eq(1).all())
    strict_sites = sites[sites.definition.eq("infarction_specific") & sites.legacy_eligible]
    check("all original 41 hospitals retained and identical", len(strict_sites) == 41 and strict_sites.jaccard.eq(1).all())
    strict_effects = effects[effects.definition.eq("infarction_specific") & effects.alternative.eq("gem_forward")]
    check("identical cohorts have identical endpoints", strict_effects.difference.eq(0).all() and strict_effects.se.eq(0).all())
    check("CI arithmetic", np.allclose(effects.ci_low, effects.difference - 1.96 * effects.se, equal_nan=True)
          and np.allclose(effects.ci_high, effects.difference + 1.96 * effects.se, equal_nan=True))
    concordance = pd.read_csv(args.concordance)
    primary = concordance[concordance.eicu_native_n.gt(0)].copy()
    check("original 18 phenotype comparison panel retained", len(primary) == 18)
    result_rows = []
    for index, definition in enumerate(metrics.definition.drop_duplicates()):
        frame = primary.copy()
        for database, unit, column in (("MIMIC", "ICD9_only", "mimic_icd9_instability"),
                                      ("eICU", "hospitalization", "eicu_instability")):
            row = metrics[metrics.definition.eq(definition) & metrics.dataset.eq(database)
                          & metrics.analysis_unit.eq(unit) & metrics.alternative.eq("gem_forward")]
            check(f"unique rank input {definition} {database}", len(row) == 1)
            frame.loc[frame.phenotype_id.eq("i_stroke"), column] = 1 - float(row.jaccard.iloc[0])
        x, y = frame.mimic_icd9_instability.to_numpy(), frame.eicu_instability.to_numpy()
        statistic = spearmanr(x, y)
        rx, ry = rankdata(x), rankdata(y)
        rx, ry = rx - rx.mean(), ry - ry.mean()
        rx, ry = rx / np.linalg.norm(rx), ry / np.linalg.norm(ry)
        rng = np.random.default_rng(20261003 + index)
        replicates, extreme = 100_000, 0
        for _ in range(20):
            permutations = np.argsort(rng.random((5000, len(frame))), axis=1)
            statistics = ry[permutations] @ rx
            extreme += int((np.abs(statistics) >= abs(statistic.statistic) - 1e-12).sum())
        permutation_p = (extreme + 1) / (replicates + 1)
        result_rows.append({"definition": definition, "n_phenotypes": len(frame),
                            "rho": float(statistic.statistic), "asymptotic_p": float(statistic.pvalue),
                            "permutation_p": permutation_p, "permutation_replicates": replicates,
                            "seed": 20261003 + index,
                            "scope": "only stroke redefined; other 17 definitions unchanged"})
    rank_results = pd.DataFrame(result_rows)
    rank_results.to_csv(args.results / "stroke_boundary_rank_sensitivity.csv", index=False)
    report = {"status": "passed", "checks": tests,
              "rank_sensitivity": result_rows,
              "interpretation": "Rank sensitivity is targeted and post hoc, not a clinically harmonized 18-phenotype analysis."}
    (args.results / "stroke_boundary_validation.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(rank_results.to_string(index=False))
    print(f"{len(tests)} aggregate consistency checks passed")


if __name__ == "__main__":
    main()
