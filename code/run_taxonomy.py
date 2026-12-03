#!/usr/bin/env python3
from __future__ import annotations

from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import MAPS, OUT, load_ccsr, load_config, load_diagnoses, load_gem, load_phecode, nodot, starts_any


def native_memberships(code: str, version: str, phenotypes: list[dict]) -> set[str]:
    key = "icd9_prefixes" if version == "9" else "icd10_prefixes"
    return {
        phenotype["id"]
        for phenotype in phenotypes
        if starts_any(code, [nodot(value) for value in phenotype[key]])
    }


def mapped_memberships(targets: set[str], target_type: str, phenotypes: list[dict]) -> set[str]:
    output = set()
    for phenotype in phenotypes:
        if target_type == "icd9":
            prefixes = [nodot(value) for value in phenotype["icd9_prefixes"]]
            if any(starts_any(target, prefixes) for target in targets):
                output.add(phenotype["id"])
        elif target_type == "icd10":
            prefixes = [nodot(value) for value in phenotype["icd10_prefixes"]]
            if any(starts_any(target, prefixes) for target in targets):
                output.add(phenotype["id"])
        elif target_type == "phecode":
            prefixes = phenotype["phecode_prefixes"]
            if any(
                target == prefix or target.startswith(prefix)
                for target in targets
                for prefix in prefixes
            ):
                output.add(phenotype["id"])
        elif target_type == "ccsr":
            if targets & set(phenotype["ccsr_categories"]):
                output.add(phenotype["id"])
        else:
            raise ValueError(target_type)
    return output


def structural_class(targets: set[str], indegree: Counter) -> str:
    outdegree = len(targets)
    if outdegree == 0:
        return "unmapped"
    has_many_to_one = any(indegree[target] > 1 for target in targets)
    if outdegree > 1 and has_many_to_one:
        return "many_to_many"
    if outdegree > 1:
        return "one_to_many"
    if has_many_to_one:
        return "many_to_one"
    return "one_to_one"


def semantic_class(native: set[str], mapped: set[str], mapped_flag: bool) -> str:
    if not native and not mapped:
        return "outside_panel_no_change"
    if native == mapped:
        return "preserved"
    if native and not mapped:
        return "unmapped_loss" if not mapped_flag else "semantic_narrowing"
    if mapped and not native:
        return "semantic_broadening"
    overlap = native & mapped
    if not overlap:
        return "cross_phenotype_migration"
    if native < mapped:
        return "preserved_with_broadening"
    if mapped < native:
        return "preserved_with_narrowing"
    return "mixed_semantic_change"


def resource_rows(
    resource: str,
    version: str,
    source_to_targets: dict[str, set[str]],
    target_type: str,
    observed: pd.DataFrame,
    phenotypes: list[dict],
) -> list[dict]:
    indegree = Counter(
        target for targets in source_to_targets.values() for target in targets
    )
    observed_stats = observed.groupby("code").agg(
        diagnosis_rows=("hadm_id", "size"), admissions=("hadm_id", "nunique")
    )
    rows = []
    for source, stats in observed_stats.iterrows():
        targets = source_to_targets.get(source, set())
        native = native_memberships(source, version, phenotypes)
        mapped = mapped_memberships(targets, target_type, phenotypes)
        structure = structural_class(targets, indegree)
        rows.append(
            {
                "resource": resource,
                "source_version": version,
                "source_code": source,
                "target_type": target_type,
                "out_degree": len(targets),
                "max_target_in_degree": max((indegree[target] for target in targets), default=0),
                "structural_class": structure,
                "native_phenotypes": "|".join(sorted(native)),
                "mapped_phenotypes": "|".join(sorted(mapped)),
                "semantic_consequence": semantic_class(native, mapped, bool(targets)),
                "granularity_change_candidate": structure in {"one_to_many", "many_to_one", "many_to_many"},
                "diagnosis_rows": int(stats.diagnosis_rows),
                "admissions": int(stats.admissions),
            }
        )
    return rows


def main() -> None:
    config = load_config()
    phenotypes = config["phenotypes"]
    diagnoses = load_diagnoses()
    gem_fwd = {
        source: set(targets)
        for source, targets in load_gem(
            MAPS / "icd9toicd10cmgem.csv", "icd9cm", "icd10cm"
        ).items()
    }
    gem_bwd = {
        source: set(targets)
        for source, targets in load_gem(
            MAPS / "icd10cmtoicd9gem.csv", "icd10cm", "icd9cm"
        ).items()
    }
    phecode = load_phecode()
    ccsr, _ = load_ccsr()
    phe9 = {code: set(targets) for (version, code), targets in phecode.items() if version == "9"}
    phe10 = {code: set(targets) for (version, code), targets in phecode.items() if version == "10"}
    ccsr9 = {}
    for source, targets in gem_fwd.items():
        categories = set()
        for target in targets:
            categories |= ccsr.get(target, set())
        if categories:
            ccsr9[source] = categories

    resources = [
        ("gem_forward", "9", gem_fwd, "icd10"),
        ("gem_backward", "10", gem_bwd, "icd9"),
        ("phecode", "9", phe9, "phecode"),
        ("phecode", "10", phe10, "phecode"),
        ("ccsr", "9", ccsr9, "ccsr"),
        ("ccsr", "10", ccsr, "ccsr"),
    ]
    rows = []
    for resource, version, mapping, target_type in resources:
        print(f"Classifying {resource} ICD-{version}...", flush=True)
        observed = diagnoses.loc[diagnoses.icd_version == version, ["hadm_id", "code"]]
        rows.extend(
            resource_rows(resource, version, mapping, target_type, observed, phenotypes)
        )
    code_level = pd.DataFrame(rows)
    code_level.to_parquet(OUT / "mapping_taxonomy_code_level.parquet", index=False)

    phenotype_rows = []
    complexity_rows = []
    for row in code_level.itertuples(index=False):
        native = set(filter(None, row.native_phenotypes.split("|")))
        mapped = set(filter(None, row.mapped_phenotypes.split("|")))
        for pid in native | mapped:
            if pid in native and pid in mapped:
                consequence = "preserved"
            elif pid in native:
                consequence = (
                    "cross_phenotype_migration_out"
                    if mapped
                    else ("unmapped_loss" if row.structural_class == "unmapped" else "semantic_narrowing")
                )
            else:
                consequence = "cross_phenotype_migration_in" if native else "semantic_broadening"
            phenotype_rows.append(
                {
                    "phenotype_id": pid,
                    "resource": row.resource,
                    "source_version": row.source_version,
                    "source_code": row.source_code,
                    "out_degree": row.out_degree,
                    "structural_class": row.structural_class,
                    "semantic_consequence": consequence,
                    "granularity_change_candidate": row.granularity_change_candidate,
                    "diagnosis_rows": row.diagnosis_rows,
                    "admissions": row.admissions,
                }
            )
    phenotype_level = pd.DataFrame(phenotype_rows)
    keys = [
        "phenotype_id", "resource", "source_version", "structural_class",
        "semantic_consequence",
    ]
    aggregated = phenotype_level.groupby(keys, as_index=False)[
        ["diagnosis_rows", "admissions"]
    ].sum()
    code_counts = phenotype_level.groupby(keys, as_index=False).size().rename(
        columns={"size": "n_source_codes"}
    )
    aggregated = aggregated.merge(code_counts, on=keys, how="left")
    aggregated.to_csv(OUT / "disagreement_taxonomy.csv", index=False)

    top_drivers = (
        phenotype_level.sort_values(
            ["phenotype_id", "resource", "semantic_consequence", "admissions"],
            ascending=[True, True, True, False],
        )
        .groupby(["phenotype_id", "resource", "semantic_consequence"], as_index=False)
        .head(20)
    )
    top_drivers.to_csv(OUT / "taxonomy_top_drivers.csv", index=False)

    # Diagnosis-row-frequency-weighted complexity among phenotype-relevant codes.
    for (pid, resource), group in phenotype_level.groupby(["phenotype_id", "resource"]):
        weights = group.diagnosis_rows.to_numpy(dtype=float)
        branching_or_unmapped = group.structural_class.isin(
            ["unmapped", "one_to_many", "many_to_many"]
        ).to_numpy(dtype=float)
        many_to_one = group.structural_class.isin(
            ["many_to_one", "many_to_many"]
        ).to_numpy(dtype=float)
        semantic_change = group.semantic_consequence.ne("preserved").to_numpy(dtype=float)
        complexity_rows.append(
            {
                "phenotype_id": pid,
                "resource": resource,
                "relevant_diagnosis_rows": int(weights.sum()),
                "branching_or_unmapped_rate": float(
                    np.average(branching_or_unmapped, weights=weights)
                ),
                "many_to_one_rate": float(np.average(many_to_one, weights=weights)),
                "out_degree_weighted_mean": float(
                    np.average(group.out_degree.to_numpy(dtype=float), weights=weights)
                ),
                "semantic_change_rate": float(np.average(semantic_change, weights=weights)),
            }
        )
    complexity = pd.DataFrame(complexity_rows)
    mapping_path = {"gem_forward": "gem_forward", "phecode": "phecode", "ccsr": "ccsr"}
    metrics = pd.read_csv(OUT / "phenotype_summary.csv")
    associations = []
    merged_parts = []
    for resource, path in mapping_path.items():
        left = complexity[complexity.resource == resource]
        right = metrics[metrics.path == path][["phenotype_id", "jaccard_vs_native"]]
        merged = left.merge(right, on="phenotype_id", how="inner")
        merged["instability"] = 1 - merged.jaccard_vs_native
        merged_parts.append(merged)
        for predictor in (
            "branching_or_unmapped_rate",
            "out_degree_weighted_mean",
            "semantic_change_rate",
        ):
            rho, pvalue = spearmanr(merged[predictor], merged.instability)
            associations.append(
                {
                    "resource": resource,
                    "predictor": predictor,
                    "outcome": "1_minus_jaccard_vs_native",
                    "n_phenotypes": len(merged),
                    "spearman_rho": rho,
                    "p_value": pvalue,
                }
            )
    pd.concat(merged_parts, ignore_index=True).to_csv(
        OUT / "taxonomy_instability_data.csv", index=False
    )
    pd.DataFrame(associations).to_csv(
        OUT / "taxonomy_instability_association.csv", index=False
    )
    print(
        f"Wrote taxonomy for {len(code_level):,} observed resource/code combinations "
        f"and {len(phenotype_level):,} phenotype-relevant rows."
    )


if __name__ == "__main__":
    main()
