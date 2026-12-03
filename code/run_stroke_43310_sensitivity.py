#!/usr/bin/env python3
"""Reviewer-requested sensitivity analysis excluding ICD-9-CM 433.10.

The script recreates only the ischemic-stroke membership sets required for the
sensitivity analysis. It leaves all frozen phenotype definitions and existing
baseline outputs unchanged.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


EXPECTED_COUNTS = {
    "native_baseline": 12017,
    "gem_forward": 9022,
    "phecode": 13874,
}


def nodot(value: object) -> str:
    return str(value).strip().upper().replace(".", "")


def starts_any(code: str, prefixes: list[str]) -> bool:
    return any(code.startswith(prefix) for prefix in prefixes)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_gem(path: Path) -> dict[str, list[str]]:
    frame = pd.read_csv(path, dtype=str)
    frame["no_map"] = frame["no_map"].fillna("0")
    frame = frame[frame["no_map"] != "1"]
    mapping: dict[str, list[str]] = defaultdict(list)
    for source, target in zip(frame["icd9cm"].map(nodot), frame["icd10cm"].map(nodot)):
        if source and target and target not in mapping[source]:
            mapping[source].append(target)
    return dict(mapping)


def jaccard(left: set[int], right: set[int]) -> float:
    union = left | right
    return len(left & right) / len(union) if union else 1.0


def metrics(
    analysis: str,
    era_name: str,
    left_name: str,
    left: set[int],
    right_name: str,
    right: set[int],
) -> dict[str, object]:
    return {
        "analysis": analysis,
        "era": era_name,
        "path_a": left_name,
        "path_b": right_name,
        "n_a": len(left),
        "n_b": len(right),
        "n_inter": len(left & right),
        "n_union": len(left | right),
        "jaccard": jaccard(left, right),
        "only_a": len(left - right),
        "only_b": len(right - left),
    }


def markdown_table(frame: pd.DataFrame) -> str:
    """Render a small DataFrame as Markdown without optional dependencies."""
    columns = list(frame.columns)
    header = "| " + " | ".join(columns) + " |"
    separator = "| " + " | ".join("---" for _ in columns) + " |"
    body = []
    for row in frame.itertuples(index=False, name=None):
        values = []
        for value in row:
            if isinstance(value, float):
                values.append(f"{value:.6f}")
            else:
                values.append(str(value))
        body.append("| " + " | ".join(values) + " |")
    return "\n".join([header, separator, *body])


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--diagnoses", type=Path, required=True)
    parser.add_argument("--gem", type=Path, required=True)
    parser.add_argument("--phecode", type=Path, required=True)
    parser.add_argument("--phenotypes", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    specification = json.loads(args.phenotypes.read_text(encoding="utf-8"))
    phenotype = next(item for item in specification["phenotypes"] if item["id"] == "i_stroke")
    prefixes_9 = [nodot(item) for item in phenotype["icd9_prefixes"]]
    prefixes_10 = [nodot(item) for item in phenotype["icd10_prefixes"]]
    phecode_prefixes = [str(item) for item in phenotype["phecode_prefixes"]]

    gem = load_gem(args.gem)
    gem_forward_codes = {
        source
        for source, targets in gem.items()
        if any(starts_any(target, prefixes_10) for target in targets)
    }

    phecode_frame = pd.read_csv(args.phecode, dtype=str)
    phecode_frame["code"] = phecode_frame["icd"].map(nodot)
    phecode_frame["version"] = phecode_frame["vocabulary_id"].str.upper().map(
        lambda value: "9" if "9" in value else "10"
    )
    matching_phecode_keys = {
        (version, code)
        for version, code, phecode in zip(
            phecode_frame["version"], phecode_frame["code"], phecode_frame["phecode"]
        )
        if any(str(phecode).startswith(prefix) for prefix in phecode_prefixes)
    }

    diagnoses = pd.read_csv(
        args.diagnoses,
        dtype={"hadm_id": "int64", "icd_code": "string", "icd_version": "string"},
        usecols=["hadm_id", "icd_code", "icd_version"],
    )
    diagnoses["code"] = diagnoses["icd_code"].map(nodot)
    diagnoses["icd_version"] = diagnoses["icd_version"].str.strip()

    mask_native_9 = (diagnoses["icd_version"] == "9") & diagnoses["code"].map(
        lambda code: starts_any(code, prefixes_9)
    )
    mask_native_10 = (diagnoses["icd_version"] == "10") & diagnoses["code"].map(
        lambda code: starts_any(code, prefixes_10)
    )
    mask_native_baseline = mask_native_9 | mask_native_10
    mask_43310 = (diagnoses["icd_version"] == "9") & (diagnoses["code"] == "43310")
    mask_native_excluding_43310 = mask_native_baseline & ~mask_43310

    mask_gem = mask_native_10 | (
        (diagnoses["icd_version"] == "9") & diagnoses["code"].isin(gem_forward_codes)
    )
    diagnosis_keys = zip(
        diagnoses["icd_version"].to_numpy(), diagnoses["code"].to_numpy()
    )
    mask_phecode = np.fromiter(
        (key in matching_phecode_keys for key in diagnosis_keys),
        dtype=bool,
        count=len(diagnoses),
    )

    path_sets = {
        "native_baseline": set(diagnoses.loc[mask_native_baseline, "hadm_id"].unique()),
        "native_excluding_43310": set(
            diagnoses.loc[mask_native_excluding_43310, "hadm_id"].unique()
        ),
        "gem_forward": set(diagnoses.loc[mask_gem, "hadm_id"].unique()),
        "phecode": set(diagnoses.loc[mask_phecode, "hadm_id"].unique()),
    }

    observed_counts = {name: len(path_sets[name]) for name in EXPECTED_COUNTS}
    if observed_counts != EXPECTED_COUNTS:
        raise RuntimeError(
            "Baseline consistency check failed: "
            f"expected={EXPECTED_COUNTS}, observed={observed_counts}"
        )

    admission_era = (
        diagnoses.groupby("hadm_id")["icd_version"]
        .agg(lambda values: "9" if set(values) == {"9"} else ("10" if set(values) == {"10"} else "mixed"))
        .to_dict()
    )

    def select_era(admissions: set[int], era_name: str) -> set[int]:
        if era_name == "overall":
            return admissions
        return {admission for admission in admissions if admission_era.get(admission) == era_name}

    comparisons = [
        ("definition_change", "native_baseline", "native_excluding_43310"),
        ("reviewer_sensitivity", "native_excluding_43310", "gem_forward"),
        ("reviewer_sensitivity", "native_excluding_43310", "phecode"),
        ("baseline_reference", "native_baseline", "gem_forward"),
        ("baseline_reference", "native_baseline", "phecode"),
    ]
    rows: list[dict[str, object]] = []
    for analysis, left_name, right_name in comparisons:
        for era_name in ("overall", "9", "10", "mixed"):
            left = select_era(path_sets[left_name], era_name)
            right = select_era(path_sets[right_name], era_name)
            rows.append(metrics(analysis, era_name, left_name, left, right_name, right))

    results = pd.DataFrame(rows)
    result_path = args.out / "stroke_43310_sensitivity.csv"
    results.to_csv(result_path, index=False, float_format="%.9f")

    removed_admissions = path_sets["native_baseline"] - path_sets["native_excluding_43310"]
    admissions_with_43310 = set(diagnoses.loc[mask_43310, "hadm_id"].unique())
    summary_rows = results[results["era"].eq("overall")]
    summary = [
        "# Ischemic-stroke sensitivity analysis: excluding ICD-9-CM 433.10",
        "",
        "## Reproducibility metadata",
        "",
        f"- diagnoses: `{args.diagnoses}`",
        f"- diagnoses SHA-256: `{sha256(args.diagnoses)}`",
        f"- GEM: `{args.gem}`",
        f"- GEM SHA-256: `{sha256(args.gem)}`",
        f"- phecodeX: `{args.phecode}`",
        f"- phecodeX SHA-256: `{sha256(args.phecode)}`",
        "- unit: hospital admission (`hadm_id`)",
        "- exclusion: exact normalized ICD-9-CM code `43310` only",
        "",
        "## Baseline consistency gate",
        "",
        f"- expected and observed counts match: `{observed_counts}`",
        "",
        "## Exclusion effect",
        "",
        f"- admissions containing ICD-9-CM 433.10: **{len(admissions_with_43310):,}**",
        f"- admissions removed from the native stroke cohort: **{len(removed_admissions):,}**",
        f"- native baseline: **{len(path_sets['native_baseline']):,}**",
        f"- native excluding 433.10: **{len(path_sets['native_excluding_43310']):,}**",
        "",
        "## Overall comparisons",
        "",
        markdown_table(summary_rows),
        "",
    ]
    summary_path = args.out / "stroke_43310_sensitivity_summary.md"
    summary_path.write_text("\n".join(summary), encoding="utf-8")

    print(f"Baseline counts verified: {observed_counts}")
    print(f"Admissions with 433.10: {len(admissions_with_43310):,}")
    print(f"Admissions removed from native: {len(removed_admissions):,}")
    print(summary_rows.to_string(index=False))
    print(f"Wrote {result_path}")
    print(f"Wrote {summary_path}")


if __name__ == "__main__":
    main()
