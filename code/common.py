from __future__ import annotations

import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
MAPS = Path(os.environ.get("IJMI_MAPS_DIR", str(ROOT / "maps")))
MIMIC = Path(os.environ.get("IJMI_MIMIC_DIR", str(ROOT / "mimic-iv-3.1")))
OUT = Path(os.environ.get("IJMI_RESULTS_DIR", str(ROOT / "results")))
CACHE = Path(os.environ.get("IJMI_CACHE_DIR", str(ROOT / "cache")))
PROVENANCE = OUT / "provenance"
for directory in (OUT, CACHE, PROVENANCE):
    directory.mkdir(parents=True, exist_ok=True)


def nodot(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip().upper().replace(".", "")


def starts_any(code: str, prefixes: list[str] | tuple[str, ...]) -> bool:
    return any(code.startswith(prefix) for prefix in prefixes)


def load_config() -> dict:
    with (ROOT / "phenotypes_ijmi.json").open(encoding="utf-8") as handle:
        return json.load(handle)


def load_gem(path: Path, source: str, target: str) -> dict[str, list[str]]:
    frame = pd.read_csv(path, dtype=str)
    frame["no_map"] = frame["no_map"].fillna("0")
    frame = frame[frame["no_map"] != "1"]
    mapping: dict[str, list[str]] = defaultdict(list)
    for left, right in zip(frame[source].map(nodot), frame[target].map(nodot)):
        if left and right and right not in mapping[left]:
            mapping[left].append(right)
    return dict(mapping)


def load_phecode() -> dict[tuple[str, str], set[str]]:
    frame = pd.read_csv(MAPS / "phecodeX_unrolled_ICD_CM.csv", dtype=str)
    mapping: dict[tuple[str, str], set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        version = "9" if str(row.vocabulary_id).upper() == "ICD9CM" else "10"
        mapping[(version, nodot(row.icd))].add(str(row.phecode))
    return dict(mapping)


def load_ccsr() -> tuple[dict[str, set[str]], dict[str, str]]:
    frame = pd.read_csv(MAPS / "DXCCSR_v2025-1.csv", dtype=str)
    frame.columns = [column.strip().strip("'") for column in frame.columns]
    for column in frame.columns:
        frame[column] = frame[column].astype(str).str.strip().str.strip("'")
    codes = frame["ICD-10-CM CODE"].map(nodot)
    mapping: dict[str, set[str]] = defaultdict(set)
    descriptions: dict[str, str] = {}
    for index in range(1, 7):
        category_col = f"CCSR CATEGORY {index}"
        description_col = f"CCSR CATEGORY {index} DESCRIPTION"
        for code, category, description in zip(
            codes, frame[category_col], frame[description_col]
        ):
            category = str(category).strip().strip("'")
            description = str(description).strip().strip("'")
            if not code or not category or category.lower() in {"nan", "none"}:
                continue
            mapping[code].add(category)
            if description and description.lower() not in {"nan", "none"}:
                descriptions[category] = description
    return dict(mapping), descriptions


def load_diagnoses() -> pd.DataFrame:
    frame = pd.read_csv(
        MIMIC / "hosp/diagnoses_icd.csv.gz",
        usecols=["subject_id", "hadm_id", "seq_num", "icd_code", "icd_version"],
        dtype={"subject_id": "int64", "hadm_id": "int64", "seq_num": "Int64", "icd_code": str, "icd_version": str},
    )
    frame["code"] = frame["icd_code"].map(nodot)
    return frame.drop(columns=["icd_code"])


def jaccard(left: set[int], right: set[int]) -> float:
    union = len(left | right)
    return len(left & right) / union if union else 1.0


def cohort_paths(
    diagnoses: pd.DataFrame,
    phenotypes: list[dict],
    gem_forward: dict[str, list[str]],
    gem_backward: dict[str, list[str]],
    phecode: dict[tuple[str, str], set[str]],
    ccsr: dict[str, set[str]],
) -> dict[str, dict[str, set[int]]]:
    icd9_to_ccsr: dict[str, set[str]] = {}
    for source, targets in gem_forward.items():
        categories: set[str] = set()
        for target in targets:
            categories |= ccsr.get(target, set())
        if categories:
            icd9_to_ccsr[source] = categories

    version = diagnoses["icd_version"].to_numpy()
    codes = diagnoses["code"].to_numpy()
    pairs = list(zip(version, codes))
    output: dict[str, dict[str, set[int]]] = {}

    for phenotype in phenotypes:
        pid = phenotype["id"]
        p9 = [nodot(value) for value in phenotype["icd9_prefixes"]]
        p10 = [nodot(value) for value in phenotype["icd10_prefixes"]]
        pphe = phenotype["phecode_prefixes"]
        ccsr_targets = set(phenotype["ccsr_categories"])

        match9 = (diagnoses.icd_version == "9") & diagnoses.code.map(
            lambda code: starts_any(code, p9)
        )
        match10 = (diagnoses.icd_version == "10") & diagnoses.code.map(
            lambda code: starts_any(code, p10)
        )
        native = set(diagnoses.loc[match9 | match10, "hadm_id"].unique())

        forward_codes = {
            source
            for source, targets in gem_forward.items()
            if any(starts_any(target, p10) for target in targets)
        }
        forward_mask = (diagnoses.icd_version == "9") & diagnoses.code.isin(
            forward_codes
        )
        gem_fwd = set(diagnoses.loc[match10 | forward_mask, "hadm_id"].unique())

        backward_codes = {
            source
            for source, targets in gem_backward.items()
            if any(starts_any(target, p9) for target in targets)
        }
        backward_mask = (diagnoses.icd_version == "10") & diagnoses.code.isin(
            backward_codes
        )
        gem_fbm = native | set(
            diagnoses.loc[forward_mask | backward_mask, "hadm_id"].unique()
        )

        phecode_keys = {
            key
            for key, mapped in phecode.items()
            if any(
                any(value == prefix or value.startswith(prefix) for prefix in pphe)
                for value in mapped
            )
        }
        phecode_mask = np.fromiter(
            (pair in phecode_keys for pair in pairs), dtype=bool, count=len(pairs)
        )
        phecode_set = set(diagnoses.loc[phecode_mask, "hadm_id"].unique())

        ccsr10 = {code for code, categories in ccsr.items() if categories & ccsr_targets}
        ccsr9 = {
            code for code, categories in icd9_to_ccsr.items() if categories & ccsr_targets
        }
        ccsr_mask = (
            (diagnoses.icd_version == "10") & diagnoses.code.isin(ccsr10)
        ) | ((diagnoses.icd_version == "9") & diagnoses.code.isin(ccsr9))
        ccsr_set = set(diagnoses.loc[ccsr_mask, "hadm_id"].unique())

        output[pid] = {
            "native": native,
            "gem_forward": gem_fwd,
            "gem_fbm": gem_fbm,
            "phecode": phecode_set,
            "ccsr": ccsr_set,
        }
        print(
            f"{pid:12s} native={len(native):7,d} gemF={len(gem_fwd):7,d} "
            f"gemFBM={len(gem_fbm):7,d} phe={len(phecode_set):7,d} "
            f"ccsr={len(ccsr_set):7,d}",
            flush=True,
        )
    return output


def cohorts_to_frame(cohorts: dict[str, dict[str, set[int]]]) -> pd.DataFrame:
    parts = []
    for phenotype, paths in cohorts.items():
        for path, admissions in paths.items():
            parts.append(
                pd.DataFrame(
                    {"phenotype_id": phenotype, "path": path, "hadm_id": sorted(admissions)}
                )
            )
    return pd.concat(parts, ignore_index=True)


def frame_to_cohorts(frame: pd.DataFrame) -> dict[str, dict[str, set[int]]]:
    output: dict[str, dict[str, set[int]]] = defaultdict(dict)
    for (phenotype, path), group in frame.groupby(["phenotype_id", "path"]):
        output[str(phenotype)][str(path)] = set(group.hadm_id.astype(int))
    return dict(output)
