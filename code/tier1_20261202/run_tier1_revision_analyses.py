#!/usr/bin/env python3
"""Tier-1 IJMI Revision Aggregate Computations (2026-12-02).

Runs 6 fast, reproducible aggregate analyses on MIMIC-IV v3.1 and eICU-CRD v2.0.
Outputs ONLY aggregate, non-patient-level tables and JSON summaries.
Never modifies frozen run outputs or writes patient-level identifiers.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import re
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

# Portable path configuration via environment variables.
# Set IJMI_MIMIC_DIR, IJMI_EICU_DIR, and IJMI_MAPS_DIR to credentialed local copies
# before re-executing. Never publish patient-level source tables or cache parquet files.
REPO_ROOT = Path(__file__).resolve().parents[2]
MIMIC_ROOT = Path(os.environ.get("IJMI_MIMIC_DIR", str(REPO_ROOT / "data/mimic-iv-3.1")))
DATA_MIMIC = Path(os.environ.get("IJMI_MIMIC_HOSP_DIR", str(MIMIC_ROOT / "hosp")))
DATA_EICU = Path(os.environ.get("IJMI_EICU_DIR", str(REPO_ROOT / "data/eicu-crd-2.0")))
DATA_MAPS = Path(os.environ.get("IJMI_MAPS_DIR", str(REPO_ROOT / "data/icd-maps")))
MAPS_FY2018 = Path(os.environ.get("IJMI_CMS_FY2018_DIR", str(DATA_MAPS / "cms_fy2018")))
PROJ = Path(os.environ.get("IJMI_CODE_DIR", str(REPO_ROOT / "code")))
CACHE = Path(os.environ.get("IJMI_CACHE_DIR", str(PROJ / "cache")))
RESULTS_MIMIC = Path(os.environ.get("IJMI_RESULTS_DIR", str(PROJ / "results")))
RESULTS_EICU = Path(os.environ.get("IJMI_EICU_RESULTS_DIR", str(PROJ / "eicu_external/results")))
OUT = Path(os.environ.get("IJMI_TIER1_OUT_DIR", str(REPO_ROOT / "aggregate_results/tier1_20261202_rerun")))

INFARCTION_CODES = (
    "43301", "43311", "43321", "43331", "43381", "43391",
    "43401", "43411", "43491",
)
ICD9_PATTERN = re.compile(r"^(?:\d{3,5}|E\d{3,4}|V\d{2,4})$")
MEASURES = (
    "hospital_mortality",
    "hospital_los_days",
    "readmission_30d",
    "diagnosis_count",
    "charlson_quan",
    "age",
    "female",
    "icu_admission",
    "icu_mortality",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def nodot(val: object) -> str:
    if pd.isna(val):
        return ""
    return str(val).strip().upper().replace(".", "")


def nodot_eicu(val: object) -> str:
    if pd.isna(val):
        return ""
    return re.sub(r"[^A-Z0-9]", "", str(val).strip().upper())


def starts_any(code: str, prefixes: tuple[str, ...] | list[str]) -> bool:
    return any(code.startswith(p) for p in prefixes)


def jaccard_metrics(left: set[int], right: set[int]) -> dict:
    inter = left & right
    union = left | right
    return {
        "n_native": len(left),
        "n_alternative": len(right),
        "intersection": len(inter),
        "union": len(union),
        "only_native": len(left - right),
        "only_alternative": len(right - left),
        "jaccard": (len(inter) / len(union)) if union else float("nan"),
    }


def overlap_effect(
    frame: pd.DataFrame,
    id_col: str,
    left: set[int],
    right: set[int],
    variable: str,
    cluster: str | None,
) -> dict:
    """Exact Supplementary Methods S1 overlap-aware influence-function estimator."""
    values = pd.to_numeric(frame[variable], errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(values)
    a = frame[id_col].isin(left).to_numpy() & valid
    b = frame[id_col].isin(right).to_numpy() & valid
    if not a.sum() or not b.sum():
        return {
            "n_native_observed": int(a.sum()),
            "n_alternative_observed": int(b.sum()),
            "native_mean": float("nan"),
            "alternative_mean": float("nan"),
            "difference": float("nan"),
            "se": float("nan"),
            "ci_low": float("nan"),
            "ci_high": float("nan"),
            "n_clusters": 0,
        }
    mu_a = float(values[a].mean())
    mu_b = float(values[b].mean())
    n = len(frame)
    x = np.where(valid, values, 0.0)
    phi = b * (x - mu_b) / b.mean() - a * (x - mu_a) / a.mean()
    if cluster is None:
        se = float(np.std(phi, ddof=1) / np.sqrt(n))
        g = n
    else:
        if frame[cluster].isna().any():
            raise ValueError(f"Missing {cluster}")
        sums = pd.Series(phi).groupby(frame[cluster].reset_index(drop=True), sort=False).sum()
        g = len(sums)
        se = float(np.sqrt(g / (g - 1) * np.square(sums.to_numpy()).sum()) / n) if g > 1 else float("nan")
    diff = mu_b - mu_a
    return {
        "n_native_observed": int(a.sum()),
        "n_alternative_observed": int(b.sum()),
        "native_mean": mu_a,
        "alternative_mean": mu_b,
        "difference": diff,
        "se": se,
        "ci_low": diff - 1.96 * se,
        "ci_high": diff + 1.96 * se,
        "n_clusters": int(g),
    }


def average_ranks(x: np.ndarray) -> np.ndarray:
    """Exact average ranks for ties (matches scipy.stats.rankdata(method='average'))."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(n, dtype=float)
    sx = x[order]
    i = 0
    while i < n:
        j = i
        while j + 1 < n and sx[j + 1] == sx[i]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        ranks[order[i : j + 1]] = avg
        i = j + 1
    return ranks


def spearman_perm(x: np.ndarray, y: np.ndarray, n_perm: int = 100_000, seed: int = 20261202) -> tuple[float, float]:
    """Exact Spearman rho with average ranks and two-sided Monte Carlo permutation P."""
    rx = average_ranks(x)
    ry = average_ranks(y)
    rx_c = rx - rx.mean()
    ry_c = ry - ry.mean()
    denom = float(np.sqrt(np.sum(rx_c ** 2) * np.sum(ry_c ** 2)))
    if denom == 0.0:
        return float("nan"), float("nan")
    rx_u = rx_c / np.sqrt(np.sum(rx_c ** 2))
    ry_u = ry_c / np.sqrt(np.sum(ry_c ** 2))
    obs = float(np.dot(rx_u, ry_u))

    rng = np.random.default_rng(seed)
    # Vectorized in chunks of 10,000 for speed and low memory
    exceed = 0
    n = len(rx_u)
    chunk = 10_000
    done = 0
    abs_obs = abs(obs) - 1e-12
    while done < n_perm:
        k = min(chunk, n_perm - done)
        # Generate k random permutations of ry_u
        idx = np.argsort(rng.random((k, n)), axis=1)
        perm_ry = ry_u[idx]
        rhos = perm_ry @ rx_u
        exceed += int(np.sum(np.abs(rhos) >= abs_obs))
        done += k
    p_perm = (exceed + 1) / (n_perm + 1)
    return obs, float(p_perm)


def load_cms_gem_txt(path: Path) -> pd.DataFrame:
    """Parse official CMS fixed/whitespace-delimited GEM txt (e.g., 2018_I9gem.txt)."""
    rows = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            if len(parts) != 3 or len(parts[2]) != 5:
                raise ValueError(f"Unexpected CMS GEM line: {line!r}")
            src, dst, fl = parts
            rows.append((
                src.upper().replace(".", ""),
                dst.upper().replace(".", ""),
                fl,
                int(fl[0]),  # approximate
                int(fl[1]),  # no_map
                int(fl[2]),  # combination
                int(fl[3]),  # scenario
                int(fl[4]),  # choice_list
            ))
    return pd.DataFrame(
        rows,
        columns=["source", "target", "flags", "approximate", "no_map", "combination", "scenario", "choice_list"],
    )


def load_frozen_gem_csv(path: Path, src_col: str, dst_col: str) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str)
    out = pd.DataFrame({
        "source": df[src_col].map(nodot),
        "target": df[dst_col].map(nodot),
        "flags": df["flags"].fillna("").astype(str).str.strip(),
        "approximate": pd.to_numeric(df["approximate"].fillna("0"), errors="coerce").fillna(0).astype(int),
        "no_map": pd.to_numeric(df["no_map"].fillna("0"), errors="coerce").fillna(0).astype(int),
        "combination": pd.to_numeric(df["combination"].fillna("0"), errors="coerce").fillna(0).astype(int),
        "scenario": pd.to_numeric(df["scenario"].fillna("0"), errors="coerce").fillna(0).astype(int),
        "choice_list": pd.to_numeric(df["choice_list"].fillna("0"), errors="coerce").fillna(0).astype(int),
    })
    return out


def gem_df_to_dict(gem_df: pd.DataFrame) -> dict[str, list[str]]:
    valid = gem_df[gem_df["no_map"] != 1]
    mapping: dict[str, list[str]] = defaultdict(list)
    for s, t in zip(valid["source"], valid["target"]):
        if s and t and t not in mapping[s]:
            mapping[s].append(t)
    return dict(mapping)


def load_phecode_full(path: Path) -> dict[tuple[str, str], set[str]]:
    frame = pd.read_csv(path, dtype=str)
    mapping: dict[tuple[str, str], set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        version = "9" if str(row.vocabulary_id).upper() == "ICD9CM" else "10"
        mapping[(version, nodot(row.icd))].add(str(row.phecode))
    return dict(mapping)


def load_ccsr_full(path: Path) -> tuple[dict[str, set[str]], dict[str, str]]:
    frame = pd.read_csv(path, dtype=str)
    frame.columns = [c.strip().strip("'") for c in frame.columns]
    for c in frame.columns:
        frame[c] = frame[c].astype(str).str.strip().str.strip("'")
    codes = frame["ICD-10-CM CODE"].map(nodot)
    mapping: dict[str, set[str]] = defaultdict(set)
    descs: dict[str, str] = {}
    for idx in range(1, 7):
        cat_col = f"CCSR CATEGORY {idx}"
        desc_col = f"CCSR CATEGORY {idx} DESCRIPTION"
        for code, cat, desc in zip(codes, frame[cat_col], frame[desc_col]):
            if not code or not cat or cat.lower() in {"nan", "none"}:
                continue
            mapping[code].add(cat)
            if desc and desc.lower() not in {"nan", "none"}:
                descs[cat] = desc
    return dict(mapping), descs


def classify_stroke_driver(version: str, code: str, title: str) -> str:
    t = title.lower()
    if code.startswith("R297") or "nihss" in t:
        return "NIH Stroke Scale (R29.7xx) severity score codes without I63"
    if code.startswith("I69") or code.startswith("438") or "sequela" in t or "late effect" in t:
        return "Sequelae / late effects of cerebrovascular disease"
    if code.startswith("Z8673") or code.startswith("V1254") or "personal history" in t or "history of" in t:
        return "Personal history of TIA / cerebral infarction"
    if code.startswith("I978") or code.startswith("99702") or "intraoperative" in t or "postprocedural" in t or "iatrogenic" in t:
        return "Intraoperative / postprocedural cerebrovascular infarction"
    if code.startswith(("I65", "I66")) or (code.startswith(("433", "434")) and code.endswith("0")):
        return "Occlusion/stenosis without cerebral infarction"
    if code.startswith("I67") or code.startswith("437") or code.startswith("436") or code.startswith("I64") or "transient" in t or code.startswith(("G45", "435")):
        return "Other / ill-defined cerebrovascular disease or TIA"
    if code.startswith(("I60", "I61", "I62", "430", "431", "432")) or "hemorrhage" in t:
        return "Intracranial / nontraumatic hemorrhage"
    if code.startswith("O99") or code.startswith("674") or "puerperium" in t or "pregnancy" in t:
        return "Obstetric / puerperal cerebrovascular complication"
    return "Other cerebrovascular / neurological code"


def classify_afib_ccsr_driver(version: str, code: str, title: str) -> str:
    t = title.lower()
    if "supraventricular" in t or code.startswith(("I471", "4270")):
        return "Supraventricular tachycardia (SVT)"
    if "premature" in t or code.startswith(("I491", "I492", "I493", "I494", "4276")):
        return "Premature beats / ectopic depolarization (PAC/PVC)"
    if "ventricular" in t or code.startswith(("I472", "I490", "4271", "4274")):
        return "Ventricular tachycardia / fibrillation / flutter"
    if "sick sinus" in t or "sinoatrial" in t or "bradycardia" in t or code.startswith(("I495", "42781")):
        return "Sick sinus syndrome / sinoatrial node dysfunction"
    if "unspecified" in t or "other specified cardiac" in t or code.startswith(("I498", "I499", "42789", "4279")):
        return "Other / unspecified cardiac dysrhythmia"
    if "re-entry" in t or "pre-excitation" in t or code.startswith(("I456", "4267")):
        return "Pre-excitation / re-entry arrhythmia"
    return "Other cardiac dysrhythmia (CIR017)"


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    checks: list[dict] = []

    def assert_check(name: str, cond: bool, detail: str = "") -> None:
        checks.append({"check": name, "passed": bool(cond), "detail": detail})
        if not cond:
            raise AssertionError(f"CHECK FAILED: {name} ({detail})")

    print("Loading configuration and reference tables...", flush=True)
    with (PROJ / "phenotypes_ijmi.json").open(encoding="utf-8") as f:
        config = json.load(f)
    phenotypes = config["phenotypes"]
    pheno_by_id = {p["id"]: p for p in phenotypes}

    # Load frozen & FY2018 GEMs
    gem9_frozen_df = load_frozen_gem_csv(DATA_MAPS / "icd9toicd10cmgem.csv", "icd9cm", "icd10cm")
    gem10_frozen_df = load_frozen_gem_csv(DATA_MAPS / "icd10cmtoicd9gem.csv", "icd10cm", "icd9cm")
    gem9_2018_df = load_cms_gem_txt(MAPS_FY2018 / "2018_I9gem.txt")
    gem10_2018_df = load_cms_gem_txt(MAPS_FY2018 / "2018_I10gem.txt")

    gem9_frozen = gem_df_to_dict(gem9_frozen_df)
    gem10_frozen = gem_df_to_dict(gem10_frozen_df)
    gem9_2018 = gem_df_to_dict(gem9_2018_df)
    gem10_2018 = gem_df_to_dict(gem10_2018_df)

    phecode_map = load_phecode_full(DATA_MAPS / "phecodeX_unrolled_ICD_CM.csv")
    ccsr_map, ccsr_descs = load_ccsr_full(DATA_MAPS / "DXCCSR_v2025-1.csv")

    # Load MIMIC-IV dictionary
    d_icd = pd.read_csv(DATA_MIMIC / "d_icd_diagnoses.csv.gz", dtype=str)
    d_icd["code"] = d_icd["icd_code"].map(nodot)
    title_lookup: dict[tuple[str, str], str] = {
        (str(v), c): str(t) for v, c, t in zip(d_icd["icd_version"], d_icd["code"], d_icd["long_title"])
    }
    rawcode_lookup: dict[tuple[str, str], str] = {
        (str(v), c): str(r) for v, c, r in zip(d_icd["icd_version"], d_icd["code"], d_icd["icd_code"])
    }

    # Load MIMIC-IV raw tables & cached features/memberships
    print("Loading MIMIC-IV tables...", flush=True)
    mimic_patients = pd.read_csv(DATA_MIMIC / "patients.csv.gz", dtype={"subject_id": "int64", "anchor_year_group": str})
    mimic_admissions = pd.read_csv(DATA_MIMIC / "admissions.csv.gz", usecols=["subject_id", "hadm_id"], dtype={"subject_id": "int64", "hadm_id": "int64"})
    mimic_diag = pd.read_csv(
        DATA_MIMIC / "diagnoses_icd.csv.gz",
        usecols=["subject_id", "hadm_id", "seq_num", "icd_code", "icd_version"],
        dtype={"subject_id": "int64", "hadm_id": "int64", "seq_num": "Int64", "icd_code": str, "icd_version": str},
    )
    mimic_diag["code"] = mimic_diag["icd_code"].map(nodot)

    mimic_features = pd.read_parquet(CACHE / "admission_features.parquet")
    mimic_era = pd.read_parquet(CACHE / "admission_era.parquet")
    mimic_cohorts_df = pd.read_parquet(CACHE / "cohort_membership.parquet")

    frozen_cohorts: dict[str, dict[str, set[int]]] = defaultdict(dict)
    for (pid, path), grp in mimic_cohorts_df.groupby(["phenotype_id", "path"]):
        frozen_cohorts[str(pid)][str(path)] = set(grp["hadm_id"].astype(int))

    # Load eICU raw tables
    print("Loading eICU-CRD tables...", flush=True)
    eicu_hospital = pd.read_csv(DATA_EICU / "hospital.csv.gz", dtype=str)
    eicu_patient = pd.read_csv(DATA_EICU / "patient.csv.gz", dtype=str)
    for col in ("patientunitstayid", "patienthealthsystemstayid", "hospitalid"):
        eicu_patient[col] = pd.to_numeric(eicu_patient[col], errors="raise").astype("int64")

    def parse_age(val: object) -> float:
        s = str(val).strip()
        if s == "> 89":
            return 90.0
        try:
            return float(s)
        except (TypeError, ValueError):
            return float("nan")

    eicu_patient["age_num"] = eicu_patient["age"].map(parse_age)
    eicu_patient["adult_eligible"] = eicu_patient["age_num"].ge(18) & eicu_patient["age_num"].notna()
    eicu_patient["female"] = eicu_patient["gender"].astype(str).str.upper().eq("FEMALE").astype(float)
    eicu_patient["hospital_mortality"] = eicu_patient["hospitaldischargestatus"].astype(str).str.upper().eq("EXPIRED").astype(float)
    admit_off = pd.to_numeric(eicu_patient["hospitaladmitoffset"], errors="coerce")
    disch_off = pd.to_numeric(eicu_patient["hospitaldischargeoffset"], errors="coerce")
    eicu_patient["hospital_los_days"] = (disch_off - admit_off) / 1440.0
    eicu_patient.loc[eicu_patient["hospital_los_days"] < 0, "hospital_los_days"] = float("nan")

    eicu_diag_raw = pd.read_csv(
        DATA_EICU / "diagnosis.csv.gz",
        usecols=["diagnosisid", "patientunitstayid", "diagnosisstring", "icd9code"],
        dtype={"diagnosisid": "int64", "patientunitstayid": "int64", "diagnosisstring": str, "icd9code": str},
    )
    raw_code_str = eicu_diag_raw["icd9code"].fillna("").astype(str).str.strip()
    eicu_diag_raw["source_code"] = raw_code_str.str.split(",", n=1).str[0].map(nodot_eicu)
    eicu_diag_raw["valid_icd9"] = eicu_diag_raw["source_code"].map(lambda x: bool(ICD9_PATTERN.fullmatch(x)))
    eicu_link = eicu_patient[["patientunitstayid", "patienthealthsystemstayid", "hospitalid", "uniquepid", "adult_eligible"]]
    eicu_diag_merged = eicu_diag_raw.merge(eicu_link, on="patientunitstayid", how="left", validate="many_to_one")
    eicu_diag_valid_full = eicu_diag_merged[
        eicu_diag_merged["valid_icd9"] & eicu_diag_merged["adult_eligible"]
    ].copy()
    eicu_diag_dedup = eicu_diag_valid_full.drop_duplicates(["patienthealthsystemstayid", "patientunitstayid", "source_code"])

    eicu_frozen_df = pd.read_parquet(RESULTS_EICU / "eicu_cohort_membership.parquet")
    eicu_frozen_hosp: dict[str, dict[str, set[int]]] = defaultdict(dict)
    for (pid, path), grp in eicu_frozen_df[eicu_frozen_df["analysis_unit"] == "hospitalization"].groupby(["phenotype_id", "path"]):
        eicu_frozen_hosp[str(pid)][str(path)] = set(grp["entity_id"].astype(int))

    # =========================================================================
    # TASK 1: Baseline Cohort / RECORD Table Numbers
    # =========================================================================
    print("\n--- TASK 1: Baseline Cohort / RECORD Table Numbers ---", flush=True)
    assert_check("MIMIC total admissions == 546028", len(mimic_admissions) == 546028, str(len(mimic_admissions)))
    assert_check("MIMIC total diag rows == 6364488", len(mimic_diag) == 6364488, str(len(mimic_diag)))

    mimic_hadm_vers = mimic_diag.groupby("hadm_id")["icd_version"].nunique()
    mimic_hadm_minv = mimic_diag.groupby("hadm_id")["icd_version"].first()
    hadm_icd9_only = set(mimic_hadm_vers[(mimic_hadm_vers == 1) & (mimic_hadm_minv == "9")].index)
    hadm_icd10_only = set(mimic_hadm_vers[(mimic_hadm_vers == 1) & (mimic_hadm_minv == "10")].index)
    hadm_mixed = set(mimic_hadm_vers[mimic_hadm_vers > 1].index)
    all_mimic_hadms = set(mimic_admissions["hadm_id"])
    coded_mimic_hadms = set(mimic_diag["hadm_id"].unique())
    hadm_no_diag = all_mimic_hadms - coded_mimic_hadms

    assert_check(
        "MIMIC era partition sums to coded admissions",
        len(hadm_icd9_only) + len(hadm_icd10_only) + len(hadm_mixed) == len(coded_mimic_hadms),
        f"{len(hadm_icd9_only)}+{len(hadm_icd10_only)}+{len(hadm_mixed)} vs {len(coded_mimic_hadms)}",
    )
    assert_check(
        "MIMIC coded admissions == 545497",
        len(coded_mimic_hadms) == 545497,
        str(len(coded_mimic_hadms)),
    )

    rows_icd9_only = int(mimic_diag["hadm_id"].isin(hadm_icd9_only).sum())
    rows_icd10_only = int(mimic_diag["hadm_id"].isin(hadm_icd10_only).sum())
    rows_mixed = int(mimic_diag["hadm_id"].isin(hadm_mixed).sum())
    rows_v9 = int((mimic_diag["icd_version"] == "9").sum())
    rows_v10 = int((mimic_diag["icd_version"] == "10").sum())

    mimic_adm_per_pt_all = mimic_admissions.groupby("subject_id")["hadm_id"].nunique()
    mimic_adm_per_pt_coded = mimic_diag.groupby("subject_id")["hadm_id"].nunique()

    # eICU baseline numbers
    eicu_adults = eicu_patient[eicu_patient["adult_eligible"]].copy()
    eicu_hosp = eicu_adults.groupby("patienthealthsystemstayid", as_index=False).agg(
        uniquepid=("uniquepid", "first"),
        hospitalid=("hospitalid", "first"),
        age=("age_num", "median"),
        female=("female", "first"),
        hospital_mortality=("hospital_mortality", "max"),
        hospital_los_days=("hospital_los_days", "median"),
    )
    eicu_coded_hosp_ids = set(eicu_diag_dedup["patienthealthsystemstayid"].unique())
    eicu_hosp_coded = eicu_hosp[eicu_hosp["patienthealthsystemstayid"].isin(eicu_coded_hosp_ids)]

    assert_check("eICU adult encounters == 165795", len(eicu_hosp) == 165795, str(len(eicu_hosp)))
    assert_check("eICU coded encounters == 140536", len(eicu_hosp_coded) == 140536, str(len(eicu_hosp_coded)))

    eicu_enc_per_pt_all = eicu_hosp.groupby("uniquepid")["patienthealthsystemstayid"].nunique()
    eicu_enc_per_pt_coded = eicu_hosp_coded.groupby("uniquepid")["patienthealthsystemstayid"].nunique()

    eicu_site_sum = pd.read_csv(RESULTS_EICU / "eicu_site_summary.csv")
    elig_hosp_map = dict(zip(eicu_site_sum["phenotype_id"], eicu_site_sum["eligible_hospitals"].astype(int)))

    def dist_stats(s: pd.Series) -> dict:
        return {
            "n_units": int(len(s)),
            "mean": float(s.mean()),
            "sd": float(s.std(ddof=1)),
            "median": float(s.median()),
            "q1": float(s.quantile(0.25)),
            "q3": float(s.quantile(0.75)),
            "iqr": float(s.quantile(0.75) - s.quantile(0.25)),
            "min": float(s.min()),
            "max": float(s.max()),
        }

    task1_json = {
        "mimic_iv_v3_1": {
            "patients_table_unique_subject_id": int(mimic_patients["subject_id"].nunique()),
            "admissions_total": int(len(mimic_admissions)),
            "admissions_with_diagnoses": int(len(coded_mimic_hadms)),
            "admissions_without_diagnoses": int(len(hadm_no_diag)),
            "unique_subject_id_overall_admitted": int(mimic_admissions["subject_id"].nunique()),
            "unique_subject_id_with_diagnoses": int(mimic_diag["subject_id"].nunique()),
            "admissions_per_patient_overall": dist_stats(mimic_adm_per_pt_all),
            "admissions_per_patient_with_diagnoses": dist_stats(mimic_adm_per_pt_coded),
            "icd9_only_admissions": int(len(hadm_icd9_only)),
            "icd9_only_admissions_pct_of_all": float(100.0 * len(hadm_icd9_only) / len(mimic_admissions)),
            "icd9_only_admissions_pct_of_coded": float(100.0 * len(hadm_icd9_only) / len(coded_mimic_hadms)),
            "icd10_only_admissions": int(len(hadm_icd10_only)),
            "icd10_only_admissions_pct_of_all": float(100.0 * len(hadm_icd10_only) / len(mimic_admissions)),
            "icd10_only_admissions_pct_of_coded": float(100.0 * len(hadm_icd10_only) / len(coded_mimic_hadms)),
            "mixed_version_admissions": int(len(hadm_mixed)),
            "mixed_version_admissions_pct_of_all": float(100.0 * len(hadm_mixed) / len(mimic_admissions)),
            "mixed_version_admissions_pct_of_coded": float(100.0 * len(hadm_mixed) / len(coded_mimic_hadms)),
            "diagnosis_rows_total": int(len(mimic_diag)),
            "diagnosis_rows_in_icd9_only_admissions": rows_icd9_only,
            "diagnosis_rows_in_icd10_only_admissions": rows_icd10_only,
            "diagnosis_rows_in_mixed_admissions": rows_mixed,
            "diagnosis_rows_icd_version_9": rows_v9,
            "diagnosis_rows_icd_version_10": rows_v10,
            "baseline_demographics_all_admissions": {
                "age_mean": float(mimic_features["age"].mean()),
                "age_sd": float(mimic_features["age"].std(ddof=1)),
                "age_median": float(mimic_features["age"].median()),
                "age_q1": float(mimic_features["age"].quantile(0.25)),
                "age_q3": float(mimic_features["age"].quantile(0.75)),
                "female_pct": float(100.0 * mimic_features["female"].mean()),
                "hospital_mortality_pct": float(100.0 * mimic_features["hospital_mortality"].mean()),
                "hospital_los_days_mean": float(mimic_features["hospital_los_days"].mean()),
                "hospital_los_days_median": float(mimic_features["hospital_los_days"].median()),
                "hospital_los_days_q1": float(mimic_features["hospital_los_days"].quantile(0.25)),
                "hospital_los_days_q3": float(mimic_features["hospital_los_days"].quantile(0.75)),
                "diagnosis_count_median": float(mimic_features["diagnosis_count"].median()),
                "diagnosis_count_q1": float(mimic_features["diagnosis_count"].quantile(0.25)),
                "diagnosis_count_q3": float(mimic_features["diagnosis_count"].quantile(0.75)),
                "icu_admission_pct": float(100.0 * mimic_features["icu_admission"].mean()),
            },
        },
        "eicu_crd_v2_0": {
            "total_raw_unit_stays": int(eicu_patient["patientunitstayid"].nunique()),
            "total_raw_hospitalizations": int(eicu_patient["patienthealthsystemstayid"].nunique()),
            "total_adult_unit_stays": int(eicu_adults["patientunitstayid"].nunique()),
            "total_adult_encounters": int(len(eicu_hosp)),
            "coded_adult_encounters": int(len(eicu_hosp_coded)),
            "coded_adult_encounters_pct": float(100.0 * len(eicu_hosp_coded) / len(eicu_hosp)),
            "unique_uniquepid_adult_overall": int(eicu_hosp["uniquepid"].nunique()),
            "unique_uniquepid_adult_coded": int(eicu_hosp_coded["uniquepid"].nunique()),
            "uniquepid_missing_adult": int(eicu_hosp["uniquepid"].isna().sum()),
            "encounters_per_patient_adult_overall": dist_stats(eicu_enc_per_pt_all),
            "encounters_per_patient_adult_coded": dist_stats(eicu_enc_per_pt_coded),
            "unique_hospitals_table": int(eicu_hospital["hospitalid"].nunique()),
            "unique_hospitals_adult_overall": int(eicu_hosp["hospitalid"].nunique()),
            "unique_hospitals_adult_coded": int(eicu_hosp_coded["hospitalid"].nunique()),
            "eligible_hospitals_union_ge_50": {
                "i_stroke": elig_hosp_map["i_stroke"],
                "copd": elig_hosp_map["copd"],
                "ami": elig_hosp_map["ami"],
                "ckd": elig_hosp_map["ckd"],
                "hf": elig_hosp_map["hf"],
                "all_phenotypes": elig_hosp_map,
            },
            "diagnosis_rows_total_raw": int(len(eicu_diag_raw)),
            "diagnosis_rows_adult_dedup_unit_code": int(len(eicu_diag_dedup)),
            "diagnosis_rows_adult_dedup_hosp_code": int(eicu_diag_dedup.drop_duplicates(["patienthealthsystemstayid", "source_code"]).shape[0]),
            "baseline_demographics_adult_encounters": {
                "age_mean": float(eicu_hosp["age"].mean()),
                "age_sd": float(eicu_hosp["age"].std(ddof=1)),
                "age_median": float(eicu_hosp["age"].median()),
                "age_q1": float(eicu_hosp["age"].quantile(0.25)),
                "age_q3": float(eicu_hosp["age"].quantile(0.75)),
                "female_pct": float(100.0 * eicu_hosp["female"].mean()),
                "hospital_mortality_pct": float(100.0 * eicu_hosp["hospital_mortality"].mean()),
                "hospital_los_days_mean": float(eicu_hosp["hospital_los_days"].mean()),
                "hospital_los_days_median": float(eicu_hosp["hospital_los_days"].median()),
                "hospital_los_days_q1": float(eicu_hosp["hospital_los_days"].quantile(0.25)),
                "hospital_los_days_q3": float(eicu_hosp["hospital_los_days"].quantile(0.75)),
            },
        },
    }
    (OUT / "task1_baseline_cohort_record.json").write_text(json.dumps(task1_json, indent=2) + "\n", encoding="utf-8")
    print("Task 1 done.", flush=True)

    # =========================================================================
    # TASK 2: Infarction-Specific Stroke Residual Grouper Drivers + Patient-Clustered Endpoints
    # =========================================================================
    print("\n--- TASK 2: Infarction-Specific Stroke Grouper Drivers & Patient-Clustered Endpoints ---", flush=True)
    m_stroke_inf = (
        ((mimic_diag["icd_version"] == "9") & mimic_diag["code"].isin(INFARCTION_CODES))
        | ((mimic_diag["icd_version"] == "10") & mimic_diag["code"].str.startswith("I63"))
    )
    stroke_inf_native = set(mimic_diag.loc[m_stroke_inf, "hadm_id"].unique())
    stroke_gem_fwd = frozen_cohorts["i_stroke"]["gem_forward"]
    stroke_phe = frozen_cohorts["i_stroke"]["phecode"]
    stroke_ccsr = frozen_cohorts["i_stroke"]["ccsr"]

    assert_check("Infarction-specific stroke n == 9022", len(stroke_inf_native) == 9022, str(len(stroke_inf_native)))
    assert_check("Infarction-specific stroke == GEM-forward", stroke_inf_native == stroke_gem_fwd)
    assert_check("Stroke phecodeX-only == 4852", len(stroke_phe - stroke_inf_native) == 4852, str(len(stroke_phe - stroke_inf_native)))
    assert_check("Stroke native-only vs phecodeX == 0", len(stroke_inf_native - stroke_phe) == 0, str(len(stroke_inf_native - stroke_phe)))
    assert_check("Stroke CCSR-only == 945", len(stroke_ccsr - stroke_inf_native) == 945, str(len(stroke_ccsr - stroke_inf_native)))
    assert_check("Stroke native-only vs CCSR == 0", len(stroke_inf_native - stroke_ccsr) == 0, str(len(stroke_inf_native - stroke_ccsr)))

    # Aligned AFib (42731, 42732 + I48)
    m_afib_aligned = (
        ((mimic_diag["icd_version"] == "9") & mimic_diag["code"].str.startswith(("42731", "42732")))
        | ((mimic_diag["icd_version"] == "10") & mimic_diag["code"].str.startswith("I48"))
    )
    afib_aligned_native = set(mimic_diag.loc[m_afib_aligned, "hadm_id"].unique())
    afib_ccsr = frozen_cohorts["afib"]["ccsr"]
    afib_ccsr_only = afib_ccsr - afib_aligned_native
    afib_native_only_vs_ccsr = afib_aligned_native - afib_ccsr
    print(
        f"Aligned AFib native={len(afib_aligned_native):,}, CCSR={len(afib_ccsr):,}, "
        f"CCSR-only={len(afib_ccsr_only):,}, native-only={len(afib_native_only_vs_ccsr):,}, "
        f"J={jaccard_metrics(afib_aligned_native, afib_ccsr)['jaccard']:.4f}",
        flush=True,
    )

    # Build qualifying code sets for phecodeX stroke (CV_431.11), CCSR stroke (CIR020), CCSR AFib (CIR017)
    icd9_to_ccsr_frozen: dict[str, set[str]] = {}
    for s, targets in gem9_frozen.items():
        cats: set[str] = set()
        for t in targets:
            cats |= ccsr_map.get(t, set())
        if cats:
            icd9_to_ccsr_frozen[s] = cats

    phe_stroke_keys = {
        k for k, vals in phecode_map.items() if any(v == "CV_431.11" or v.startswith("CV_431.11") for v in vals)
    }
    ccsr_stroke_keys = (
        {("10", c) for c, cats in ccsr_map.items() if "CIR020" in cats}
        | {("9", c) for c, cats in icd9_to_ccsr_frozen.items() if "CIR020" in cats}
    )
    ccsr_afib_keys = (
        {("10", c) for c, cats in ccsr_map.items() if "CIR017" in cats}
        | {("9", c) for c, cats in icd9_to_ccsr_frozen.items() if "CIR017" in cats}
    )

    def extract_grouper_drivers(
        scenario: str,
        extra_hadms: set[int],
        qualifying_keys: set[tuple[str, str]],
        classifier,
        top_n: int = 25,
    ) -> tuple[list[dict], dict]:
        sub = mimic_diag[mimic_diag["hadm_id"].isin(extra_hadms)].copy()
        sub["vcode"] = list(zip(sub["icd_version"], sub["code"]))
        qual = sub[sub["vcode"].isin(qualifying_keys)][["hadm_id", "icd_version", "code", "vcode"]].drop_duplicates()
        covered_hadms = set(qual["hadm_id"].unique())
        assert_check(
            f"{scenario} qualifying codes explain 100% of extra admissions",
            covered_hadms == extra_hadms,
            f"covered={len(covered_hadms)} vs extra={len(extra_hadms)}",
        )
        # Exclusive count: admissions with only 1 qualifying vcode
        n_q_per_hadm = qual.groupby("hadm_id")["vcode"].nunique()
        excl_hadms = set(n_q_per_hadm[n_q_per_hadm == 1].index)
        qual_excl = qual[qual["hadm_id"].isin(excl_hadms)]
        excl_counts = qual_excl.groupby(["icd_version", "code"])["hadm_id"].nunique().to_dict()

        # Non-exclusive admission count per (icd_version, code)
        code_hadms: dict[tuple[str, str], set[int]] = {}
        for (v, c), grp in qual.groupby(["icd_version", "code"]):
            code_hadms[(str(v), str(c))] = set(grp["hadm_id"].unique())

        ordered = sorted(code_hadms.items(), key=lambda kv: (-len(kv[1]), kv[0]))
        rows = []
        cum_set: set[int] = set()
        class_hadms: dict[str, set[int]] = defaultdict(set)
        for rank, ((v, c), hset) in enumerate(ordered, start=1):
            cum_set |= hset
            title = title_lookup.get((v, c), "(title not in d_icd_diagnoses)")
            cclass = classifier(v, c, title)
            class_hadms[cclass] |= hset
            if rank <= top_n:
                gem_targets = ";".join(gem9_frozen.get(c, [])) if v == "9" else ""
                rows.append({
                    "scenario": scenario,
                    "rank": rank,
                    "extra_admissions_total": len(extra_hadms),
                    "icd_version": v,
                    "code": c,
                    "raw_icd_code": rawcode_lookup.get((v, c), c),
                    "long_title": title,
                    "gem_forward_targets_if_icd9": gem_targets,
                    "n_admissions": len(hset),
                    "pct_coverage": 100.0 * len(hset) / len(extra_hadms),
                    "exclusive_n_admissions": int(excl_counts.get((v, c), 0)),
                    "exclusive_pct": 100.0 * int(excl_counts.get((v, c), 0)) / len(extra_hadms),
                    "cumulative_n_admissions": len(cum_set),
                    "cumulative_pct": 100.0 * len(cum_set) / len(extra_hadms),
                    "clinical_class": cclass,
                })
        class_summary = {
            cls: {"n_admissions_nonexclusive": len(hset), "pct_of_extra": 100.0 * len(hset) / len(extra_hadms)}
            for cls, hset in sorted(class_hadms.items(), key=lambda kv: -len(kv[1]))
        }
        meta = {
            "scenario": scenario,
            "extra_admissions_total": len(extra_hadms),
            "n_distinct_qualifying_codes": len(ordered),
            "icd9_extra_admissions": len(extra_hadms & hadm_icd9_only),
            "icd10_extra_admissions": len(extra_hadms & hadm_icd10_only),
            "mixed_extra_admissions": len(extra_hadms & hadm_mixed),
            "class_summary": class_summary,
        }
        return rows, meta

    drv_rows = []
    drv_meta = {}
    for scen, extra_set, qkeys, clf in (
        ("stroke_infarction_phecodeX_only", stroke_phe - stroke_inf_native, phe_stroke_keys, classify_stroke_driver),
        ("stroke_infarction_ccsr_only", stroke_ccsr - stroke_inf_native, ccsr_stroke_keys, classify_stroke_driver),
        ("afib_aligned_ccsr_only", afib_ccsr_only, ccsr_afib_keys, classify_afib_ccsr_driver),
    ):
        r, m = extract_grouper_drivers(scen, extra_set, qkeys, clf, top_n=25)
        drv_rows.extend(r)
        drv_meta[scen] = m

    pd.DataFrame(drv_rows).to_csv(OUT / "task2_infarction_stroke_grouper_drivers.csv", index=False)
    (OUT / "task2_grouper_driver_class_summary.json").write_text(json.dumps(drv_meta, indent=2) + "\n", encoding="utf-8")

    # Patient-clustered (and iid) endpoints for infarction-specific stroke grouper contrasts
    # First verify reproduction of original stroke patient-clustered mortality (2.014 pp) and LOS (1.099 d)
    orig_check_mort = overlap_effect(
        mimic_features, "hadm_id", frozen_cohorts["i_stroke"]["native"], stroke_gem_fwd, "hospital_mortality", "subject_id"
    )
    orig_check_los = overlap_effect(
        mimic_features, "hadm_id", frozen_cohorts["i_stroke"]["native"], stroke_gem_fwd, "hospital_los_days", "subject_id"
    )
    assert_check(
        "Reproduce Table S6 original stroke mortality diff (2.014 pp)",
        abs(orig_check_mort["difference"] * 100 - 2.014) < 0.002,
        f"{orig_check_mort['difference']*100:.4f}",
    )
    assert_check(
        "Reproduce Table S6 original stroke LOS diff (1.099 d)",
        abs(orig_check_los["difference"] - 1.099) < 0.002,
        f"{orig_check_los['difference']:.4f}",
    )

    t2_ep_rows = []
    for alt_name, alt_set in (
        ("gem_forward", stroke_gem_fwd),
        ("phecode", stroke_phe),
        ("ccsr", stroke_ccsr),
    ):
        j_info = jaccard_metrics(stroke_inf_native, alt_set)
        for measure in MEASURES:
            is_prop = measure in {"hospital_mortality", "readmission_30d", "female", "icu_admission", "icu_mortality"}
            for cluster_label, cluster_col in (("patient_subject_id", "subject_id"), ("iid_admission", None)):
                res = overlap_effect(mimic_features, "hadm_id", stroke_inf_native, alt_set, measure, cluster_col)
                scale = 100.0 if is_prop else 1.0
                t2_ep_rows.append({
                    "phenotype_id": "i_stroke_infarction_specific",
                    "native_definition": "9_infarction_icd9_plus_I63",
                    "alternative": alt_name,
                    "n_native": j_info["n_native"],
                    "n_alternative": j_info["n_alternative"],
                    "only_alternative": j_info["only_alternative"],
                    "jaccard": j_info["jaccard"],
                    "measure": measure,
                    "unit": "percentage_points" if is_prop else ("days" if "days" in measure else "score_or_count"),
                    "variance_type": cluster_label,
                    **res,
                    "native_mean_scaled": res["native_mean"] * scale,
                    "alternative_mean_scaled": res["alternative_mean"] * scale,
                    "difference_scaled": res["difference"] * scale,
                    "se_scaled": res["se"] * scale,
                    "ci_low_scaled": res["ci_low"] * scale,
                    "ci_high_scaled": res["ci_high"] * scale,
                })
    pd.DataFrame(t2_ep_rows).to_csv(OUT / "task2_infarction_stroke_grouper_endpoints.csv", index=False)
    print("Task 2 done.", flush=True)

    # =========================================================================
    # TASK 3: CMS FY2018 GEM Sensitivity + Combination-Flag & CCSR Unmapped Audit
    # =========================================================================
    print("\n--- TASK 3: CMS FY2018 GEM Sensitivity & Combination/CCSR-Unmapped Audit ---", flush=True)
    # 3a. Compare frozen GEM vs CMS FY2018 GEM across all 19 phenotypes in MIMIC-IV & eICU
    # Pre-build ICD-9 -> CCSR under FY2018 GEM
    icd9_to_ccsr_2018: dict[str, set[str]] = {}
    for s, targets in gem9_2018.items():
        cats = set()
        for t in targets:
            cats |= ccsr_map.get(t, set())
        if cats:
            icd9_to_ccsr_2018[s] = cats

    mimic_v9_mask = mimic_diag["icd_version"] == "9"
    mimic_v10_mask = mimic_diag["icd_version"] == "10"

    # Build fast inverted index: unique code -> set of hadm_id / hospitalization_id
    code9_to_hadms: dict[str, set[int]] = {}
    for c, grp in mimic_diag.loc[mimic_v9_mask, ["code", "hadm_id"]].drop_duplicates().groupby("code", sort=False):
        code9_to_hadms[str(c)] = set(grp["hadm_id"].to_numpy(dtype=int))
    code10_to_hadms: dict[str, set[int]] = {}
    for c, grp in mimic_diag.loc[mimic_v10_mask, ["code", "hadm_id"]].drop_duplicates().groupby("code", sort=False):
        code10_to_hadms[str(c)] = set(grp["hadm_id"].to_numpy(dtype=int))
    eicu_code_to_hosps: dict[str, set[int]] = {}
    for c, grp in eicu_diag_dedup[["source_code", "patienthealthsystemstayid"]].drop_duplicates().groupby("source_code", sort=False):
        eicu_code_to_hosps[str(c)] = set(grp["patienthealthsystemstayid"].to_numpy(dtype=int))

    def union_codes(index: dict[str, set[int]], codes_iter) -> set[int]:
        out_set: set[int] = set()
        for c in codes_iter:
            s = index.get(c)
            if s:
                out_set |= s
        return out_set

    t3_mimic_rows = []
    t3_eicu_rows = []
    for p in phenotypes:
        pid = p["id"]
        p9 = tuple(nodot(x) for x in p["icd9_prefixes"])
        p10 = tuple(nodot(x) for x in p["icd10_prefixes"])
        ccsr_cats = set(p["ccsr_categories"])

        # MIMIC native via inverted index (instant!)
        nat9_codes = [c for c in code9_to_hadms if c.startswith(p9)]
        nat10_codes = [c for c in code10_to_hadms if c.startswith(p10)]
        mimic_nat9 = union_codes(code9_to_hadms, nat9_codes)
        mimic_nat10 = union_codes(code10_to_hadms, nat10_codes)
        mimic_native = mimic_nat9 | mimic_nat10
        assert_check(f"MIMIC native repro {pid}", mimic_native == frozen_cohorts[pid]["native"])

        # MIMIC GEM-forward frozen vs FY2018
        fwd_codes_f = {s for s, ts in gem9_frozen.items() if any(starts_any(t, p10) for t in ts)}
        fwd_codes_18 = {s for s, ts in gem9_2018.items() if any(starts_any(t, p10) for t in ts)}
        mimic_gf_f = mimic_nat10 | union_codes(code9_to_hadms, fwd_codes_f)
        mimic_gf_18 = mimic_nat10 | union_codes(code9_to_hadms, fwd_codes_18)
        assert_check(f"MIMIC gem_fwd repro {pid}", mimic_gf_f == frozen_cohorts[pid]["gem_forward"])

        # MIMIC GEM-BU frozen vs FY2018
        bwd_codes_f = {s for s, ts in gem10_frozen.items() if any(starts_any(t, p9) for t in ts)}
        bwd_codes_18 = {s for s, ts in gem10_2018.items() if any(starts_any(t, p9) for t in ts)}
        mimic_bu_f = mimic_native | mimic_gf_f | union_codes(code10_to_hadms, bwd_codes_f)
        mimic_bu_18 = mimic_native | mimic_gf_18 | union_codes(code10_to_hadms, bwd_codes_18)
        assert_check(f"MIMIC gem_fbm repro {pid}", mimic_bu_f == frozen_cohorts[pid]["gem_fbm"])

        # MIMIC CCSR frozen vs FY2018
        ccsr10_codes = {c for c, cats in ccsr_map.items() if cats & ccsr_cats}
        ccsr9_f = {c for c, cats in icd9_to_ccsr_frozen.items() if cats & ccsr_cats}
        ccsr9_18 = {c for c, cats in icd9_to_ccsr_2018.items() if cats & ccsr_cats}
        mimic_ccsr10 = union_codes(code10_to_hadms, ccsr10_codes)
        mimic_ccsr_f = mimic_ccsr10 | union_codes(code9_to_hadms, ccsr9_f)
        mimic_ccsr_18 = mimic_ccsr10 | union_codes(code9_to_hadms, ccsr9_18)
        assert_check(f"MIMIC ccsr repro {pid}", mimic_ccsr_f == frozen_cohorts[pid]["ccsr"])

        for scope_name, scope_filter in (("overall", None), ("ICD9_only", hadm_icd9_only)):
            nat_s = mimic_native if scope_filter is None else (mimic_native & scope_filter)
            for path_name, set_f, set_18 in (
                ("gem_forward", mimic_gf_f, mimic_gf_18),
                ("gem_fbm", mimic_bu_f, mimic_bu_18),
                ("ccsr", mimic_ccsr_f, mimic_ccsr_18),
            ):
                sf = set_f if scope_filter is None else (set_f & scope_filter)
                s18 = set_18 if scope_filter is None else (set_18 & scope_filter)
                mf = jaccard_metrics(nat_s, sf)
                m18 = jaccard_metrics(nat_s, s18)
                t3_mimic_rows.append({
                    "phenotype_id": pid,
                    "phenotype": p["name"],
                    "scope": scope_name,
                    "path": path_name,
                    "n_native": mf["n_native"],
                    "n_alt_frozen": mf["n_alternative"],
                    "n_alt_fy2018": m18["n_alternative"],
                    "delta_n_alt": m18["n_alternative"] - mf["n_alternative"],
                    "symmetric_diff_frozen_vs_fy2018": len(sf ^ s18),
                    "j_frozen": mf["jaccard"],
                    "j_fy2018": m18["jaccard"],
                    "delta_j": m18["jaccard"] - mf["jaccard"],
                    "abs_delta_j": abs(m18["jaccard"] - mf["jaccard"]),
                })

        # eICU native vs GEM-forward frozen vs FY2018
        e_nat = union_codes(eicu_code_to_hosps, [c for c in eicu_code_to_hosps if c.startswith(p9)])
        e_gf_f = union_codes(eicu_code_to_hosps, fwd_codes_f)
        e_gf_18 = union_codes(eicu_code_to_hosps, fwd_codes_18)
        assert_check(f"eICU native repro {pid}", e_nat == eicu_frozen_hosp[pid].get("native", set()))
        assert_check(f"eICU gem_fwd repro {pid}", e_gf_f == eicu_frozen_hosp[pid].get("gem_forward", set()))

        emf = jaccard_metrics(e_nat, e_gf_f)
        em18 = jaccard_metrics(e_nat, e_gf_18)
        t3_eicu_rows.append({
            "phenotype_id": pid,
            "phenotype": p["name"],
            "n_native": emf["n_native"],
            "n_gem_frozen": emf["n_alternative"],
            "n_gem_fy2018": em18["n_alternative"],
            "delta_n_gem": em18["n_alternative"] - emf["n_alternative"],
            "symmetric_diff_frozen_vs_fy2018": len(e_gf_f ^ e_gf_18),
            "j_frozen": emf["jaccard"],
            "j_fy2018": em18["jaccard"],
            "delta_j": em18["jaccard"] - emf["jaccard"],
            "abs_delta_j": abs(em18["jaccard"] - emf["jaccard"]),
        })

    # Also check infarction-specific stroke under FY2018 GEM in MIMIC and eICU
    fwd_i63_18 = {s for s, ts in gem9_2018.items() if any(t.startswith("I63") for t in ts)}
    mimic_gf_i63_18 = union_codes(code10_to_hadms, [c for c in code10_to_hadms if c.startswith("I63")]) | union_codes(code9_to_hadms, fwd_i63_18)
    eicu_inf_nat = union_codes(eicu_code_to_hosps, INFARCTION_CODES)
    eicu_gf_i63_18 = union_codes(eicu_code_to_hosps, fwd_i63_18)

    t3_mimic_df = pd.DataFrame(t3_mimic_rows)
    t3_eicu_df = pd.DataFrame(t3_eicu_rows)
    t3_mimic_df.to_csv(OUT / "task3_fy2018_gem_sensitivity_mimic.csv", index=False)
    t3_eicu_df.to_csv(OUT / "task3_fy2018_gem_sensitivity_eicu.csv", index=False)

    # 3b. GEM flag & combination audit + CCSR unmapped diagnosis-row rate
    def gem_flag_stats(df: pd.DataFrame, name: str) -> dict:
        n_total = len(df)
        retained = df[df["no_map"] != 1]
        n_ret = len(retained)
        return {
            "name": name,
            "total_rows": int(n_total),
            "unique_source_codes_total": int(df["source"].nunique()),
            "no_map_1_rows": int((df["no_map"] == 1).sum()),
            "no_map_1_pct": float(100.0 * (df["no_map"] == 1).mean()),
            "retained_no_map_0_rows": int(n_ret),
            "approximate_1_rows": int((df["approximate"] == 1).sum()),
            "approximate_1_pct_all": float(100.0 * (df["approximate"] == 1).mean()),
            "approximate_1_pct_retained": float(100.0 * (retained["approximate"] == 1).mean()),
            "combination_1_rows": int((df["combination"] == 1).sum()),
            "combination_1_pct_all": float(100.0 * (df["combination"] == 1).mean()),
            "combination_1_pct_retained": float(100.0 * (retained["combination"] == 1).mean()),
            "unique_source_codes_with_combination_1": int(df.loc[df["combination"] == 1, "source"].nunique()),
            "unique_source_codes_with_no_map_1": int(df.loc[df["no_map"] == 1, "source"].nunique()),
        }

    # Exact difference between frozen GEM and CMS FY2018 GEM
    pairs_frozen = set(zip(gem9_frozen_df["source"], gem9_frozen_df["target"], gem9_frozen_df["no_map"]))
    pairs_2018 = set(zip(gem9_2018_df["source"], gem9_2018_df["target"], gem9_2018_df["no_map"]))
    active_pairs_frozen = set(zip(gem9_frozen_df.loc[gem9_frozen_df["no_map"] != 1, "source"], gem9_frozen_df.loc[gem9_frozen_df["no_map"] != 1, "target"]))
    active_pairs_2018 = set(zip(gem9_2018_df.loc[gem9_2018_df["no_map"] != 1, "source"], gem9_2018_df.loc[gem9_2018_df["no_map"] != 1, "target"]))

    # MIMIC-IV ICD-9 rows hitting combination=1 and CCSR unmapped rate
    mimic_v9 = mimic_diag[mimic_v9_mask]
    mimic_v10 = mimic_diag[mimic_v10_mask]
    comb_src_frozen = set(gem9_frozen_df.loc[gem9_frozen_df["combination"] == 1, "source"])
    nomap_src_frozen = set(gem9_frozen_df.loc[gem9_frozen_df["no_map"] == 1, "source"])
    gem_mapped_src_frozen = set(gem9_frozen.keys())
    ccsr_mapped_src_frozen = set(icd9_to_ccsr_frozen.keys())

    v9_codes = mimic_v9["code"]
    v9_n = len(mimic_v9)
    v9_comb_rows = int(v9_codes.isin(comb_src_frozen).sum())
    v9_gem_unmapped_mask = ~v9_codes.isin(gem_mapped_src_frozen)
    v9_gem_nomap_flag_rows = int((v9_gem_unmapped_mask & v9_codes.isin(nomap_src_frozen)).sum())
    v9_gem_absent_rows = int((v9_gem_unmapped_mask & ~v9_codes.isin(nomap_src_frozen)).sum())
    v9_gem_mapped_but_ccsr_unmapped_mask = v9_codes.isin(gem_mapped_src_frozen) & ~v9_codes.isin(ccsr_mapped_src_frozen)
    v9_total_ccsr_unmapped_mask = ~v9_codes.isin(ccsr_mapped_src_frozen)

    # Same under FY2018 GEM
    v9_ccsr_unmapped_2018 = int((~v9_codes.isin(set(icd9_to_ccsr_2018.keys()))).sum())
    v9_gem_mapped_ccsr_unmapped_2018 = int((v9_codes.isin(set(gem9_2018.keys())) & ~v9_codes.isin(set(icd9_to_ccsr_2018.keys()))).sum())

    # ICD-10 rows unmapped in CCSR
    v10_ccsr_unmapped = int((~mimic_v10["code"].isin(set(ccsr_map.keys()))).sum())

    # Top unmapped ICD-9 codes reaching zero CCSR categories
    unm_df = mimic_v9[v9_total_ccsr_unmapped_mask]
    top_unm_rows = []
    for code, cnt in unm_df["code"].value_counts().head(25).items():
        in_gem = code in gem_mapped_src_frozen
        reason = "GEM_mapped_target_absent_in_CCSR_v2025_1" if in_gem else ("GEM_no_map_1" if code in nomap_src_frozen else "ICD9_absent_in_GEM")
        top_unm_rows.append({
            "icd9_code": code,
            "raw_icd_code": rawcode_lookup.get(("9", code), code),
            "long_title": title_lookup.get(("9", code), "(not in d_icd_diagnoses)"),
            "n_rows": int(cnt),
            "pct_of_all_icd9_rows": float(100.0 * cnt / v9_n),
            "pct_of_unmapped_icd9_rows": float(100.0 * cnt / int(v9_total_ccsr_unmapped_mask.sum())),
            "reason": reason,
            "frozen_gem_targets": ";".join(gem9_frozen.get(code, [])),
            "fy2018_gem_targets": ";".join(gem9_2018.get(code, [])),
            "mapped_in_fy2018_to_ccsr": code in icd9_to_ccsr_2018,
        })
    pd.DataFrame(top_unm_rows).to_csv(OUT / "task3_ccsr_unmapped_top_codes.csv", index=False)

    gf_m_ov = t3_mimic_df[(t3_mimic_df["scope"] == "overall") & (t3_mimic_df["path"] == "gem_forward")]
    gf_m_i9 = t3_mimic_df[(t3_mimic_df["scope"] == "ICD9_only") & (t3_mimic_df["path"] == "gem_forward")]
    task3_audit = {
        "frozen_gem_i9_to_i10": gem_flag_stats(gem9_frozen_df, "frozen_NBER_icd9toicd10cmgem.csv"),
        "frozen_gem_i10_to_i9": gem_flag_stats(gem10_frozen_df, "frozen_NBER_icd10cmtoicd9gem.csv"),
        "fy2018_gem_i9_to_i10": gem_flag_stats(gem9_2018_df, "official_CMS_2018_I9gem.txt"),
        "fy2018_gem_i10_to_i9": gem_flag_stats(gem10_2018_df, "official_CMS_2018_I10gem.txt"),
        "frozen_vs_fy2018_i9_table_diff": {
            "total_triples_frozen": len(pairs_frozen),
            "total_triples_fy2018": len(pairs_2018),
            "active_pairs_frozen": len(active_pairs_frozen),
            "active_pairs_fy2018": len(active_pairs_2018),
            "active_pairs_only_in_frozen": len(active_pairs_frozen - active_pairs_2018),
            "active_pairs_only_in_fy2018": len(active_pairs_2018 - active_pairs_frozen),
            "active_pairs_shared": len(active_pairs_frozen & active_pairs_2018),
        },
        "code_handling_of_gem_flags": (
            "common.py load_gem() excludes rows with no_map == '1', retains rows with approximate == '1', "
            "and retains combination == '1' rows as flat individual source->target edges without requiring "
            "multi-code scenario/choice_list conjunction."
        ),
        "fy2018_sensitivity_summary": {
            "mimic_overall_gem_forward_max_abs_delta_j": float(gf_m_ov["abs_delta_j"].max()),
            "mimic_icd9_gem_forward_max_abs_delta_j": float(gf_m_i9["abs_delta_j"].max()),
            "eicu_gem_forward_max_abs_delta_j": float(t3_eicu_df["abs_delta_j"].max()),
            "mimic_overall_phenotypes_with_nonzero_delta_j": gf_m_ov.loc[gf_m_ov["abs_delta_j"] > 0, ["phenotype_id", "j_frozen", "j_fy2018", "delta_j", "delta_n_alt"]].to_dict(orient="records"),
            "eicu_phenotypes_with_nonzero_delta_j": t3_eicu_df.loc[t3_eicu_df["abs_delta_j"] > 0, ["phenotype_id", "j_frozen", "j_fy2018", "delta_j", "delta_n_gem"]].to_dict(orient="records"),
            "mimic_infarction_stroke_j_fy2018": jaccard_metrics(stroke_inf_native, mimic_gf_i63_18)["jaccard"],
            "eicu_infarction_stroke_j_fy2018": jaccard_metrics(eicu_inf_nat, eicu_gf_i63_18)["jaccard"],
            "mimic_overall_gem_fbm_max_abs_delta_j": float(t3_mimic_df[(t3_mimic_df["scope"] == "overall") & (t3_mimic_df["path"] == "gem_fbm")]["abs_delta_j"].max()),
            "mimic_overall_ccsr_max_abs_delta_j": float(t3_mimic_df[(t3_mimic_df["scope"] == "overall") & (t3_mimic_df["path"] == "ccsr")]["abs_delta_j"].max()),
        },
        "mimic_icd9_combination_and_ccsr_unmapped_audit": {
            "total_mimic_icd9_rows": int(v9_n),
            "icd9_rows_with_combination_1_in_frozen_gem": v9_comb_rows,
            "icd9_rows_with_combination_1_pct": float(100.0 * v9_comb_rows / v9_n),
            "icd9_rows_unmapped_at_gem_step_total": int(v9_gem_unmapped_mask.sum()),
            "icd9_rows_unmapped_at_gem_no_map_1": v9_gem_nomap_flag_rows,
            "icd9_rows_unmapped_at_gem_absent_code": v9_gem_absent_rows,
            "icd9_rows_mapped_by_gem_but_unmapped_in_ccsr_v2025_1": int(v9_gem_mapped_but_ccsr_unmapped_mask.sum()),
            "icd9_rows_total_unmapped_to_ccsr_frozen_gem": int(v9_total_ccsr_unmapped_mask.sum()),
            "icd9_rows_total_unmapped_to_ccsr_frozen_gem_pct": float(100.0 * v9_total_ccsr_unmapped_mask.mean()),
            "icd9_rows_mapped_by_gem_but_unmapped_in_ccsr_pct": float(100.0 * v9_gem_mapped_but_ccsr_unmapped_mask.mean()),
            "icd9_rows_total_unmapped_to_ccsr_fy2018_gem": v9_ccsr_unmapped_2018,
            "icd9_rows_total_unmapped_to_ccsr_fy2018_gem_pct": float(100.0 * v9_ccsr_unmapped_2018 / v9_n),
            "icd9_rows_mapped_by_fy2018_gem_but_unmapped_in_ccsr": v9_gem_mapped_ccsr_unmapped_2018,
            "total_mimic_icd10_rows": int(len(mimic_v10)),
            "icd10_rows_unmapped_in_ccsr_v2025_1": v10_ccsr_unmapped,
            "icd10_rows_unmapped_in_ccsr_v2025_1_pct": float(100.0 * v10_ccsr_unmapped / len(mimic_v10)),
        },
    }
    (OUT / "task3_gem_flags_and_ccsr_unmapped_audit.json").write_text(json.dumps(task3_audit, indent=2) + "\n", encoding="utf-8")
    print("Task 3 done.", flush=True)

    # =========================================================================
    # TASK 4: MDD Boundary (+311) & Downstream Contrasts + eICU 436 diagnosisstring Audit
    # =========================================================================
    print("\n--- TASK 4: MDD (+311) & Downstream Contrasts + eICU 436 diagnosisstring Audit ---", flush=True)
    mdd_native = frozen_cohorts["mdd"]["native"]
    mdd_ep_rows = []
    for alt_name in ("gem_forward", "gem_fbm", "phecode", "ccsr"):
        alt_set = frozen_cohorts["mdd"][alt_name]
        j_info = jaccard_metrics(mdd_native, alt_set)
        for measure in MEASURES:
            is_prop = measure in {"hospital_mortality", "readmission_30d", "female", "icu_admission", "icu_mortality"}
            scale = 100.0 if is_prop else 1.0
            for cluster_label, cluster_col in (("patient_subject_id", "subject_id"), ("iid_admission", None)):
                res = overlap_effect(mimic_features, "hadm_id", mdd_native, alt_set, measure, cluster_col)
                mdd_ep_rows.append({
                    "phenotype_id": "mdd",
                    "native_definition": "original_2962_2963_plus_F32_F33",
                    "alternative": alt_name,
                    "n_native": j_info["n_native"],
                    "n_alternative": j_info["n_alternative"],
                    "jaccard": j_info["jaccard"],
                    "measure": measure,
                    "unit": "percentage_points" if is_prop else ("days" if "days" in measure else "score_or_count"),
                    "variance_type": cluster_label,
                    **res,
                    "native_mean_scaled": res["native_mean"] * scale,
                    "alternative_mean_scaled": res["alternative_mean"] * scale,
                    "difference_scaled": res["difference"] * scale,
                    "se_scaled": res["se"] * scale,
                    "ci_low_scaled": res["ci_low"] * scale,
                    "ci_high_scaled": res["ci_high"] * scale,
                })
    pd.DataFrame(mdd_ep_rows).to_csv(OUT / "task4_mdd_downstream_clustered.csv", index=False)

    # MDD +311 sensitivity in MIMIC-IV (overall & ICD9-only) and eICU
    mdd_p311_native_mimic = (
        union_codes(code9_to_hadms, [c for c in code9_to_hadms if c.startswith(("2962", "2963", "311"))])
        | union_codes(code10_to_hadms, [c for c in code10_to_hadms if c.startswith(("F32", "F33"))])
    )
    mdd_p311_rows = []
    for scope_name, scope_filter in (("overall", None), ("ICD9_only", hadm_icd9_only)):
        nat_orig_s = mdd_native if scope_filter is None else (mdd_native & scope_filter)
        nat_p311_s = mdd_p311_native_mimic if scope_filter is None else (mdd_p311_native_mimic & scope_filter)
        for def_name, nat_s in (("original_2962_2963", nat_orig_s), ("expanded_2962_2963_plus_311", nat_p311_s)):
            for alt_name in ("gem_forward", "phecode", "ccsr"):
                alt_s = frozen_cohorts["mdd"][alt_name]
                if scope_filter is not None:
                    alt_s = alt_s & scope_filter
                m = jaccard_metrics(nat_s, alt_s)
                mdd_p311_rows.append({
                    "dataset": "MIMIC-IV",
                    "scope": scope_name,
                    "native_definition": def_name,
                    "alternative": alt_name,
                    **m,
                })

    # eICU MDD +311 check
    eicu_mdd_orig = eicu_frozen_hosp["mdd"].get("native", set())
    eicu_mdd_p311 = union_codes(eicu_code_to_hosps, [c for c in eicu_code_to_hosps if c.startswith(("2962", "2963", "311"))])
    eicu_mdd_gf = eicu_frozen_hosp["mdd"].get("gem_forward", set())
    eicu_mdd_phe = eicu_frozen_hosp["mdd"].get("phecode", set())
    for def_name, nat_s in (("original_2962_2963", eicu_mdd_orig), ("expanded_2962_2963_plus_311", eicu_mdd_p311)):
        for alt_name, alt_s in (("gem_forward", eicu_mdd_gf), ("phecode", eicu_mdd_phe)):
            m = jaccard_metrics(nat_s, alt_s)
            mdd_p311_rows.append({
                "dataset": "eICU-CRD",
                "scope": "hospitalization",
                "native_definition": def_name,
                "alternative": alt_name,
                **m,
            })
    pd.DataFrame(mdd_p311_rows).to_csv(OUT / "task4_mdd_plus_311_boundary.csv", index=False)

    # eICU 436 diagnosisstring audit
    eicu_stroke_nat = eicu_frozen_hosp["i_stroke"]["native"]
    eicu_stroke_gf = eicu_frozen_hosp["i_stroke"]["gem_forward"]
    eicu_stroke_nat_only = eicu_stroke_nat - eicu_stroke_gf
    assert_check("eICU stroke native-only == 3396", len(eicu_stroke_nat_only) == 3396, str(len(eicu_stroke_nat_only)))

    # Filter eicu_diag_valid_full to native-only encounters with source_code == '436'
    eicu_436_rows = eicu_diag_valid_full[
        eicu_diag_valid_full["patienthealthsystemstayid"].isin(eicu_stroke_nat_only)
        & (eicu_diag_valid_full["source_code"] == "436")
    ].copy()
    eicu_436_encounters = set(eicu_436_rows["patienthealthsystemstayid"].unique())
    assert_check("eICU native-only stroke carrying 436 == 3389", len(eicu_436_encounters) == 3389, str(len(eicu_436_encounters)))

    # Non-436 native-only encounters (should be 7)
    eicu_non436_enc = eicu_stroke_nat_only - eicu_436_encounters
    eicu_non436_rows = eicu_diag_valid_full[
        eicu_diag_valid_full["patienthealthsystemstayid"].isin(eicu_non436_enc)
        & eicu_diag_valid_full["source_code"].str.startswith(("433", "434", "436"))
    ]

    # Tabulate diagnosisstring among the 3,389 encounters carrying 436
    eicu_436_rows["diagnosisstring_clean"] = eicu_436_rows["diagnosisstring"].fillna("(missing)").astype(str).str.strip()
    ds_rows = []
    enc_by_ds = eicu_436_rows.groupby("diagnosisstring_clean")["patienthealthsystemstayid"].nunique()
    cnt_by_ds = eicu_436_rows.groupby("diagnosisstring_clean")["diagnosisid"].count()
    # Check exclusive encounter count
    n_ds_per_enc = eicu_436_rows.groupby("patienthealthsystemstayid")["diagnosisstring_clean"].nunique()
    excl_enc_ids = set(n_ds_per_enc[n_ds_per_enc == 1].index)
    excl_by_ds = eicu_436_rows[eicu_436_rows["patienthealthsystemstayid"].isin(excl_enc_ids)].groupby("diagnosisstring_clean")["patienthealthsystemstayid"].nunique().to_dict()

    for rank, (ds, n_enc) in enumerate(enc_by_ds.sort_values(ascending=False).items(), start=1):
        ds_rows.append({
            "rank": rank,
            "diagnosisstring": ds,
            "n_encounters": int(n_enc),
            "pct_of_3389_encounters": float(100.0 * n_enc / len(eicu_436_encounters)),
            "exclusive_encounters": int(excl_by_ds.get(ds, 0)),
            "n_diagnosis_rows": int(cnt_by_ds[ds]),
        })
    pd.DataFrame(ds_rows).to_csv(OUT / "task4_eicu_436_diagnosisstring_audit.csv", index=False)

    non436_breakdown = (
        eicu_non436_rows.groupby(["source_code", "diagnosisstring"])["patienthealthsystemstayid"]
        .nunique()
        .reset_index(name="n_encounters")
        .sort_values("n_encounters", ascending=False)
        .to_dict(orient="records")
    )
    eicu_436_summary = {
        "eicu_stroke_native_total": len(eicu_stroke_nat),
        "eicu_stroke_gem_forward_total": len(eicu_stroke_gf),
        "eicu_stroke_native_only_total": len(eicu_stroke_nat_only),
        "eicu_stroke_native_only_with_436": len(eicu_436_encounters),
        "eicu_stroke_native_only_with_436_pct": float(100.0 * len(eicu_436_encounters) / len(eicu_stroke_nat_only)),
        "eicu_stroke_native_only_without_436": len(eicu_non436_enc),
        "n_distinct_diagnosisstrings_for_436": len(ds_rows),
        "top_diagnosisstrings_for_436": ds_rows[:10],
        "non436_native_only_breakdown": non436_breakdown,
    }
    (OUT / "task4_eicu_436_summary.json").write_text(json.dumps(eicu_436_summary, indent=2) + "\n", encoding="utf-8")
    print("Task 4 done.", flush=True)

    # =========================================================================
    # TASK 5: Leave-One-Phenotype-Out Rank Correlation (n=17, dropping Stroke) + Consistent Permutation P
    # =========================================================================
    print("\n--- TASK 5: Leave-One-Phenotype-Out Rank Correlation (100,000 permutations) ---", flush=True)
    conc = pd.read_csv(RESULTS_EICU / "cross_dataset_concordance.csv")
    eval18 = conc[conc["eicu_native_n"] > 0].reset_index(drop=True)
    assert_check("Evaluable eICU phenotypes == 18", len(eval18) == 18, str(len(eval18)))

    # Verify exact reproduction of full n=18 Spearman rho (0.5077130065212576)
    rho_18_ov, p_18_ov = spearman_perm(
        eval18["mimic_overall_instability"].to_numpy(),
        eval18["eicu_instability"].to_numpy(),
        n_perm=100_000,
        seed=20261003,
    )
    rho_18_i9, p_18_i9 = spearman_perm(
        eval18["mimic_icd9_instability"].to_numpy(),
        eval18["eicu_instability"].to_numpy(),
        n_perm=100_000,
        seed=20261003,
    )
    assert_check(
        "Reproduce n=18 Spearman rho == 0.5077130065212576",
        abs(rho_18_ov - 0.5077130065212576) < 1e-12 and abs(rho_18_i9 - 0.5077130065212576) < 1e-12,
        f"ov={rho_18_ov}, i9={rho_18_i9}",
    )

    loo_rows = [{
        "dropped_phenotype_id": "NONE_FULL_18",
        "dropped_phenotype": "None (all 18 native-positive eICU phenotypes)",
        "n_phenotypes": 18,
        "spearman_rho_mimic_overall": rho_18_ov,
        "permutation_p_mimic_overall": p_18_ov,
        "spearman_rho_mimic_icd9": rho_18_i9,
        "permutation_p_mimic_icd9": p_18_i9,
        "permutation_replicates": 100_000,
        "seed": 20261003,
    }]
    for idx, row in eval18.iterrows():
        sub = eval18.drop(index=idx)
        seed = 20261210 + int(idx)
        r_ov, p_ov = spearman_perm(
            sub["mimic_overall_instability"].to_numpy(),
            sub["eicu_instability"].to_numpy(),
            n_perm=100_000,
            seed=seed,
        )
        r_i9, p_i9 = spearman_perm(
            sub["mimic_icd9_instability"].to_numpy(),
            sub["eicu_instability"].to_numpy(),
            n_perm=100_000,
            seed=seed,
        )
        loo_rows.append({
            "dropped_phenotype_id": row["phenotype_id"],
            "dropped_phenotype": row["phenotype"],
            "n_phenotypes": 17,
            "spearman_rho_mimic_overall": r_ov,
            "permutation_p_mimic_overall": p_ov,
            "spearman_rho_mimic_icd9": r_i9,
            "permutation_p_mimic_icd9": p_i9,
            "permutation_replicates": 100_000,
            "seed": seed,
        })
    loo_df = pd.DataFrame(loo_rows)
    loo_df.to_csv(OUT / "task5_loo_rank_correlation.csv", index=False)
    print("Task 5 done.", flush=True)

    # =========================================================================
    # TASK 6: Non-Circular Temporal Discontinuity Check (anchor_year_group)
    # =========================================================================
    print("\n--- TASK 6: Non-Circular Temporal Discontinuity Check (anchor_year_group) ---", flush=True)
    adm_ayg = mimic_admissions.merge(
        mimic_patients[["subject_id", "anchor_year_group"]],
        on="subject_id",
        how="left",
        validate="many_to_one",
    )
    assert_check("No missing anchor_year_group", adm_ayg["anchor_year_group"].isna().sum() == 0)

    adm_ayg["is_coded"] = adm_ayg["hadm_id"].isin(coded_mimic_hadms)
    adm_ayg["is_icd9_only"] = adm_ayg["hadm_id"].isin(hadm_icd9_only)
    adm_ayg["is_icd10_only"] = adm_ayg["hadm_id"].isin(hadm_icd10_only)
    adm_ayg["is_mixed"] = adm_ayg["hadm_id"].isin(hadm_mixed)

    adm_ayg["stroke_broad_native"] = adm_ayg["hadm_id"].isin(frozen_cohorts["i_stroke"]["native"])
    adm_ayg["stroke_infarction_native"] = adm_ayg["hadm_id"].isin(stroke_inf_native)
    adm_ayg["stroke_gem_forward"] = adm_ayg["hadm_id"].isin(stroke_gem_fwd)
    adm_ayg["stroke_phecodeX"] = adm_ayg["hadm_id"].isin(stroke_phe)
    adm_ayg["stroke_ccsr"] = adm_ayg["hadm_id"].isin(stroke_ccsr)

    ayg_order = sorted(adm_ayg["anchor_year_group"].unique())
    t6_rows = []
    for grp_name in ayg_order:
        sub = adm_ayg[adm_ayg["anchor_year_group"] == grp_name]
        n_all = len(sub)
        n_cod = int(sub["is_coded"].sum())
        n_i9 = int(sub["is_icd9_only"].sum())
        n_i10 = int(sub["is_icd10_only"].sum())
        n_mix = int(sub["is_mixed"].sum())
        row = {
            "anchor_year_group": grp_name,
            "n_admissions_all": n_all,
            "n_admissions_coded": n_cod,
            "n_icd9_only": n_i9,
            "n_icd10_only": n_i10,
            "n_mixed": n_mix,
            "icd9_share_pct_all": 100.0 * n_i9 / n_all,
            "icd10_share_pct_all": 100.0 * n_i10 / n_all,
            "mixed_share_pct_all": 100.0 * n_mix / n_all,
            "icd10_share_pct_coded": 100.0 * n_i10 / n_cod,
        }
        for col in (
            "stroke_broad_native",
            "stroke_infarction_native",
            "stroke_gem_forward",
            "stroke_phecodeX",
            "stroke_ccsr",
        ):
            cnt = int(sub[col].sum())
            row[f"n_{col}"] = cnt
            row[f"prev_pct_all_{col}"] = 100.0 * cnt / n_all
            row[f"prev_pct_coded_{col}"] = 100.0 * cnt / n_cod
        t6_rows.append(row)

    t6_df = pd.DataFrame(t6_rows)
    t6_df.to_csv(OUT / "task6_temporal_discontinuity_anchor_year_group.csv", index=False)

    # Summary contrasts across transition (2008-2010 vs 2020-2022, and 2011-2013 vs 2017-2019)
    t6_idx = t6_df.set_index("anchor_year_group")
    t6_summary = {"groups": ayg_order, "definitions": {}}
    for col in (
        "stroke_broad_native",
        "stroke_infarction_native",
        "stroke_gem_forward",
        "stroke_phecodeX",
        "stroke_ccsr",
    ):
        pcol = f"prev_pct_all_{col}"
        vals = t6_idx[pcol]
        g_first, g_last = ayg_order[0], ayg_order[-1]
        entry = {
            "prevalence_by_group_pct_all": {g: float(vals[g]) for g in ayg_order},
            "min_pct": float(vals.min()),
            "max_pct": float(vals.max()),
            "range_pp": float(vals.max() - vals.min()),
            "delta_last_minus_first_pp": float(vals[g_last] - vals[g_first]),
            "rel_change_last_vs_first_pct": float(100.0 * (vals[g_last] - vals[g_first]) / vals[g_first]),
        }
        if "2011 - 2013" in vals.index and "2017 - 2019" in vals.index:
            entry["delta_2017_2019_minus_2011_2013_pp"] = float(vals["2017 - 2019"] - vals["2011 - 2013"])
            entry["rel_change_2017_2019_vs_2011_2013_pct"] = float(
                100.0 * (vals["2017 - 2019"] - vals["2011 - 2013"]) / vals["2011 - 2013"]
            )
        t6_summary["definitions"][col] = entry
    (OUT / "task6_temporal_discontinuity_summary.json").write_text(json.dumps(t6_summary, indent=2) + "\n", encoding="utf-8")
    print("Task 6 done.", flush=True)

    # Save provenance manifest
    manifest = {
        "analysis": "tier1_ijmi_revision_20261202",
        "runtime_seconds": round(time.time() - t0, 2),
        "patient_identifiers_in_outputs": False,
        "frozen_results_overwritten": False,
        "software": {
            "python": platform.python_version(),
            "pandas": pd.__version__,
            "numpy": np.__version__,
        },
        "script_sha256": sha256_file(Path(__file__)),
        "inputs_sha256": {
            "phenotypes_ijmi.json": sha256_file(PROJ / "phenotypes_ijmi.json"),
            "frozen_icd9toicd10cmgem.csv": sha256_file(DATA_MAPS / "icd9toicd10cmgem.csv"),
            "frozen_icd10cmtoicd9gem.csv": sha256_file(DATA_MAPS / "icd10cmtoicd9gem.csv"),
            "cms_fy2018_2018_I9gem.txt": sha256_file(MAPS_FY2018 / "2018_I9gem.txt"),
            "cms_fy2018_2018_I10gem.txt": sha256_file(MAPS_FY2018 / "2018_I10gem.txt"),
            "phecodeX_unrolled_ICD_CM.csv": sha256_file(DATA_MAPS / "phecodeX_unrolled_ICD_CM.csv"),
            "DXCCSR_v2025-1.csv": sha256_file(DATA_MAPS / "DXCCSR_v2025-1.csv"),
        },
        "checks_passed": len(checks),
        "checks": checks,
    }
    (OUT / "tier1_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"\nALL 6 TASKS COMPLETED SUCCESSFULLY in {manifest['runtime_seconds']}s ({len(checks)} assertions passed).", flush=True)


if __name__ == "__main__":
    main()
