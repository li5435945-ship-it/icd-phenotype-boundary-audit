#!/usr/bin/env python3
"""Post hoc stroke boundary sensitivity; never overwrite frozen analyses.

Uses existing diagnosis rows and frozen alternative memberships. Only the aligned
I63/I64 scenario changes the GEM target. Reports descriptive cohort comparisons,
not diagnostic accuracy, and discloses changes in site eligibility.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd

INFARCTION_CODES = (
    "43301", "43311", "43321", "43331", "43381", "43391",
    "43401", "43411", "43491",
)
DEFINITIONS = {
    "legacy_broad": {"rule9": "broad", "prefix10": ("I63",)},
    "exclude_43310": {"rule9": "exclude_43310", "prefix10": ("I63",)},
    "infarction_specific": {"rule9": "specific", "prefix10": ("I63",)},
    "infarction_plus_436_fixed_target": {
        "rule9": "specific_plus_436", "prefix10": ("I63",),
    },
    "infarction_or_unspecified_aligned": {
        "rule9": "specific_plus_436", "prefix10": ("I63", "I64"),
    },
}
REFERENCES = {
    "official_code_descriptions": "https://www.cms.gov/quarterlyproviderupdates/downloads/CMS1500F.pdf",
    "clinical_algorithm_context": "https://doi.org/10.1136/bmjopen-2016-013785",
}


def normalized(values: pd.Series) -> pd.Series:
    return values.fillna("").astype(str).str.strip().str.upper().str.replace(".", "", regex=False)


def native9_mask(codes: pd.Series, rule: str) -> pd.Series:
    if rule in {"broad", "exclude_43310"}:
        mask = codes.str.startswith(("433", "434", "436"))
        return mask & codes.ne("43310") if rule == "exclude_43310" else mask
    mask = codes.isin(INFARCTION_CODES)
    if rule == "specific_plus_436":
        mask = mask | codes.eq("436")
    elif rule != "specific":
        raise ValueError(rule)
    return mask


def gem_sources(path: Path, target_prefixes: tuple[str, ...]) -> set[str]:
    gem = pd.read_csv(path, dtype=str)
    source, target = normalized(gem.icd9cm), normalized(gem.icd10cm)
    mask = gem.no_map.fillna("0").ne("1") & target.str.startswith(target_prefixes)
    return set(source[mask])


def ids(frame: pd.DataFrame, mask: pd.Series, column: str) -> set[int]:
    return set(frame.loc[mask, column].astype(int).unique())


def metrics(left: set[int], right: set[int]) -> dict:
    intersection, union = left & right, left | right
    return {
        "n_native": len(left), "n_alternative": len(right),
        "intersection": len(intersection), "union": len(union),
        "only_native": len(left - right), "only_alternative": len(right - left),
        "jaccard": len(intersection) / len(union) if union else np.nan,
    }


def overlap_effect(frame: pd.DataFrame, id_column: str, left: set[int],
                   right: set[int], variable: str, cluster: str | None) -> dict:
    values = pd.to_numeric(frame[variable], errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(values)
    a = frame[id_column].isin(left).to_numpy() & valid
    b = frame[id_column].isin(right).to_numpy() & valid
    if not a.sum() or not b.sum():
        return {"n_native_observed": int(a.sum()), "n_alternative_observed": int(b.sum()),
                "native_mean": np.nan, "alternative_mean": np.nan, "difference": np.nan,
                "se": np.nan, "ci_low": np.nan, "ci_high": np.nan, "n_clusters": 0}
    mu_a, mu_b = float(values[a].mean()), float(values[b].mean())
    n = len(frame)
    x = np.where(valid, values, 0.0)
    phi = b * (x - mu_b) / b.mean() - a * (x - mu_a) / a.mean()
    if cluster is None:
        se = float(np.std(phi, ddof=1) / np.sqrt(n))
        g = n
    else:
        if frame[cluster].isna().any():
            raise ValueError(f"Missing {cluster}; clustering cannot silently exclude rows")
        sums = pd.Series(phi).groupby(frame[cluster].reset_index(drop=True), sort=False).sum()
        g = len(sums)
        se = float(np.sqrt(g / (g - 1) * np.square(sums.to_numpy()).sum()) / n) if g > 1 else np.nan
    difference = mu_b - mu_a
    return {"n_native_observed": int(a.sum()), "n_alternative_observed": int(b.sum()),
            "native_mean": mu_a, "alternative_mean": mu_b, "difference": difference,
            "se": se, "ci_low": difference - 1.96 * se,
            "ci_high": difference + 1.96 * se, "n_clusters": g}


def hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def self_test() -> None:
    codes = pd.Series([*INFARCTION_CODES, "43310", "43330", "43490", "433110", "433", "436", "I63"])
    assert int(native9_mask(codes, "specific").sum()) == 9
    assert int(native9_mask(codes, "specific_plus_436").sum()) == 10
    assert not native9_mask(pd.Series(["43310", "43330", "43490"]), "specific").any()
    assert metrics({1, 2}, {2, 3})["jaccard"] == 1 / 3
    assert np.isnan(metrics(set(), set())["jaccard"])
    test = pd.DataFrame({"id": [1, 2, 3, 4], "patient": [1, 1, 2, 2], "y": [0., 1., 0., 1.]})
    for cluster in (None, "patient"):
        same = overlap_effect(test, "id", {1, 2, 3, 4}, {1, 2, 3, 4}, "y", cluster)
        assert same["difference"] == 0 and same["se"] == 0
    distinct = overlap_effect(test, "id", {1, 3}, {2, 4}, "y", "patient")
    assert distinct["difference"] == 1 and distinct["se"] == 0
    print("Self-tests passed: exact clinical codes, exclusion, empty unions, overlap and clusters", flush=True)


def analyze(project: Path, mimic: Path, maps: Path, out: Path) -> None:
    if out.exists() and any(out.iterdir()):
        raise RuntimeError(f"Refusing to overwrite nonempty output directory: {out}")
    files = {
        "mimic_diagnoses": mimic / "hosp/diagnoses_icd.csv.gz",
        "mimic_features": project / "cache/admission_features.parquet",
        "mimic_membership": project / "cache/cohort_membership.parquet",
        "eicu_diagnoses": project / "eicu_external/cache/cleaned_icd9_source.parquet",
        "eicu_features": project / "eicu_external/cache/eicu_hospital_features.parquet",
        "eicu_membership": project / "eicu_external/results/eicu_cohort_membership.parquet",
        "eicu_patient": project / "eicu_external/data/patient.csv.gz",
        "gem": maps / "icd9toicd10cmgem.csv",
        "phenotype_config": project / "phenotypes_ijmi.json",
    }
    for name, path in files.items():
        if not path.is_file():
            raise FileNotFoundError(f"Missing {name}: {path}")
    print("Loading frozen features, memberships and diagnosis rows", flush=True)
    mf = pd.read_parquet(files["mimic_features"])
    mm = pd.read_parquet(files["mimic_membership"])
    mm = mm[mm.phenotype_id.eq("i_stroke")]
    md = pd.read_csv(files["mimic_diagnoses"], usecols=["hadm_id", "icd_code", "icd_version"],
                     dtype={"hadm_id": "int64", "icd_code": str, "icd_version": str})
    md["code"] = normalized(md.icd_code)
    ef = pd.read_parquet(files["eicu_features"])
    ed = pd.read_parquet(files["eicu_diagnoses"])
    em = pd.read_parquet(files["eicu_membership"])
    em = em[em.phenotype_id.eq("i_stroke")]
    print(f"Membership columns: {list(em.columns)}", flush=True)
    ep = pd.read_csv(files["eicu_patient"], usecols=["patienthealthsystemstayid", "uniquepid"], dtype=str)
    ep.patienthealthsystemstayid = pd.to_numeric(ep.patienthealthsystemstayid, errors="raise").astype("int64")
    if ep.groupby("patienthealthsystemstayid").uniquepid.nunique().gt(1).any():
        raise ValueError("Inconsistent patient identity within eICU hospitalization")
    patient_lookup = ep.drop_duplicates("patienthealthsystemstayid").set_index("patienthealthsystemstayid").uniquepid
    ef["patient_cluster"] = ef.hospitalization_id.map(patient_lookup)
    if ef.patient_cluster.isna().any():
        raise ValueError("eICU patient cluster link incomplete")
    universe_m = set(mf.hadm_id.astype(int))
    universe_e = set(ef.hospitalization_id.astype(int))
    if not set(md.hadm_id.astype(int)).issubset(universe_m):
        raise ValueError("MIMIC diagnosis universe differs from frozen features")
    if not set(ed.patienthealthsystemstayid.astype(int)).issubset(universe_e):
        raise ValueError("eICU diagnosis universe differs from frozen features")
    if mf.hadm_id.duplicated().any() or ef.hospitalization_id.duplicated().any():
        raise ValueError("Analysis features must contain one row per hospitalization")
    fixed_m = {str(path): set(group.hadm_id.astype(int)) for path, group in mm.groupby("path")}
    # Frozen external memberships encode both analysis units in entity_id.
    e_id = next((name for name in ("entity_id", "admission_id", "hospitalization_id", "encounter_id", "analysis_id", "unit_id") if name in em.columns), None)
    if e_id is None:
        raise ValueError(f"Unknown external membership ID schema: {list(em.columns)}")
    frozen_e = em[em.analysis_unit.eq("hospitalization")]
    fixed_e = {str(path): set(group[e_id].astype(int)) for path, group in frozen_e.groupby("path")}
    m9, m10 = md.icd_version.eq("9"), md.icd_version.eq("10")
    era9, era10 = ids(md, m9, "hadm_id"), ids(md, m10, "hadm_id")
    eras = {"overall": universe_m, "ICD9_only": era9 - era10,
            "ICD10_only": era10 - era9, "mixed": era9 & era10}
    gem_i63 = gem_sources(files["gem"], ("I63",))
    gem_i63_i64 = gem_sources(files["gem"], ("I63", "I64"))
    rows, effects, drivers, sites, site_summaries = [], [], [], [], []
    sets = {}
    for definition, spec in DEFINITIONS.items():
        p10 = spec["prefix10"]
        mn_mask = (m9 & native9_mask(md.code, spec["rule9"])) | (m10 & md.code.str.startswith(p10))
        en_mask = native9_mask(ed.source_code, spec["rule9"])
        mn, en = ids(md, mn_mask, "hadm_id"), ids(ed, en_mask, "patienthealthsystemstayid")
        gm = fixed_m["gem_forward"]
        ge = fixed_e["gem_forward"]
        if "I64" in p10:
            gm = ids(md, (m9 & md.code.isin(gem_i63_i64)) | (m10 & md.code.str.startswith(p10)), "hadm_id")
            ge = ids(ed, ed.source_code.isin(gem_i63_i64), "patienthealthsystemstayid")
        if definition == "legacy_broad":
            if mn != fixed_m["native"] or en != fixed_e["native"]:
                raise ValueError("Legacy stroke membership fails frozen baseline replication")
            reconstructed_m = ids(md, (m9 & md.code.isin(gem_i63)) | (m10 & md.code.str.startswith(("I63",))), "hadm_id")
            reconstructed_e = ids(ed, ed.source_code.isin(gem_i63), "patienthealthsystemstayid")
            if reconstructed_m != gm or reconstructed_e != ge:
                raise ValueError("GEM legacy membership fails frozen baseline replication")
            print("Frozen legacy native and GEM memberships reproduced exactly in both databases", flush=True)
        sets[definition] = {"MIMIC": {"native": mn, "gem_forward": gm, "phecode": fixed_m["phecode"], "ccsr": fixed_m["ccsr"]},
                            "eICU": {"native": en, "gem_forward": ge, "phecode": fixed_e["phecode"]}}
    site_lookup = {int(site): set(group.hospitalization_id.astype(int)) for site, group in ef.groupby("hospitalid")}
    legacy_en = sets["legacy_broad"]["eICU"]["native"]
    legacy_eg = sets["legacy_broad"]["eICU"]["gem_forward"]
    original_eligible = {site for site, hosp in site_lookup.items() if len((legacy_en | legacy_eg) & hosp) >= 50}
    for definition, by_database in sets.items():
        for dataset, paths in by_database.items():
            frame, id_column = (mf, "hadm_id") if dataset == "MIMIC" else (ef, "hospitalization_id")
            native = paths["native"]
            legacy = sets["legacy_broad"][dataset]["native"]
            subsets = eras if dataset == "MIMIC" else {"hospitalization": universe_e}
            for path, alternative in paths.items():
                if path == "native":
                    continue
                for unit, subset in subsets.items():
                    row = {"dataset": dataset, "definition": definition, "analysis_unit": unit, "alternative": path,
                           **metrics(native & subset, alternative & subset)}
                    row["legacy_native_removed"] = len((legacy - native) & subset)
                    row["new_native_added"] = len((native - legacy) & subset)
                    rows.append(row)
                clusters = (None, "subject_id") if dataset == "MIMIC" else (None, "patient_cluster", "hospitalid")
                outcomes = ["hospital_mortality", "hospital_los_days", "diagnosis_count", "charlson_quan"]
                if dataset == "MIMIC":
                    outcomes.append("readmission_30d")
                for variable in outcomes:
                    for cluster in clusters:
                        effects.append({"dataset": dataset, "definition": definition, "alternative": path,
                                        "variable": variable, "variance": cluster or "iid_overlap_aware",
                                        **overlap_effect(frame, id_column, native, alternative, variable, cluster)})
                diagnosis, diag_id, code = (md, "hadm_id", "code") if dataset == "MIMIC" else (ed, "patienthealthsystemstayid", "source_code")
                for partition, members in (("only_native", native - alternative), ("only_alternative", alternative - native)):
                    relevant = diagnosis[diagnosis[diag_id].isin(members)]
                    if dataset == "MIMIC":
                        relevant = relevant[relevant.code.str.startswith(("433", "434", "436", "I63", "I64", "I69"))]
                    else:
                        relevant = relevant[relevant.source_code.str.startswith(("433", "434", "436", "438"))]
                    counts = relevant.groupby(code)[diag_id].nunique().sort_values(ascending=False).head(15)
                    for value, n in counts.items():
                        drivers.append({"dataset": dataset, "definition": definition, "alternative": path,
                                        "partition": partition, "partition_n": len(members), "code": value,
                                        "n_hospitalizations_containing_code": int(n), "counts_nonexclusive": True})
            if dataset == "eICU":
                for site, hosp in site_lookup.items():
                    metric = metrics(native & hosp, paths["gem_forward"] & hosp)
                    sites.append({"definition": definition, "hospitalid": site,
                                  "legacy_eligible": site in original_eligible, "currently_eligible": metric["union"] >= 50,
                                  **metric})
                site_frame = pd.DataFrame([r for r in sites if r["definition"] == definition])
                for scope, eligible in (("current_union_at_least_50", site_frame.currently_eligible),
                                        ("original_41_hospitals", site_frame.legacy_eligible)):
                    sub = site_frame[eligible]
                    nonempty = sub[sub.union.gt(0)]
                    site_summaries.append({"definition": definition, "site_scope": scope, "n_sites": len(sub),
                                           "n_empty_union": int(sub.union.eq(0).sum()), "n_currently_eligible": int(sub.currently_eligible.sum()),
                                           "median_jaccard": float(nonempty.jaccard.median()),
                                           "q1": float(nonempty.jaccard.quantile(.25)), "q3": float(nonempty.jaccard.quantile(.75)),
                                           "n_below_090": int(nonempty.jaccard.lt(.90).sum())})
    out.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(rows)
    result.to_csv(out / "stroke_boundary_metrics.csv", index=False)
    pd.DataFrame(effects).to_csv(out / "stroke_boundary_downstream.csv", index=False)
    pd.DataFrame(drivers).to_csv(out / "stroke_boundary_code_drivers.csv", index=False)
    pd.DataFrame(sites).to_csv(out / "stroke_boundary_site_metrics.csv", index=False)
    pd.DataFrame(site_summaries).to_csv(out / "stroke_boundary_site_summary.csv", index=False)
    manifest = {"analysis": "post_hoc_stroke_boundary_sensitivity", "definitions": DEFINITIONS,
                "exact_icd9_infarction_codes": INFARCTION_CODES, "references": REFERENCES,
                "frozen_analysis_overwritten": False, "patient_identifiers_in_outputs": False,
                "baseline_membership_exactly_replicated": True,
                "units": {"MIMIC": "hospital_admission", "eICU": "adult_hospitalization"},
                "native_rule": "any qualifying diagnosis, unchanged diagnosis-position policy",
                "uncertainty": "descriptive overlap-aware mean differences; iid, patient-clustered and eICU hospital-clustered normal-approximation CI",
                "jaccard_uncertainty": "point estimates only in this targeted boundary analysis",
                "site_threshold": 50, "software": {"python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__},
                "script_sha256": hash_file(Path(__file__)),
                "inputs": {name: {"path": str(path), "sha256": hash_file(path)} for name, path in files.items()}}
    (out / "stroke_boundary_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    show = result[result.analysis_unit.isin(["overall", "ICD9_only", "hospitalization"]) & result.alternative.eq("gem_forward")]
    print(show.to_string(index=False), flush=True)
    print(pd.DataFrame(site_summaries).to_string(index=False), flush=True)
    print(f"Completed; aggregate outputs only: {out}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--project", type=Path)
    parser.add_argument("--mimic", type=Path)
    parser.add_argument("--maps", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if any(getattr(args, name) is None for name in ("project", "mimic", "maps", "out")):
        parser.error("--project, --mimic, --maps and --out are required")
    analyze(args.project, args.mimic, args.maps, args.out)


if __name__ == "__main__":
    main()
