#!/usr/bin/env python3
"""Targeted, post hoc scope and clustered-variance audit; preserve frozen runs.

Only aggregate outputs are written. Definitions are operational sensitivities,
not chart-adjudicated clinical gold standards. Original memberships are verified
before changing a boundary; grouping memberships are held fixed.
"""
from __future__ import annotations

import argparse
import copy
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd

from run_stroke_boundary_sensitivity import (
    hash_file, ids, metrics, normalized, overlap_effect, native9_mask,
)

FOCUS = ("i_stroke", "copd", "ami", "ckd", "hf")
MEASURES = ("age", "female", "diagnosis_count", "charlson_quan",
            "hospital_mortality", "hospital_los_days", "readmission_30d",
            "icu_admission", "icu_mortality")
VARIANTS = {
    "copd": {
        "original": {},
        "exclude_J47_target": {"icd10_prefixes": ["J41", "J42", "J43", "J44"]},
        "include_bronchiectasis_source": {"icd9_prefixes": ["491", "492", "494", "496"]},
        "include_obstructive_asthma_and_bronchiectasis_source": {
            "icd9_prefixes": ["491", "492", "4932", "494", "496"]},
    },
    "afib": {
        "original": {},
        "include_flutter_source": {"icd9_prefixes": ["42731", "42732"]},
    },
}
SCOPE_NOTES = {
    "hf": "ICD-10 includes I11.0/I13.0/I13.2 combination-code families in addition to I50; ICD-9 uses only 428. Code-set equivalence is not assumed.",
    "dm": "ICD-9 uses 250; frozen ICD-10 prefixes include E12/E14. Dictionary and observed-code coverage are reported rather than assuming all prefixes are valid ICD-10-CM categories.",
    "copd": "ICD-10 includes J47 bronchiectasis; ICD-9 excludes 494 bronchiectasis and 493.2 obstructive asthma. Both families appear among frozen GEM-forward entrants. Target/source scope sensitivities are reported separately.",
    "ami": "Frozen acute infarction families 410 versus I21/I22; membership agreement does not validate clinical accuracy or exclude version-specific code changes.",
    "afib": "427.31 alone excludes 427.32 flutter, whereas I48 covers fibrillation and flutter; CIR017 has a wider dysrhythmia grouping scope. Inclusion of source flutter is an explicit broadened sensitivity.",
    "ckd": "Frozen chronic kidney disease families 585 versus N18; stage/version granularity and grouping coverage remain implementation choices.",
    "sepsis": "Frozen infection/sepsis families include 995.91/995.92 versus R65.2 in addition to 038 versus A40/A41; combination coding and specificity require purpose-specific review.",
    "i_stroke": "433/434 prefixes include without-infarction diagnoses and 436 ill-defined cerebrovascular disease; I63 is infarction-specific. Exact-code sensitivities are provided separately.",
    "htn": "Frozen essential hypertension families 401 versus I10; complicated hypertensive disease is not included by these native prefixes.",
    "asthma": "493 includes obstructive asthma 493.2; frozen GEM may translate this family outside J45. The source/target code boundary, not only resource connectivity, requires review.",
    "pneumonia": "Frozen 480-486 versus J12-J18 families are operational selections, not a chart-validated all-cause pneumonia phenotype.",
    "aki": "Native 584/N17 selects acute kidney injury; configured CCSR GEN002 also includes unspecified renal failure.",
    "epilepsy": "Native 345/G40 selects epilepsy; configured CCSR NVS009 also includes convulsions.",
    "gi_bleed": "Native 578/K92.0-K92.2 selects nonspecific bleeding-code families; etiologic bleeding codes may enter grouping resources outside these native selections.",
    "cirrhosis": "ICD-9 selects 571.2/571.5/571.6 whereas ICD-10 also includes fibrosis/toxic-liver-disease families K74/K71.7; CCSR DIG019 is broader than the native selection.",
    "uti": "Native 599.0/N39.0 selects unspecified urinary infection, not every site-specific urinary infection; broader grouping scope is reported by category identity.",
    "mdd": "296.2/296.3 excludes ICD-9 311; F32/F33 target membership admits GEM targets from 311 and other non-native source codes. Empty native eICU cohort prevents the primary external rank comparison.",
    "crc": "ICD-9 154 includes anal-site descendants not represented by the C18/C19/C20 target selection; the intended anatomic scope must be distinguished from code translation.",
    "pe": "Frozen 415.1/I26 selects embolism families; configured CCSR CIR013 is labeled acute pulmonary embolism. Neither code-family nor grouping agreement establishes clinical accuracy.",
}


def select_native(d: pd.DataFrame, phenotype: dict, unit: str, eicu: bool = False) -> set[int]:
    if eicu:
        mask = d.source_code.str.startswith(tuple(phenotype["icd9_prefixes"]))
    else:
        mask = (d.icd_version.eq("9") & d.code.str.startswith(tuple(phenotype["icd9_prefixes"]))) | (
            d.icd_version.eq("10") & d.code.str.startswith(tuple(phenotype["icd10_prefixes"])))
    return ids(d, mask, unit)


def select_gem(d: pd.DataFrame, phenotype: dict, gem: pd.DataFrame,
               unit: str, eicu: bool = False) -> set[int]:
    sources = set(gem.loc[gem.target.str.startswith(tuple(phenotype["icd10_prefixes"])), "source"])
    if eicu:
        mask = d.source_code.isin(sources)
    else:
        mask = (d.icd_version.eq("9") & d.code.isin(sources)) | (
            d.icd_version.eq("10") & d.code.str.startswith(tuple(phenotype["icd10_prefixes"])))
    return ids(d, mask, unit)


def self_test() -> None:
    from run_stroke_boundary_sensitivity import self_test as original_test
    original_test()
    d = pd.DataFrame({"source_code": ["4910", "4940", "49322", "42731", "42732"],
                      "id": [1, 2, 3, 4, 5]})
    assert select_native(d, {"icd9_prefixes": ["491", "496"]}, "id", True) == {1}
    assert select_native(d, {"icd9_prefixes": ["42731", "42732"]}, "id", True) == {4, 5}
    f = pd.DataFrame({"id": [1, 2, 3, 4], "patient": [1, 1, 2, 2], "x": [0., 1., 0., 1.]})
    a = overlap_effect(f, "id", {1, 2, 3}, {2, 3, 4}, "x", "patient")
    b = overlap_effect(f.iloc[::-1].reset_index(drop=True), "id", {1, 2, 3}, {2, 3, 4}, "x", "patient")
    assert np.allclose([a["difference"], a["se"]], [b["difference"], b["se"]])
    print("Scope and row-order invariance self-tests passed", flush=True)


def run(project: Path, mimic: Path, maps: Path, out: Path) -> None:
    if out.exists() and any(out.iterdir()):
        raise RuntimeError(f"Refusing to overwrite existing results: {out}")
    files = {
        "config": project / "phenotypes_ijmi.json",
        "mimic_diagnoses": mimic / "hosp/diagnoses_icd.csv.gz",
        "mimic_dictionary": mimic / "hosp/d_icd_diagnoses.csv.gz",
        "mimic_features": project / "cache/admission_features.parquet",
        "mimic_memberships": project / "cache/cohort_membership.parquet",
        "eicu_features": project / "eicu_external/cache/eicu_hospital_features.parquet",
        "eicu_diagnoses": project / "eicu_external/cache/cleaned_icd9_source.parquet",
        "eicu_memberships": project / "eicu_external/results/eicu_cohort_membership.parquet",
        "eicu_patient": project / "eicu_external/data/patient.csv.gz",
        "eicu_all_tokens": project / "eicu_external/token_sensitivity/cache/cleaned_icd9_source_all_tokens.parquet",
        "gem": maps / "icd9toicd10cmgem.csv",
        "ccsr": maps / "DXCCSR_v2025-1.csv",
        "original_mimic_effects": project / "results/downstream_pairwise_effects.csv",
        "original_eicu_effects": project / "eicu_external/results/eicu_downstream_effects.csv",
    }
    for path in files.values():
        if not path.is_file():
            raise FileNotFoundError(path)
    config = json.loads(files["config"].read_text())
    phenotypes = {p["id"]: p for p in config["phenotypes"]}
    print("Loading existing frozen features and memberships", flush=True)
    mf, ef = pd.read_parquet(files["mimic_features"]), pd.read_parquet(files["eicu_features"])
    if mf.hadm_id.duplicated().any() or ef.hospitalization_id.duplicated().any():
        raise ValueError("Features must be unique per analysis unit")
    mm = pd.read_parquet(files["mimic_memberships"])
    em = pd.read_parquet(files["eicu_memberships"])
    em = em[em.analysis_unit.eq("hospitalization")]
    ep = pd.read_csv(files["eicu_patient"], usecols=["patienthealthsystemstayid", "uniquepid"], dtype=str)
    ep.patienthealthsystemstayid = pd.to_numeric(ep.patienthealthsystemstayid).astype("int64")
    if ep.groupby("patienthealthsystemstayid").uniquepid.nunique().gt(1).any():
        raise ValueError("Ambiguous patient linkage")
    lookup = ep.drop_duplicates("patienthealthsystemstayid").set_index("patienthealthsystemstayid").uniquepid
    ef["patient_cluster"] = ef.hospitalization_id.map(lookup)
    md = pd.read_csv(files["mimic_diagnoses"], usecols=["hadm_id", "icd_code", "icd_version"],
                     dtype={"hadm_id": "int64", "icd_code": str, "icd_version": str})
    md["code"] = normalized(md.icd_code)
    ed, ad = pd.read_parquet(files["eicu_diagnoses"]), pd.read_parquet(files["eicu_all_tokens"])
    gem = pd.read_csv(files["gem"], dtype=str)
    gem = gem[gem.no_map.fillna("0").ne("1")].copy()
    gem["source"], gem["target"] = normalized(gem.icd9cm), normalized(gem.icd10cm)
    dct = pd.read_csv(files["mimic_dictionary"], dtype=str)
    dct["code"] = normalized(dct.icd_code)
    ccsr = pd.read_csv(files["ccsr"], dtype=str)
    ccsr.columns = ccsr.columns.str.strip().str.strip("'")
    category_names = {}
    for j in range(1, 7):
        for code, name in zip(ccsr[f"CCSR CATEGORY {j}"], ccsr[f"CCSR CATEGORY {j} DESCRIPTION"]):
            code, name = str(code).strip().strip("'"), str(name).strip().strip("'")
            if code and code != "nan":
                category_names[code] = name
    ms = {(pid, path): set(g.hadm_id.astype(int)) for (pid, path), g in mm.groupby(["phenotype_id", "path"])}
    es = {(pid, path): set(g.entity_id.astype(int)) for (pid, path), g in em.groupby(["phenotype_id", "path"])}
    print("Verifying all 19 original native/GEM cohort memberships", flush=True)
    checks = []

    def check(label: str, condition: bool) -> None:
        checks.append({"check": label, "passed": bool(condition)})
        if not condition:
            raise AssertionError(label)

    for pid, ph in phenotypes.items():
        for dataset, d, frozen, unit, is_e in (("MIMIC", md, ms, "hadm_id", False),
                                              ("eICU", ed, es, "patienthealthsystemstayid", True)):
            for path, selected in (("native", select_native(d, ph, unit, is_e)),
                                   ("gem_forward", select_gem(d, ph, gem, unit, is_e))):
                check(f"{dataset} {pid} {path} exact baseline", selected == frozen.get((pid, path), set()))
    print("Baseline membership reproduction passed", flush=True)
    audit, catalog = [], []
    observed = md.groupby(["icd_version", "code"]).agg(
        diagnosis_rows=("hadm_id", "size"), distinct_admissions=("hadm_id", "nunique")).reset_index()
    for pid, ph in phenotypes.items():
        empty = []
        for version, key in (("9", "icd9_prefixes"), ("10", "icd10_prefixes")):
            for prefix in ph[key]:
                matches = dct[dct.icd_version.eq(version) & dct.code.str.startswith(prefix)]
                if matches.empty:
                    empty.append(f"ICD-{version}:{prefix}")
            subset = dct[dct.icd_version.eq(version) & dct.code.str.startswith(tuple(ph[key]))].merge(
                observed, on=["icd_version", "code"], how="left")
            subset.insert(0, "phenotype_id", pid)
            subset["diagnosis_rows"] = subset.diagnosis_rows.fillna(0).astype(int)
            subset["distinct_admissions"] = subset.distinct_admissions.fillna(0).astype(int)
            catalog.append(subset[["phenotype_id", "icd_version", "code", "long_title", "diagnosis_rows", "distinct_admissions"]])
        audit.append({"phenotype_id": pid, "phenotype": ph["name"],
                      "icd9_prefixes": "; ".join(ph["icd9_prefixes"]),
                      "icd10_prefixes": "; ".join(ph["icd10_prefixes"]),
                      "phecodeX_prefixes": "; ".join(ph["phecode_prefixes"]),
                      "ccsr_categories": "; ".join(ph["ccsr_categories"]),
                      "ccsr_category_titles": "; ".join(category_names.get(c, c) for c in ph["ccsr_categories"]),
                      "configured_ccsr_scope_note": ph.get("ccsr_scope_note", "No scope note in original configuration; equivalence not established"),
                      "dictionary_unmatched_prefixes": "; ".join(empty),
                      "scope_audit_note": SCOPE_NOTES[pid],
                      "definition_source": "Frozen investigator-selected operational prefix/group sets; code titles from MIMIC-IV v3.1 dictionary; category titles from CCSR v2025.1",
                      "clinical_validation": "Not chart-adjudicated; no clinical gold standard asserted"})
    effects, boundary, drivers, token_checks = [], [], [], []
    print("Computing clustered contrasts for the five focus phenotypes", flush=True)
    original_effects = {"MIMIC": pd.read_csv(files["original_mimic_effects"]),
                        "eICU": pd.read_csv(files["original_eicu_effects"])}
    for dataset, frame, frozen, unit, clusters in (
        ("MIMIC", mf, ms, "hadm_id", (None, "subject_id")),
        ("eICU", ef, es, "hospitalization_id", (None, "patient_cluster", "hospitalid"))):
        for pid in FOCUS:
            paths = config["paths"][1:] if dataset == "MIMIC" else ("gem_forward",)
            for path in paths:
                a, b = frozen[(pid, "native")], frozen[(pid, path)]
                for variable in MEASURES:
                    if variable not in frame:
                        continue
                    for cluster in clusters:
                        effect = overlap_effect(frame, unit, a, b, variable, cluster)
                        label = "iid" if cluster is None else ("hospital" if cluster == "hospitalid" else "patient")
                        effects.append({"dataset": dataset, "phenotype_id": pid, "definition": "original",
                                        "path": path, "measure": variable, "variance": label,
                                        "cohort_n_native": len(a), "cohort_n_alternative": len(b), **effect})
                        if cluster is None:
                            old = original_effects[dataset]
                            row = old[old.phenotype_id.eq(pid) & old.path.eq(path) & old.measure.eq(variable)]
                            if len(row) == 1:
                                check(f"iid reproduction {dataset}/{pid}/{path}/{variable}",
                                      np.allclose([effect["difference"], effect["se"]],
                                                  [row.difference_path_minus_native.iloc[0], row.standard_error.iloc[0]],
                                                  atol=1e-12, rtol=1e-8, equal_nan=True))
    print("Computing explicit COPD and fibrillation/flutter boundary sensitivities", flush=True)
    for pid, variants in VARIANTS.items():
        for name, override in variants.items():
            ph = copy.deepcopy(phenotypes[pid])
            ph.update(override)
            for dataset, d, frozen, unit, is_e in (("MIMIC", md, ms, "hadm_id", False),
                                                  ("eICU", ed, es, "patienthealthsystemstayid", True)):
                a, b = select_native(d, ph, unit, is_e), select_gem(d, ph, gem, unit, is_e)
                units = {"hospitalization": set(ef.hospitalization_id)} if is_e else {
                    "overall": set(mf.hadm_id),
                    "ICD9_only": set(md.loc[md.icd_version.eq("9"), "hadm_id"]) - set(md.loc[md.icd_version.eq("10"), "hadm_id"]),
                    "ICD10_only": set(md.loc[md.icd_version.eq("10"), "hadm_id"]) - set(md.loc[md.icd_version.eq("9"), "hadm_id"])}
                for analysis_unit, eligible in units.items():
                    for path in ("gem_forward", "phecode", "ccsr") if not is_e else ("gem_forward",):
                        alt = b if path == "gem_forward" else frozen[(pid, path)]
                        boundary.append({"dataset": dataset, "phenotype_id": pid, "definition": name,
                                         "analysis_unit": analysis_unit, "path": path,
                                         "icd9_prefixes": ";".join(ph["icd9_prefixes"]),
                                         "icd10_prefixes": ";".join(ph["icd10_prefixes"]),
                                         **metrics(a & eligible, alt & eligible)})
                source = d if is_e else d[d.icd_version.eq("9")]
                code_col = "source_code" if is_e else "code"
                extra = b - a
                source_targets = gem[gem.target.str.startswith(tuple(ph["icd10_prefixes"]))]
                for code in sorted(source_targets.source.unique()):
                    hit = ids(source, source[code_col].eq(code), unit) & extra
                    if hit:
                        drivers.append({"dataset": dataset, "phenotype_id": pid, "definition": name,
                                        "source_code": code, "targets_in_boundary": ";".join(sorted(set(source_targets.loc[source_targets.source.eq(code), "target"]))),
                                        "gem_only_admissions_with_code": len(hit),
                                        "code_count_may_overlap": True})
                if is_e:
                    aa, bb = select_native(ad, ph, unit, True), select_gem(ad, ph, gem, unit, True)
                    token_checks.append({"phenotype_id": pid, "definition": name,
                                         "native_membership_equal": a == aa, "gem_membership_equal": b == bb,
                                         "first_token_jaccard": metrics(a, b)["jaccard"],
                                         "all_token_jaccard": metrics(aa, bb)["jaccard"]})
    # Extend token checks to the newly reported exact-code stroke definitions.
    for rule in ("specific", "specific_plus_436"):
        a = ids(ed, native9_mask(ed.source_code, rule), "patienthealthsystemstayid")
        aa = ids(ad, native9_mask(ad.source_code, rule), "patienthealthsystemstayid")
        b, bb = select_gem(ed, phenotypes["i_stroke"], gem, "patienthealthsystemstayid", True), select_gem(ad, phenotypes["i_stroke"], gem, "patienthealthsystemstayid", True)
        token_checks.append({"phenotype_id": "i_stroke", "definition": rule,
                             "native_membership_equal": a == aa, "gem_membership_equal": b == bb,
                             "first_token_jaccard": metrics(a, b)["jaccard"],
                             "all_token_jaccard": metrics(aa, bb)["jaccard"]})
    effect_frame = pd.DataFrame(effects)
    check("CI arithmetic", np.allclose(effect_frame.ci_low, effect_frame.difference - 1.96 * effect_frame.se, equal_nan=True)
          and np.allclose(effect_frame.ci_high, effect_frame.difference + 1.96 * effect_frame.se, equal_nan=True))
    check("nineteen scope rows", len(audit) == 19)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(audit).to_csv(out / "phenotype_scope_audit.csv", index=False)
    pd.concat(catalog, ignore_index=True).to_csv(out / "native_code_catalog.csv", index=False)
    effect_frame.to_csv(out / "focus_clustered_effects.csv", index=False)
    pd.DataFrame(boundary).to_csv(out / "copd_afib_boundary_metrics.csv", index=False)
    pd.DataFrame(drivers).to_csv(out / "copd_afib_boundary_drivers.csv", index=False)
    pd.DataFrame(token_checks).to_csv(out / "boundary_token_sensitivity.csv", index=False)
    manifest = {"analysis": "post_hoc_pre_submission_scope_and_cluster_audit", "frozen_results_overwritten": False,
                "patient_identifiers_in_outputs": False, "baseline_memberships_exactly_reproduced": True,
                "clinical_accuracy_not_established": True, "scope_notes": SCOPE_NOTES, "boundary_variants": VARIANTS,
                "grouping_cohorts": "held fixed in targeted sensitivities", "focus_phenotypes": FOCUS,
                "cluster_variance": "overlap-aware influence sum; separate one-way patient/hospital estimates; normal 95% CI",
                "software": {"python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__},
                "script_sha256": hash_file(Path(__file__)),
                "helper_sha256": hash_file(Path(__file__).with_name("run_stroke_boundary_sensitivity.py")),
                "inputs": {k: {"path": str(v), "sha256": hash_file(v)} for k, v in files.items()}}
    (out / "pre_submission_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (out / "pre_submission_validation.json").write_text(json.dumps({"status": "passed", "checks": checks}, indent=2) + "\n")
    print(f"Completed: {len(effects)} variance rows, {len(boundary)} scope comparisons, {len(checks)} checks", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path)
    parser.add_argument("--mimic", type=Path)
    parser.add_argument("--maps", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
    else:
        if not all((args.project, args.mimic, args.maps, args.out)):
            parser.error("--project, --mimic, --maps and --out are required")
        self_test()
        run(args.project.resolve(), args.mimic.resolve(), args.maps.resolve(), args.out.resolve())
