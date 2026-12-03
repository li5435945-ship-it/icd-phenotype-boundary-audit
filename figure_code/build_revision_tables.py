"""Build supplementary tables from aggregate scope and clustered-effect results."""
from pathlib import Path
import argparse
import json
import pandas as pd


def tex(value):
    s = str(value)
    for a, b in [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#")]:
        s = s.replace(a, b)
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--paper", type=Path, required=True)
    args = ap.parse_args()
    scope = pd.read_csv(args.results / "phenotype_scope_audit.csv").fillna("")
    boundary = pd.read_csv(args.results / "copd_afib_boundary_metrics.csv")
    effects = pd.read_csv(args.results / "focus_clustered_effects.csv")
    validation = json.loads((args.results / "pre_submission_validation.json").read_text())
    assert len(scope) == 19 and len(effects) == 450 and validation["status"] == "passed"
    lines = [r"\begingroup\small\setlength{\tabcolsep}{3pt}",
             r"\begin{longtable}{p{2.0cm}p{3.1cm}p{1.6cm}p{3.6cm}p{4.5cm}}",
             r"\caption{Frozen 19-phenotype scope crosswalk. Native definitions are operational prefixes, not clinically validated equivalents. ICD strings are shown in normalized form; full dictionary code titles and frequencies accompany the aggregate audit.}\label{tab:scope_audit}\\",
             r"\toprule Phenotype & Native ICD-9 / ICD-10 & phecodeX & CCSR category and title & Scope caveat \\",
             r"\midrule\endfirsthead",
             r"\toprule Phenotype & Native ICD-9 / ICD-10 & phecodeX & CCSR category and title & Scope caveat \\",
             r"\midrule\endhead\bottomrule\endfoot"]
    for r in scope.itertuples(index=False):
        cells = [r.phenotype, f"9: {r.icd9_prefixes}; 10: {r.icd10_prefixes}", r.phecodeX_prefixes,
                 f"{r.ccsr_categories}: {r.ccsr_category_titles}", r.scope_audit_note]
        lines.append(" & ".join(tex(c) for c in cells) + r" \\")
    lines += [r"\end{longtable}\endgroup", r"\clearpage"]
    variants = {"original": "Original", "exclude_J47_target": "Target excludes J47",
                "include_bronchiectasis_source": "Source adds 494",
                "include_obstructive_asthma_and_bronchiectasis_source": "Source adds 493.2 and 494",
                "include_flutter_source": "Source adds 427.32"}
    lines += [r"\begin{table}[htbp]\centering\small",
              r"\caption{Targeted COPD and fibrillation/flutter scope sensitivities. GEM-forward point estimates are shown; original frozen results remain unchanged. Target-exclusion recalculates GEM membership; source-expansion variants deliberately broaden the clinical scope.}\label{tab:scope_sensitivity}",
              r"\begin{tabularx}{\textwidth}{lXrrrr}\toprule",
              r"Phenotype & Variant & MIMIC $n_N/n_G$ & $J$ & eICU $n_N/n_G$ & $J$ \\\midrule"]
    for pid in ("copd", "afib"):
        sub = boundary[(boundary.phenotype_id == pid) & (boundary.path == "gem_forward")]
        for name in sub.definition.unique():
            m = sub[(sub.dataset == "MIMIC") & (sub.analysis_unit == "overall") & (sub.definition == name)].iloc[0]
            e = sub[(sub.dataset == "eICU") & (sub.definition == name)].iloc[0]
            cells = ["COPD" if pid == "copd" else "AF/flutter", variants[name],
                     f"{m.n_native:,}/{m.n_alternative:,}", f"{m.jaccard:.4f}",
                     f"{e.n_native:,}/{e.n_alternative:,}", f"{e.jaccard:.4f}"]
            lines.append(" & ".join(cells) + r" \\")
    lines += [r"\bottomrule\end{tabularx}\end{table}", r"\clearpage"]
    lines += [r"\begin{longtable}{lllp{3.4cm}p{3.4cm}}",
              r"\caption{Original frozen GEM-forward versus native endpoint contrasts for five focus phenotypes. Mortality is in percentage points, LOS in days. Patient and hospital estimates are separate one-way cluster analyses. Other paths, readmission, and composition measures are in the 450-row aggregate output.}\label{tab:focus_cluster}\\",
              r"\toprule Database & Phenotype & Cluster & Mortality (95\% CI) & LOS (95\% CI) \\\midrule\endfirsthead",
              r"\toprule Database & Phenotype & Cluster & Mortality (95\% CI) & LOS (95\% CI) \\\midrule\endhead\bottomrule\endfoot"]
    selected = effects[(effects.path == "gem_forward") & effects.variance.isin(["patient", "hospital"])]
    labels = {"i_stroke": "Stroke", "copd": "COPD", "ami": "AMI", "ckd": "CKD", "hf": "Heart failure"}
    for db in ("MIMIC", "eICU"):
        for pid, label in labels.items():
            for cluster in (["patient"] if db == "MIMIC" else ["patient", "hospital"]):
                sub = selected[(selected.dataset == db) & (selected.phenotype_id == pid) & (selected.variance == cluster)]
                vals = []
                for measure, multiplier in [("hospital_mortality", 100), ("hospital_los_days", 1)]:
                    row = sub[sub.measure == measure].iloc[0]
                    vals.append(f"{row.difference*multiplier:.3f} ({row.ci_low*multiplier:.3f}, {row.ci_high*multiplier:.3f})")
                lines.append(" & ".join([db, label, cluster.capitalize(), *vals]) + r" \\")
    lines += [r"\end{longtable}"]
    (args.paper / "revision_scope_tables.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Built scope table (19 rows), boundary table (6 variants), focus cluster table (15 rows)")


if __name__ == "__main__":
    main()
