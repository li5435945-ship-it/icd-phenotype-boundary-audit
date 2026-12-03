#!/usr/bin/env python3
from __future__ import annotations

import json

import pandas as pd

from common import OUT, load_config


def fmt_n(value) -> str:
    return f"{int(value):,}"


def main() -> None:
    config = load_config()
    summary = pd.read_csv(OUT / "phenotype_summary.csv")
    pairs = pd.read_csv(OUT / "pairwise_mapping_metrics.csv")
    effects = pd.read_csv(OUT / "downstream_pairwise_effects.csv")
    smd = pd.read_csv(OUT / "downstream_smd_vs_native.csv")
    associations = pd.read_csv(OUT / "taxonomy_instability_association.csv")
    metadata = json.loads((OUT / "downstream_metadata.json").read_text())

    lines = [
        "# IJMI experiment summary",
        "",
        f"Frozen panel: **{len(config['phenotypes'])} phenotypes**; "
        f"paths: **{len(config['paths'])}**; unit: hospital admission (`hadm_id`).",
        "",
        "## Expanded mapping panel",
        "",
        "| Phenotype | Native N | GEM-forward N / J (95% CI) | phecodeX N / J (95% CI) | CCSR N / J (95% CI) |",
        "|---|---:|---:|---:|---:|",
    ]
    pair_lookup = pairs[
        (pairs.stratum == "overall") & (pairs.path_a == "native")
    ].set_index(["phenotype_id", "path_b"])
    for phenotype in config["phenotypes"]:
        pid = phenotype["id"]
        native = summary[(summary.phenotype_id == pid) & (summary.path == "native")].iloc[0]
        cells = []
        for path in ("gem_forward", "phecode", "ccsr"):
            metric = pair_lookup.loc[(pid, path)]
            cells.append(
                f"{fmt_n(metric.n_b)} / {metric.jaccard:.3f} "
                f"({metric.jaccard_ci_low:.3f}–{metric.jaccard_ci_high:.3f})"
            )
        lines.append(
            f"| {phenotype['name']} | {fmt_n(native.n)} | {cells[0]} | {cells[1]} | {cells[2]} |"
        )

    lines += [
        "",
        "## Downstream clinical-impact contrasts versus native",
        "",
        "Differences use path minus native. Mortality/readmission are absolute proportions; LOS is days.",
        "",
        "| Phenotype | Path | Mortality difference (95% CI) | LOS difference (95% CI) | 30-day readmission difference (95% CI) | Maximum absolute SMD |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for pid in config["downstream_focus"]:
        for path in config["paths"][1:]:
            subset = effects[(effects.phenotype_id == pid) & (effects.path == path)].set_index("measure")
            max_smd = smd[(smd.phenotype_id == pid) & (smd.path == path)].smd_vs_native.abs().max()
            def effect_cell(measure: str, scale: float = 1.0) -> str:
                row = subset.loc[measure]
                return (
                    f"{row.difference_path_minus_native * scale:+.3f} "
                    f"({row.ci_low * scale:+.3f} to {row.ci_high * scale:+.3f})"
                )
            lines.append(
                f"| {pid} | {path} | {effect_cell('hospital_mortality')} | "
                f"{effect_cell('hospital_los_days')} | {effect_cell('readmission_30d')} | {max_smd:.3f} |"
            )

    lines += [
        "",
        "## Mechanism–instability association",
        "",
        "Exploratory Spearman associations across the 19 phenotypes:",
        "",
        "| Resource | Predictor | rho | p |",
        "|---|---|---:|---:|",
    ]
    for row in associations.itertuples(index=False):
        lines.append(f"| {row.resource} | {row.predictor} | {row.spearman_rho:.3f} | {row.p_value:.3g} |")

    quality = metadata["data_quality"]
    lines += [
        "",
        "## Data-quality notes",
        "",
        f"- {quality['admissions']:,} admissions were available; none had calculated age <18 years.",
        f"- {quality['hospital_los_missing_or_negative_excluded']:,} admissions with missing/negative hospital LOS were excluded only from LOS summaries.",
        "- ICU mortality denotes death timestamped within the ICU interval; 30-day readmission is restricted to live discharges.",
        "- Structural complexity and semantic consequence are separate outputs; granularity-change flags are candidates, not manual semantic adjudications.",
        "- eICU-CRD external validation is not included because the data are not yet present on the server.",
    ]
    (OUT / "EXPERIMENT_SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Wrote EXPERIMENT_SUMMARY.md")


if __name__ == "__main__":
    main()
