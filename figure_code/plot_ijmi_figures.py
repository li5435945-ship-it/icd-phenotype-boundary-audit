#!/usr/bin/env python3
"""Create the submission-grade IJMI quantitative figure set.

The script uses only frozen, real experiment outputs.  It exports editable PDF/SVG,
600-dpi TIFF, 300-dpi PNG previews, and the exact source-data subset used by each
figure.  No eICU-CRD placeholder or simulated observation is introduced.
"""

from __future__ import annotations

import argparse
import json
import math
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image


MM = 1 / 25.4
FULL_WIDTH = 180 * MM

COLORS = {
    "ink": "#202124",
    "muted": "#6B7280",
    "grid": "#D7DCE2",
    "band": "#F4F6F8",
    "native": "#4B5563",
    "gem_forward": "#0072B2",
    "gem_fbm": "#56B4E9",
    "phecode": "#E69F00",
    "ccsr": "#CC79A7",
    "loss": "#D55E00",
    "shared": "#009E73",
    "stroke": "#D55E00",
    "copd": "#8E6C9F",
    "stable": "#4C78A8",
    "other": "#A9B0B8",
}

PATH_ORDER = ["gem_forward", "gem_fbm", "phecode", "ccsr"]
PATH_LABEL = {
    "gem_forward": "GEM-forward",
    "gem_fbm": "GEM-BU",
    "phecode": "phecodeX",
    "ccsr": "CCSR",
}
PATH_SHORT = {
    "gem_forward": "GEM-fwd",
    "gem_fbm": "GEM-BU",
    "phecode": "phecodeX",
    "ccsr": "CCSR",
}
PATH_MARKER = {
    "gem_forward": "o",
    "gem_fbm": "s",
    "phecode": "^",
    "ccsr": "D",
}

PHENO_SHORT = {
    "hf": "Heart failure",
    "dm": "Diabetes mellitus",
    "copd": "COPD",
    "ami": "Acute myocardial infarction",
    "afib": "Atrial fibrillation",
    "ckd": "Chronic kidney disease",
    "sepsis": "Sepsis",
    "i_stroke": "Ischemic stroke",
    "htn": "Essential hypertension",
    "asthma": "Asthma",
    "pneumonia": "Pneumonia",
    "aki": "Acute kidney injury",
    "epilepsy": "Epilepsy",
    "gi_bleed": "Gastrointestinal hemorrhage",
    "cirrhosis": "Cirrhosis/hepatic fibrosis",
    "uti": "Urinary tract infection",
    "mdd": "Major depressive disorder",
    "crc": "Colorectal cancer",
    "pe": "Pulmonary embolism",
}


def set_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.0,
            "axes.labelsize": 7.5,
            "axes.titlesize": 8.2,
            "axes.titleweight": "semibold",
            "xtick.labelsize": 6.7,
            "ytick.labelsize": 6.7,
            "legend.fontsize": 6.6,
            "axes.linewidth": 0.7,
            "axes.edgecolor": COLORS["ink"],
            "axes.labelcolor": COLORS["ink"],
            "xtick.color": COLORS["ink"],
            "ytick.color": COLORS["ink"],
            "text.color": COLORS["ink"],
            "xtick.major.width": 0.65,
            "ytick.major.width": 0.65,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def panel_label(ax: plt.Axes, label: str, x: float = -0.12, y: float = 1.04) -> None:
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        fontsize=9.5,
        fontweight="bold",
        va="bottom",
        ha="left",
        clip_on=False,
    )


def clean_axis(ax: plt.Axes, grid_axis: str | None = "x") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=COLORS["grid"], linewidth=0.45, alpha=0.8)
        ax.set_axisbelow(True)


def path_handles(include_native: bool = False) -> list[Line2D]:
    keys = (["native"] if include_native else []) + PATH_ORDER
    labels = {"native": "Native", **PATH_LABEL}
    markers = {"native": "o", **PATH_MARKER}
    return [
        Line2D(
            [0],
            [0],
            marker=markers[k],
            linestyle="none",
            markersize=4.6,
            markerfacecolor=COLORS[k],
            markeredgecolor="white",
            markeredgewidth=0.45,
            label=labels[k],
        )
        for k in keys
    ]


def save_figure(fig: plt.Figure, outdir: Path, stem: str, title: str) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width, height = fig.canvas.get_width_height()
    outside = []
    from matplotlib.text import Text
    dormant_ticks = set()
    for ax in fig.axes:
        for axis, limits in [(ax.xaxis, sorted(ax.get_xlim())), (ax.yaxis, sorted(ax.get_ylim()))]:
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not limits[0]-1e-9 <= tick.get_loc() <= limits[1]+1e-9:
                    dormant_ticks.update([tick.label1, tick.label2])
    for item in fig.findobj(Text):
        if not item.get_visible() or not item.get_text() or item in dormant_ticks:
            continue
        bounds = item.get_window_extent(renderer)
        if bounds.x0 < -1 or bounds.y0 < -1 or bounds.x1 > width+1 or bounds.y1 > height+1:
            outside.append({"text": item.get_text(), "bbox": list(bounds.extents)})
    audit_path = outdir.parent / "figure_geometry_audit.json"
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    audit[stem] = {"canvas_pixels": [width, height], "text_outside_canvas": outside}
    audit_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    if outside:
        raise ValueError(f"Text outside canvas in {stem}: {outside}")
    metadata = {"Title": title, "Author": "Xiangmin Liu and colleagues"}
    fig.savefig(outdir / f"{stem}.pdf", metadata=metadata)
    fig.savefig(outdir / f"{stem}.svg", metadata={"Title": title})
    tiff_path = outdir / f"{stem}.tiff"
    fig.savefig(
        tiff_path,
        dpi=600,
        pil_kwargs={"compression": "tiff_lzw"},
    )
    # Matplotlib writes TIFF as RGBA even on a white canvas.  Flatten to RGB for
    # conservative journal compatibility while retaining the 600-dpi metadata.
    with Image.open(tiff_path) as tiff_image:
        rgb = tiff_image.convert("RGB")
        rgb.save(tiff_path, dpi=(600, 600), compression="tiff_lzw")
    fig.savefig(outdir / f"{stem}.png", dpi=300)
    plt.close(fig)


def require_columns(df: pd.DataFrame, columns: list[str], name: str) -> None:
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(f"{name} is missing required columns: {missing}")


def load_inputs(results: Path, legacy_results: Path) -> dict[str, pd.DataFrame]:
    files = {
        "mapping": results / "pairwise_mapping_metrics.csv",
        "effects": results / "downstream_pairwise_effects.csv",
        "smd": results / "downstream_smd_vs_native.csv",
        "taxonomy": results / "taxonomy_instability_data.csv",
        "association": results / "taxonomy_instability_association_bh_fdr.csv",
        "drivers": results / "taxonomy_top_drivers.csv",
        "sensitivity": results / "stroke_43310_sensitivity.csv",
        "stroke_codes": legacy_results / "stroke_defining_code_dissection.csv",
    }
    missing = [str(p) for p in files.values() if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing source files:\n" + "\n".join(missing))
    data = {k: pd.read_csv(v) for k, v in files.items()}

    require_columns(
        data["mapping"],
        [
            "phenotype_id",
            "stratum",
            "path_a",
            "path_b",
            "n_a",
            "n_b",
            "jaccard",
            "jaccard_ci_low",
            "jaccard_ci_high",
        ],
        "pairwise_mapping_metrics.csv",
    )
    require_columns(
        data["effects"],
        ["phenotype_id", "path", "measure", "difference_path_minus_native", "ci_low", "ci_high"],
        "downstream_pairwise_effects.csv",
    )
    require_columns(data["smd"], ["phenotype_id", "path", "measure", "level", "smd_vs_native"], "downstream_smd_vs_native.csv")
    require_columns(
        data["taxonomy"],
        ["phenotype_id", "resource", "semantic_change_rate", "jaccard_vs_native", "instability"],
        "taxonomy_instability_data.csv",
    )
    return data


def figure1_mapping_landscape(data: dict[str, pd.DataFrame], outdir: Path, srcdir: Path) -> None:
    df = data["mapping"]
    q = df[
        (df["stratum"] == "overall")
        & (df["path_a"] == "native")
        & (df["path_b"].isin(PATH_ORDER))
    ].copy()
    if (q[["n_a", "n_b"]] <= 0).any().any():
        raise ValueError("Figure 1 cohort-size ratios require strictly positive cohort counts")
    q["size_ratio"] = q["n_b"] / q["n_a"]
    q["log2_size_ratio"] = np.log2(q["size_ratio"])
    q["phenotype_label"] = q["phenotype_id"].map(PHENO_SHORT)
    counts = q.groupby("phenotype_id")["path_b"].nunique()
    if len(counts) != 19 or not (counts == 4).all():
        raise ValueError("Figure 1 expects 19 phenotypes and four native-vs-alternative paths each")

    order = (
        q.groupby("phenotype_id")["jaccard"]
        .min()
        .sort_values(kind="mergesort")
        .index.tolist()
    )
    ybase = np.arange(len(order), dtype=float)
    offsets = dict(zip(PATH_ORDER, [-0.24, -0.08, 0.08, 0.24]))

    fig = plt.figure(figsize=(FULL_WIDTH, 160 * MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.10)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    fig.subplots_adjust(left=0.205, right=0.978, top=0.92, bottom=0.105, wspace=0.15)

    for i in range(len(order)):
        if i % 2 == 0:
            for ax in (ax1, ax2):
                ax.axhspan(i - 0.47, i + 0.47, color=COLORS["band"], zorder=0)

    for path in PATH_ORDER:
        sub = q[q["path_b"] == path].set_index("phenotype_id").loc[order]
        y = ybase + offsets[path]
        x = sub["jaccard"].to_numpy()
        xerr = np.vstack(
            [x - sub["jaccard_ci_low"].to_numpy(), sub["jaccard_ci_high"].to_numpy() - x]
        )
        ax1.errorbar(
            x,
            y,
            xerr=xerr,
            fmt=PATH_MARKER[path],
            ms=3.8,
            color=COLORS[path],
            mec="white",
            mew=0.35,
            ecolor=COLORS[path],
            elinewidth=0.75,
            capsize=1.3,
            capthick=0.7,
            zorder=3,
        )
        ax2.scatter(
            sub["log2_size_ratio"],
            y,
            s=18,
            marker=PATH_MARKER[path],
            facecolor=COLORS[path],
            edgecolor="white",
            linewidth=0.35,
            zorder=3,
        )

    ax1.axvline(0.90, color=COLORS["muted"], linestyle=(0, (3, 2)), linewidth=0.8)
    ax1.text(0.90, -1.08, "0.90", ha="center", va="bottom", fontsize=6.2, color=COLORS["muted"])
    ax1.set_xlim(0.28, 1.012)
    ax1.set_xticks([0.3, 0.5, 0.7, 0.9, 1.0])
    ax1.set_xlabel("Jaccard index vs native cohort (95% CI)")
    ax1.set_title("Admission-set agreement", loc="left", pad=8)
    ax1.set_yticks(ybase)
    ax1.set_yticklabels([PHENO_SHORT[p] for p in order])
    ax1.set_ylim(len(order) - 0.45, -0.72)
    clean_axis(ax1, "x")
    panel_label(ax1, "a", x=-0.08, y=1.01)

    ax2.axvline(0, color=COLORS["muted"], linewidth=0.8)
    ratio_ticks = np.array([0.5, 1.0, 2.0, 3.0])
    ax2.set_xticks(np.log2(ratio_ticks), ["0.5×", "1×", "2×", "3×"])
    ax2.set_xlim(-1.05, 1.78)
    ax2.set_xlabel("Alternative/native cohort size")
    ax2.set_title("Cohort-size shift", loc="left", pad=8)
    ax2.tick_params(axis="y", left=False, labelleft=False)
    clean_axis(ax2, "x")
    panel_label(ax2, "b", x=-0.08, y=1.01)

    fig.legend(
        handles=path_handles(),
        loc="upper center",
        bbox_to_anchor=(0.60, 0.99),
        ncol=4,
        columnspacing=1.0,
        handletextpad=0.35,
    )
    fig.text(
        0.978,
        0.012,
        "MIMIC-IV; admission-level cohorts",
        ha="right",
        va="bottom",
        fontsize=6.0,
        color=COLORS["muted"],
    )

    q.sort_values(["phenotype_id", "path_b"]).to_csv(srcdir / "Fig1_source_data.csv", index=False)
    save_figure(fig, outdir, "Fig1_mapping_landscape", "Mapping-dependent cohort instability across 19 phenotypes")


def _outcome_panel_data(data: dict[str, pd.DataFrame]) -> pd.DataFrame:
    effects = data["effects"].copy()
    focus = ["i_stroke", "copd", "ami", "ckd", "hf"]
    measures = ["hospital_mortality", "hospital_los_days", "readmission_30d"]
    q = effects[
        effects["phenotype_id"].isin(focus)
        & effects["path"].isin(PATH_ORDER)
        & effects["measure"].isin(measures)
    ].copy()
    proportion = q["measure"].isin(["hospital_mortality", "readmission_30d"])
    q.loc[proportion, ["difference_path_minus_native", "ci_low", "ci_high"]] *= 100.0

    smd = data["smd"].copy()
    smd = smd[smd["phenotype_id"].isin(focus) & smd["path"].isin(PATH_ORDER)].copy()
    smd["abs_smd"] = smd["smd_vs_native"].abs()
    max_smd = (
        smd.groupby(["phenotype_id", "path"], as_index=False)["abs_smd"]
        .max()
        .rename(columns={"abs_smd": "maximum_absolute_smd"})
    )
    q = q.merge(max_smd, on=["phenotype_id", "path"], how="left", validate="many_to_one")
    return q


def figure2_downstream(data: dict[str, pd.DataFrame], outdir: Path, srcdir: Path) -> None:
    q = _outcome_panel_data(data)
    focus = ["i_stroke", "copd", "ami", "ckd", "hf"]
    group_labels = {
        "i_stroke": "Ischemic stroke",
        "copd": "COPD",
        "ami": "AMI (high overlap)",
        "ckd": "CKD (high overlap)",
        "hf": "HF (high overlap)",
    }

    rows: list[tuple[str, str, float]] = []
    y = 0.0
    group_centers: dict[str, float] = {}
    group_bounds: dict[str, tuple[float, float]] = {}
    for pid in focus:
        start = y
        for path in PATH_ORDER:
            rows.append((pid, path, y))
            y += 1.0
        end = y - 1.0
        group_centers[pid] = (start + end) / 2
        group_bounds[pid] = (start - 0.45, end + 0.45)
        y += 0.75
    row_lookup = {(pid, path): ypos for pid, path, ypos in rows}

    specs = [
        ("hospital_mortality", "Hospital mortality\nDifference (percentage points)", "difference_path_minus_native"),
        ("hospital_los_days", "Hospital length of stay\nDifference (days)", "difference_path_minus_native"),
        ("readmission_30d", "30-day readmission\nDifference (percentage points)", "difference_path_minus_native"),
        ("maximum_absolute_smd", "Maximum absolute\nstandardized difference", "maximum_absolute_smd"),
    ]

    fig, axes_grid = plt.subplots(2, 2, figsize=(FULL_WIDTH, 190 * MM), sharey=True)
    axes = axes_grid.ravel()
    fig.subplots_adjust(left=0.245, right=0.970, top=0.91, bottom=0.085, hspace=0.30, wspace=0.22)

    for ax in axes:
        for gi, pid in enumerate(focus):
            lo, hi = group_bounds[pid]
            if gi % 2 == 0:
                ax.axhspan(lo, hi, color=COLORS["band"], zorder=0)
        ax.set_ylim(y - 0.5, -0.65)
        clean_axis(ax, "x")

    for col, (measure, title, value_col) in enumerate(specs):
        ax = axes[col]
        if measure != "maximum_absolute_smd":
            sub = q[q["measure"] == measure]
            for r in sub.itertuples(index=False):
                ypos = row_lookup[(r.phenotype_id, r.path)]
                value = getattr(r, value_col)
                ax.errorbar(
                    value,
                    ypos,
                    xerr=np.array([[value - r.ci_low], [r.ci_high - value]]),
                    fmt=PATH_MARKER[r.path],
                    ms=3.8,
                    color=COLORS[r.path],
                    mec="white",
                    mew=0.35,
                    ecolor=COLORS[r.path],
                    elinewidth=0.8,
                    capsize=1.4,
                    capthick=0.7,
                    zorder=3,
                )
            all_lows = sub["ci_low"].to_numpy()
            all_highs = sub["ci_high"].to_numpy()
            lo = min(all_lows.min(), 0.0)
            hi = max(all_highs.max(), 0.0)
            pad = max((hi - lo) * 0.12, 0.02)
            ax.set_xlim(lo - pad, hi + pad)
            ax.axvline(0, color=COLORS["muted"], linewidth=0.75)
        else:
            sub = q[["phenotype_id", "path", "maximum_absolute_smd"]].drop_duplicates()
            for r in sub.itertuples(index=False):
                ypos = row_lookup[(r.phenotype_id, r.path)]
                ax.scatter(
                    r.maximum_absolute_smd,
                    ypos,
                    s=18,
                    marker=PATH_MARKER[r.path],
                    facecolor=COLORS[r.path],
                    edgecolor="white",
                    linewidth=0.35,
                    zorder=3,
                )
            xmax = max(0.20, sub["maximum_absolute_smd"].max() * 1.12)
            ax.set_xlim(-0.006, xmax)
            ax.set_xticks([0, .05, .10, .15, .20])
            ax.axvline(0.10, color=COLORS["muted"], linestyle=(0, (3, 2)), linewidth=0.75)
            ax.text(0.10, -0.58, "0.10", ha="center", va="bottom", fontsize=5.8, color=COLORS["muted"])
        ax.set_title(title, pad=9)
        ax.set_xlabel("Path minus native" if measure != "maximum_absolute_smd" else "Absolute SMD")
        panel_label(ax, chr(ord("a") + col), x=-0.08, y=1.02)

    tick_positions = [row_lookup[(pid, p)] for pid in focus for p in PATH_ORDER]
    tick_labels = [PATH_SHORT[p] for _pid in focus for p in PATH_ORDER]
    for ax in (axes[0], axes[2]):
        ax.set_yticks(tick_positions)
        ax.set_yticklabels(tick_labels)
        ax.tick_params(axis="y", pad=2)
        for pid in focus:
            center = group_centers[pid]
            ax.text(
                -0.34,
                center,
                group_labels[pid],
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="center",
                fontsize=6.2,
                fontweight="semibold" if pid in ["i_stroke", "copd"] else "normal",
                clip_on=False,
            )
    for ax in (axes[1], axes[3]):
        ax.tick_params(axis="y", left=False, labelleft=False)

    fig.legend(
        handles=path_handles(),
        loc="upper center",
        bbox_to_anchor=(0.63, 0.982),
        ncol=4,
        columnspacing=1.1,
        handletextpad=0.35,
    )
    fig.text(
        0.985,
        0.010,
        "Error bars: overlap-aware, patient-clustered 95% CIs; SMDs are descriptive",
        ha="right",
        fontsize=5.8,
        color=COLORS["muted"],
    )

    q.sort_values(["phenotype_id", "path", "measure"]).to_csv(srcdir / "Fig3_source_data.csv", index=False)
    save_figure(fig, outdir, "Fig3_downstream_clinical_impact", "Downstream cohort-level estimate shifts versus native definitions")


def _smart_p(p: float) -> str:
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"


def figure3_mechanism(data: dict[str, pd.DataFrame], outdir: Path, srcdir: Path) -> None:
    tax = data["taxonomy"].copy()
    assoc = data["association"].copy()
    resources = ["gem_forward", "phecode", "ccsr"]
    resource_titles = {"gem_forward": "GEM-forward", "phecode": "phecodeX", "ccsr": "CCSR"}

    fig = plt.figure(figsize=(FULL_WIDTH, 140 * MM))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.2, 0.92], hspace=0.52, wspace=0.34)
    top_axes = [fig.add_subplot(gs[0, i]) for i in range(3)]
    ax_coef = fig.add_subplot(gs[1, :])
    fig.subplots_adjust(left=0.175, right=0.985, top=0.92, bottom=0.18)

    for i, (ax, resource) in enumerate(zip(top_axes, resources)):
        sub = tax[tax["resource"] == resource].copy()
        x = sub["semantic_change_rate"] * 100
        y = sub["instability"] * 100
        ax.scatter(
            x,
            y,
            s=24,
            facecolor=COLORS[resource],
            edgecolor="white",
            linewidth=0.45,
            alpha=0.9,
            zorder=3,
        )
        arow = assoc[(assoc["resource"] == resource) & (assoc["predictor"] == "semantic_change_rate")].iloc[0]
        ax.text(
            0.03,
            0.96,
            f"Spearman ρ = {arow.spearman_rho:.2f}\nBH q = {_smart_p(arow.p_value_bh)}",
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=6.4,
            color=COLORS["ink"],
        )
        xpad = max(3.0, float(x.max()) * 0.10)
        ypad = max(3.0, float(y.max()) * 0.12)
        ax.set_xlim(min(-1.0, float(x.min()) - xpad * 0.25), float(x.max()) + xpad)
        ax.set_ylim(min(-1.0, float(y.min()) - ypad * 0.25), float(y.max()) + ypad)
        label_rows = sub.nlargest(3, "instability").sort_values("instability", ascending=False)
        compact_names = {
            "mdd": "MDD",
            "i_stroke": "Stroke",
            "copd": "COPD",
            "pe": "PE",
            "crc": "CRC",
            "gi_bleed": "GI bleed",
            "cirrhosis": "Cirrhosis",
            "ckd": "CKD",
        }
        offsets_by_resource = {
            "gem_forward": [(-6, -9), (6, 7), (-6, 8)],
            "phecode": [(-7, 11), (-7, -11), (-7, -5)],
            "ccsr": [(-7, 4), (6, -9), (-7, -7)],
        }
        offsets = offsets_by_resource[resource]
        for j, r in enumerate(label_rows.itertuples(index=False)):
            dx, dy = offsets[j]
            ha = "right" if dx < 0 else "left"
            annotation = ax.annotate(
                compact_names.get(r.phenotype_id, PHENO_SHORT[r.phenotype_id]),
                (r.semantic_change_rate * 100, r.instability * 100),
                xytext=(dx, dy),
                textcoords="offset points",
                ha=ha,
                va="center",
                fontsize=6.0,
                arrowprops=dict(arrowstyle="-", color=COLORS["muted"], lw=0.45),
            )
            annotation.set_clip_on(True)
        outlier_offsets = {
            "phecode": (-6, 12),
            "ccsr": (-6, 12),
        }
        if resource in outlier_offsets:
            ckd_rows = sub[sub["phenotype_id"] == "ckd"]
            if not ckd_rows.empty and "ckd" not in set(label_rows["phenotype_id"]):
                r_ckd = ckd_rows.iloc[0]
                dx, dy = outlier_offsets[resource]
                annotation = ax.annotate(
                    compact_names["ckd"],
                    (r_ckd.semantic_change_rate * 100, r_ckd.instability * 100),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    ha="right",
                    va="bottom",
                    fontsize=6.0,
                    arrowprops=dict(arrowstyle="-", color=COLORS["muted"], lw=0.45),
                )
                annotation.set_clip_on(True)
        ax.set_title(resource_titles[resource], pad=6)
        ax.set_xlabel("Semantic-change rate (%)")
        if i == 0:
            ax.set_ylabel("Cohort instability, 1 − Jaccard (%)")
        clean_axis(ax, "both")
        panel_label(ax, chr(ord("a") + i), x=-0.08, y=1.02)

    predictor_order = [
        "semantic_change_rate",
        "branching_or_unmapped_rate",
        "out_degree_weighted_mean",
    ]
    predictor_labels = {
        "semantic_change_rate": "Semantic-change rate",
        "branching_or_unmapped_rate": "Branching/unmapped rate",
        "out_degree_weighted_mean": "Mean out-degree",
    }
    ypos = np.arange(3)
    offsets = {"gem_forward": -0.18, "phecode": 0.0, "ccsr": 0.18}
    for resource in resources:
        sub = assoc[assoc["resource"] == resource].set_index("predictor").loc[predictor_order]
        for yi, r in zip(ypos + offsets[resource], sub.itertuples()):
            significant = r.p_value_bh < 0.05
            ax_coef.scatter(
                r.spearman_rho,
                yi,
                s=32,
                marker=PATH_MARKER[resource],
                facecolor=COLORS[resource] if significant else "white",
                edgecolor=COLORS[resource],
                linewidth=0.9,
                zorder=3,
            )
    ax_coef.axvline(0, color=COLORS["muted"], linewidth=0.75)
    ax_coef.set_xlim(-0.48, 1.0)
    ax_coef.set_xticks([-0.4, 0.0, 0.4, 0.8])
    ax_coef.set_yticks(ypos, [predictor_labels[p] for p in predictor_order])
    ax_coef.invert_yaxis()
    ax_coef.set_xlabel("Spearman correlation with cohort instability")
    ax_coef.set_title("Exploratory audit correlates of cohort instability", loc="left", pad=8)
    clean_axis(ax_coef, "x")
    panel_label(ax_coef, "d", x=-0.07, y=1.02)
    legend = [
        Line2D([0], [0], marker=PATH_MARKER[k], linestyle="none", markersize=4.7, markerfacecolor=COLORS[k], markeredgecolor="white", label=resource_titles[k])
        for k in resources
    ]
    legend += [
        Line2D([0], [0], marker="o", linestyle="none", markersize=4.7, markerfacecolor=COLORS["muted"], markeredgecolor=COLORS["muted"], label="BH q < 0.05"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=4.7, markerfacecolor="white", markeredgecolor=COLORS["muted"], label="BH q ≥ 0.05"),
    ]
    ax_coef.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.52, -0.24), ncol=5, columnspacing=0.9, handletextpad=0.3)
    ax_coef.text(0.995, 0.04, "n = 19 phenotypes per resource", transform=ax_coef.transAxes, ha="right", va="bottom", fontsize=6.0, color=COLORS["muted"])

    tax.to_csv(srcdir / "Fig2_scatter_source_data.csv", index=False)
    assoc.to_csv(srcdir / "Fig2_association_source_data.csv", index=False)
    save_figure(fig, outdir, "Fig2_disagreement_mechanisms", "Exploratory structural and semantic audit correlates of cohort instability")


def _stroke_code_tick_label(code: str, title: str) -> str:
    labels = {
        "43310": "433.10\nCarotid stenosis",
        "43330": "433.30\nMultiple precerebral stenosis",
        "43320": "433.20\nVertebral stenosis",
        "43490": "434.90\nCerebral artery occlusion",
        "43300": "433.00\nBasilar stenosis",
        "I69354": "I69.354 (left non-dominant)\nHemiplegia/hemiparesis",
        "I69351": "I69.351 (right dominant)\nHemiplegia/hemiparesis",
        "I69398": "I69.398\nOther sequelae",
        "I69320": "I69.320\nAphasia",
        "I69392": "I69.392\nFacial weakness",
    }
    if code in labels:
        return labels[code]
    formatted_code = f"{code[:3]}.{code[3:]}" if "." not in code and len(code) > 3 else code
    return f"{formatted_code}\n{textwrap.shorten(str(title), width=31, placeholder='…')}"


def figure4_stroke(data: dict[str, pd.DataFrame], outdir: Path, srcdir: Path) -> None:
    sens = data["sensitivity"].copy()
    codes = data["stroke_codes"].copy()
    era_order = ["overall", "9", "10"]
    era_labels = ["Overall", "ICD-9 era", "ICD-10 era"]

    fig = plt.figure(figsize=(FULL_WIDTH, 190 * MM))
    top_axes = [fig.add_axes([0.10, 0.75, 0.38, 0.18]), fig.add_axes([0.60, 0.75, 0.38, 0.18])]
    bottom_axes = [fig.add_axes([0.21, 0.40, 0.77, 0.20]), fig.add_axes([0.21, 0.09, 0.77, 0.20])]

    comparison_specs = [
        ("gem_forward", "Native vs GEM-forward"),
        ("phecode", "Native vs phecodeX"),
    ]
    for idx, (ax, (path, title)) in enumerate(zip(top_axes, comparison_specs)):
        before = (
            sens[(sens["analysis"] == "baseline_reference") & (sens["path_b"] == path)]
            .set_index("era")
            .loc[era_order]
        )
        after = (
            sens[(sens["analysis"] == "reviewer_sensitivity") & (sens["path_b"] == path)]
            .set_index("era")
            .loc[era_order]
        )
        x = np.arange(3)
        for xi, b, a in zip(x, before["jaccard"], after["jaccard"]):
            ax.plot([xi, xi], [b, a], color=COLORS["grid"], linewidth=1.4, zorder=1)
        ax.scatter(x - 0.055, before["jaccard"], s=28, color=COLORS["native"], marker="o", edgecolor="white", linewidth=0.4, zorder=3, label="Original native definition")
        ax.scatter(x + 0.055, after["jaccard"], s=30, color=COLORS["shared"], marker="D", edgecolor="white", linewidth=0.4, zorder=3, label="Native excluding ICD-9 433.10")
        for xi, b, a in zip(x, before["jaccard"], after["jaccard"]):
            if abs(a - b) >= 0.015:
                if xi == 0:
                    ax.text(xi + 0.08, b - 0.035, f"{b:.2f}", ha="left", va="top", fontsize=5.8, color=COLORS["native"])
                else:
                    ax.text(xi - 0.08, b - 0.035, f"{b:.2f}", ha="right", va="top", fontsize=5.8, color=COLORS["native"])
                ax.text(xi + 0.08, a + 0.025, f"{a:.2f}", ha="left", va="bottom", fontsize=5.8, color=COLORS["shared"])
        ax.set_xticks(x, era_labels)
        ax.set_ylim(0.46, 1.04)
        ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        ax.set_title(title, loc="left", pad=7)
        if idx == 0:
            ax.set_ylabel("Jaccard index")
        clean_axis(ax, "y")
        panel_label(ax, chr(ord("a") + idx), x=-0.10, y=1.02)
    fig.text(
        0.10,
        0.695,
        "Excluding 433.10: 12,017 → 10,103 native admissions",
        fontsize=5.8,
        color=COLORS["muted"],
        va="bottom",
        ha="left",
    )
    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COLORS["native"], markeredgecolor="white", markersize=5, label="Original native definition"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=COLORS["shared"], markeredgecolor="white", markersize=5, label="Native excluding ICD-9 433.10"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.50, 0.982), ncol=2, columnspacing=1.3, handletextpad=0.35)

    code_specs = [
        (
            "only_native",
            COLORS["loss"],
            "Admissions unique to native",
            "Native-only ICD-9-CM codes without mention of infarction",
        ),
        (
            "only_phecode",
            COLORS["phecode"],
            "Admissions unique to phecodeX",
            "phecodeX-only ICD-10-CM post-infarction sequelae",
        ),
    ]
    selected_codes = []
    for idx, (ax, (partition, color, xlabel, title)) in enumerate(zip(bottom_axes, code_specs)):
        sub = codes[(codes["comparison"] == "native_vs_phecode") & (codes["partition"] == partition)].copy()
        sub = sub.sort_values("n_hadm_with_defining_code", ascending=False).head(5).iloc[::-1]
        selected_codes.append(sub)
        labels = [
            _stroke_code_tick_label(str(r.icd_code), r.long_title)
            for r in sub.itertuples(index=False)
        ]
        y = np.arange(len(sub))
        ax.barh(y, sub["n_hadm_with_defining_code"], color=color, height=0.62, edgecolor="white", linewidth=0.35)
        ax.set_yticks(y, labels)
        ax.tick_params(axis="y", labelsize=5.8)
        xmax = sub["n_hadm_with_defining_code"].max() * 1.24
        ax.set_xlim(0, xmax)
        for yi, value in zip(y, sub["n_hadm_with_defining_code"]):
            ax.text(value + xmax * 0.018, yi, f"{int(value):,}", va="center", fontsize=5.8)
        n_partition = int(sub["n_hadm_in_partition"].iloc[0])
        ax.set_title(f"{title} (partition n = {n_partition:,})", loc="left", pad=7)
        ax.set_xlabel(xlabel)
        clean_axis(ax, "x")
        panel_label(ax, chr(ord("c") + idx), x=-0.045, y=1.02)

    fig.text(
        0.98,
        0.345,
        "Code-level admission counts are non-mutually exclusive",
        ha="right",
        va="center",
        fontsize=5.5,
        color=COLORS["muted"],
    )

    pd.concat(selected_codes, ignore_index=True).to_csv(srcdir / "Fig4_code_source_data.csv", index=False)
    sens.to_csv(srcdir / "Fig4_sensitivity_source_data.csv", index=False)
    save_figure(fig, outdir, "Fig4_stroke_sensitivity_and_drivers", "Stroke definition sensitivity and code-level disagreement drivers")


def figure5_external_validation(eicu_results: Path, outdir: Path, srcdir: Path) -> None:
    """Plot cross-database transportability, site replication, and outcome boundaries."""
    cross_path = eicu_results / "cross_dataset_concordance.csv"
    site_path = eicu_results / "eicu_site_metrics.csv"
    effects_path = eicu_results / "eicu_downstream_effects.csv"
    stats_path = eicu_results / "cross_dataset_statistics.json"
    missing = [str(p) for p in [cross_path, site_path, effects_path, stats_path] if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing eICU external-validation files:\n" + "\n".join(missing))

    cross = pd.read_csv(cross_path)
    site = pd.read_csv(site_path)
    effects = pd.read_csv(effects_path)
    with stats_path.open(encoding="utf-8") as handle:
        stats = json.load(handle)

    require_columns(
        cross,
        ["phenotype_id", "phenotype", "eicu_native_n", "eicu_instability", "mimic_icd9_instability"],
        "cross_dataset_concordance.csv",
    )
    require_columns(
        site,
        ["phenotype_id", "hospitalid", "union", "jaccard", "below_0_90"],
        "eicu_site_metrics.csv",
    )
    require_columns(
        effects,
        ["phenotype_id", "path", "cohort_n", "measure", "difference_path_minus_native", "ci_low", "ci_high"],
        "eicu_downstream_effects.csv",
    )

    cross = cross.copy()
    cross["included_in_primary"] = cross["eicu_native_n"] > 0
    cross["exclusion_reason"] = np.where(cross.included_in_primary, "", "eICU native cohort n = 0")
    cross.sort_values(["included_in_primary", "eicu_instability"], ascending=[False, False]).to_csv(
        srcdir / "Fig5a_cross_dataset_source_data.csv", index=False
    )

    focus_order = ["i_stroke", "copd", "hf", "ckd", "ami"]
    focus_site = site[site.phenotype_id.isin(focus_order)].copy()
    focus_site["display_order"] = focus_site.phenotype_id.map({p: i for i, p in enumerate(focus_order)})
    focus_site.sort_values(["display_order", "hospitalid"]).drop(columns="display_order").to_csv(
        srcdir / "Fig5b_site_source_data.csv", index=False
    )

    outcome_order = ["i_stroke", "copd", "ami"]
    outcome_measures = ["hospital_los_days", "hospital_mortality"]
    outcome = effects[
        (effects.path == "gem_forward")
        & effects.phenotype_id.isin(outcome_order)
        & effects.measure.isin(outcome_measures)
    ].copy()
    native_n = cross.set_index("phenotype_id")["eicu_native_n"]
    outcome["native_cohort_n"] = outcome.phenotype_id.map(native_n).astype(int)
    outcome["display_order"] = outcome.phenotype_id.map({p: i for i, p in enumerate(outcome_order)})
    outcome.sort_values(["measure", "display_order"]).drop(columns="display_order").to_csv(
        srcdir / "Fig5c_outcome_source_data.csv", index=False
    )

    fig = plt.figure(figsize=(FULL_WIDTH, 155 * MM))
    outer = fig.add_gridspec(
        2,
        2,
        height_ratios=[1.0, 1.04],
        width_ratios=[1.08, 0.92],
        left=0.150,
        right=0.985,
        bottom=0.085,
        top=0.955,
        hspace=0.42,
        wspace=0.38,
    )
    ax_a = fig.add_subplot(outer[0, :])
    ax_b = fig.add_subplot(outer[1, 0])
    outcome_grid = outer[1, 1].subgridspec(2, 1, hspace=0.90)
    ax_c1 = fig.add_subplot(outcome_grid[0, 0])
    ax_c2 = fig.add_subplot(outcome_grid[1, 0])

    primary = cross[cross.included_in_primary].copy()
    point_colors = []
    point_sizes = []
    for pid in primary.phenotype_id:
        if pid == "i_stroke":
            point_colors.append(COLORS["stroke"])
            point_sizes.append(42)
        elif pid == "copd":
            point_colors.append(COLORS["copd"])
            point_sizes.append(36)
        elif pid in {"ami", "ckd", "hf"}:
            point_colors.append(COLORS["stable"])
            point_sizes.append(31)
        else:
            point_colors.append(COLORS["other"])
            point_sizes.append(25)
    ax_a.scatter(
        primary.mimic_icd9_instability,
        primary.eicu_instability,
        s=point_sizes,
        c=point_colors,
        edgecolors="white",
        linewidths=0.55,
        alpha=0.96,
        zorder=3,
    )
    lim = (-0.018, 0.505)
    ax_a.plot([0, 0.50], [0, 0.50], color=COLORS["grid"], lw=0.85, ls=(0, (3, 2)), zorder=1)
    ax_a.set_xlim(lim)
    ax_a.set_ylim(lim)
    ax_a.set_xticks(np.arange(0, 0.51, 0.1))
    ax_a.set_yticks(np.arange(0, 0.51, 0.1))
    ax_a.set_xlabel("MIMIC-IV ICD-9-era instability (1 − Jaccard)")
    ax_a.set_ylabel("eICU instability (1 − Jaccard)")
    ax_a.set_title("Phenotype vulnerability is moderately transportable", loc="left", pad=7)
    clean_axis(ax_a, grid_axis=None)
    panel_label(ax_a, "a", x=-0.08, y=1.02)

    label_offsets = {
        "i_stroke": (7, -11),
        "copd": (7, 7),
        "sepsis": (7, 5),
        "crc": (7, -10),
    }
    for pid, (dx, dy) in label_offsets.items():
        row = primary[primary.phenotype_id == pid]
        if row.empty:
            continue
        rr = row.iloc[0]
        label = {"i_stroke": "Ischemic stroke", "copd": "COPD", "sepsis": "Sepsis", "crc": "Colorectal cancer"}[pid]
        color = COLORS["stroke"] if pid == "i_stroke" else COLORS["copd"] if pid == "copd" else COLORS["muted"]
        ax_a.annotate(
            label,
            (rr.mimic_icd9_instability, rr.eicu_instability),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=6.4,
            color=color,
            fontweight="semibold" if pid in {"i_stroke", "copd"} else "normal",
            ha="left",
            va="center",
        )
    ax_a.annotate(
        "AMI, CKD",
        xy=(0.001, 0.001),
        xytext=(0.105, 0.013),
        textcoords="data",
        fontsize=6.2,
        color=COLORS["stable"],
        ha="left",
        va="bottom",
        arrowprops={"arrowstyle": "-", "color": COLORS["stable"], "lw": 0.65},
    )

    sens = stats["sensitivity_excluding_zero_native_eicu"]["like_for_like_icd9"]
    all_result = stats["like_for_like_icd9"]
    ax_a.text(
        0.985,
        0.145,
        f"Spearman ρ = {sens['spearman_rho']:.2f}, P = {sens['p_value']:.3f}; n = 18",
        transform=ax_a.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.9,
        fontweight="semibold",
        color=COLORS["ink"],
    )
    ax_a.text(
        0.985,
        0.065,
        f"Sensitivity including MDD: ρ = {all_result['spearman_rho']:.2f}, P = {all_result['p_value']:.3f}",
        transform=ax_a.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.0,
        color=COLORS["muted"],
    )

    site_colors = {
        "i_stroke": COLORS["stroke"],
        "copd": COLORS["copd"],
        "hf": COLORS["stable"],
        "ckd": COLORS["stable"],
        "ami": COLORS["stable"],
    }
    site_labels = {
        "i_stroke": "Ischemic stroke",
        "copd": "COPD",
        "hf": "Heart failure",
        "ckd": "CKD",
        "ami": "AMI",
    }
    y_positions = np.arange(len(focus_order))[::-1]
    y_ticklabels = []
    for y, pid in zip(y_positions, focus_order):
        values = focus_site.loc[focus_site.phenotype_id == pid, "jaccard"].to_numpy(dtype=float)
        hospital_ids = focus_site.loc[focus_site.phenotype_id == pid, "hospitalid"].to_numpy(dtype=np.int64)
        jitter = ((((hospital_ids * 2654435761) % 1000) / 999.0) - 0.5) * 0.23
        color = site_colors[pid]
        ax_b.scatter(values, y + jitter, s=8.5, color=color, alpha=0.46, edgecolors="none", zorder=2)
        q1, med, q3 = np.quantile(values, [0.25, 0.50, 0.75])
        ax_b.plot([q1, q3], [y, y], color=COLORS["ink"], lw=2.2, solid_capstyle="round", zorder=4)
        ax_b.plot(med, y, marker="|", ms=8, mew=1.15, color="white", zorder=5)
        ax_b.plot(med, y, marker="o", ms=3.1, color=COLORS["ink"], zorder=6)
        y_ticklabels.append(f"{site_labels[pid]}  (n={len(values)})")
    ax_b.axvline(0.90, color=COLORS["muted"], lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax_b.text(
        0.898,
        0.055,
        "0.90",
        transform=ax_b.get_xaxis_transform(),
        color=COLORS["muted"],
        fontsize=6.1,
        ha="right",
        va="bottom",
    )
    ax_b.set_xlim(0.18, 1.015)
    ax_b.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax_b.set_yticks(y_positions)
    ax_b.set_yticklabels(y_ticklabels)
    ax_b.set_xlabel("Hospital-level Jaccard index")
    ax_b.set_title("Stroke disagreement replicates across eICU hospitals", loc="left", pad=7)
    clean_axis(ax_b, grid_axis="x")
    panel_label(ax_b, "b", x=-0.08, y=1.02)
    stroke_values = focus_site.loc[focus_site.phenotype_id == "i_stroke", "jaccard"]
    stroke_below = int((stroke_values < 0.90).sum())
    ax_b.text(
        0.205,
        y_positions[0] - 0.32,
        f"median {stroke_values.median():.2f}; {stroke_below}/{len(stroke_values)} hospitals <0.90",
        color=COLORS["stroke"],
        fontsize=6.2,
        fontweight="semibold",
        ha="left",
        va="top",
    )

    effect_colors = [COLORS["stroke"], COLORS["copd"], COLORS["stable"]]
    outcome_labels = {"i_stroke": "Stroke", "copd": "COPD", "ami": "AMI"}
    for ax, measure, xlabel, scale in [
        (ax_c1, "hospital_los_days", "Hospital LOS difference (days)", 1.0),
        (ax_c2, "hospital_mortality", "Mortality difference (percentage points)", 100.0),
    ]:
        subset = outcome[outcome.measure == measure].set_index("phenotype_id").loc[outcome_order].reset_index()
        yy = np.arange(len(outcome_order))[::-1]
        estimates = subset.difference_path_minus_native.to_numpy(dtype=float) * scale
        lows = subset.ci_low.to_numpy(dtype=float) * scale
        highs = subset.ci_high.to_numpy(dtype=float) * scale
        for yi, est, lo, hi, color in zip(yy, estimates, lows, highs, effect_colors):
            ax.plot([lo, hi], [yi, yi], color=color, lw=1.35, solid_capstyle="round")
            ax.plot(est, yi, marker="o", ms=4.0, color=color, markeredgecolor="white", markeredgewidth=0.45)
        ax.axvline(0, color=COLORS["muted"], lw=0.75, ls=(0, (3, 2)))
        ax.set_yticks(yy)
        ax.set_yticklabels([outcome_labels[p] for p in outcome_order])
        ax.set_xlabel(xlabel, fontsize=6.2, labelpad=3)
        clean_axis(ax, grid_axis="x")
        ax.tick_params(axis="both", labelsize=6.2)
        ax.margins(y=0.28)
    ax_c1.set_title("No clear endpoint shifts", loc="left", y=1.12, pad=0)
    panel_label(ax_c1, "c", x=-0.10, y=1.12)
    ax_c1.text(
        0.99,
        0.98,
        "Both panels: GEM-forward − native (95% CI)",
        transform=ax_c1.transAxes,
        ha="right",
        va="top",
        fontsize=5.4,
        color=COLORS["muted"],
    )

    save_figure(
        fig,
        outdir,
        "Fig5_eicu_external_validation",
        "Cross-database and multicentre eICU external validation",
    )


def supplementary1_era_heatmaps(data: dict[str, pd.DataFrame], outdir: Path, srcdir: Path) -> None:
    df = data["mapping"]
    q = df[(df["path_a"] == "native") & (df["path_b"].isin(PATH_ORDER))].copy()
    min_order = (
        q[q["stratum"] == "overall"].groupby("phenotype_id")["jaccard"].min().sort_values().index.tolist()
    )
    strata = ["overall", "icd9", "icd10"]
    titles = ["Overall", "ICD-9 era", "ICD-10 era"]
    cmap = LinearSegmentedColormap.from_list("agreement", ["#A50026", "#FEE08B", "#E8F4F8", "#0072B2"])

    fig, axes = plt.subplots(1, 3, figsize=(FULL_WIDTH, 153 * MM), sharey=True)
    fig.subplots_adjust(left=0.205, right=0.89, top=0.93, bottom=0.12, wspace=0.16)
    im = None
    for i, (ax, stratum, title) in enumerate(zip(axes, strata, titles)):
        mat = (
            q[q["stratum"] == stratum]
            .pivot(index="phenotype_id", columns="path_b", values="jaccard")
            .reindex(index=min_order, columns=PATH_ORDER)
        )
        if mat.isna().any().any():
            raise ValueError(f"Missing cells in {stratum} Jaccard heatmap")
        im = ax.imshow(mat.to_numpy(), aspect="auto", cmap=cmap, vmin=0.0, vmax=1.0, interpolation="nearest")
        ax.set_xticks(np.arange(4), ["GEM-fwd", "GEM-BU", "phecodeX", "CCSR"], rotation=45, ha="right", rotation_mode="anchor")
        ax.set_title(title, pad=7)
        ax.tick_params(length=0)
        if i == 0:
            ax.set_yticks(np.arange(len(min_order)), [PHENO_SHORT[p] for p in min_order])
        for spine in ax.spines.values():
            spine.set_visible(False)
        panel_label(ax, chr(ord("a") + i), x=-0.08, y=1.01)
    cbar_ax = fig.add_axes([0.905, 0.18, 0.012, 0.67])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label("Jaccard index vs native")
    cbar.outline.set_linewidth(0.55)
    q.sort_values(["stratum", "phenotype_id", "path_b"]).to_csv(srcdir / "FigS1_source_data.csv", index=False)
    save_figure(fig, outdir, "FigS1_era_stratified_agreement", "Era-stratified mapping agreement across all phenotypes")


def supplementary2_smd_heatmap(data: dict[str, pd.DataFrame], outdir: Path, srcdir: Path) -> None:
    smd = data["smd"].copy()
    focus = ["i_stroke", "copd", "ami", "ckd", "hf"]
    row_order = [(pid, path) for pid in focus for path in PATH_ORDER]
    smd["feature"] = smd["measure"]
    race = smd["measure"] == "race_group"
    smd.loc[race, "feature"] = "race: " + smd.loc[race, "level"].astype(str).str.replace("_", " ")
    feature_order = [
        "age",
        "diagnosis_count",
        "charlson_quan",
        "hospital_los_days",
        "female",
        "icu_admission",
        "hospital_mortality",
        "icu_mortality",
        "readmission_30d",
        "race: White",
        "race: Black",
        "race: Hispanic or Latino",
        "race: Asian",
        "race: Other or unknown",
    ]
    idx = pd.MultiIndex.from_tuples(row_order, names=["phenotype_id", "path"])
    mat = smd.pivot_table(index=["phenotype_id", "path"], columns="feature", values="smd_vs_native", aggfunc="first").reindex(index=idx, columns=feature_order)
    if mat.isna().any().any():
        raise ValueError("Missing cells in standardized-difference heatmap")
    vmax = max(0.18, float(np.nanmax(np.abs(mat.to_numpy()))))
    cmap = LinearSegmentedColormap.from_list("smd", ["#2166AC", "#F7F7F7", "#B2182B"])
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)

    fig, ax = plt.subplots(figsize=(FULL_WIDTH, 128 * MM))
    fig.subplots_adjust(left=0.23, right=0.89, top=0.84, bottom=0.21)
    im = ax.imshow(mat.to_numpy(), aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_xticks(np.arange(len(feature_order)), [
        "Age", "Diagnosis\ncount", "Charlson\nindex", "Hospital\nLOS", "Female", "ICU\nadmission", "Hospital\nmortality", "ICU\nmortality", "30-day\nreadmission", "White", "Black", "Hispanic/\nLatino", "Asian", "Other/\nunknown"
    ], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(len(row_order)), [PATH_SHORT[p] for _pid, p in row_order])
    ax.tick_params(length=0)
    for gi, pid in enumerate(focus):
        center = gi * 4 + 1.5
        group_name = {"ami": "AMI", "ckd": "CKD", "hf": "Heart failure"}.get(pid, PHENO_SHORT[pid])
        ax.text(-0.14, center, group_name, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5, fontweight="semibold" if pid in ["i_stroke", "copd"] else "normal", clip_on=False)
        if gi > 0:
            ax.axhline(gi * 4 - 0.5, color="white", linewidth=1.8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("Standardized differences in cohort characteristics and outcomes relative to native definitions", loc="left", pad=10)
    cbar_ax = fig.add_axes([0.91, 0.23, 0.014, 0.57])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label("Standardized difference")
    cbar.outline.set_linewidth(0.55)
    fig.text(
        0.22,
        0.955,
        "Blue: lower   White: near zero (no missing cells)   Red: higher in alternative cohort",
        fontsize=6.2,
        color=COLORS["muted"],
        ha="left",
    )
    smd.sort_values(["phenotype_id", "path", "measure", "level"]).to_csv(srcdir / "FigS2_source_data.csv", index=False)
    save_figure(fig, outdir, "FigS2_full_standardized_differences", "Full standardized-difference profile for downstream comparison cohorts")


def write_manifest(outdir: Path, srcdir: Path) -> None:
    records = [
        ("Fig1_mapping_landscape", "Main", "Overall admission-set agreement and cohort-size shift across 19 phenotypes", "pairwise_mapping_metrics.csv"),
        ("Fig2_disagreement_mechanisms", "Main", "Exploratory structural/semantic associations, BH-adjusted", "taxonomy_instability_data.csv; taxonomy_instability_association_bh_fdr.csv"),
        ("Fig3_downstream_clinical_impact", "Main", "Patient-clustered clinical contrasts and descriptive standardized differences", "focus_clustered_effects.csv; downstream_smd_vs_native.csv"),
        ("Fig4_stroke_sensitivity_and_drivers", "Main", "Stroke boundary sensitivity and residual grouping differences", "stroke_boundary_metrics.csv; stroke_boundary_code_drivers.csv"),
        ("Fig5_eicu_external_validation", "Main", "Definition-conditional cross-database replication and clustered endpoints", "cross_dataset_concordance.csv; stroke_boundary_rank_sensitivity.csv; stroke_boundary_site_metrics.csv; focus_clustered_effects.csv"),
        ("FigS1_era_stratified_agreement", "Supplement", "Era-stratified agreement for all phenotype-path combinations", "pairwise_mapping_metrics.csv"),
        ("FigS2_full_standardized_differences", "Supplement", "Full standardized-difference heatmap", "downstream_smd_vs_native.csv"),
    ]
    manifest = pd.DataFrame(records, columns=["figure", "placement", "claim", "input"])
    manifest["formats"] = "PDF; SVG; TIFF (600 dpi); PNG (300 dpi)"
    manifest["source_data_directory"] = "source_data/"
    manifest.to_csv(outdir.parent / "figure_manifest.csv", index=False)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", type=Path, required=True, help="Frozen ijmi_extensions/results directory")
    parser.add_argument("--legacy-results", type=Path, required=True, help="Existing output directory containing stroke code dissection")
    parser.add_argument("--eicu-results", type=Path, required=True, help="Frozen eICU external-validation results directory")
    parser.add_argument("--output", type=Path, required=True, help="Figure package directory")
    parser.add_argument("--boundary-results", type=Path, required=True, help="Post hoc stroke boundary aggregate results")
    parser.add_argument("--audit-results", type=Path, required=True, help="Scope and five-focus cluster aggregate results")
    parser.add_argument("--only", choices=["all", "fig2", "fig3", "r2"], default="all", help="Generate all figures, only Fig2, only Fig3, or Round-2 updated figures (Fig1, Fig2, Fig5)")
    args = parser.parse_args()

    set_style()
    generated = args.output / "generated"
    source_data = args.output / "source_data"
    generated.mkdir(parents=True, exist_ok=True)
    source_data.mkdir(parents=True, exist_ok=True)
    data = load_inputs(args.results, args.legacy_results)
    clustered = pd.read_csv(args.audit_results / "focus_clustered_effects.csv")
    data["effects"] = clustered[(clustered.dataset == "MIMIC") & (clustered.variance == "patient")].rename(columns={"difference": "difference_path_minus_native"})

    if args.only == "fig2":
        figure3_mechanism(data, generated, source_data)
        print(f"Wrote Fig2_disagreement_mechanisms to {generated}")
        return

    if args.only == "fig3":
        figure2_downstream(data, generated, source_data)
        print(f"Wrote Fig3_downstream_clinical_impact to {generated}")
        return

    if args.only == "r2":
        figure1_mapping_landscape(data, generated, source_data)
        figure3_mechanism(data, generated, source_data)
        from revision_panels import figures
        figures(args.boundary_results, args.audit_results, args.eicu_results, generated, source_data,
                (COLORS, FULL_WIDTH, MM, clean_axis, panel_label, save_figure), only_fig5=True)
        write_manifest(generated, source_data)
        print(f"Wrote Round-2 updated figures (Fig1, Fig2, Fig5) to {generated}")
        return

    figure1_mapping_landscape(data, generated, source_data)
    figure2_downstream(data, generated, source_data)
    figure3_mechanism(data, generated, source_data)
    from revision_panels import figures
    figures(args.boundary_results, args.audit_results, args.eicu_results, generated, source_data,
            (COLORS, FULL_WIDTH, MM, clean_axis, panel_label, save_figure))
    supplementary1_era_heatmaps(data, generated, source_data)
    supplementary2_smd_heatmap(data, generated, source_data)
    write_manifest(generated, source_data)

    print(f"Wrote 7 figures to {generated}")


if __name__ == "__main__":
    main()
