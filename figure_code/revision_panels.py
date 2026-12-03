"""Boundary-aware figure panels derived exclusively from aggregate results."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


DEFINITIONS = ["legacy_broad", "exclude_43310", "infarction_specific", "infarction_plus_436_fixed_target"]
LABELS = {"legacy_broad": "Original", "exclude_43310": "Exclude 433.10",
          "infarction_specific": "Infarction-specific", "infarction_plus_436_fixed_target": "Specific + 436"}


def figures(boundary: Path, audit: Path, external: Path, outdir: Path, srcdir: Path, style, only_fig5: bool = False):
    C, W, MM, clean, tag, save = style
    metrics = pd.read_csv(boundary / "stroke_boundary_metrics.csv")
    drivers = pd.read_csv(boundary / "stroke_boundary_code_drivers.csv", dtype={"code": str})
    ranks = pd.read_csv(boundary / "stroke_boundary_rank_sensitivity.csv")
    sites = pd.read_csv(boundary / "stroke_boundary_site_metrics.csv")
    effects = pd.read_csv(audit / "focus_clustered_effects.csv")
    if not only_fig5:
        # Figure 4: source boundary, residual grouping, and code-level attribution.
        fig, axes = plt.subplots(2, 2, figsize=(W, 143*MM))
        fig.subplots_adjust(left=.175, right=.975, top=.92, bottom=.105, wspace=.48, hspace=.60)
        a, b, c, d = axes.ravel()
        selected = metrics[(metrics.definition.isin(DEFINITIONS)) & (metrics.alternative == "gem_forward")
                           & metrics.analysis_unit.isin(["overall", "hospitalization"])]
        for db, color, marker, offset in [("MIMIC", C["gem_forward"], "o", -.10), ("eICU", C["stroke"], "D", .10)]:
            rows = selected[selected.dataset == db].set_index("definition").loc[DEFINITIONS]
            a.scatter(rows.jaccard, np.arange(4)+offset, color=color, marker=marker, s=23, edgecolors="white", linewidths=.4, label="MIMIC-IV" if db == "MIMIC" else "eICU")
        a.set(yticks=np.arange(4), yticklabels=[LABELS[k] for k in DEFINITIONS], xlim=(.45, 1.055), ylim=(3.55, -.55), xlabel="Native/GEM-forward Jaccard")
        a.set_title("Source boundary changes agreement", loc="left", pad=8)
        fig.legend(*a.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.57, .998), ncol=2, fontsize=6.5, handletextpad=.3, columnspacing=1.2)
        clean(a, "x"); tag(a, "a", x=-.08, y=1.02)
        group = metrics[(metrics.dataset == "MIMIC") & (metrics.definition == "infarction_specific") & (metrics.analysis_unit == "overall")].copy()
        group = group.set_index("alternative").loc[["gem_forward", "phecode", "ccsr"]]
        for yi, (path, row) in enumerate(group.iterrows()):
            b.scatter(row.jaccard, yi, s=28, marker="o", color=C[path], edgecolors="white", linewidths=.4)
            b.text(row.jaccard+.03, yi, f"{row.jaccard:.3f}", va="center", fontsize=6.3)
        b.set(yticks=[0, 1, 2], yticklabels=["GEM-forward", "phecodeX", "CCSR"], xlim=(.45, 1.17), xticks=[.5, .75, 1.0], ylim=(2.5, -.5), xlabel="Jaccard vs infarction-specific native")
        b.set_title("Grouping differences persist", loc="left", pad=8)
        b.text(.02, .04, "MIMIC-IV native n = 9,022", transform=b.transAxes, fontsize=6.1, color=C["muted"])
        clean(b, "x"); tag(b, "b", x=-.08, y=1.02)
        code_sources = []
        for ax, db, title, number in [(c, "MIMIC", "MIMIC-IV original native-only codes", 4), (d, "eICU", "eICU original native-only codes", 2)]:
            rows = drivers[(drivers.dataset == db) & (drivers.definition == "legacy_broad") & (drivers.alternative == "gem_forward") & (drivers.partition == "only_native")].nlargest(number, "n_hospitalizations_containing_code").copy()
            assert len(rows) == number
            counts = rows.n_hospitalizations_containing_code.to_numpy()
            ax.barh(np.arange(number), counts, color=C["stroke"], height=.5)
            labels = [s[:3]+"."+s[3:] if len(s)>3 else s for s in rows.code]
            ax.set(yticks=np.arange(number), yticklabels=labels, ylim=(number-.4, -.6), xlim=(0, counts.max()*1.26), xlabel="Encounters carrying code")
            for yi, n in enumerate(counts):
                ax.text(n+counts.max()*.025, yi, f"{n:,}", fontsize=6.3, va="center")
            ax.set_title(title, loc="left", pad=8)
            clean(ax, "x"); tag(ax, "c" if db == "MIMIC" else "d", x=-.08, y=1.02)
            code_sources.append(rows)
        fig.text(.975, .016, "Fixed I63 target; post hoc point estimates. Code counts may overlap.", ha="right", fontsize=6, color=C["muted"])
        selected.to_csv(srcdir / "Fig4a_boundary_source_data.csv", index=False)
        group.reset_index().to_csv(srcdir / "Fig4b_grouping_source_data.csv", index=False)
        pd.concat(code_sources).to_csv(srcdir / "Fig4cd_driver_source_data.csv", index=False)
        save(fig, outdir, "Fig4_stroke_sensitivity_and_drivers", "Stroke boundary sensitivity and code drivers")

    # Figure 5: original concordance, conditional ranks, same-hospital comparisons,
    # and split-axis clustered endpoint contrasts (Mortality in pp; LOS in days).
    cross = pd.read_csv(external / "cross_dataset_concordance.csv")
    cross["included_in_primary"] = cross.eicu_native_n.gt(0)
    primary = cross[cross.included_in_primary].copy()
    assert len(primary) == 18
    fig = plt.figure(figsize=(W, 156*MM))
    gs = fig.add_gridspec(2, 2, left=.15, right=.965, top=.925, bottom=.105, hspace=.52, wspace=.42)
    a = fig.add_subplot(gs[0, 0])
    b = fig.add_subplot(gs[0, 1])
    c = fig.add_subplot(gs[1, 0])
    d_grid = gs[1, 1].subgridspec(2, 1, hspace=1.05)
    d_mort = fig.add_subplot(d_grid[0, 0])
    d_los = fig.add_subplot(d_grid[1, 0])

    for row in primary.itertuples(index=False):
        color = C["stroke"] if row.phenotype_id == "i_stroke" else C["copd"] if row.phenotype_id == "copd" else C["stable"] if row.phenotype_id in ["ami", "ckd"] else C["other"]
        a.scatter(row.mimic_icd9_instability, row.eicu_instability, s=28 if row.phenotype_id == "i_stroke" else 15, color=color, edgecolors="white", linewidths=.4, zorder=3)
    a.plot([0, .5], [0, .5], color=C["grid"], ls="--", lw=.7, zorder=1)
    stroke = primary[primary.phenotype_id == "i_stroke"].iloc[0]
    a.annotate("Stroke", (stroke.mimic_icd9_instability, stroke.eicu_instability), xytext=(-4, -12), textcoords="offset points", ha="right", fontsize=6.5, color=C["stroke"])
    copd = primary[primary.phenotype_id == "copd"].iloc[0]
    a.annotate("COPD", (copd.mimic_icd9_instability, copd.eicu_instability), xytext=(2, 8), textcoords="offset points", fontsize=6.2, color=C["copd"])
    a.annotate("AMI, CKD", (0, 0), xytext=(15, 15), textcoords="offset points", fontsize=6.2, color=C["stable"], arrowprops={"arrowstyle":"-", "lw":.5, "color":C["stable"]})
    a.set(xlim=(-.018, .53), ylim=(-.018, .53), xlabel="MIMIC-IV ICD-9 instability (1 − J)", ylabel="eICU instability (1 − J)")
    a.set_title("Original definitions: concordance", loc="left", pad=8)
    a.text(.03, .96, "ρ = 0.508; permutation P = 0.033\nn = 18; MDD native cohort empty", transform=a.transAxes, ha="left", va="top", fontsize=6.1, color=C["muted"])
    clean(a, None); tag(a, "a", x=-.09, y=1.02)
    selected_defs = ["legacy_broad", "infarction_specific", "infarction_plus_436_fixed_target"]
    rank = ranks.set_index("definition").loc[selected_defs].reset_index()
    b.axis("off")
    b.set_title("Rank association depends on scope", loc="left", pad=8)
    for xpos, label in [(.00, "Stroke definition"), (.69, "ρ"), (.99, "P (perm.)")]:
        b.text(xpos, .89, label, transform=b.transAxes, fontsize=6.4, fontweight="semibold", ha="left" if xpos == 0 else "right")
    for yi, row in enumerate(rank.itertuples(index=False)):
        yy = .70-yi*.18
        for xpos, label in [(.00, LABELS[row.definition]), (.69, f"{row.rho:.3f}"), (.99, f"{row.permutation_p:.3f}")]:
            b.text(xpos, yy, label, transform=b.transAxes, fontsize=6.5, ha="left" if xpos == 0 else "right")
    b.text(0, .08, "Only stroke changed; other 17 phenotypes fixed.\n100,000 permutations; no between-ρ test.", transform=b.transAxes, fontsize=6.1, color=C["muted"])
    tag(b, "b", x=-.09, y=1.02)
    retained = sites[sites.legacy_eligible & sites.definition.isin(selected_defs)].copy()
    for yi, definition in enumerate(selected_defs):
        sub = retained[retained.definition == definition].sort_values("hospitalid")
        assert len(sub) == 41 and sub.jaccard.notna().all()
        # Deterministic vertical offsets separate all 41 sites, without sampling.
        offsets = np.linspace(-.15, .15, 41)
        c.scatter(sub.jaccard, yi+offsets, s=10, color=C["stroke"] if yi == 0 else C["gem_forward"], alpha=.60, edgecolors="white", linewidths=.2)
        c.plot([sub.jaccard.quantile(.25), sub.jaccard.quantile(.75)], [yi, yi], color=C["ink"], lw=2.4, solid_capstyle="round")
        c.scatter(sub.jaccard.median(), yi, color=C["ink"], s=13, zorder=4)
    c.axvline(.9, color=C["muted"], ls="--", lw=.7)
    c.set(yticks=np.arange(3), yticklabels=["Original", "Specific", "Specific + 436"], xlim=(-.035, 1.06), ylim=(2.55, -.55), xlabel="Hospital-level Jaccard")
    c.set_title("Same 41 hospitals, different rules", loc="left", pad=8)
    c.text(.02, .04, "Dots: hospitals; black: median and IQR", transform=c.transAxes, fontsize=6.0, color=C["muted"])
    clean(c, "x"); tag(c, "c", x=-.09, y=1.02)

    endpoint = effects[(effects.dataset == "eICU") & (effects.phenotype_id == "i_stroke") & (effects.path == "gem_forward") & effects.variance.isin(["patient", "hospital"]) & effects.measure.isin(["hospital_mortality", "hospital_los_days"])].copy()
    d_specs = [
        (d_mort, "hospital_mortality", 100.0, (-0.65, 1.25), [-0.5, 0.0, 0.5, 1.0], "Mortality difference (pp)"),
        (d_los, "hospital_los_days", 1.0, (-0.35, 0.78), [-0.25, 0.0, 0.25, 0.50, 0.75], "LOS difference (days)"),
    ]
    for ax_d, measure, multiplier, xlim, xticks, xlabel in d_specs:
        for yi, (cluster, marker, color) in enumerate([("patient", "o", C["stroke"]), ("hospital", "D", C["native"])]):
            row = endpoint[(endpoint.measure == measure) & (endpoint.variance == cluster)].iloc[0]
            value, lo, hi = multiplier*np.array([row.difference, row.ci_low, row.ci_high])
            ax_d.errorbar(value, yi, xerr=[[value-lo], [hi-value]], fmt=marker, color=color, ms=4.0, elinewidth=.9, capsize=1.6, mec="white", mew=.4, zorder=3)
        ax_d.axvline(0, color=C["muted"], ls="--", lw=.75, zorder=1)
        ax_d.set(yticks=[0, 1], yticklabels=["Patient", "Hospital"], ylim=(1.55, -0.55), xlim=xlim, xticks=xticks)
        ax_d.set_xlabel(xlabel, fontsize=6.6, labelpad=3)
        ax_d.tick_params(axis="both", labelsize=6.3)
        clean(ax_d, "x")
    d_mort.set_title("Original stroke endpoint contrasts", loc="left", pad=8)
    # Align panel label 'd' exactly with column 'b' horizontally and row 'c' vertically.
    b_pos = b.get_position()
    c_pos = c.get_position()
    fig.text(
        b_pos.x0 - 0.09 * b_pos.width,
        c_pos.y1 + 0.02 * c_pos.height,
        "d",
        fontsize=9.5,
        fontweight="bold",
        va="bottom",
        ha="left",
    )
    fig.text(.965, .016, "Post hoc boundary sensitivity; panel d: GEM-forward minus native (separate one-way clustered 95% CIs).", ha="right", fontsize=6.0, color=C["muted"])
    cross.to_csv(srcdir / "Fig5a_cross_dataset_source_data.csv", index=False)
    rank.to_csv(srcdir / "Fig5b_rank_source_data.csv", index=False)
    retained.to_csv(srcdir / "Fig5c_site_source_data.csv", index=False)
    endpoint.to_csv(srcdir / "Fig5d_outcome_source_data.csv", index=False)
    save(fig, outdir, "Fig5_eicu_external_validation", "Conditional cross-database replication in eICU-CRD")
