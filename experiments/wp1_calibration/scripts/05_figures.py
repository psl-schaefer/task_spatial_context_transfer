#!/usr/bin/env python3
"""Step 5 - figures. Every figure is drawn from a CSV in `results/` (the table view of the chart).

Colour encodes the ROLE of an entry, never its rank:
  blue   = prediction method          orange = training-only candidate control
  aqua   = solution-dependent oracle  grey   = existing controls / reference lines
(three-hue palette validated all-pairs for colour-vision deficiency; every mark is also labelled
on the y axis, so identity never depends on colour alone).
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

from wp1_common import CI_QUERIES, CPU_METHODS, FIGURES, MAXIMIZE, METRICS, NO_CHANGE, POSITIVE_CONTROL, RESULTS, dataset_id  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID, REF = "#191919", "#666666", "#e6e6e6", "#8a8a8a"
RED_POLE, BLUE_POLE, MID = "#ec4647", "#257de0", "#efefef"
METRIC_LABEL = {"energy_distance": "Energy distance (lower is better)", "mse": "MSE (lower is better)", "pearson_delta": "Pearson delta (higher is better)"}
METRIC_SHORT = {"energy_distance": "Energy distance", "mse": "MSE", "pearson_delta": "Pearson delta"}
QUERY_LABEL = {q: q.split("__")[0].replace("-", " ") + ": Thalamus to Isocortex" for q in CI_QUERIES}
QUERY_LABEL_2L = {q: v.replace(": ", ":\n") for q, v in QUERY_LABEL.items()}  # for rotated row labels
CANDS = ["permuted_shift", "permuted_shift_binned", "wrong_cell_type", "oracle_permuted_true_shift"]
ROLE_COLOR = {**{m: BLUE for m in CPU_METHODS}, NO_CHANGE: INK, POSITIVE_CONTROL: INK,
              "permuted_shift": ORANGE, "permuted_shift_binned": ORANGE, "wrong_cell_type": ORANGE, "oracle_permuted_true_shift": AQUA}
LABEL_BOX = dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92)  # keeps value labels legible over reference lines
METHOD_ORDER = ["ct_mean_shift", "ridge_expression", "ridge_composition", "mean_shift"]

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9.5, "axes.labelsize": 9, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": REF, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": INK, "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.axisbelow": True, "figure.dpi": 110, "savefig.dpi": 220, "savefig.bbox": "tight", "font.family": "DejaVu Sans",
})


def save(fig, name: str) -> None:
    fig.savefig(FIGURES / f"{name}.png", facecolor="white")
    plt.close(fig)
    print("wrote", f"figures/{name}.png")


def fmt(v: float) -> str:
    return f"{v:.3f}" if abs(v) < 10 else f"{v:.1f}"


def sfmt(v: float) -> str:
    """Signed scaled score; one more decimal for values that would otherwise print as -0.00."""
    return f"{v:+.3f}" if 0 < abs(v) < 0.01 else f"{v:+.2f}"


def log_x(ax) -> None:
    ax.set_xscale("log")
    ax.xaxis.set_minor_formatter(NullFormatter())


def grid_axes(nrows, ncols, width, height, **kw):
    fig, axes = plt.subplots(nrows, ncols, figsize=(width, height), squeeze=False, **kw)
    for ax in axes.ravel():
        ax.grid(axis="y", visible=False)
        ax.tick_params(length=0)
    return fig, axes


def role_legend(fig, roles, **kw):
    spec = {"method": ("Prediction method", BLUE, "o"), "control": ("Existing control", INK, "o"),
            "candidate": ("Candidate control (training only)", ORANGE, "o"), "oracle": ("Solution-dependent reference", AQUA, "o")}
    handles = [Line2D([], [], marker=spec[r][2], color="none", markerfacecolor=spec[r][1], markeredgecolor="white", markersize=7, label=spec[r][0]) for r in roles]
    fig.legend(handles=handles, frameon=False, ncols=len(handles), loc="lower center", fontsize=8.5, **kw)


# ---------------------------------------------------------------------------------------------


def fig1_raw_scores(scores):
    ents = [POSITIVE_CONTROL, *METHOD_ORDER, NO_CHANGE]
    fig, axes = grid_axes(2, 3, 11.5, 4.6, sharey=True)
    base = scores[(scores["seed"] == -1) & (scores["status"] == "succeeded")]
    for r, q in enumerate(CI_QUERIES):
        for c, metric in enumerate(METRICS):
            ax = axes[r, c]
            sub = base[(base["dataset_id"] == dataset_id(q)) & (base["metric_id"] == metric)].set_index("method_id")["value"]
            y = np.arange(len(ents))[::-1]
            if not MAXIMIZE[metric]:
                log_x(ax)
            ax.axvline(sub[NO_CHANGE], color=REF, lw=1, ls=(0, (4, 3)), zorder=1)
            ax.scatter([sub[e] for e in ents], y, s=46, c=[ROLE_COLOR[e] for e in ents], edgecolors="white", linewidths=1.2, zorder=3)
            for e, yy in zip(ents, y):
                ax.annotate(fmt(sub[e]), (sub[e], yy), xytext=(8, 0), textcoords="offset points", va="center", fontsize=8, color=MUTED, bbox=LABEL_BOX, zorder=5)
            ax.set_yticks(y, ents)
            ax.margins(x=0.22, y=0.12)
            if r == 0:
                ax.set_title(METRIC_LABEL[metric], loc="left")
            if c == 0:
                ax.set_ylabel(QUERY_LABEL_2L[q], fontsize=8.5)
    fig.suptitle("Raw benchmark scores on the two CI queries (dashed line = no_change)", x=0.01, ha="left", fontsize=11, fontweight="bold")
    role_legend(fig, ["method", "control"], bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=(0, 0.02, 1, 0.96))
    save(fig, "fig1_raw_scores")


def fig2_error_ratio(rel):
    fig, axes = grid_axes(1, 2, 9.5, 3.4, sharey=True)
    metrics = ["mse", "energy_distance"]
    y = np.arange(len(METHOD_ORDER))[::-1]
    markers = {CI_QUERIES[0]: "o", CI_QUERIES[1]: "s"}
    for ax, metric in zip(axes[0], metrics):
        ax.set_xscale("log", base=2)
        ax.axvline(1, color=INK, lw=1)
        for q, off in zip(CI_QUERIES, (0.17, -0.17)):
            sub = rel[(rel["dataset_id"] == dataset_id(q)) & (rel["metric_id"] == metric)].set_index("method_id")
            ratio = sub.loc[METHOD_ORDER, "value"] / sub.loc[METHOD_ORDER, "no_change"]
            ax.hlines(y + off, 1, ratio, color=BLUE, lw=1.6, alpha=0.45, zorder=2)
            ax.scatter(ratio, y + off, s=44, marker=markers[q], c=BLUE, edgecolors="white", linewidths=1.2, zorder=3)
            for m, yy, v in zip(METHOD_ORDER, y + off, ratio):
                pct = 100 * (v - 1)
                ax.annotate(f"{pct:+.0f}%" if abs(pct) >= 10 else f"{pct:+.1f}%", (v, yy), xytext=(7 if v >= 1 else -7, 0),
                            textcoords="offset points", va="center", ha="left" if v >= 1 else "right", fontsize=8, color=MUTED)
        ax.set_yticks(y, METHOD_ORDER)
        ax.set_xticks([0.25, 0.5, 1, 2, 4, 8], ["0.25x", "0.5x", "1x", "2x", "4x", "8x"])
        ax.set_xlim(0.2, 14)
        ax.set_title(METRIC_SHORT[metric] + " relative to no_change", loc="left")
        ax.set_xlabel("method error / no_change error (log scale; left of 1x = better)")
    handles = [Line2D([], [], marker=markers[q], color="none", markerfacecolor=BLUE, markeredgecolor="white", markersize=7, label=QUERY_LABEL[q]) for q in CI_QUERIES]
    fig.legend(handles=handles, frameon=False, ncols=2, loc="lower center", bbox_to_anchor=(0.5, -0.07), fontsize=8.5)
    fig.suptitle("The same method can beat no_change in one query and be far worse in another", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, "fig2_error_ratio_vs_no_change")


def fig3_violation_matrix(rel):
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

    cmap = LinearSegmentedColormap.from_list("div", [RED_POLE, MID, BLUE_POLE])
    cols = [(q, m) for q in CI_QUERIES for m in METRICS]
    mat = np.array([[rel[(rel["dataset_id"] == dataset_id(q)) & (rel["metric_id"] == m) & (rel["method_id"] == meth)]["scaled_unclipped"].item() for q, m in cols] for meth in METHOD_ORDER])
    verdict = np.array([[rel[(rel["dataset_id"] == dataset_id(q)) & (rel["metric_id"] == m) & (rel["method_id"] == meth)]["verdict_vs_no_change"].item() for q, m in cols] for meth in METHOD_ORDER])
    fig, ax = plt.subplots(figsize=(9.2, 3.3))
    ax.grid(False)
    ax.imshow(np.clip(mat, -1, 1), cmap=cmap, norm=TwoSlopeNorm(0, -1, 1), aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            tag = {"worse": "worse", "better": "better", "indistinguishable": "tie"}[verdict[i, j]]
            dark = abs(np.clip(mat[i, j], -1, 1)) > 0.55
            ax.text(j, i, f"{sfmt(mat[i, j])}\n{tag}", ha="center", va="center", fontsize=8.5, color="white" if dark else INK,
                    fontweight="bold" if tag == "worse" else "normal")
    ax.set_xticks(range(len(cols)), [METRIC_SHORT[m] for _, m in cols])
    ax.set_yticks(range(len(METHOD_ORDER)), METHOD_ORDER)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(METHOD_ORDER)), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", length=0)
    ax.axvline(2.5, color="white", lw=6)
    for k, q in enumerate(CI_QUERIES):
        ax.text(1 + 3 * k, -0.78, QUERY_LABEL[q], ha="center", va="bottom", fontsize=9, color=INK)
    fig.suptitle("Where methods fall below no_change", x=0.01, y=1.08, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.01, -0.06, "Cell value = unclipped calibrated score (0 = no_change, 1 = technical_duplicate); colour saturates at -1 and +1.\n"
             "worse / better = same direction in at least 9 of the 10 split evaluations; tie = direction not consistent across splits.", fontsize=8, color=MUTED, ha="left")
    save(fig, "fig3_violation_matrix")


def fig4_calibrated(rel):
    fig, axes = grid_axes(2, 3, 11.5, 4.3, sharey=True, sharex=True)
    y = np.arange(len(METHOD_ORDER))[::-1]
    lo, hi = -1.3, 1.12
    for r, q in enumerate(CI_QUERIES):
        for c, metric in enumerate(METRICS):
            ax = axes[r, c]
            sub = rel[(rel["dataset_id"] == dataset_id(q)) & (rel["metric_id"] == metric)].set_index("method_id").loc[METHOD_ORDER]
            ax.axvspan(lo, 0, color="#fbeaea", zorder=0)
            ax.axvline(0, color=INK, lw=1)
            ax.axvline(1, color=REF, lw=1, ls=(0, (4, 3)))
            for yy, (_, row) in zip(y, sub.iterrows()):
                v = row["scaled_unclipped"]
                if v < lo:
                    ax.annotate("", xy=(lo + 0.02, yy), xytext=(lo + 0.3, yy), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.6))
                    ax.text(lo + 0.34, yy, f"{v:.2f} (off scale)", va="center", fontsize=8, color=MUTED)
                    continue
                ax.hlines(yy, max(row["scaled_split_min"], lo), min(row["scaled_split_max"], hi), color=BLUE, lw=1.6, alpha=0.45, zorder=2)
                ax.scatter(v, yy, s=46, c=BLUE, edgecolors="white", linewidths=1.2, zorder=3)
                ax.annotate(sfmt(v), (v, yy), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8, color=MUTED)
            ax.set_xlim(lo, hi)
            ax.set_yticks(y, METHOD_ORDER)
            ax.margins(y=0.2)
            if r == 0:
                ax.set_title(METRIC_SHORT[metric], loc="left")
            if c == 0:
                ax.set_ylabel(QUERY_LABEL_2L[q], fontsize=8.5)
            if r == 1:
                ax.set_xlabel("calibrated score, not clipped")
    fig.suptitle("Unclipped calibrated scores: 0 = no_change, 1 = technical_duplicate (shaded = worse than no_change)", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.01, -0.035, "Dot = score from the aggregated metric values. Thin bar = range over the 10 split evaluations (split variability, not a confidence interval).", fontsize=8, color=MUTED)
    fig.tight_layout(rect=(0, 0.01, 1, 0.95))
    save(fig, "fig4_calibrated_scores_unclipped")


def fig5_openproblems(opc):
    ents = [POSITIVE_CONTROL, *METHOD_ORDER, NO_CHANGE]
    fig, axes = grid_axes(1, 3, 11.5, 3.3, sharey=True)
    y = np.arange(len(ents))[::-1]
    for ax, metric in zip(axes[0], METRICS):
        sub = opc[opc["metric_id"] == metric].set_index("method_id").loc[ents]
        ax.axvline(0, color=INK, lw=1)
        ax.axvline(1, color=REF, lw=1, ls=(0, (4, 3)))
        ax.set_xscale("symlog", linthresh=1.0, linscale=1.6)
        ax.scatter(sub["openproblems_qc_scaled"], y, s=150, marker="s", facecolors="none", edgecolors=ORANGE, linewidths=1.8, zorder=3)
        ax.scatter(sub["openproblems_report_scaled"], y, s=80, marker="o", facecolors="none", edgecolors=AQUA, linewidths=1.8, zorder=3)
        ax.scatter(sub["independent_scaled"], y, s=18, c=BLUE, zorder=4)
        for yy, v in zip(y, sub["independent_scaled"]):
            left = v > -1  # label on the left of the mark, except for the far-left off-range values
            ax.annotate(sfmt(v), (v, yy), xytext=(-9 if left else 9, 0), textcoords="offset points", ha="right" if left else "left", va="center", fontsize=7.5, color=MUTED, bbox=LABEL_BOX, zorder=5)
        ax.set_yticks(y, ents)
        ax.set_xticks([-6, -3, -1, 0, 1], ["-6", "-3", "-1", "0", "1"])
        ax.set_xlim(-9, 1.6)
        ax.margins(y=0.16)
        ax.set_title(METRIC_SHORT[metric], loc="left")
        ax.set_xlabel("scaled score (symmetric log beyond -1)")
    handles = [
        Line2D([], [], marker="s", color="none", markerfacecolor="none", markeredgecolor=ORANGE, markeredgewidth=1.8, markersize=10, label="OpenProblems QC check (pinned generate_qc)"),
        Line2D([], [], marker="o", color="none", markerfacecolor="none", markeredgecolor=AQUA, markeredgewidth=1.8, markersize=9, label="OpenProblems HTML report (4-decimal inputs)"),
        Line2D([], [], marker="o", color="none", markerfacecolor=BLUE, markersize=5, label="Independent calculation (full precision)"),
    ]
    fig.legend(handles=handles, frameon=False, ncols=3, loc="lower center", bbox_to_anchor=(0.5, -0.1), fontsize=8.5)
    fig.suptitle("The QC check reports 1.0 for every score; the report and our calculation agree (astrocyte query)", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0.02, 1, 0.94))
    save(fig, "fig5_openproblems_qc_vs_report")


def fig6_candidates(scores):
    ents = [POSITIVE_CONTROL, *METHOD_ORDER, NO_CHANGE, *CANDS]
    fig, axes = grid_axes(2, 3, 12, 6.2, sharey=True)
    ok = scores[scores["status"] == "succeeded"]
    y = np.arange(len(ents))[::-1]
    for r, q in enumerate(CI_QUERIES):
        for c, metric in enumerate(METRICS):
            ax = axes[r, c]
            sub = ok[(ok["dataset_id"] == dataset_id(q)) & (ok["metric_id"] == metric)]
            if not MAXIMIZE[metric]:
                log_x(ax)
            nc = sub[sub["method_id"] == NO_CHANGE]["value"].item()
            ax.axvline(nc, color=REF, lw=1, ls=(0, (4, 3)), zorder=1)
            ax.axhspan(-0.5, len(CANDS) - 0.5, color="#f7f7f7", zorder=0)
            for e, yy in zip(ents, y):
                v = sub[sub["method_id"] == e]["value"].to_numpy()
                if len(v) == 1:
                    ax.scatter(v, [yy], s=46, c=ROLE_COLOR[e], edgecolors="white", linewidths=1.2, zorder=3)
                else:
                    ax.scatter(v, np.full(len(v), yy), s=20, c=ROLE_COLOR[e], alpha=0.45, linewidths=0, zorder=3)
                    ax.plot([v.mean()] * 2, [yy - 0.3, yy + 0.3], color=ROLE_COLOR[e], lw=2.2, zorder=4)
            ax.set_yticks(y, ents)
            ax.margins(x=0.08, y=0.06)
            ax.set_ylim(-0.6, len(ents) - 0.4)
            if r == 0:
                ax.set_title(METRIC_LABEL[metric], loc="left")
            if c == 0:
                ax.set_ylabel(QUERY_LABEL_2L[q], fontsize=8.5)
    fig.suptitle("No candidate is consistently weaker than no_change (dashed line) in both queries", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.01, -0.075, "Candidates: one small dot per random seed (10 seeds), vertical tick = seed mean. Log x axis for energy distance and MSE.", fontsize=8, color=MUTED)
    role_legend(fig, ["method", "control", "candidate", "oracle"], bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=(0, 0.02, 1, 0.96))
    save(fig, "fig6_candidate_controls_raw")


def fig7_null(null, scores):
    fig, axes = grid_axes(2, 3, 12.5, 6.2)
    base = scores[(scores["seed"] == -1) & (scores["status"] == "succeeded")]
    for r, q in enumerate(CI_QUERIES):
        for c, metric in enumerate(METRICS):
            ax = axes[r, c]
            ax.grid(axis="x", visible=False)
            ax.grid(axis="y", visible=True)
            sub = null[(null["dataset_id"] == dataset_id(q)) & (null["metric_id"] == metric)]
            a = sub[sub["candidate_id"] == "permuted_shift"]["value"]
            b = sub[sub["candidate_id"] == "permuted_shift_binned"]["value"]
            vals = base[(base["dataset_id"] == dataset_id(q)) & (base["metric_id"] == metric)].set_index("method_id")["value"]
            shown = [m for m in [NO_CHANGE, *METHOD_ORDER]]
            lo = min(a.min(), b.min(), *[vals[m] for m in shown])
            hi = max(a.max(), b.max(), *[vals[m] for m in shown if not (metric != "pearson_delta" and vals[m] > 2 * max(a.max(), b.max()))])
            bins = np.linspace(lo - 0.02 * (hi - lo), hi + 0.02 * (hi - lo), 46)
            ax.hist(a, bins=bins, color=ORANGE, alpha=0.75, edgecolor="white", linewidth=0.4, label="permuted_shift (any gene)")
            ax.hist(b, bins=bins, histtype="step", color=AQUA, linewidth=1.8, label="permuted_shift_binned (expression-matched)")
            top = ax.get_ylim()[1]
            order = sorted(shown, key=lambda m: vals[m])
            for k, m in enumerate(order):
                x = vals[m]
                off_scale = x > bins[-1]
                xx = bins[-1] if off_scale else x
                ax.axvline(xx, color=INK if m == NO_CHANGE else BLUE, lw=1.4, ls="-" if not off_scale else (0, (2, 2)))
                # one text level per entry, so labels can never overlap each other
                right = xx > (lo + hi) / 2
                ax.text(xx, top * (1.04 + 0.09 * k), (" " if not right else "") + m + (f" = {fmt(x)}, off scale " if off_scale else "") + (" " if right else ""),
                        fontsize=7.5, color=INK, ha="right" if right else "left", va="bottom")
            ax.set_ylim(0, top * 1.52)
            if r == 0:
                ax.set_title(METRIC_LABEL[metric], loc="left", pad=4)
            if c == 0:
                ax.set_ylabel(QUERY_LABEL_2L[q] + "\n(number of permutations)", fontsize=8.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    handles += [Line2D([], [], color=BLUE, lw=1.4), Line2D([], [], color=INK, lw=1.4)]
    labels += ["prediction method", "no_change"]
    fig.legend(handles, labels, frameon=False, ncols=4, loc="lower center", bbox_to_anchor=(0.5, -0.04), fontsize=8.5)
    fig.suptitle("Permutation null (500 gene-label permutations): the expression-matched variant keeps real signal", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0.02, 1, 0.96))
    save(fig, "fig7_permutation_null")


def fig8_rankings(ranks):
    options = [(NO_CHANGE, "current"), ("permuted_shift", "replace"), ("permuted_shift", "pool"), ("permuted_shift_binned", "replace"),
               ("permuted_shift_binned", "pool"), ("wrong_cell_type", "replace"), ("wrong_cell_type", "pool")]
    labels = ["no_change (current)", "permuted_shift, replaces no_change", "permuted_shift, added to pool", "permuted_shift_binned, replaces",
              "permuted_shift_binned, added", "wrong_cell_type, replaces", "wrong_cell_type, added"]
    fig, axes = grid_axes(1, 4, 12, 3.5, sharey=True, sharex=True)
    y = np.arange(len(options))[::-1]
    for ax, method in zip(axes[0], METHOD_ORDER):
        ax.axvline(0, color=INK, lw=1)
        for yy, (floor, sem) in zip(y, options):
            sub = ranks[(ranks["floor"] == floor) & (ranks["semantics"] == sem) & (ranks["method_id"] == method)].set_index("aggregate")
            cl, un = sub.loc["clipped", "overall_score_mean"], sub.loc["unclipped", "overall_score_mean"]
            ax.hlines(yy, min(cl, max(un, -1.2)), max(cl, un), color=BLUE, lw=1.4, alpha=0.4, zorder=2)
            if un < -1.2:
                ax.annotate("", xy=(-1.18, yy), xytext=(-0.95, yy), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.4))
                ax.text(-0.92, yy + 0.22, f"{un:.2f}", fontsize=7.5, color=MUTED, va="bottom")
            else:
                ax.scatter(un, yy, s=52, facecolors="white", edgecolors=BLUE, linewidths=1.6, zorder=3)
            ax.scatter(cl, yy, s=52, c=BLUE, edgecolors="white", linewidths=1.2, zorder=4)
            ax.annotate(f"#{int(sub.loc['clipped', 'rank_of_mean_score'])}", (cl, yy), xytext=(8, 0), textcoords="offset points", va="center", fontsize=8.5, color=INK)
        ax.set_xlim(-1.25, 1.05)
        ax.set_yticks(y, labels)
        ax.set_title(method, loc="left")
        ax.margins(y=0.1)
    handles = [Line2D([], [], marker="o", color="none", markerfacecolor=BLUE, markeredgecolor="white", markersize=8, label="clipped to [0, 1] before averaging (OpenProblems report); #rank among the four methods"),
               Line2D([], [], marker="o", color="none", markerfacecolor="white", markeredgecolor=BLUE, markeredgewidth=1.6, markersize=7, label="not clipped")]
    fig.legend(handles=handles, frameon=False, ncols=2, loc="lower center", bbox_to_anchor=(0.5, -0.13), fontsize=8.5)
    fig.supxlabel("mean scaled score over the three metrics and the two queries", fontsize=9, y=0.0)
    fig.suptitle("Changing the negative reference changes aggregated scores and can reorder methods", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0.02, 1, 0.94))
    save(fig, "fig8_rankings_by_reference")


def fig9_spatial(var, anchor, inv):
    ents = [*METHOD_ORDER, NO_CHANGE]
    fig, axes = grid_axes(1, 3, 12.5, 3.5, sharey=True)
    y = np.arange(len(ents))[::-1]
    markers = {CI_QUERIES[0]: "o", CI_QUERIES[1]: "s"}
    ax = axes[0, 0]
    piv = inv.groupby(["dataset_id", "method_id"])["max_abs_change_relative"].max().unstack("dataset_id")
    for q, off in zip(CI_QUERIES, (0.17, -0.17)):
        v = 100 * piv.loc[ents, dataset_id(q)].fillna(0)
        ax.hlines(y + off, 0, v, color=BLUE, lw=1.6, alpha=0.45)
        ax.scatter(v, y + off, s=42, marker=markers[q], c=BLUE, edgecolors="white", linewidths=1.2, zorder=3)
    ax.set_yticks(y, ents)
    ax.set_xlabel("largest change of any metric after shuffling (%)")
    ax.set_title("G1  metrics after a split-preserving shuffle", loc="left")
    ax = axes[0, 1]
    for q, off in zip(CI_QUERIES, (0.17, -0.17)):
        v = 100 * var[var["dataset_id"] == dataset_id(q)].set_index("method_id").loc[ents, "anchor_dependent_variance_share"]
        ax.hlines(y + off, 0, v, color=BLUE, lw=1.6, alpha=0.45)
        ax.scatter(v, y + off, s=42, marker=markers[q], c=BLUE, edgecolors="white", linewidths=1.2, zorder=3)
        for yy, x in zip(y + off, v):
            ax.annotate(f"{x:.2f}%", (x, yy), xytext=(7, 0), textcoords="offset points", va="center", fontsize=7.5, color=MUTED)
    ax.set_xlabel("prediction variance that depends on the anchor (%)")
    ax.set_title("G2  how spatial are the predictions?", loc="left")
    ax.margins(x=0.25)
    ax = axes[0, 2]
    a10 = anchor[anchor["k_local_target_cells"] == 10]
    ax.axvline(0, color=INK, lw=1)
    for q, off in zip(CI_QUERIES, (0.17, -0.17)):
        sub = a10[a10["dataset_id"] == dataset_id(q)].set_index("method_id").loc[ents]
        ok = sub["anchor_effect_correlation"].notna().to_numpy()
        ax.hlines((y + off)[ok], (sub["null_mean"] - 1.96 * sub["null_sd"])[ok], sub["null_q975"][ok], color=REF, lw=5, alpha=0.5, zorder=1)
        ax.scatter(sub["anchor_effect_correlation"][ok], (y + off)[ok], s=42, marker=markers[q], c=BLUE, edgecolors="white", linewidths=1.2, zorder=3)
        for yy in (y + off)[~ok]:
            ax.text(0.004, yy, "no anchor-dependent prediction", fontsize=7.5, color=MUTED, va="center")
    ax.set_xlabel("anchor-effect correlation with local truth (k = 10)")
    ax.set_title("G3  neighbourhood-conditioned score (pilot)", loc="left")
    handles = [Line2D([], [], marker=markers[q], color="none", markerfacecolor=BLUE, markeredgecolor="white", markersize=7, label=QUERY_LABEL[q]) for q in CI_QUERIES]
    handles.append(Line2D([], [], color=REF, lw=5, alpha=0.5, label="random-anchor null (central 95%)"))
    fig.legend(handles=handles, frameon=False, ncols=3, loc="lower center", bbox_to_anchor=(0.5, -0.09), fontsize=8.5)
    fig.suptitle("Spatial specificity pilot: the population metrics are blind to where a prediction is placed", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0.02, 1, 0.94))
    save(fig, "fig9_spatial_specificity_pilot")


def main() -> None:
    scores = pd.read_csv(RESULTS / "all_scores.csv")
    rel = pd.read_csv(RESULTS / "relative_to_no_change.csv")
    fig1_raw_scores(scores)
    fig2_error_ratio(rel)
    fig3_violation_matrix(rel)
    fig4_calibrated(rel)
    fig5_openproblems(pd.read_csv(RESULTS / "openproblems_comparison.csv"))
    fig6_candidates(scores)
    fig7_null(pd.read_csv(RESULTS / "permutation_null.csv"), scores)
    fig8_rankings(pd.read_csv(RESULTS / "rankings_by_floor.csv"))
    pilot = RESULTS / "spatial_pilot_anchor_effect.csv"
    if pilot.exists():
        fig9_spatial(pd.read_csv(RESULTS / "spatial_pilot_anchor_variance.csv"), pd.read_csv(pilot), pd.read_csv(RESULTS / "spatial_pilot_shuffle_invariance_summary.csv"))


if __name__ == "__main__":
    main()
