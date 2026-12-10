#!/usr/bin/env python3
"""Step 4 - consolidated analysis tables (Task B) and the candidate-floor comparison (Task E).

Reads only CSV/JSON/Zarr artifacts written by steps 1-3 and the QC reproduction. Writes tables to
`results/`. Figures are drawn by `05_figures.py` from these tables.
"""

from __future__ import annotations

import itertools

import anndata as ad
import numpy as np
import pandas as pd

import calibration as cal
import candidate_controls as cc
from evaluation_detail import aggregate_like_official, evaluate_detailed
from wp1_common import (
    DATA,
    METHODS as CPU_METHODS,
    MAXIMIZE,
    METRICS,
    NO_CHANGE,
    POSITIVE_CONTROL,
    PRED,
    RESULTS,
    WP1_CODE,
    assert_metric_directions,
    discover_datasets,
)

TRAINING_ONLY_FLOORS = ("permuted_shift", "permuted_shift_binned", "wrong_cell_type")
ORACLE_FLOOR = "oracle_permuted_true_shift"
N_EVAL = 10  # 5 repeats x 2 orientations per section
CONSISTENT = 9  # "consistently worse/better" = same sign in at least 9 of the 10 split evaluations


def load_scores() -> pd.DataFrame:
    base = pd.read_csv(RESULTS / "baseline_scores.csv")
    base["seed"] = -1
    base["role"] = np.where(base["method_id"] == POSITIVE_CONTROL, "positive_control", np.where(base["method_id"] == NO_CHANGE, "no_change", "method"))
    cand = pd.read_csv(RESULTS / "candidate_runs.csv").rename(columns={"candidate_id": "method_id"})
    cand["paramset"] = "default"
    cand["role"] = np.where(cand["method_id"] == ORACLE_FLOOR, "candidate_solution_dependent", "candidate_training_only")
    cols = ["dataset_id", "query_id", "normalization_id", "method_id", "paramset", "seed", "role", "metric_id", "value", "status"]
    return pd.concat([base[cols], cand[cols]], ignore_index=True)


# ---------------------------------------------------------------------------------------------
# Part B - existing methods relative to no_change
# ---------------------------------------------------------------------------------------------


def per_evaluation_table() -> pd.DataFrame:
    """Per split-evaluation values for controls and CPU methods, validated against official scores."""
    official = pd.read_csv(RESULTS / "baseline_scores.csv")
    frames = []
    for ds_id in discover_datasets():
        solution = ad.read_zarr(DATA / ds_id / "solution.anndata.zarr")
        for method in (POSITIVE_CONTROL, NO_CHANGE, *CPU_METHODS):
            detail = evaluate_detailed(solution, ad.read_zarr(PRED / ds_id / method / "prediction.anndata.zarr"))
            agg = aggregate_like_official(detail)
            for metric in METRICS:
                ref = official.query("dataset_id == @ds_id and method_id == @method and metric_id == @metric")["value"].item()
                assert abs(agg[metric] - ref) < 1e-12, (ds_id, method, metric, agg[metric], ref)
            detail.insert(0, "method_id", method)
            detail.insert(0, "dataset_id", ds_id)
            frames.append(detail)
    return pd.concat(frames, ignore_index=True)


def relative_to_no_change(scores: pd.DataFrame, per_eval: pd.DataFrame) -> pd.DataFrame:
    ok = scores[(scores["status"] == "succeeded") & (scores["seed"] == -1)]
    wide = ok.pivot_table(index=["dataset_id", "normalization_id", "metric_id"], columns="method_id", values="value")
    # average the three anchor draws inside each split evaluation -> 10 values per method
    ev = per_eval.groupby(["dataset_id", "method_id", "repeat", "orientation"])[list(METRICS)].mean().reset_index()
    rows = []
    for (ds_id, norm, metric), ref in wide.iterrows():
        maximize = MAXIMIZE[metric]
        nc, pos = ref[NO_CHANGE], ref[POSITIVE_CONTROL]
        ev_ds = ev[ev["dataset_id"] == ds_id].set_index(["repeat", "orientation"])
        nc_ev = ev_ds[ev_ds["method_id"] == NO_CHANGE][metric]
        pos_ev = ev_ds[ev_ds["method_id"] == POSITIVE_CONTROL][metric]
        for method in CPU_METHODS:
            value = ref[method]
            worse_by = float(cal.worsening(value, nc, maximize))
            m_ev = ev_ds[ev_ds["method_id"] == method][metric]
            worse_ev = cal.worsening(m_ev, nc_ev, maximize)
            scaled_ev = pd.Series(cal.scale(m_ev, nc_ev, pos_ev), index=m_ev.index)
            n_worse = int((worse_ev > 0).sum())
            if worse_by > 0 and n_worse >= CONSISTENT:
                verdict = "worse"
            elif worse_by < 0 and n_worse <= N_EVAL - CONSISTENT:
                verdict = "better"
            else:
                verdict = "indistinguishable"
            # A relative % needs a ratio scale with a strictly positive reference.
            if maximize:
                rel, rel_note = np.nan, "undefined: correlation is not a ratio scale and no_change is 0 by convention"
            elif nc <= 0:
                rel, rel_note = np.nan, "undefined: reference is not strictly positive"
            else:
                rel, rel_note = 100.0 * worse_by / nc, ""
            rows.append(
                {
                    "dataset_id": ds_id,
                    "normalization_id": norm,
                    "method_id": method,
                    "metric_id": metric,
                    "maximize": maximize,
                    "value": value,
                    "no_change": nc,
                    "technical_duplicate": pos,
                    "worse_than_no_change_by": worse_by,
                    "absolute_deterioration": max(worse_by, 0.0),
                    "relative_deterioration_pct": max(rel, 0.0) if np.isfinite(rel) else np.nan,
                    "relative_change_pct_signed": rel,
                    "relative_note": rel_note,
                    "scaled_unclipped": float(cal.scale(value, nc, pos)),
                    "scaled_split_min": float(scaled_ev.min()),
                    "scaled_split_max": float(scaled_ev.max()),
                    "scaled_mean_of_split_ratios": float(scaled_ev.mean()),
                    "n_split_evaluations_worse": n_worse,
                    "n_split_evaluations": len(worse_ev),
                    "verdict_vs_no_change": verdict,
                }
            )
    return pd.DataFrame(rows)


def openproblems_comparison(rel: pd.DataFrame) -> pd.DataFrame:
    """Our full-precision scaled scores next to what the pinned OpenProblems QC and report compute."""
    qc_file = WP1_CODE / "repro_qc" / "output" / "qc_scaling_per_row.csv"
    if not qc_file.exists():
        return pd.DataFrame()  # the QC reproduction belongs to the CI Nextflow run; absent elsewhere
    qc = pd.read_csv(qc_file)
    qc = qc.rename(columns={"dataset_name": "dataset_id", "method_name": "method_id", "metric_name": "metric_id"})
    qc = qc[["dataset_id", "method_id", "metric_id", "metric_value", "pinned_scaled", "corrected_scaled"]].rename(
        columns={
            "metric_value": "value_rounded_4dp",
            "pinned_scaled": "openproblems_qc_scaled",
            "corrected_scaled": "openproblems_report_scaled",
        }
    )
    ours = rel[["dataset_id", "method_id", "metric_id", "value", "scaled_unclipped"]].rename(columns={"scaled_unclipped": "independent_scaled"})
    if not set(qc["dataset_id"]) <= set(ours["dataset_id"]):
        return pd.DataFrame()  # the reproduced QC run is not part of this analysis
    out = qc.merge(ours, on=["dataset_id", "method_id", "metric_id"], how="left", validate="one_to_one")
    is_ctrl = out["method_id"].isin([NO_CHANGE, POSITIVE_CONTROL])
    out.loc[out["method_id"] == NO_CHANGE, "independent_scaled"] = 0.0
    out.loc[out["method_id"] == POSITIVE_CONTROL, "independent_scaled"] = 1.0
    out["report_minus_independent"] = out["openproblems_report_scaled"] - out["independent_scaled"]
    out["is_control"] = is_ctrl
    return out


# ---------------------------------------------------------------------------------------------
# Part E - candidate floors
# ---------------------------------------------------------------------------------------------


def floor_summary(scores: pd.DataFrame) -> pd.DataFrame:
    ok = scores[scores["status"] == "succeeded"]
    refs = ok[ok["seed"] == -1].pivot_table(index=["dataset_id", "metric_id"], columns="method_id", values="value")
    rows = []
    for (ds_id, cand, metric), grp in ok[ok["role"].str.startswith("candidate")].groupby(["dataset_id", "method_id", "metric_id"]):
        maximize = MAXIMIZE[metric]
        v = grp["value"].to_numpy()
        nc, pos = refs.loc[(ds_id, metric), NO_CHANGE], refs.loc[(ds_id, metric), POSITIVE_CONTROL]
        methods = refs.loc[(ds_id, metric), list(CPU_METHODS)]
        worse_than_nc = cal.worsening(v, nc, maximize) > 0
        # where would no_change land if this candidate were the 0-anchor?
        nc_position = cal.scale(nc, v, pos)
        n_methods_below = [(cal.worsening(methods.to_numpy(), f, maximize) > 0).sum() for f in v]
        rows.append(
            {
                "dataset_id": ds_id,
                "candidate_id": cand,
                "info_class": grp["role"].iloc[0].replace("candidate_", ""),
                "metric_id": metric,
                "n_seeds": len(v),
                "mean": v.mean(),
                "sd": v.std(ddof=1),
                "min": v.min(),
                "max": v.max(),
                "no_change": nc,
                "technical_duplicate": pos,
                "ratio_to_no_change": v.mean() / nc if (not maximize and nc > 0) else np.nan,
                "frac_seeds_worse_than_no_change": worse_than_nc.mean(),
                "frac_seeds_worse_than_technical_duplicate": (cal.worsening(v, pos, maximize) > 0).mean(),
                "no_change_position_if_floor_mean": nc_position.mean(),
                "no_change_position_if_floor_sd": nc_position.std(ddof=1),
                "mean_n_methods_below_floor_of_4": float(np.mean(n_methods_below)),
            }
        )
    return pd.DataFrame(rows)


def scaled_by_floor(scores: pd.DataFrame) -> pd.DataFrame:
    """Scaled score of every method (and of no_change) under every reference option, per seed.

    replace : the candidate is the negative reference; no_change becomes an ordinary method.
    pool    : OpenProblems semantics - the candidate is added to the control pool next to
              no_change and technical_duplicate; the range is [worst, best] over that pool.
    """
    ok = scores[scores["status"] == "succeeded"]
    refs = ok[ok["seed"] == -1].pivot_table(index=["dataset_id", "metric_id"], columns="method_id", values="value")
    rows = []
    entities = [*CPU_METHODS, NO_CHANGE]
    for (ds_id, metric), ref in refs.iterrows():
        maximize = MAXIMIZE[metric]
        nc, pos = ref[NO_CHANGE], ref[POSITIVE_CONTROL]
        for ent in entities:
            rows.append({"floor": NO_CHANGE, "semantics": "current", "seed": -1, "dataset_id": ds_id, "metric_id": metric, "method_id": ent,
                         "negative": nc, "positive": pos, "floor_defined_by": NO_CHANGE, "scaled": float(cal.scale(ref[ent], nc, pos))})
        cands = ok[(ok["dataset_id"] == ds_id) & (ok["metric_id"] == metric) & ok["role"].str.startswith("candidate")]
        for (cand, seed), grp in cands.groupby(["method_id", "seed"]):
            f = float(grp["value"].item())
            for ent in entities:
                rows.append({"floor": cand, "semantics": "replace", "seed": seed, "dataset_id": ds_id, "metric_id": metric, "method_id": ent,
                             "negative": f, "positive": pos, "floor_defined_by": cand, "scaled": float(cal.scale(ref[ent], f, pos))})
            worst, best, worst_id, _ = cal.pool_range(pd.Series({POSITIVE_CONTROL: pos, NO_CHANGE: nc, cand: f}), maximize)
            for ent in entities:
                rows.append({"floor": cand, "semantics": "pool", "seed": seed, "dataset_id": ds_id, "metric_id": metric, "method_id": ent,
                             "negative": worst, "positive": best, "floor_defined_by": worst_id, "scaled": float(cal.scale(ref[ent], worst, best))})
    return pd.DataFrame(rows)


def floor_decision_matrix(scaled: pd.DataFrame, fsum: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (floor, sem), grp in scaled.groupby(["floor", "semantics"]):
        ranked = grp[grp["method_id"].isin(CPU_METHODS)]
        per_cell = ranked.groupby(["dataset_id", "metric_id", "method_id"])["scaled"].agg(["mean", "std", "min"]).reset_index()
        n_cells = len(per_cell)
        nc_pos = grp[grp["method_id"] == NO_CHANGE].groupby(["dataset_id", "metric_id"])["scaled"].mean()
        fs = fsum[fsum["candidate_id"] == floor]
        switches = grp.groupby(["dataset_id", "metric_id"])["floor_defined_by"].nunique()
        rows.append(
            {
                "floor": floor,
                "semantics": sem,
                "info_class": "existing" if floor == NO_CHANGE else fs["info_class"].iloc[0],
                "n_method_metric_query_cells": n_cells,
                "violations_below_floor_at_seed_mean": int((per_cell["mean"] < 0).sum()),
                "violation_rate": float((per_cell["mean"] < 0).mean()),
                "violations_in_any_seed": int((per_cell["min"] < 0).sum()),
                "worst_scaled_score": float(per_cell["mean"].min()),
                "max_seed_sd_of_scaled_score": float(per_cell["std"].max()) if per_cell["std"].notna().any() else 0.0,
                "median_seed_sd_of_scaled_score": float(per_cell["std"].median()) if per_cell["std"].notna().any() else 0.0,
                "no_change_position_min": float(nc_pos.min()),
                "no_change_position_max": float(nc_pos.max()),
                "min_frac_seeds_floor_worse_than_no_change": float(fs["frac_seeds_worse_than_no_change"].min()) if len(fs) else np.nan,
                "n_query_metric_with_floor_identity_switch": int((switches > 1).sum()),
                "n_degenerate_scalings": int(grp["scaled"].isna().sum()),
            }
        )
    order = {NO_CHANGE: 0, **{c: i + 1 for i, c in enumerate([*TRAINING_ONLY_FLOORS, ORACLE_FLOOR])}}
    out = pd.DataFrame(rows)
    return out.sort_values(by=["floor", "semantics"], key=lambda s: s.map(order) if s.name == "floor" else s).reset_index(drop=True)


def rankings_by_floor(scaled: pd.DataFrame) -> pd.DataFrame:
    """Aggregated method scores and ranks under each reference option.

    `clipped`   = OpenProblems report aggregate (clip each scaled score to [0,1], mean over metrics
                  within a dataset, then mean over datasets).
    `unclipped` = the same means without clipping.
    Ranks are computed among the four CPU methods only, so they are comparable across options.
    """
    rows = []
    ranked = scaled[scaled["method_id"].isin(CPU_METHODS)]
    for (floor, sem, seed), grp in ranked.groupby(["floor", "semantics", "seed"]):
        for agg_name, fn in (("clipped", cal.openproblems_aggregate), ("unclipped", lambda s: float(s.mean()))):
            per_ds = grp.groupby(["dataset_id", "method_id"])["scaled"].apply(fn).unstack("dataset_id")
            overall = per_ds.mean(axis=1)
            rank = overall.rank(ascending=False, method="min").astype(int)
            for method in CPU_METHODS:
                row = {"floor": floor, "semantics": sem, "seed": seed, "aggregate": agg_name, "method_id": method,
                       "overall_score": overall[method], "rank": rank[method]}
                row.update({f"score__{ds.split('__', 1)[1]}": per_ds.loc[method, ds] for ds in per_ds.columns})
                rows.append(row)
    per_seed = pd.DataFrame(rows)
    score_cols = [c for c in per_seed.columns if c.startswith("score__")]
    summary = per_seed.groupby(["floor", "semantics", "aggregate", "method_id"]).agg(
        overall_score_mean=("overall_score", "mean"),
        overall_score_sd=("overall_score", "std"),
        modal_rank=("rank", lambda r: int(r.mode().iloc[0])),
        frac_seeds_at_modal_rank=("rank", lambda r: float((r == r.mode().iloc[0]).mean())),
        **{c: (c, "mean") for c in score_cols},
    ).reset_index()
    summary["rank_of_mean_score"] = summary.groupby(["floor", "semantics", "aggregate"])["overall_score_mean"].rank(ascending=False, method="min").astype(int)
    per_seed.to_csv(RESULTS / "rankings_by_floor_per_seed.csv", index=False)
    return summary


# ---------------------------------------------------------------------------------------------
# Permutation null
# ---------------------------------------------------------------------------------------------


def permutation_null_tables(scores: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    null = pd.read_csv(RESULTS / "permutation_null.csv")
    ok = scores[(scores["status"] == "succeeded") & (scores["seed"] == -1)]
    summary = null.groupby(["dataset_id", "candidate_id", "metric_id"])["value"].agg(
        n="size", mean="mean", sd="std", q025=lambda v: v.quantile(0.025), median="median", q975=lambda v: v.quantile(0.975), min="min", max="max"
    ).reset_index()
    rows = []
    for (ds_id, cand, metric), grp in null.groupby(["dataset_id", "candidate_id", "metric_id"]):
        maximize = MAXIMIZE[metric]
        v = grp["value"].to_numpy()
        for method in (NO_CHANGE, *CPU_METHODS):
            x = ok.query("dataset_id == @ds_id and method_id == @method and metric_id == @metric")["value"].item()
            n_as_good = int((v >= x).sum() if maximize else (v <= x).sum())
            rows.append(
                {
                    "dataset_id": ds_id, "null": cand, "metric_id": metric, "method_id": method, "value": x,
                    "null_mean": v.mean(), "null_sd": v.std(ddof=1),
                    "z_better_than_null": (x - v.mean()) / v.std(ddof=1) * (1 if maximize else -1),
                    "n_null_at_least_as_good": n_as_good, "n_null": len(v),
                    "empirical_p_better_than_null": (1 + n_as_good) / (len(v) + 1),
                }
            )
    positions = pd.DataFrame(rows)

    # Analytic check of the MSE null: E[MSE_perm] - MSE_no_change ~ ||delta||^2/G + 2*mean(a)*mean(delta),
    # a = mean_phi(source) - mean_phi(target). Ignores clipping at zero and split-level variation.
    theory = []
    for ds_id in discover_datasets():
        ddir = DATA / ds_id
        train, test, sol = (ad.read_zarr(ddir / f"{n}.anndata.zarr") for n in ("train", "test", "solution"))
        deltas, _ = cc.context_shift_per_section(train, test, toward_context=str(train.uns["target_context"]))
        if len(deltas) != 1:
            continue  # the closed-form check below is written for single-section datasets (the CI data)
        (delta,) = deltas.values()
        phi = np.asarray(sol.layers["normalized"].toarray() if hasattr(sol.layers["normalized"], "toarray") else sol.layers["normalized"], dtype=np.float64)
        pop = sol.obs["population"].astype(str).to_numpy()
        a = phi[pop == "source"].mean(axis=0) - phi[pop == "target"].mean(axis=0)
        te_phi = np.asarray(test.layers["normalized"].toarray() if hasattr(test.layers["normalized"], "toarray") else test.layers["normalized"], dtype=np.float64)
        realized = np.clip(te_phi + delta, 0, None).mean(axis=0) - te_phi.mean(axis=0)
        g = len(delta)
        nc_mse = ok.query("dataset_id == @ds_id and method_id == @NO_CHANGE and metric_id == 'mse'")["value"].item()
        measured = summary.query("dataset_id == @ds_id and candidate_id == 'permuted_shift' and metric_id == 'mse'")["mean"].item() - nc_mse
        # Same expectation WITH clipping, from whole-population means (no split halves): rebuild the
        # same permutations as the null and average  mean_g[(a + r)^2 - a^2],  r = realised mean shift.
        n_null = int(summary.query("dataset_id == @ds_id and candidate_id == 'permuted_shift' and metric_id == 'mse'")["n"].item())
        src_mean = te_phi.mean(axis=0)
        clipped_excess, realized_l2, cross = [], [], []
        for seed in range(n_null):
            r = cc.permuted_shift(train, test, seed=seed, binned=False).prediction.astype(np.float64).mean(axis=0) - src_mean
            clipped_excess.append(float(np.mean((a + r) ** 2 - a**2)))
            realized_l2.append(float(r @ r / len(r)))
            cross.append(float(2 * (a @ r) / len(r)))
        theory.append(
            {
                "dataset_id": ds_id, "n_genes": g,
                "delta_sq_norm_over_G": float(delta @ delta / g),
                "cross_term_2_mean_a_mean_delta": float(2 * a.mean() * delta.mean()),
                "predicted_excess_mse_no_clipping": float(delta @ delta / g + 2 * a.mean() * delta.mean()),
                "predicted_excess_mse_with_clipping_population_means": float(np.mean(clipped_excess)),
                "with_clipping__realized_shift_sq_norm_over_G": float(np.mean(realized_l2)),
                "with_clipping__cross_term_2_a_dot_r_over_G": float(np.mean(cross)),
                "measured_excess_mse_null_mean_minus_no_change": measured,
                "true_shift_sq_norm_over_G": float(a @ a / g),
                "delta_l2": float(np.linalg.norm(delta)), "true_shift_l2": float(np.linalg.norm(a)),
                "realized_shift_l2_after_clipping": float(np.linalg.norm(realized)),
                "expected_null_sd_of_pearson_1_over_sqrt_G_minus_1": 1 / np.sqrt(g - 1),
                "corr_abs_delta_with_source_expression": float(np.corrcoef(np.abs(delta), te_phi.mean(axis=0))[0, 1]),
                "corr_abs_true_shift_with_source_expression": float(np.corrcoef(np.abs(a), te_phi.mean(axis=0))[0, 1]),
            }
        )
    return summary, positions, pd.DataFrame(theory)


def main() -> None:
    assert_metric_directions()
    pd.set_option("display.width", 250, "display.max_columns", 40)
    scores = load_scores()
    scores.to_csv(RESULTS / "all_scores.csv", index=False)

    integrity = cal.integrity_report(scores, MAXIMIZE, POSITIVE_CONTROL, NO_CHANGE)
    integrity.to_csv(RESULTS / "integrity_report.csv", index=False)
    print("== integrity\n", integrity[["check", "n_problems"]].to_string(index=False))

    per_eval = per_evaluation_table()
    per_eval.to_csv(RESULTS / "per_evaluation.csv", index=False)

    rel = relative_to_no_change(scores, per_eval)
    rel.to_csv(RESULTS / "relative_to_no_change.csv", index=False)
    show = ["dataset_id", "method_id", "metric_id", "value", "no_change", "relative_change_pct_signed", "scaled_unclipped", "n_split_evaluations_worse", "verdict_vs_no_change"]
    print("\n== relative to no_change\n", rel[show].assign(dataset_id=rel["dataset_id"].str.split("__").str[1]).round(4).to_string(index=False))

    viol = rel.groupby(["dataset_id", "metric_id"]).agg(
        n_methods=("method_id", "size"),
        n_worse_point_estimate=("worse_than_no_change_by", lambda s: int((s > 0).sum())),
        n_worse_consistently=("verdict_vs_no_change", lambda s: int((s == "worse").sum())),
        n_indistinguishable=("verdict_vs_no_change", lambda s: int((s == "indistinguishable").sum())),
        max_severity_scaled_units=("scaled_unclipped", lambda s: float(max(0.0, -s.min()))),
    ).reset_index()
    viol.to_csv(RESULTS / "violations_summary.csv", index=False)
    print("\n== violations\n", viol.assign(dataset_id=viol["dataset_id"].str.split("__").str[1]).round(4).to_string(index=False))

    opc = openproblems_comparison(rel)
    if len(opc):
        opc.to_csv(RESULTS / "openproblems_comparison.csv", index=False)
        print("\n== OpenProblems QC vs report vs independent\n", opc.drop(columns=["dataset_id"]).round(4).to_string(index=False))
    else:
        print("\n== OpenProblems QC comparison skipped (no QC reproduction for these datasets)")

    fsum = floor_summary(scores)
    fsum.to_csv(RESULTS / "floor_summary.csv", index=False)
    print("\n== candidate floors\n", fsum.assign(dataset_id=fsum["dataset_id"].str.split("__").str[1]).drop(columns=["info_class", "n_seeds", "technical_duplicate"]).round(3).to_string(index=False))

    scaled = scaled_by_floor(scores)
    scaled.to_csv(RESULTS / "scaled_by_floor.csv", index=False)
    decision = floor_decision_matrix(scaled, fsum)
    decision.to_csv(RESULTS / "floor_decision_matrix.csv", index=False)
    print("\n== decision matrix\n", decision.round(3).T.to_string())

    ranks = rankings_by_floor(scaled)
    ranks.to_csv(RESULTS / "rankings_by_floor.csv", index=False)
    piv = ranks.pivot_table(index=["aggregate", "floor", "semantics"], columns="method_id", values="overall_score_mean")[list(CPU_METHODS)]
    print("\n== aggregated scores by reference option\n", piv.round(3).to_string())
    pivr = ranks.pivot_table(index=["aggregate", "floor", "semantics"], columns="method_id", values="rank_of_mean_score")[list(CPU_METHODS)]
    print("\n== ranks\n", pivr.astype(int).to_string())

    nsum, npos, theory = permutation_null_tables(scores)
    nsum.to_csv(RESULTS / "permutation_null_summary.csv", index=False)
    npos.to_csv(RESULTS / "permutation_null_method_positions.csv", index=False)
    theory.to_csv(RESULTS / "permutation_null_theory_check.csv", index=False)
    print("\n== permutation null summary\n", nsum.assign(dataset_id=nsum["dataset_id"].str.split("__").str[1]).round(4).to_string(index=False))
    sel = npos[(npos["null"] == "permuted_shift")]
    print("\n== methods vs unbinned permutation null\n", sel.assign(dataset_id=sel["dataset_id"].str.split("__").str[1]).drop(columns=["null", "n_null"]).round(4).to_string(index=False))
    print("\n== theory check\n", theory.round(4).T.to_string())


if __name__ == "__main__":
    main()
