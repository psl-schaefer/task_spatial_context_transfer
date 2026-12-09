"""Per-evaluation view of the task metrics (research instrumentation, not a new metric).

`spatial_context_utils.evaluate_predictions` returns one number per metric. For uncertainty
statements we also need the individual (section, repeat, orientation, draw) values that are averaged
into that number. `evaluate_detailed` is an instrumented mirror of the official loop: identical
arithmetic, identical seeds, but it keeps every intermediate value.

It is only trusted because `03_analysis.py` asserts, for every prediction it is used on, that
re-aggregating its records reproduces the official metric value to floating-point precision.
"""

from __future__ import annotations

import json
import sys
import zlib

import numpy as np
import pandas as pd
import scipy.sparse as sp

from wp1_common import SHARED

if str(SHARED) not in sys.path:
    sys.path.insert(0, str(SHARED))

from spatial_context_utils import (  # noqa: E402
    MIN_RELIABILITY,
    N_DIST_CELLS,
    N_SUBSAMPLES,
    FrozenPCA,
    evaluate_predictions,
    exact_energy_distance,
    pearson_corr,
    spearman_brown,
)

__all__ = ["evaluate_detailed", "aggregate_like_official", "evaluate_predictions"]


def _rows(matrix, idx) -> np.ndarray:
    block = matrix[idx]
    block = block.toarray() if sp.issparse(block) else np.asarray(block)
    return np.clip(block, 0.0, None).astype(np.float64)


def evaluate_detailed(solution, prediction, *, with_energy: bool = True) -> pd.DataFrame:
    """One row per (section, repeat, orientation, draw) with all three metric values.

    For `technical_duplicate` predictions (`uns["control_mode"]`) there is one row per
    (section, repeat, orientation) and `draw` is -1, exactly as in the official scorer.
    """
    sol_phi = solution.layers["normalized"]
    if sp.issparse(sol_phi):
        sol_phi = sol_phi.tocsr()
    pop = solution.obs["population"].astype(str).to_numpy()
    sec = solution.obs["section_id"].astype(str).to_numpy()
    halves = np.asarray(solution.obsm["split_halves"], dtype=np.int8)
    kinds = json.loads(solution.uns["split_kinds_json"])
    study_id, query_id = str(solution.uns["study_id"]), str(solution.uns["query_id"])
    n_repeats, n_draws = int(solution.uns["n_repeats"]), int(solution.uns["n_draws"])
    pca = FrozenPCA(
        mean=np.asarray(solution.var["pca50_mean"], dtype=np.float64),
        components=np.asarray(solution.varm["pca50_components"], dtype=np.float64),
    )
    is_tech_dup = str(prediction.uns.get("control_mode", "")) == "technical_duplicate"

    pred = prediction.layers["prediction"]
    pred = pred.toarray() if sp.issparse(pred) else np.asarray(pred)
    pred = np.clip(pred.astype(np.float64), 0.0, None)
    pred_ids = prediction.obs["source_cell_id"].astype(str).to_numpy()
    pred_draw = prediction.obs["draw"].astype(int).to_numpy()
    sol_names = solution.obs_names.astype(str).to_numpy()
    draw_maps = {d: pd.Series(np.flatnonzero(pred_draw == d), index=pred_ids[pred_draw == d]) for d in range(n_draws)}

    records = []
    for sec_name in sorted(set(sec)):
        src_rows = np.flatnonzero((pop == "source") & (sec == sec_name))
        tgt_rows = np.flatnonzero((pop == "target") & (sec == sec_name))
        if not len(src_rows) or not len(tgt_rows):
            continue
        for repeat in range(n_repeats):
            if "none" in (kinds.get(f"{sec_name}|{repeat}|source", "none"), kinds.get(f"{sec_name}|{repeat}|target", "none")):
                continue
            h_src, h_tgt = halves[src_rows, repeat], halves[tgt_rows, repeat]
            for orientation in (0, 1):
                a, b = (0, 1) if orientation == 0 else (1, 0)
                s1, s2 = src_rows[h_src == a], src_rows[h_src == b]
                ta, tb = tgt_rows[h_tgt == a], tgt_rows[h_tgt == b]
                s1_mean, s2_mean = _rows(sol_phi, s1).mean(axis=0), _rows(sol_phi, s2).mean(axis=0)
                ta_mat, tb_mat = _rows(sol_phi, ta), _rows(sol_phi, tb)
                ta_mean, tb_mean = ta_mat.mean(axis=0), tb_mat.mean(axis=0)
                delta_true = ta_mean - s1_mean
                reliability = spearman_brown(pearson_corr(delta_true, tb_mean - s2_mean))

                seed = [zlib.crc32(str(p).encode()) for p in (study_id, query_id, sec_name, repeat, orientation)]
                rng = np.random.default_rng(seed)
                n_sub = int(min(N_DIST_CELLS, len(s2), len(ta), len(tb)))
                sub_s2 = [np.sort(rng.choice(len(s2), n_sub, replace=False)) for _ in range(N_SUBSAMPLES)]
                sub_tb = [np.sort(rng.choice(len(tb), n_sub, replace=False)) for _ in range(N_SUBSAMPLES)]
                sub_ta = [np.sort(rng.choice(len(ta), n_sub, replace=False)) for _ in range(N_SUBSAMPLES)]
                truth = [pca.transform(ta_mat[r]) for r in sub_ta] if with_energy else []
                base = {
                    "section_id": sec_name,
                    "repeat": repeat,
                    "orientation": orientation,
                    "reliability": reliability,
                    "n_s2": len(s2),
                    "n_ta": len(ta),
                    "n_tb": len(tb),
                    "n_sub": n_sub,
                }
                if is_tech_dup:
                    delta_dup = tb_mean - s2_mean
                    records.append(
                        {
                            **base,
                            "draw": -1,
                            "energy_distance": float(np.mean([exact_energy_distance(truth[i], pca.transform(tb_mat[sub_tb[i]])) for i in range(N_SUBSAMPLES)])) if with_energy else np.nan,
                            "mse": float(np.mean((tb_mean - ta_mean) ** 2)),
                            "pearson_delta": 0.0 if np.ptp(delta_dup) == 0 else pearson_corr(delta_true, delta_dup),
                        }
                    )
                    continue
                s2_ids = sol_names[s2]
                for d in range(n_draws):
                    pred_s2 = pred[draw_maps[d].loc[s2_ids].to_numpy()]
                    pred_mean = pred_s2.mean(axis=0)
                    delta_pred = pred_mean - s2_mean
                    records.append(
                        {
                            **base,
                            "draw": d,
                            "energy_distance": float(np.mean([exact_energy_distance(truth[i], pca.transform(pred_s2[sub_s2[i]])) for i in range(N_SUBSAMPLES)])) if with_energy else np.nan,
                            "mse": float(np.mean((pred_mean - ta_mean) ** 2)),
                            "pearson_delta": 0.0 if np.ptp(delta_pred) == 0 else pearson_corr(delta_true, delta_pred),
                        }
                    )
    return pd.DataFrame.from_records(records)


def aggregate_like_official(detail: pd.DataFrame) -> dict[str, float]:
    """Re-aggregate per-evaluation records exactly as `evaluate_predictions` does."""
    out = {}
    for metric in ("energy_distance", "mse", "pearson_delta"):
        per_section = []
        for _, grp in detail.groupby("section_id", sort=False):
            if metric == "pearson_delta":
                # the official code keeps one reliability value per (repeat, orientation)
                rel = grp.drop_duplicates(["repeat", "orientation"])["reliability"].to_numpy()
                mean_rel = float(np.nanmean(rel)) if len(rel) else np.nan
                if not np.isfinite(mean_rel) or mean_rel < MIN_RELIABILITY:
                    continue
            vals = grp[metric].to_numpy()
            vals = vals[np.isfinite(vals)]
            if len(vals):
                per_section.append(float(np.mean(vals)))
        out[metric] = float(np.mean(per_section)) if per_section else float("nan")
    return out
