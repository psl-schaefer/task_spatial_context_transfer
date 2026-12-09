#!/usr/bin/env python3
"""Step 6 (optional pilot, Task G) - can the population metrics see WHERE a prediction was placed?

Three small experiments on the existing CPU predictions of both CI queries.

G1  Split-preserving shuffle. Predicted profiles are permuted among source cells that share the
    same section, the same anchor draw and the same half-assignment in all five split repeats.
    Every evaluation population S_2 then contains exactly the same multiset of predicted profiles,
    but each profile now sits at another cell's anchor. Scored with the official
    `evaluate_predictions`.

G2  How much of a prediction depends on the anchor at all? Share of the prediction variance that
    lies between the three anchor draws of the same source cell.

G3  Proof of concept for a neighbourhood-conditioned score. Every anchor is the position of a real
    held-out target cell, so the observed focal cells around the anchor give a local truth. We
    correlate the anchor-specific part of the prediction with the anchor-specific part of that
    local truth and compare with a null in which the local truths are reassigned at random among
    the unique anchors (rows that share an anchor keep sharing one truth).

Exploratory only: one section, two queries, no independent validation.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

from evaluation_detail import evaluate_predictions
from wp1_common import DATA, METHODS as CPU_METHODS, METRICS, NO_CHANGE, PRED, RESULTS, WP1_BASE_SEED, discover_datasets

N_SHUFFLES = 20
N_NULL = 500
K_LOCAL = (1, 5, 10, 20)


def dense(x) -> np.ndarray:
    return np.asarray(x.toarray() if sp.issparse(x) else x, dtype=np.float64)


def split_classes(test: ad.AnnData, solution: ad.AnnData) -> np.ndarray:
    """Class label per test row: (section, draw, half pattern over all repeats of its source cell)."""
    halves = pd.DataFrame(np.asarray(solution.obsm["split_halves"]), index=solution.obs_names.astype(str))
    pattern = halves.astype(str).agg("".join, axis=1)
    src = test.obs["source_cell_id"].astype(str)
    return (test.obs["section_id"].astype(str) + "|" + test.obs["draw"].astype(str) + "|" + src.map(pattern).to_numpy()).to_numpy()


def shuffle_within(classes: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    perm = np.arange(len(classes))
    for c in np.unique(classes):
        idx = np.flatnonzero(classes == c)
        perm[idx] = idx[rng.permutation(len(idx))]
    return perm


def within_cell_center(matrix: np.ndarray, cell_codes: np.ndarray) -> np.ndarray:
    """Subtract each source cell's mean over its anchor draws (removes everything anchor-independent)."""
    n_cells = cell_codes.max() + 1
    sums = np.zeros((n_cells, matrix.shape[1]))
    np.add.at(sums, cell_codes, matrix)
    counts = np.bincount(cell_codes, minlength=n_cells)[:, None]
    return matrix - (sums / counts)[cell_codes]


def flat_corr(a: np.ndarray, b: np.ndarray) -> float:
    a, b = a.ravel(), b.ravel()
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def main() -> None:
    inv_rows, var_rows, anchor_rows = [], [], []
    for ds_id in discover_datasets():
        ddir = DATA / ds_id
        test = ad.read_zarr(ddir / "test.anndata.zarr")
        solution = ad.read_zarr(ddir / "solution.anndata.zarr")
        if test.obs["section_id"].nunique() != 1:
            print(f"{ds_id}: skipped - the pilot is written for single-section datasets", flush=True)
            continue
        classes = split_classes(test, solution)
        class_sizes = pd.Series(classes).value_counts()
        cell_codes = pd.factorize(test.obs["source_cell_id"].astype(str))[0]

        # Local truth around every anchor: mean phi of the k nearest observed target focal cells.
        tgt = solution[(solution.obs["population"] == "target").to_numpy()]
        tgt_phi = dense(tgt.layers["normalized"])
        tree = cKDTree(np.asarray(tgt.obsm["spatial"], dtype=np.float64))
        anchor_xy = np.asarray(test.obsm["spatial"], dtype=np.float64)
        _, anchor_first, anchor_inv = np.unique(anchor_xy, axis=0, return_index=True, return_inverse=True)
        anchor_inv = anchor_inv.ravel()
        dist0, _ = tree.query(anchor_xy, k=1)
        assert dist0.max() == 0.0, "every anchor must coincide with an observed target cell"
        local_truth = {}
        for k in K_LOCAL:
            _, idx = tree.query(anchor_xy, k=k)
            idx = idx.reshape(len(anchor_xy), -1)
            local_truth[k] = tgt_phi[idx].mean(axis=1)

        for method in (NO_CHANGE, *CPU_METHODS):
            pred_ad = ad.read_zarr(PRED / ds_id / method / "prediction.anndata.zarr")
            assert (pred_ad.obs_names == test.obs_names).all()
            pred = dense(pred_ad.layers["prediction"])
            base = evaluate_predictions(solution, pred_ad)

            # ---- G1: split-preserving shuffle ------------------------------------------------
            for s in range(N_SHUFFLES):
                rng = np.random.default_rng([WP1_BASE_SEED, 61, s])
                perm = shuffle_within(classes, rng)
                shuffled = pred_ad.copy()
                shuffled.layers["prediction"] = pred[perm].astype(np.float32)
                got = evaluate_predictions(solution, shuffled)
                moved = float((np.abs(pred[perm] - pred).max(axis=1) > 0).mean())
                for metric in METRICS:
                    inv_rows.append(
                        {"dataset_id": ds_id, "method_id": method, "shuffle": s, "metric_id": metric, "original": base[metric],
                         "shuffled": got[metric], "abs_change": abs(got[metric] - base[metric]), "frac_rows_with_changed_profile": moved}
                    )

            # ---- G2: anchor-dependent share of the prediction ---------------------------------
            anchor_part = within_cell_center(pred, cell_codes)
            total = pred - pred.mean(axis=0)
            var_rows.append(
                {"dataset_id": ds_id, "method_id": method,
                 "anchor_dependent_variance_share": float((anchor_part**2).sum() / (total**2).sum()),
                 "rms_anchor_effect": float(np.sqrt((anchor_part**2).mean())),
                 "rms_total_deviation": float(np.sqrt((total**2).mean()))}
            )

            # ---- G3: anchor-effect correlation with local truth -------------------------------
            for k in K_LOCAL:
                truth_part = within_cell_center(local_truth[k], cell_codes)
                observed = flat_corr(anchor_part, truth_part)
                null = np.full(N_NULL, np.nan)
                if np.isfinite(observed):
                    # Null: reassign local truths among the UNIQUE anchors. Rows that share an anchor keep
                    # sharing one truth, so the null respects that rows are not independent.
                    rng = np.random.default_rng([WP1_BASE_SEED, 63, k])
                    truth_unique = local_truth[k][anchor_first]
                    for i in range(N_NULL):
                        shuffled_truth = truth_unique[rng.permutation(len(truth_unique))][anchor_inv]
                        null[i] = flat_corr(anchor_part, within_cell_center(shuffled_truth, cell_codes))
                anchor_rows.append(
                    {"dataset_id": ds_id, "method_id": method, "k_local_target_cells": k, "anchor_effect_correlation": observed,
                     "null_mean": float(np.nanmean(null)) if np.isfinite(observed) else np.nan,
                     "null_sd": float(np.nanstd(null, ddof=1)) if np.isfinite(observed) else np.nan,
                     "null_q975": float(np.nanquantile(null, 0.975)) if np.isfinite(observed) else np.nan,
                     "empirical_p_one_sided": float((1 + (null >= observed).sum()) / (N_NULL + 1)) if np.isfinite(observed) else np.nan,
                     "n_rows": len(pred), "n_unique_anchors": int(len(np.unique(anchor_xy, axis=0)))}
                )
        print(f"{ds_id}: {len(class_sizes)} shuffle classes, median size {int(class_sizes.median())}, "
              f"{int((class_sizes == 1).sum())} singleton classes", flush=True)

    inv = pd.DataFrame(inv_rows)
    inv.to_csv(RESULTS / "spatial_pilot_shuffle_invariance.csv", index=False)
    inv_sum = inv.groupby(["dataset_id", "method_id", "metric_id"]).agg(
        original=("original", "first"), shuffled_mean=("shuffled", "mean"), max_abs_change=("abs_change", "max"),
        frac_rows_changed=("frac_rows_with_changed_profile", "mean")).reset_index()
    inv_sum["max_abs_change_relative"] = inv_sum["max_abs_change"] / inv_sum["original"].abs().replace(0, np.nan)
    inv_sum.to_csv(RESULTS / "spatial_pilot_shuffle_invariance_summary.csv", index=False)
    var = pd.DataFrame(var_rows)
    var.to_csv(RESULTS / "spatial_pilot_anchor_variance.csv", index=False)
    anchor = pd.DataFrame(anchor_rows)
    anchor.to_csv(RESULTS / "spatial_pilot_anchor_effect.csv", index=False)

    pd.set_option("display.width", 220)
    short = lambda d: d.assign(dataset_id=d["dataset_id"].str.split("__").str[1])  # noqa: E731
    print("\n== G1 shuffle invariance\n", short(inv_sum).round(6).to_string(index=False))
    print("\n== G2 anchor-dependent variance share\n", short(var).round(5).to_string(index=False))
    print("\n== G3 anchor-effect correlation\n", short(anchor).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
