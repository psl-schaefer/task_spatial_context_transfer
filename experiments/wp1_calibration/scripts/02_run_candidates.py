#!/usr/bin/env python3
"""Step 2 - build every candidate negative control and score it with the repository's metrics.

Output: `results/candidate_runs.csv` (one row per candidate x query x seed x metric, including
status, runtimes, configuration and paths) and `results/candidate_checks.csv` (contract checks).
"""

from __future__ import annotations

import json
import shutil
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd

import candidate_controls as cc
from wp1_common import (
    DATA,
    METRICS,
    N_SEEDS,
    PRED,
    RESULTS,
    SCORES,
    discover_datasets,
    git_revision,
    run_metric,
)

# candidate id -> (builder taking (train, test, solution, seed), needs seed loop)
CANDIDATES = {
    "permuted_shift": (lambda tr, te, sol, seed: cc.permuted_shift(tr, te, seed=seed, binned=False), True),
    "permuted_shift_binned": (lambda tr, te, sol, seed: cc.permuted_shift(tr, te, seed=seed, binned=True), True),
    "wrong_cell_type": (lambda tr, te, sol, seed: cc.wrong_cell_type(tr, te, seed=seed), True),
    "wrong_context_shift": (lambda tr, te, sol, seed: cc.wrong_context_shift(tr, te), False),
    "oracle_permuted_true_shift": (lambda tr, te, sol, seed: cc.oracle_permuted_true_shift(tr, te, sol, seed=seed), True),
}


def main() -> None:
    rows, checks = [], []
    for ds_id in discover_datasets():
        query_id = ds_id.split("__", 1)[1]
        ddir = DATA / ds_id
        sol_p = ddir / "solution.anndata.zarr"
        train = ad.read_zarr(ddir / "train.anndata.zarr")
        test = ad.read_zarr(ddir / "test.anndata.zarr")
        solution = ad.read_zarr(sol_p)

        # Guard: our re-implementation of the response estimator must equal the ct_mean_shift component.
        deltas, _ = cc.context_shift_per_section(train, test, toward_context=str(train.uns["target_context"]))
        ours = cc.apply_shift(test, deltas)
        theirs = ad.read_zarr(PRED / ds_id / "ct_mean_shift" / "prediction.anndata.zarr")
        assert (theirs.obs_names == test.obs_names).all()
        max_diff = float(np.abs(ours - np.asarray(theirs.layers["prediction"])).max())
        assert max_diff == 0.0, f"response estimator diverges from ct_mean_shift (max diff {max_diff})"
        checks.append({"dataset_id": ds_id, "check": "estimator_reproduces_ct_mean_shift", "passed": True, "detail": f"max abs diff {max_diff}"})

        for cand_id, (builder, stochastic) in CANDIDATES.items():
            seeds = range(N_SEEDS) if stochastic else [0]
            previous = None
            for seed in seeds:
                base = {
                    "dataset_id": ds_id,
                    "query_id": query_id,
                    "normalization_id": str(test.uns["normalization_id"]),
                    "candidate_id": cand_id,
                    "seed": seed,
                }
                start = time.perf_counter()
                try:
                    cand = builder(train, test, solution, seed)
                except cc.CandidateUnavailable as exc:
                    for metric in METRICS:
                        rows.append({**base, "metric_id": metric, "value": np.nan, "status": "unavailable", "status_detail": str(exc)})
                    print(f"-- {ds_id} {cand_id}: UNAVAILABLE ({exc})", flush=True)
                    break
                build_runtime = time.perf_counter() - start

                # Determinism: rebuilding with the same seed must give the identical matrix.
                again = builder(train, test, solution, seed)
                deterministic = bool(np.array_equal(cand.prediction, again.prediction))
                differs_across_seeds = None if previous is None else bool(not np.array_equal(cand.prediction, previous))
                previous = cand.prediction

                out = cc.to_prediction_adata(test, cand.prediction, cand_id)
                pred_p = PRED / ds_id / cand_id / f"seed{seed}" / "prediction.anndata.zarr"
                if pred_p.exists():
                    shutil.rmtree(pred_p)
                pred_p.parent.mkdir(parents=True, exist_ok=True)
                out.write_zarr(pred_p)

                # Contract checks on what was actually written to disk.
                back = ad.read_zarr(pred_p)
                contract = {
                    "rows_aligned_with_test": bool((back.obs_names == test.obs_names).all()),
                    "genes_aligned_with_test": bool((back.var_names == test.var_names).all()),
                    "source_cell_id_matches": bool((back.obs["source_cell_id"].astype(str).to_numpy() == test.obs["source_cell_id"].astype(str).to_numpy()).all()),
                    "draw_matches": bool((back.obs["draw"].to_numpy() == test.obs["draw"].to_numpy()).all()),
                    "dataset_id_matches": str(back.uns["dataset_id"]) == ds_id,
                    "method_id_matches": str(back.uns["method_id"]) == cand_id,
                    "no_control_mode": "control_mode" not in back.uns,
                    "finite_nonnegative": bool(np.isfinite(back.layers["prediction"]).all() and (np.asarray(back.layers["prediction"]) >= 0).all()),
                    "deterministic_same_seed": deterministic,
                }
                if differs_across_seeds is not None:
                    contract["differs_across_seeds"] = differs_across_seeds
                for name, passed in contract.items():
                    checks.append({"dataset_id": ds_id, "candidate_id": cand_id, "seed": seed, "check": name, "passed": passed})

                for metric in METRICS:
                    score_p = SCORES / ds_id / cand_id / f"seed{seed}" / f"{metric}.json"
                    value, metric_runtime = run_metric(metric, sol_p, pred_p, score_p)
                    rows.append(
                        {
                            **base,
                            "metric_id": metric,
                            "value": value,
                            "status": "succeeded",
                            "info_class": cand.info_class,
                            "stochastic": cand.stochastic,
                            "build_runtime_s": build_runtime,
                            "metric_runtime_s": metric_runtime,
                            "config_json": json.dumps(cand.details, sort_keys=True),
                            "input_dir": str(ddir),
                            "prediction_path": str(pred_p),
                            "score_path": str(score_p),
                        }
                    )
                print(f"-- {ds_id} {cand_id} seed={seed}: " + ", ".join(f"{r['metric_id']}={r['value']:.4f}" for r in rows[-3:]), flush=True)

    runs = pd.DataFrame(rows)
    runs["git_revision"] = git_revision()
    runs.to_csv(RESULTS / "candidate_runs.csv", index=False)
    checks_df = pd.DataFrame(checks)
    checks_df.to_csv(RESULTS / "candidate_checks.csv", index=False)
    n_fail = int((~checks_df["passed"]).sum())
    print(f"\ncontract checks: {len(checks_df)} run, {n_fail} failed")
    print(runs.groupby(["dataset_id", "candidate_id", "status"]).size().to_string())
    if n_fail:
        print(checks_df[~checks_df["passed"]].to_string())
        sys.exit(1)


if __name__ == "__main__":
    main()
