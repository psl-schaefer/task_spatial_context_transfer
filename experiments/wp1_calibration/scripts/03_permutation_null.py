#!/usr/bin/env python3
"""Step 3 - permutation null distribution of the three metrics (500 gene-label permutations).

The ten scripted seeds of step 2 are enough to estimate a mean, not a distribution. Here the same
candidate (`permuted_shift`, with and without expression bins) is rebuilt for seeds 0..N-1 and
scored in-process with `spatial_context_utils.evaluate_predictions` - the exact function the three
Viash metric scripts call. Seeds 0..9 must reproduce the scripted values of step 2 (asserted).

Output: `results/permutation_null.csv`.
"""

from __future__ import annotations

import sys
import time

import anndata as ad
import numpy as np
import pandas as pd

import candidate_controls as cc
from evaluation_detail import evaluate_predictions
from wp1_common import DATA, METRICS, RESULTS, discover_datasets

N_NULL = int(sys.argv[1]) if len(sys.argv) > 1 else 500


def main() -> None:
    scripted = pd.read_csv(RESULTS / "candidate_runs.csv")
    rows = []
    datasets = discover_datasets()
    for ds_id in datasets:
        ddir = DATA / ds_id
        train = ad.read_zarr(ddir / "train.anndata.zarr")
        test = ad.read_zarr(ddir / "test.anndata.zarr")
        solution = ad.read_zarr(ddir / "solution.anndata.zarr")
        for cand_id, binned in (("permuted_shift", False), ("permuted_shift_binned", True)):
            start = time.perf_counter()
            for seed in range(N_NULL):
                cand = cc.permuted_shift(train, test, seed=seed, binned=binned)
                scores = evaluate_predictions(solution, cc.to_prediction_adata(test, cand.prediction, cand_id))
                rows.extend(
                    {"dataset_id": ds_id, "candidate_id": cand_id, "seed": seed, "metric_id": m, "value": scores[m]} for m in METRICS
                )
            print(f"{ds_id} {cand_id}: {N_NULL} permutations in {time.perf_counter() - start:.1f}s", flush=True)

    null = pd.DataFrame(rows)
    check = null.merge(
        scripted[scripted["status"] == "succeeded"][["dataset_id", "candidate_id", "seed", "metric_id", "value"]],
        on=["dataset_id", "candidate_id", "seed", "metric_id"],
        suffixes=("", "_scripted"),
        validate="one_to_one",
    )
    worst = float((check["value"] - check["value_scripted"]).abs().max())
    print(f"in-process vs scripted metric values on {len(check)} shared (seed, metric) pairs: max abs diff = {worst:.3e}")
    assert len(check) == len(datasets) * 2 * 10 * 3 and worst < 1e-12
    null.to_csv(RESULTS / "permutation_null.csv", index=False)
    print(null.groupby(["dataset_id", "candidate_id", "metric_id"])["value"].agg(["mean", "std", "min", "max"]).round(4).to_string())


if __name__ == "__main__":
    main()
