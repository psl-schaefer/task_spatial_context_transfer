#!/usr/bin/env python3
"""Step 1 - build both CI queries and score the existing controls + CPU methods on them.

For every query in the CI common dataset this script
  1. runs the repository's `process_dataset` component natively -> train / test / solution,
  2. runs the two existing controls and the four CPU methods natively -> predictions,
  3. scores every prediction with the repository's three Viash metric scripts,
  4. writes one tidy table `results/baseline_scores.csv`.

Validation built in:
  * the astrocyte train/test/solution stores must be numerically identical to the committed
    `resources_test/` stores used by the Nextflow benchmark;
  * the natively computed astrocyte scores must equal the full-precision Nextflow scores in
    `temp/results/testrun_2026-12-08_17-07-33/results/score_uns.yaml`.

GPU methods (cellina, steamboat, spatialprop) are NOT run here; they are recorded as `not_run`.
"""

from __future__ import annotations

import json
import shutil
import sys

import numpy as np
import pandas as pd
import yaml

from wp1_common import (
    CI_QUERIES,
    COMMON_CI,
    CONTROLS,
    CPU_METHODS,
    GPU_METHODS,
    METRICS,
    NEXTFLOW_RUN,
    PRED,
    REPO,
    RESULTS,
    SCORES,
    SRC,
    assert_metric_directions,
    dataset_dir,
    dataset_id,
    git_revision,
    run_metric,
    run_repo_script,
)


def stores_equal(a_path, b_path) -> list[str]:
    """Return a list of differences between two AnnData Zarr stores (empty list = identical)."""
    import anndata as ad
    import scipy.sparse as sp

    a, b = ad.read_zarr(a_path), ad.read_zarr(b_path)
    problems = []
    if a.shape != b.shape:
        return [f"shape {a.shape} != {b.shape}"]
    if not (a.obs_names == b.obs_names).all():
        problems.append("obs_names differ")
    if not (a.var_names == b.var_names).all():
        problems.append("var_names differ")
    for layer in a.layers:
        xa, xb = a.layers[layer], b.layers[layer]
        xa = xa.toarray() if sp.issparse(xa) else np.asarray(xa)
        xb = xb.toarray() if sp.issparse(xb) else np.asarray(xb)
        if not np.array_equal(xa, xb):
            problems.append(f"layer {layer} differs (max abs diff {np.abs(xa - xb).max():.3g})")
    for key in a.obsm:
        if not np.array_equal(np.asarray(a.obsm[key]), np.asarray(b.obsm[key])):
            problems.append(f"obsm {key} differs")
    for col in a.obs.columns:
        if not (a.obs[col].astype(str).to_numpy() == b.obs[col].astype(str).to_numpy()).all():
            problems.append(f"obs {col} differs")
    return problems


def main() -> None:
    assert_metric_directions()
    rows = []
    for query_id in CI_QUERIES:
        ds_id = dataset_id(query_id)
        ddir = dataset_dir(query_id)
        train_p, test_p, sol_p = (ddir / f"{n}.anndata.zarr" for n in ("train", "test", "solution"))
        if not all(p.exists() for p in (train_p, test_p, sol_p)):
            if ddir.exists():
                shutil.rmtree(ddir)
            ddir.mkdir(parents=True)
            print(f"== process_dataset: {ds_id}", flush=True)
            run_repo_script(
                SRC / "data_processors" / "process_dataset" / "script.py",
                {
                    "input": COMMON_CI,
                    "query_id": query_id,
                    "output_train": train_p,
                    "output_test": test_p,
                    "output_solution": sol_p,
                },
                log_name=f"process_dataset__{ds_id}",
            )

        committed = REPO / "resources_test" / "task_spatial_context_transfer" / ds_id
        if committed.exists():
            for name, path in (("train", train_p), ("test", test_p), ("solution", sol_p)):
                diffs = stores_equal(path, committed / f"{name}.anndata.zarr")
                assert not diffs, f"{ds_id} {name} differs from resources_test: {diffs}"
            print(f"   regenerated stores are identical to resources_test/ for {ds_id}", flush=True)

        runners = [(c, SRC / "control_methods" / c / "script.py", True) for c in CONTROLS]
        runners += [(m, SRC / "methods" / m / "script.py", False) for m in CPU_METHODS]
        for name, script, is_control in runners:
            pred_p = PRED / ds_id / name / "prediction.anndata.zarr"
            if pred_p.exists():
                shutil.rmtree(pred_p)
            pred_p.parent.mkdir(parents=True, exist_ok=True)
            args = {"input_train": train_p, "input_test": test_p, "output": pred_p}
            if is_control:
                args["input_solution"] = sol_p
            print(f"== {ds_id}: {name}", flush=True)
            runtime = run_repo_script(script, args, log_name=f"{ds_id}__{name}")
            for metric in METRICS:
                score_p = SCORES / ds_id / name / f"{metric}.json"
                value, metric_runtime = run_metric(metric, sol_p, pred_p, score_p)
                rows.append(
                    {
                        "dataset_id": ds_id,
                        "query_id": query_id,
                        "normalization_id": json.loads(score_p.read_text())["normalization_id"],
                        "method_id": name,
                        "paramset": "default",
                        "method_type": "control_method" if is_control else "method",
                        "metric_id": metric,
                        "value": value,
                        "status": "succeeded",
                        "method_runtime_s": runtime,
                        "metric_runtime_s": metric_runtime,
                        "prediction_path": str(pred_p.relative_to(REPO)),
                        "score_path": str(score_p.relative_to(REPO)),
                    }
                )
        for name in GPU_METHODS:
            for metric in METRICS:
                rows.append(
                    {
                        "dataset_id": ds_id,
                        "query_id": query_id,
                        "normalization_id": "log_median",
                        "method_id": name,
                        "paramset": "default",
                        "method_type": "method",
                        "metric_id": metric,
                        "value": np.nan,
                        "status": "not_run_gpu_required",
                    }
                )

    df = pd.DataFrame(rows)
    df["git_revision"] = git_revision()
    df.to_csv(RESULTS / "baseline_scores.csv", index=False)

    # Validate the natively computed astrocyte scores against the Nextflow run (full precision).
    nf = yaml.safe_load((NEXTFLOW_RUN / "results" / "score_uns.yaml").read_text())
    nf_rows = [
        {"dataset_id": e["dataset_id"], "method_id": e["method_id"], "metric_id": m, "nextflow_value": v}
        for e in nf
        for m, v in zip(e["metric_ids"], e["metric_values"], strict=True)
    ]
    cmp_df = pd.DataFrame(nf_rows).merge(df, on=["dataset_id", "method_id", "metric_id"], how="left", validate="one_to_one")
    cmp_df["abs_diff"] = (cmp_df["value"] - cmp_df["nextflow_value"]).abs()
    cmp_df[["dataset_id", "method_id", "metric_id", "nextflow_value", "value", "abs_diff"]].to_csv(
        RESULTS / "validation_native_vs_nextflow.csv", index=False
    )
    worst = float(cmp_df["abs_diff"].max())
    print(f"\nNative vs Nextflow (containerised) scores: {len(cmp_df)} values, max abs diff = {worst:.3e}")
    assert cmp_df["value"].notna().all() and worst < 1e-9, "native scores do not reproduce the Nextflow benchmark"

    table = df[df["status"] == "succeeded"].pivot_table(index=["dataset_id", "method_id"], columns="metric_id", values="value")
    print(table.to_string(float_format=lambda v: f"{v:.6f}"))


if __name__ == "__main__":
    sys.exit(main())
