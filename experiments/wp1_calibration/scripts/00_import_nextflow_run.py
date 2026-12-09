#!/usr/bin/env python3
"""Step 0 (alternative to step 1) - import a finished Nextflow benchmark run into the WP1 layout.

Use this on a machine where the benchmark was run with Nextflow and `--store_steps method`
(for example the remote GPU server). It replaces `01_prepare_queries.py`, which is CI-specific.

It does not copy data. It creates symlinks
    $WP1_OUT/data/<dataset_id>/{train,test,solution}.anndata.zarr
    $WP1_OUT/predictions/<dataset_id>/<method_id>/prediction.anndata.zarr
and writes `$WP1_OUT/results/baseline_scores.csv` from the run's full-precision `score_uns.yaml`.
Stores are matched by the `dataset_id` / `method_id` recorded inside them, not by their path.

Example:
    WP1_OUT=/data/wp1_full python 00_import_nextflow_run.py \\
        --datasets_dir /data/datasets --benchmark_dir /data/published/whole_brain_atlas
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
import zarr

from wp1_common import CONTROLS, DATA, GPU_METHODS, METHODS, METRICS, PRED, RESULTS, git_revision


def read_uns(store: Path) -> dict:
    """Read only `uns` of an AnnData Zarr store (cheap even for multi-million-cell stores)."""
    return ad.io.read_elem(zarr.open(str(store), mode="r")["uns"])


def link(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_symlink():
        dst.unlink()
    if dst.exists():
        raise FileExistsError(f"{dst} exists and is not a symlink; refusing to overwrite")
    dst.symlink_to(src.resolve(), target_is_directory=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets_dir", required=True, type=Path, help="output of the process_datasets workflow")
    ap.add_argument("--benchmark_dir", required=True, type=Path, help="publish_dir of the run_benchmark workflow")
    ap.add_argument("--predictions_dir", type=Path, default=None, help="where stored predictions live (default: --benchmark_dir)")
    args = ap.parse_args()
    wanted = {*CONTROLS, *METHODS}

    datasets = {}
    for train in sorted(args.datasets_dir.rglob("train.anndata.zarr")):
        ds_id = str(read_uns(train)["dataset_id"])
        stores = {n: train.parent / f"{n}.anndata.zarr" for n in ("train", "test", "solution")}
        if not all(p.exists() for p in stores.values()):
            print(f"!! {ds_id}: incomplete dataset triple next to {train}, skipped")
            continue
        if ds_id in datasets:
            raise RuntimeError(f"dataset_id {ds_id} found twice under {args.datasets_dir}")
        datasets[ds_id] = stores
        for name, path in stores.items():
            link(path, DATA / ds_id / f"{name}.anndata.zarr")
    print(f"linked {len(datasets)} datasets")

    found = {}
    for pred in sorted((args.predictions_dir or args.benchmark_dir).rglob("prediction.anndata.zarr")):
        uns = read_uns(pred)
        key = (str(uns["dataset_id"]), str(uns["method_id"]))
        if key[0] not in datasets or key[1] not in wanted:
            continue
        if key in found:
            raise RuntimeError(f"two stored predictions for {key}: {found[key]} and {pred} (parameter sets are not supported here)")
        found[key] = pred
        link(pred, PRED / key[0] / key[1] / "prediction.anndata.zarr")
    print(f"linked {len(found)} predictions")

    (score_file,) = sorted(args.benchmark_dir.rglob("score_uns.yaml"))
    rows = []
    for entry in yaml.safe_load(score_file.read_text()):
        if entry["dataset_id"] not in datasets or entry["method_id"] not in wanted:
            continue
        if entry.get("paramset_name") not in (None, "default"):
            raise RuntimeError(f"parameter sets are not supported here: {entry['method_id']} / {entry['paramset_name']}")
        for metric, value in zip(entry["metric_ids"], entry["metric_values"], strict=True):
            rows.append({"dataset_id": entry["dataset_id"], "normalization_id": entry["normalization_id"], "method_id": entry["method_id"],
                         "metric_id": metric, "value": float(value) if value is not None else np.nan})
    scores = pd.DataFrame(rows)
    assert not scores.duplicated(["dataset_id", "normalization_id", "method_id", "metric_id"]).any(), "duplicated score keys"

    # one row for every expected (dataset, method, metric); absent results are kept as explicit rows
    grid = pd.MultiIndex.from_product([sorted(datasets), sorted(wanted | set(GPU_METHODS)), METRICS], names=["dataset_id", "method_id", "metric_id"]).to_frame(index=False)
    out = grid.merge(scores, how="left", on=["dataset_id", "method_id", "metric_id"])
    out["normalization_id"] = out["normalization_id"].fillna("log_median")
    out["status"] = np.where(out["value"].notna() & np.isfinite(out["value"]), "succeeded", "missing_or_failed")
    out["query_id"] = out["dataset_id"].str.split("__", n=1).str[1]
    out["paramset"] = "default"
    out["method_type"] = np.where(out["method_id"].isin(CONTROLS), "control_method", "method")
    out["git_revision"] = git_revision()
    out["source"] = str(score_file)
    out.to_csv(RESULTS / "baseline_scores.csv", index=False)

    missing_pred = [(d, m) for d in datasets for m in wanted if (d, m) not in found]
    print(out.groupby(["method_id", "status"]).size().to_string())
    if missing_pred:
        print(f"!! {len(missing_pred)} (dataset, method) pairs have no stored prediction - was the benchmark run with --store_steps method?")
        print("   steps 4 and 6 need predictions for every method listed in WP1_METHODS; first missing:", missing_pred[:5])


if __name__ == "__main__":
    main()
