# 05 — Experimental protocol

This document says exactly what was run, in which order, with which inputs and which checks.
Commands to repeat it are in [08_REPRODUCIBILITY.md](08_REPRODUCIBILITY.md).
All code is in `experiments/wp1_calibration/scripts/`.

## 1. Principles

1. **Use the repository's own code for everything that produces a score.** Datasets are built by
   `src/data_processors/process_dataset/script.py`, predictions by the scripts in `src/methods/`
   and `src/control_methods/`, scores by the scripts in `src/metrics/`. The research code only
   calls them and reads their output files.
2. **Prove equivalence before trusting a shortcut.** Running the scripts natively (without
   containers) is faster than Nextflow. It is accepted only because the 18 scores of the astrocyte
   query equal the Nextflow run exactly.
3. **Never change production files.** Nothing under `src/`, `target/`, `work/`, `common/` or
   `temp/results/` was modified. Installed packages were not modified.
4. **Fix parameters before looking at results.** No candidate parameter was changed after its
   first score was seen.
5. **Keep the unit of analysis honest.** A result is reported per query and per method. Cells,
   anchor draws and split halves are not independent replicates.

## 2. Inputs

| item | value |
|---|---|
| repository commit | `4a38ebb65854c278648c6ef64009dcc1c00d2197`, branch `feat/negative-control-calibration` |
| common dataset | `resources_test/common/whole_brain_atlas_test/dataset.anndata.zarr` (CI subset of the mouse whole-brain atlas) |
| queries | `astrocyte__Thalamus__Isocortex`, `glutamatergic-neuron__Thalamus__Isocortex` (both listed in `uns["queries_json"]`) |
| normalisation | `log_median` |
| reference Nextflow run | `temp/results/testrun_2026-12-08_17-07-33/` (astrocyte query, CPU methods) |
| OpenProblems reporting | `openproblems-bio/openproblems`, branch `build/main`, commit `15d4854a`; container `generate_qc:build_main` at digest `sha256:67b2825b…` |

## 3. Steps

### Step A — QC discrepancy (`repro_qc/run_repro.sh`)

1. Take the `.viash_script.R` that Nextflow actually executed for `generate_qc`
   (`work/e3/b742dd…/`) and extract its function block unchanged.
2. Run it inside the pinned container on the published `results.json`.
3. Run a second version in which only the faulty line is replaced by a vectorised one.
4. Run the pinned version again with the rows in a different order.
5. Compare with the numbers in `report.html` and with our own full-precision calculation.

Outputs: `repro_qc/repro_output.log`, `repro_qc/output/*.csv`.

### Step 1 — build both queries and score the baselines (`01_prepare_queries.py`)

1. Run `process_dataset` for each query → `data/<dataset_id>/{train,test,solution}.anndata.zarr`.
2. Assert that the regenerated astrocyte stores are identical to the ones in `resources_test/`.
3. Run the two controls and the four CPU methods → `predictions/<dataset_id>/<method>/`.
4. Score each with the three metric scripts → `scores/…`.
5. Assert that the 18 astrocyte scores equal `score_uns.yaml` of the Nextflow run
   (`results/validation_native_vs_nextflow.csv`: maximum absolute difference 0.0).

Output: `results/baseline_scores.csv` (the three GPU methods appear as explicit rows with status
`not_run_gpu_required`, so that missing results cannot be overlooked).

### Step 2 — candidate controls (`02_run_candidates.py`)

For every query, candidate and seed 0–9:

1. Build the prediction matrix (`candidate_controls.py`).
2. Build it a second time with the same seed and require identical output.
3. Write it in the prediction format, read it back, and check: rows and genes aligned with `test`,
   `source_cell_id` and `draw` unchanged, `dataset_id` and `method_id` correct, no `control_mode`,
   all values finite and ≥ 0, different from the previous seed.
4. Score with the three metric scripts.
5. Record value, status, runtimes, configuration (as JSON), input and output paths.

Before the loop: the response estimator must reproduce the stored `ct_mean_shift` prediction with a
maximum absolute difference of 0.

Outputs: `results/candidate_runs.csv`, `results/candidate_checks.csv` (794 checks, 0 failed).

### Step 3 — permutation null (`03_permutation_null.py 500`)

500 permutations for `permuted_shift` and `permuted_shift_binned`, scored in-process with
`evaluate_predictions`, the same function the metric scripts call. Seeds 0–9 must equal the values
of step 2 (120 pairs, maximum absolute difference 1.8 × 10⁻¹⁵).

Output: `results/permutation_null.csv`.

### Step 4 — analysis tables (`04_analysis.py`)

1. **Integrity report** on the joined score table: duplicated keys, non-finite values, runs that did
   not succeed, metrics without a direction, missing or duplicated control scores, invalid control
   ordering (positive control not better than `no_change`), zero scaling denominators, references
   for which a relative percentage is undefined.
2. **Per-split values.** `evaluation_detail.py` repeats the official evaluation loop and keeps one
   record per (section, repeat, orientation, draw). Its aggregate must equal the official score to
   10⁻¹² for every method and metric.
3. **Relative to `no_change`:** signed difference, absolute deterioration, relative deterioration
   (only for metrics on a ratio scale with a positive reference), unclipped scaled score, range of
   the scaled score over the 10 split evaluations, and a verdict.
4. **Verdict rule (fixed in advance):** "worse" or "better" if the sign is the same in at least 9
   of the 10 split evaluations and agrees with the aggregated value; otherwise "indistinguishable".
5. **Comparison with OpenProblems:** pinned QC value, report value, our value, side by side.
6. **Candidate floors:** summary per candidate, scaled scores of all methods under each reference
   option (replace and pool), decision matrix, aggregated scores and ranks with and without clipping.
7. **Permutation null:** summary, position of every method (z and empirical p), and the algebraic
   check with and without clipping.

Outputs: 14 CSV files in `results/` (listed in `experiments/wp1_calibration/MANIFEST.md`).

### Step 5 — figures (`05_figures.py`)

Nine PNG files drawn only from the CSV files of step 4. Each figure was opened and inspected.

### Step 6 — spatial pilot (`06_spatial_pilot.py`)

- **G1.** Shuffle predictions among test rows that belong to the same section, the same draw and the
  same pattern of evaluation halves across the 5 repeats (84 classes per query). 20 shuffles.
  Re-score with the official function.
- **G2.** Split each prediction into "mean over the 3 draws of the same source cell" plus a remainder.
  The share of variance in the remainder is the part that depends on the anchor.
- **G3.** Correlate the remainder with the same remainder of the local truth (mean of the k nearest
  observed target cells of the focal type around each anchor; k = 1, 5, 10, 20). Null: reassign the
  local truths among the unique anchors, 500 times.

Outputs: `results/spatial_pilot_*.csv`.

## 4. Scaling formulas used

```
scaled(x; neg, pos) = (x − neg) / (pos − neg)        # no clipping; NaN if pos == neg
```

This one formula covers both metric directions: for a "lower is better" metric `pos < neg`, so the
sign of numerator and denominator flip together.

| name | negative reference | positive reference |
|---|---|---|
| current | `no_change` | `technical_duplicate` |
| replace | the candidate | `technical_duplicate` |
| pool (OpenProblems) | the worst of {`no_change`, candidate, `technical_duplicate`} | the best of the three |

Aggregation "clipped" follows the OpenProblems report: missing → 0, clip to [0, 1], mean over
metrics within a dataset, then mean over datasets. "Unclipped" uses the same means without clipping.

## 5. Seeds

| use | seed |
|---|---|
| candidate controls and permutation null | `SeedSequence([20261209, crc32(dataset_id), crc32(candidate_id), seed])`, seed = 0…9 (controls) or 0…499 (null) |
| spatial pilot | fixed generators inside `06_spatial_pilot.py`, keyed by dataset and method |
| benchmark splits and sub-samples | defined by the repository (`spatial_context_utils.py`); not changed |

## 6. What "tested" means here

| check | result |
|---|---|
| native scores = Nextflow scores (18 values) | max abs diff 0.0 |
| regenerated astrocyte dataset = `resources_test` stores | identical |
| metric directions in code = `maximize:` in the metric configs | identical |
| response estimator = `ct_mean_shift` component (2 queries) | max abs diff 0.0 |
| contract and determinism checks on candidates | 794 run, 0 failed |
| per-split evaluator = official evaluator (12 method × query pairs, 3 metrics) | within 10⁻¹² |
| in-process null = scripted candidates (120 pairs) | max abs diff 1.8 × 10⁻¹⁵ |
| import of a Nextflow run with `--store_steps method` into the WP1 layout (`00_import_nextflow_run.py`) | tested locally on a fresh CI-sized Nextflow run: 6 predictions linked, 18 scores identical |
| complete re-run of step 2 in a clean output directory (246 rows) | max abs diff 1.0 × 10⁻¹² |
| `viash ns test` | **not run** (no component was added or changed) |
| remote run script | **not run**; `bash -n` syntax check, plus the local test in the row above |
