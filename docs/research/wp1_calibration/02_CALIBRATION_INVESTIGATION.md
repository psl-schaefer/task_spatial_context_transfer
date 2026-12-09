# 02 — Why the OpenProblems QC said "0% outside the control range"

**Status: resolved and reproduced.** The discrepancy is a defect in one line of the OpenProblems
`reporting/generate_qc` component. It is not caused by our task, our metadata or our controls, and
the HTML report itself is not affected.

## 1. The discrepancy

For the astrocyte CI query we computed, by hand, unclipped control-anchored scores:

```
scaled = (method_score − negative_control_score) / (positive_control_score − negative_control_score)
```

`mean_shift` came out at −6.05 (MSE) and −3.81 (energy distance), `ridge_composition` slightly
below 0 on all three metrics. Yet `report/quality_control.json` of the same run says, for every
metric: "Percentage outside: 0%", and for energy distance "Inside range: 6, Worst score: 1, Best
score: 1". Six scores cannot all be exactly 1.

## 2. What actually runs (exact versions)

| Item | Value |
|---|---|
| Dependency declaration | `_viash.yaml` → `repositories: openproblems, repo: openproblems-bio/openproblems, tag: build/main` |
| Built from source commit | `15d4854a25d924da8e7345f2b1e1e2790d16cf0f` (`git_tag: v1.0.0-1449-g15d4854a`), Viash 0.9.7 |
| Where that is recorded | `target/dependencies/github/openproblems-bio/openproblems/build/main/nextflow/reporting/generate_qc/.config.vsh.yaml`, `build_info` |
| Container | `ghcr.io/openproblems-bio/openproblems/reporting/generate_qc:build_main`, digest `sha256:67b2825baab5414fbf9b97ccc12ad9b502baae69b0a58601277a257840c50706` (R 4.6.2, dplyr 1.2.1) |

The reporting sub-workflow `process_task_results` ran these processes (names from
`temp/results/testrun_2026-12-08_17-07-33/trace.txt`):

| Work directory | Process | Role |
|---|---|---|
| `work/c3/fe0ce6…` | `get_results` | builds `results.json` from `score_uns.yaml` |
| `work/e3/b742dd…` | `generate_qc` | builds `quality_control.json` ← **the defect is here** |
| `work/b8/7bdec5…` | `combine_output` | merges everything into `task_results.json` |
| `work/5d/bea3f4…` | `render_report` | renders `report.html` with R + Quarto (`functions.R`, `report.qmd`) |

So the QC numbers exist before the HTML is rendered, exactly as suspected: they are produced by
`generate_qc`, and `render_report` only displays them.

## 3. The scaling formula, as implemented

There are **two independent implementations** of the same scaling in the pinned OpenProblems code.

### 3a. `generate_qc` — function `check_metric_scaling()`

Source: `work/e3/b742ddcf550683af7c9151d138c757/.viash_script.R` (the script Nextflow executed).

```r
control_range <- metric_results |>
  dplyr::filter(method_name %in% control_methods) |>
  dplyr::group_by(dataset_name) |>
  dplyr::summarise(control_min = min(metric_value), control_max = max(metric_value))

scaled_metrics <- metric_results |>
  dplyr::left_join(control_range, by = "dataset_name") |>
  dplyr::mutate(
    scaled_value = (metric_value - control_min) / (control_max - control_min),
    # Reverse metric values if lower is better
    scaled_value = ifelse(maximize, scaled_value, 1 - scaled_value),   # <-- defect
    outside = scaled_value < 0 | scaled_value > 1,
    ...
```

called as `check_metric_scaling(results_long, .metric, control_methods, task_name, maximize = metric_maximize[[.metric]])`.

### 3b. `render_report` — `report.qmd`, chunk `normalization-controls`

```r
scaled_scores <- scores |>
  dplyr::left_join(control_ranges, by = c("dataset", "metric")) |>
  dplyr::mutate(
    scaled_value = (value - control_min) / (control_max - control_min),
    scaled_value = dplyr::if_else(metric %in% metric_reverse, 1 - scaled_value, scaled_value)
  )
```

and, for the leaderboard (`functions.R`):

```r
aggregate_scores <- function(scores) {
  scores[is.na(scores)] <- 0
  scores[scores < 0] <- 0
  scores[scores > 1] <- 1
  mean(scores, na.rm = TRUE)
}
```

### What these tell us

| Question | Answer (pinned code) |
|---|---|
| Scaling formula | `(value − control_min) / (control_max − control_min)`, then `1 − x` when the metric is minimised. Algebraically identical to our formula when the positive control is the best control and the negative control is the worst. |
| How are controls identified? | Every method whose `type == "control_method"` in `method_info.json`. Both of ours are typed correctly. There is **no notion of positive or negative**: the range is simply the minimum and maximum over the whole control pool, per dataset and metric. |
| Are negative values kept? | Per-metric scaled scores: **kept, unclipped**, in both implementations. Leaderboard mean (`aggregate_scores`): **clipped to [0, 1]**, and missing values become 0. |
| Metric direction | Read from `metric_info.json` → `maximize`. Ours are correct (`FALSE, FALSE, TRUE`). |
| Precision | `get_results` writes `results.json` with `jsonlite::write_json()` default `digits = 4`. QC and report therefore work on values rounded to 4 decimals. |

## 4. Root cause

`maximize` is a single `TRUE`/`FALSE`. Base R's `ifelse(test, yes, no)` returns a result **with the
length of `test`** — here length 1 — so it returns only the *first* element of the chosen vector.
`dplyr::mutate()` then recycles that single number down the whole column.

Result: **within each metric, every row gets the scaled score of whichever row happens to be
first.** In our `results.json` the first row is `technical_duplicate`, whose scaled score is 1.
So every score is reported as 1, nothing is "outside", and all QC scaling checks pass.

Small numeric illustration (three rows, a metric where lower is better):

| method | raw-scaled | what `ifelse(FALSE, x, 1 − x)` puts in the column | correct `1 − x` |
|---|---:|---:|---:|
| positive control | 0.00 | 1 | 1.00 |
| negative control | 1.00 | 1 | 0.00 |
| bad model | 7.05 | 1 | −6.05 |

`report.qmd` uses `dplyr::if_else(metric %in% metric_reverse, …)`, where the test is a full-length
vector, so it is correct.

## 5. Evidence

Reproduction: `experiments/wp1_calibration/repro_qc/run_repro.sh` (runs inside the pinned container;
sources the pinned functions read-only; modifies nothing in `target/`, `work/` or installed packages).
Log: `experiments/wp1_calibration/repro_qc/repro_output.log`. Tables: `repro_qc/output/*.csv`.

1. **Toy example** — reproduces the table above; `length(ifelse(maximize, x, 1 - x))` is `1`.
2. **Real results through the pinned `check_metric_scaling()` verbatim** — returns "0 outside" and
   "worst = best = 1" for all three metrics, identical to `quality_control.json`.
3. **Same arithmetic with a length-preserving reversal** (`if (maximize) x else 1 - x`):

   | metric | scores | outside range (pinned QC) | outside range (corrected) | worst scaled (corrected) |
   |---|---:|---:|---:|---:|
   | energy_distance | 6 | 0 | 2 (33%) | −3.805 |
   | mse | 6 | 0 | 2 (33%) | −6.047 |
   | pearson_delta | 6 | 0 | 1 (17%) | −0.091 |

4. **Order dependence** — feeding the identical MSE results in a different row order changes the
   QC verdict:

   | first row | pinned "% outside" | pinned "worst score" |
   |---|---:|---:|
   | technical_duplicate | 0 | 1 |
   | mean_shift | 1 (100%) | −6.047 |
   | no_change | 0 | 0 |

5. **The report is right** — `report.html` contains `-6.04726598702502` and `-3.80535836959011`,
   which are exactly the corrected values in row 3.
6. **Agreement with our independent calculation** —
   `experiments/wp1_calibration/results/openproblems_comparison.csv` and Figure 5. The report's
   values differ from ours only in the third or fourth significant digit (−6.047 vs −6.051), which
   is the 4-decimal rounding of the inputs.
7. **Still present upstream** — the line
   `scaled_value = ifelse(maximize, scaled_value, 1 - scaled_value),` is in
   `src/reporting/generate_qc/script.R` on the `main` branch of `openproblems-bio/openproblems`
   (checked online on 2026-12-09).

## 6. Explanations that were considered and ruled out

| Hypothesis | Verdict | Why |
|---|---|---|
| Different scaling formula | Ruled out | Same affine formula; section 3. |
| Clipping | Ruled out for QC | QC does not clip; the report clips only in the leaderboard mean. |
| Wrong grouping | Ruled out | Range is grouped by dataset after filtering to one metric. |
| Controls not recognised | Ruled out | The reproduction prints `control methods: technical_duplicate, no_change`. |
| Wrong metric direction or metadata | Ruled out | `maximize` is `FALSE, FALSE, TRUE` as intended. |
| Missing GPU methods | Unrelated | They produce the separate "missing results" warnings only. |
| Report-rendering defect | Ruled out | The report computes correct values; the defect is upstream of it. |

## 7. Consequences for our benchmark

- **Today the QC cannot alert us to out-of-range scores at all.** Any number of methods can fall
  below `no_change` and the "Scaling" checks stay green. Our run's clean QC was a false negative.
- **Once the line is fixed upstream, our task will fail the scaling QC** on the astrocyte query
  (33% of scores outside for two metrics; the threshold is 10%) as long as `no_change` is the floor
  and `mean_shift` is in the benchmark. This is the real `TODO(lower-bound-control)` problem and it
  is discussed in `06_RESULTS_AND_FINDINGS.md`.
- **Leaderboard clipping hides harm.** `aggregate_scores()` sets every score below 0 to 0. With
  `no_change` as the floor, `mean_shift` at −6.05 and `ridge_composition` at −0.003 both count as 0.
- **Rounding risk (not yet observed, flagged).** Because scores are rounded to 4 decimals before
  scaling, a metric whose control values are of order 1e-4 or smaller would be scaled from one or
  two significant digits, and two controls that round to the same value would give a zero
  denominator. Our CI MSE values (0.005–0.77) are safe; the full datasets have not been checked.

## 8. Is an upstream report needed?

Yes. A search of the upstream issue tracker for `generate_qc scaling` and `ifelse maximize scaled`
found no report of this defect. The one related open issue,
[openproblems-bio/openproblems#956](https://github.com/openproblems-bio/openproblems/issues/956)
("Scaling QC cannot detect a negative control defining the top of the scale"), concerns the
missing positive/negative distinction in the control pool — a different problem in the same function.

**Nothing has been filed.** A ready-to-send draft follows; filing it is a decision for you and Philipp.

> **Title:** `generate_qc`: scaling check recycles the first row's scaled value (`ifelse` with scalar `maximize`)
>
> In `src/reporting/generate_qc/script.R`, `check_metric_scaling()` reverses minimised metrics with
> `scaled_value = ifelse(maximize, scaled_value, 1 - scaled_value)`. `maximize` is length 1, so
> `ifelse()` returns a length-1 value that `mutate()` recycles: every score of a metric is replaced
> by the scaled score of the first row. The "% outside range", "worst score" and "best score"
> checks then depend only on row order. With a control method in the first row they always pass.
>
> Minimal reproduction: `tibble(x = c(0, 1, 7.05)) |> mutate(y = ifelse(FALSE, x, 1 - x))` gives
> `y = 1, 1, 1`.
>
> Suggested fix: `scaled_value = if (maximize) scaled_value else 1 - scaled_value`
> (or `dplyr::if_else(rep(maximize, dplyr::n()), …)`), matching `report.qmd`, which already uses a
> vectorised `dplyr::if_else()`.
>
> Observed at commit `15d4854a` (`build/main`), R 4.6.2, dplyr 1.2.1.

## 9. A second, unrelated metadata error found on the way

`src/metrics/pearson_delta/config.vsh.yaml` cites DOI `10.1101/2025.04.06.647437` for the
split-control Pearson delta. In the repository's own `docs/task_specification/references.bib` that
DOI belongs to **Steamboat** (Liang et al.). The Nicol, Shivakumar and Irizarry preprint it should
point to is `10.64898/2026.05.07.723486`. Not changed by this work; one-line fix for Philipp to approve.
