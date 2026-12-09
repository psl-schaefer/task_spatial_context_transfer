# 10 — Teach me: every experiment, step by step

This document explains each experiment of this work package in simple English.
It is written for a Master's student in bioinformatics. You do not need to read the other documents
first, but [01_RESEARCH_BACKGROUND.md](01_RESEARCH_BACKGROUND.md) helps.

Each experiment has the same ten parts:

1. Why we did it
2. The problem in one sentence
3. Inputs
4. Algorithm
5. A small example with numbers
6. Outputs
7. How to read the result
8. Where the code is
9. Why the conclusion follows
10. What it does **not** show

All paths are relative to the repository root. "WP1" means `experiments/wp1_calibration/`.

---

## 0. Five ideas you need first

**The task.** We have cells of one type (for example astrocytes) in one brain region (the *source
context*, Thalamus). A method must predict what their gene expression would look like in another
region (the *target context*, Isocortex). This is called *spatial context transfer*.

**No per-cell truth.** A cell cannot be measured in two regions. So we cannot check one predicted
cell against "its" true cell. We can only compare the *group* of predicted cells with the *group* of
real target cells.

**Three metrics.**

| metric | what it compares | better is |
|---|---|---|
| MSE | the average predicted profile with the average real profile, gene by gene | lower |
| energy distance | the whole cloud of predicted cells with the whole cloud of real cells | lower |
| Pearson delta | the predicted *change* (prediction − source) with the real *change* (target − source), over genes | higher |

**Two controls.**

- `no_change`: "predict that nothing changes." The prediction is the source cell itself.
- `technical_duplicate`: "the best you can hope for." One half of the real target cells is used as
  the prediction for the other half. Its error is pure sampling noise.

**A scaled score.** Raw metric values are hard to compare (an MSE of 0.11 means nothing by itself).
So we put each value on a ruler where `no_change` is 0 and `technical_duplicate` is 1:

```
scaled = (value − no_change) / (technical_duplicate − no_change)
```

Example with MSE (lower is better): `no_change` = 0.113, `technical_duplicate` = 0.005.
A method with MSE 0.077 gets (0.077 − 0.113) / (0.005 − 0.113) = (−0.036) / (−0.108) = **0.33**.
It closed one third of the gap between "do nothing" and "perfect".
A method with MSE 0.765 gets (0.765 − 0.113) / (−0.108) = **−6.05**. Negative means: worse than
doing nothing.

Notice that the formula works for "lower is better" without any extra step. Both the top and the
bottom of the fraction become negative, and the signs cancel.

---

## Experiment 1 — Why did the quality-control report say "everything is fine"?

### 1. Why we did it
The automatic OpenProblems quality-control (QC) file said that 0 % of the scaled scores were outside
the range from 0 to 1. A hand calculation gave −6.05 for one method. One of the two had to be wrong.
Before changing any control we needed to know which.

### 2. The problem in one sentence
Find the exact line of code that makes the QC report disagree with the hand calculation.

### 3. Inputs
- `temp/results/testrun_2026-12-08_17-07-33/report/results.json` (the scores the QC step read).
- The script that Nextflow really executed for the QC step: `work/e3/b742dd…/.viash_script.R`.
- The container image that ran it (pinned by its digest).

### 4. Algorithm
1. Find which version of the OpenProblems code the benchmark uses (branch `build/main`,
   commit `15d4854a`).
2. Read the function `check_metric_scaling()` in the executed script.
3. Copy that function, unchanged, into a small test script.
4. Run it inside the same container on the same `results.json`. Save every intermediate value.
5. Change **one** line (make it work element by element) and run again.
6. Run the unchanged version once more with the rows in another order.

### 5. A small example with numbers
The faulty line is:

```r
scaled_value = ifelse(maximize, scaled_value, 1 - scaled_value)
```

`scaled_value` is a column with one number per method. `maximize` is a **single** TRUE or FALSE.
In R, `ifelse()` returns a result as long as its *first* argument. The first argument has length 1,
so the result has length 1. Then the table function copies that one number into every row.

For MSE (`maximize = FALSE`), before this line the column is:

| method | value | scaled before the line |
|---|---|---|
| `technical_duplicate` | 0.0051 | 0.000 |
| `no_change` | 0.1130 | 1.000 |
| `mean_shift` | 0.7655 | 7.047 |

The line should give `1 − scaled`: 1.000, 0.000, **−6.047**.
What it really gives: `1 − (first row)` = 1 − 0 = 1, copied to all rows: 1, 1, 1.
Every method now looks perfect, and nothing is outside [0, 1].

### 6. Outputs
- `WP1/repro_qc/repro_output.log`
- `WP1/repro_qc/output/qc_scaling_per_row.csv` (pinned and corrected value for every row)
- `WP1/repro_qc/output/qc_scaling_summary.csv`
- `WP1/repro_qc/output/qc_scaling_order_dependence.csv`
- Figure `WP1/figures/fig5_openproblems_qc_vs_report.png`

### 7. How to read the result
In the figure, the orange squares (QC check) are all at 1. The green circles (HTML report) and the
blue dots (our calculation) agree with each other and show the real values.
With the corrected line: 2 of 6 scores are outside the range for energy distance (worst −3.81),
2 of 6 for MSE (worst −6.05), 1 of 6 for Pearson delta (−0.09).

### 8. Where the code is
- `WP1/repro_qc/run_repro.sh` (starts the container)
- `WP1/repro_qc/repro_generate_qc_scaling.R` (the test)
- Full write-up: [02_CALIBRATION_INVESTIGATION.md](02_CALIBRATION_INVESTIGATION.md)

### 9. Why the conclusion follows
- Changing only that one line changes the result from "0 % outside" to the hand-calculated values.
- When `mean_shift` is put in the first row, the unchanged code reports 100 % outside. A correct
  check cannot depend on row order.
- The HTML report uses a different, correct function and already shows −6.047.

### 10. What it does not show
- It does not show that the scores are wrong. The scores are right; only the *check* is broken.
- We did not run the newest upstream code. We only read it and saw the same line.
- We did not report the bug upstream.

---

## Experiment 2 — Can we trust scores computed outside Nextflow?

### 1. Why we did it
The benchmark normally runs in containers through Nextflow. That is slow for hundreds of small runs.
We wanted to call the same Python scripts directly. That is only allowed if it gives the same numbers.

### 2. The problem in one sentence
Show that running the repository's scripts directly gives exactly the scores of the Nextflow run.

### 3. Inputs
- The CI dataset `resources_test/common/whole_brain_atlas_test/dataset.anndata.zarr`.
- The Nextflow scores `temp/results/testrun_2026-12-08_17-07-33/results/score_uns.yaml`.

### 4. Algorithm
1. Build the astrocyte query with the repository's `process_dataset` script.
2. Check that the three resulting files equal the ones stored in `resources_test/`.
3. Run `no_change`, `technical_duplicate` and the four CPU methods.
4. Score each with the three metric scripts.
5. Subtract the Nextflow scores and look at the largest difference.
6. Build the second query (glutamatergic neuron) the same way and score it.

### 5. A small example with numbers
Nextflow says `ct_mean_shift` MSE = 0.07727597125618778. Our direct run prints the same digits.
The difference is 0.0. This is true for all 18 numbers (6 methods × 3 metrics).

### 6. Outputs
- `WP1/results/validation_native_vs_nextflow.csv` (18 rows, column `abs_diff` all 0)
- `WP1/results/baseline_scores.csv` (both queries; GPU methods listed as `not_run_gpu_required`)

### 7. How to read the result
A maximum difference of exactly 0 means the two ways of running are interchangeable for this data.

### 8. Where the code is
`WP1/scripts/01_prepare_queries.py`, helpers in `WP1/scripts/wp1_common.py`
(`run_repo_script`, `run_metric`).

### 9. Why the conclusion follows
Same scripts, same inputs, same outputs to the last digit. There is no room for a hidden difference.

### 10. What it does not show
- Equality was checked for one query. The second query has no Nextflow run to compare with.
- It says nothing about the GPU methods. They were not run.

---

## Experiment 3 — How far below (or above) `no_change` is each method?

### 1. Why we did it
After Experiment 1 we know that some scores really are below `no_change`. We need to know which,
by how much, and whether it could be an accident of one random split.

### 2. The problem in one sentence
For every method, metric and query, measure the distance to `no_change` in several honest ways.

### 3. Inputs
`WP1/results/baseline_scores.csv` and the stored predictions in `WP1/predictions/`.

### 4. Algorithm
1. **Check the table first** (integrity report): no duplicated rows, no missing controls, no
   infinite values, the positive control is better than `no_change`, the scaling denominator is not 0.
2. Compute four numbers for each method:
   - signed difference to `no_change` (positive = worse),
   - absolute deterioration = that difference if it is positive, otherwise 0,
   - relative deterioration in % = difference ÷ `no_change` (only where this makes sense, see below),
   - the unclipped scaled score.
3. **Look inside the score.** The official score is an average over 10 "split evaluations"
   (5 random splits of the cells into halves × 2 directions). We recompute each of the 10 separately.
4. Give a verdict: "worse" if the method is worse than `no_change` in at least 9 of the 10,
   "better" if it is better in at least 9, otherwise "indistinguishable".

### 5. A small example with numbers
`mean_shift`, astrocyte query, MSE = 0.7655; `no_change` = 0.1130; `technical_duplicate` = 0.0051.

- signed difference: 0.7655 − 0.1130 = 0.6525 (worse)
- relative deterioration: 0.6525 / 0.1130 = 5.78 = **578 %**
- scaled score: (0.7655 − 0.1130) / (0.0051 − 0.1130) = **−6.05**
- worse than `no_change` in 10 of 10 split evaluations → verdict "worse"

When does a percentage make no sense? For Pearson delta, `no_change` is 0. Dividing by 0 is
impossible. And a correlation is not a quantity like a length: 0.4 is not "twice as much" as 0.2.
So the table leaves the percentage empty for Pearson delta and says why.

### 6. Outputs
- `WP1/results/integrity_report.csv`
- `WP1/results/relative_to_no_change.csv` (24 rows = 4 methods × 3 metrics × 2 queries)
- `WP1/results/violations_summary.csv`
- `WP1/results/per_evaluation.csv` (the 10 split evaluations, per anchor draw)
- Figures `fig1_raw_scores.png`, `fig2_error_ratio_vs_no_change.png`, `fig3_violation_matrix.png`,
  `fig4_calibrated_scores_unclipped.png`

### 7. How to read the result
- 5 of 24 cells are below `no_change`. All are in the astrocyte query.
- `mean_shift` is 4.8 times (energy distance) and 6.8 times (MSE) worse than `no_change` there.
  In the other query the same method is among the best.
- `ridge_composition` is only 0.3 % worse than `no_change`, but in all 10 split evaluations.
  Tiny, but consistent.

### 8. Where the code is
- `WP1/scripts/04_analysis.py`: `per_evaluation_table()`, `relative_to_no_change()`
- `WP1/scripts/calibration.py`: `scale()`, `worsening()`, `integrity_report()`
- `WP1/scripts/evaluation_detail.py`: `evaluate_detailed()` (the per-split calculation)

### 9. Why the conclusion follows
The per-split calculation reproduces the official score to 12 decimal places, so it is the same
calculation, just not averaged. A sign that is the same in 10 of 10 splits is not caused by one
lucky split.

### 10. What it does not show
- The 10 splits use the same cells again and again. They are **not** 10 independent experiments.
  "10 of 10" is a stability check, not a p-value.
- Two queries are not enough to say how common the problem is.
- It does not explain *why* `mean_shift` fails. Our explanation (the average shift over all cells
  mainly reflects which cell types live in a region) is a guess that fits, not a tested result.

---

## Experiment 4 — What does clipping do to the leaderboard?

### 1. Why we did it
The OpenProblems report sets every scaled score below 0 to 0 and every score above 1 to 1 before it
averages. We wanted to see what that does to a method that is far below 0.

### 2. The problem in one sentence
Compare the average score and the rank of each method with and without clipping.

### 3. Inputs
The scaled scores from Experiment 3.

### 4. Algorithm
1. For each method and query: average its three scaled scores (one per metric).
2. Average over the two queries.
3. Do this twice: once after clipping each score to [0, 1], once without clipping.
4. Rank the four methods in both versions.

### 5. A small example with numbers
`mean_shift`, astrocyte query: scaled scores −3.81, −6.05, +0.29.

- Not clipped: (−3.81 − 6.05 + 0.29) / 3 = **−3.19**
- Clipped: (0 + 0 + 0.29) / 3 = **0.10**

Glutamatergic query: 0.69, 0.42, 0.80 → 0.64 in both versions.
Overall: clipped (0.10 + 0.64) / 2 = **0.37** → rank 2 of 4. Not clipped (−3.19 + 0.64) / 2 =
**−1.28** → rank 4 of 4.

### 6. Outputs
`WP1/results/rankings_by_floor.csv` (rows with `floor = no_change`), figure
`fig8_rankings_by_reference.png` (first row of each panel).

### 7. How to read the result
Clipping turns "seven times worse than doing nothing" into "zero". After averaging, the method looks
second-best. A reader of the leaderboard cannot see that it failed badly in one query.

### 8. Where the code is
`WP1/scripts/04_analysis.py`: `rankings_by_floor()`; `WP1/scripts/calibration.py`:
`openproblems_aggregate()`.

### 9. Why the conclusion follows
It is plain arithmetic on the measured scores. The only assumption is that we copied the report's
averaging rule correctly (clip, average over metrics, then over datasets).

### 10. What it does not show
- We re-implemented the averaging; we did not run the OpenProblems report code with clipping
  switched off.
- With many datasets, one bad query has less weight. The effect may be smaller in the full benchmark.

---

## Experiment 5 — Can we build a control that is worse than `no_change`?

### 1. Why we did it
One possible fix for "scores below zero" is a weaker zero point. We wanted to test this idea fairly,
with controls that are *wrong for a clear reason*, not just terrible.

### 2. The problem in one sentence
Build several "plausibly wrong" predictions and check whether any of them is reliably worse than
`no_change` in every query, on every metric and for every random seed.

### 3. Inputs
For each query: `train` (what a method may see), `test` (the source cells to predict for).
The held-out `solution` is **not** used, except by one reference that is labelled as such.

### 4. Algorithm
Four candidates were built. Each was run with 10 random seeds.

**A. `permuted_shift` — right amount of change, wrong genes.**
1. Estimate how much each gene changes from source to target using *other* cell types
   (this is exactly what the method `ct_mean_shift` does). Call this list of numbers δ.
2. Shuffle the gene labels of δ at random.
3. Add the shuffled δ to every source cell. Set negative results to 0.

**B. `permuted_shift_binned` — the same, but a gene only swaps with genes of similar expression.**
Sort the genes by their expression in the source cells, cut them into groups of 16, shuffle inside
each group.

**C. `wrong_cell_type` — real cells, wrong type.**
For each source cell pick a random real cell that is in the target region, in the same section, has
a similar total count, but is of a *different* cell type. Use its profile as the prediction.

**D. `wrong_context_shift` — the change toward a third region.**
Could not be built: the CI data has only two regions. The code reports "unavailable" and stops. It
does not replace it with something else.

**Reference (not a fair control): `oracle_permuted_true_shift`.**
Like B, but it shuffles the *true* change, read from the held-out solution. It is only there to
answer: "is A weak just because the estimated change is too small?"

For every candidate and seed we also checked the file: same rows and genes as `test`, same cell ids,
no negative or missing values, same result when built twice with the same seed, and no
`control_mode` tag (that tag is reserved for `technical_duplicate`).

### 5. A small example with numbers
Three genes. A source cell has expression (2.0, 0.1, 1.0). The estimated change is
δ = (+1.0, −0.8, 0.0).

- `ct_mean_shift` predicts (3.0, **0.0**, 1.0). The middle value would be −0.7, and is set to 0.
- A shuffle gives δ′ = (−0.8, 0.0, +1.0). `permuted_shift` predicts (1.2, 0.1, 2.0).

Same amount of change, but on the wrong genes.

### 6. Outputs
- `WP1/results/candidate_runs.csv` (one row per candidate × query × seed × metric, with status,
  runtime, settings and file paths)
- `WP1/results/candidate_checks.csv` (794 checks, 0 failed)
- `WP1/results/floor_summary.csv`
- Figure `fig6_candidate_controls_raw.png`

### 7. How to read the result
"Ratio" = candidate error ÷ `no_change` error. Above 1 means worse than `no_change`.

| candidate | astrocyte (energy distance / MSE) | glutamatergic (energy distance / MSE) |
|---|---|---|
| `permuted_shift` | 1.29 / 1.51 | 1.00 / 1.03 |
| `permuted_shift_binned` | 1.29 / 1.57 | 0.82 / 0.80 |
| `wrong_cell_type` | 2.83 / 3.32 | 0.49 / 0.50 |
| oracle reference | 1.43 / 1.68 | 0.63 / 0.77 |

Every candidate is worse than `no_change` for astrocytes. None is worse for glutamatergic neurons;
three are clearly better. And for astrocytes, `mean_shift` (ratio 4.8 / 6.8) is still worse than
every candidate.

### 8. Where the code is
- `WP1/scripts/candidate_controls.py` (one function per candidate; `to_prediction_adata()` writes
  the output format)
- `WP1/scripts/02_run_candidates.py` (the loop over queries, candidates and seeds, and the checks)
- Design notes: [04_CANDIDATE_CONTROLS.md](04_CANDIDATE_CONTROLS.md)

### 9. Why the conclusion follows
A floor must be below everything, everywhere. One clear counter-example is enough to reject a
candidate. Each candidate has one: it is as good as or better than `no_change` in the glutamatergic
query. So none of them can serve as the zero point.

### 10. What it does not show
- Only two queries and 128 genes. A candidate might behave better on other data.
- Candidate D was not tested at all.
- We did not try other settings (group size, number of count classes). We chose them once, before
  looking at any score, and did not tune them. Tuning a control until it gives the wanted answer
  would be cheating.

---

## Experiment 6 — The permutation null: "right genes, or just any change?"

### 1. Why we did it
Ten seeds tell us an average. To see the whole range of what random gene assignments produce, we
need many more. This also showed us *why* the shuffled control is not clearly worse than `no_change`.

### 2. The problem in one sentence
Draw 500 random gene shuffles, score each, and see where the real methods fall in that distribution.

### 3. Inputs
The same as Experiment 5, candidates A and B.

### 4. Algorithm
1. For seed = 0 … 499: build the shuffled prediction and compute the three metrics.
2. Check that seeds 0–9 give the same numbers as Experiment 5.
3. For each method compute a z-score: (method − mean of the 500) ÷ (standard deviation of the 500),
   with the sign chosen so that positive = better than random.
4. Also count how many of the 500 are at least as good as the method. Empirical p = (count + 1) / 501.
5. Compare the measured extra MSE with a formula (below).

### 5. A small example with numbers
**z-score.** Astrocyte query, MSE. The 500 shuffles have mean 0.1716 and standard deviation 0.0159.
`ct_mean_shift` has 0.0773. z = (0.1716 − 0.0773) / 0.0159 = **5.9**. None of the 500 shuffles is
that good. So `ct_mean_shift` clearly puts the change on the right genes.

**Why the shuffled control is gentle.** If you add a list δ to the wrong genes, the squared error
should grow by about "the mean of δ²". For the glutamatergic query that predicts +0.068.
We measured only +0.010. Why? Because of the rule "set negative values to 0":

- A negative shift on a gene with almost no expression does nothing (0.1 − 0.8 becomes 0, a change
  of only −0.1).
- So mostly the *positive* shifts survive on low genes. That is not random any more: genes that are
  low in the source are often higher in the target. The surviving shift accidentally points the
  right way.

When we repeat the formula with this rule included, we get +0.0097. Measured: +0.0096. The numbers
match, so this is the explanation.

### 6. Outputs
- `WP1/results/permutation_null.csv` (500 × 2 candidates × 2 queries × 3 metrics)
- `WP1/results/permutation_null_summary.csv`
- `WP1/results/permutation_null_method_positions.csv` (z and p for every method)
- `WP1/results/permutation_null_theory_check.csv`
- Figure `fig7_permutation_null.png`

### 7. How to read the result
In the figure the orange bars are the 500 shuffles. Vertical lines are the methods.

- A method far on the good side of the orange bars has learned *which* genes change.
- A method inside the orange bars is not better than a random gene assignment of the same size.
  Example: `ridge_composition` in the glutamatergic query (z = 0.3 for energy distance) — although
  it "beats `no_change`" there.
- The green outline (expression-matched shuffle) sits far on the *good* side in the glutamatergic
  query. All 500 of its shuffles beat `no_change`. So this "null" still contains real signal:
  highly expressed genes are also the ones that change most.

### 8. Where the code is
- `WP1/scripts/03_permutation_null.py`
- `WP1/scripts/04_analysis.py`: `permutation_null_tables()`

### 9. Why the conclusion follows
- The standard deviation of the Pearson-delta null (0.10 and 0.09) equals what statistics predicts
  for two unrelated lists of 128 numbers (1/√127 = 0.089). So the null behaves like a real null.
- The formula with clipping reproduces the measured extra MSE to three decimals in both queries.
- Because about half of the shuffles are as good as `no_change` in one query, a shuffled control
  cannot be a floor.

### 10. What it does not show
- This null shuffles the change estimated by one rule (`ct_mean_shift`). Another rule gives another
  null.
- The clipping explanation was checked for MSE only.
- A z-score here is not a test of "the method is good". It only says "better than random genes".

---

## Experiment 7 — If we changed the zero point, would the ranking change?

### 1. Why we did it
Even if a candidate is not a good floor, we should know what would happen to the scores and the
ranking if someone used it.

### 2. The problem in one sentence
Recompute all scaled scores with each candidate as the negative reference and compare rankings.

### 3. Inputs
The baseline scores and the candidate scores (10 seeds).

### 4. Algorithm
Two ways of using a candidate:

- **replace**: zero = the candidate. `no_change` becomes a normal entry.
- **pool** (what OpenProblems does): put all controls in one pool. Zero = the worst of them,
  one = the best of them.

For each way, each candidate and each seed: recompute the scaled scores, average them (with and
without clipping), rank the four methods, and count how many scores are below zero.

### 5. A small example with numbers
**Inside one query and one metric nothing can change order.** Changing the zero point is like
changing from Celsius to Fahrenheit: all values move and stretch together.

**After averaging, the order can change.** Invented numbers: method A scores 0.6 and 0.1 in two
cells (mean 0.35). Method B scores 0.3 and 0.3 (mean 0.30). A leads. Now cell 1 gets a much weaker
zero point, so every score s there becomes (s + 1) / 2: A 0.80, B 0.65. Cell 2 stays. New means:
A 0.45, B 0.475. B leads. Nothing changed inside a cell; only the *weight* of cell 1 shrank.

### 6. Outputs
- `WP1/results/scaled_by_floor.csv`, `floor_decision_matrix.csv`, `rankings_by_floor.csv`,
  `rankings_by_floor_per_seed.csv`
- Figure `fig8_rankings_by_reference.png`

### 7. How to read the result
- Scores below zero: 5 of 24 today. With `wrong_cell_type` as zero: **13** of 24. A "floor" that is
  better than `no_change` in one query makes the problem worse.
- With `permuted_shift` in the pool, "zero" is sometimes `no_change` and sometimes the candidate,
  depending on the seed (in 4 of 6 cells). A ruler whose zero moves with a random number is not a
  good ruler.
- The ranking of the four methods changes only with `wrong_cell_type`.
- In no option does `mean_shift` on astrocytes come back above zero. Worst score: between −1.1 and
  −3.6.

### 8. Where the code is
`WP1/scripts/04_analysis.py`: `scaled_by_floor()`, `floor_decision_matrix()`, `rankings_by_floor()`.

### 9. Why the conclusion follows
None of the options removes the negative scores that started this work, and each adds a new problem
(more negatives, a moving zero, or a changed ranking). Keeping `no_change` and showing the sign is
the simplest option that hides nothing.

### 10. What it does not show
With four methods, a ranking has only 24 possible orders. "The ranking did not change" is weak
evidence. With nine methods and many queries it could look different.

---

## Experiment 8 (pilot) — Do the metrics notice *where* a prediction is placed?

### 1. Why we did it
The task is called *spatial* context transfer. A method gets a target position (an "anchor") for
every prediction. We wanted to know whether the metrics reward using that position.

### 2. The problem in one sentence
Check whether the scores change when predictions are moved to the wrong positions, and measure how
much the predictions depend on position at all.

### 3. Inputs
Stored predictions of the four methods and `no_change`; coordinates of anchors and real target cells.

### 4. Algorithm
- **G1 (shuffle).** Move predictions between rows, but only between rows that always fall in the
  same evaluation half. Score again. Repeat 20 times.
- **G2 (how spatial is a prediction?).** Each source cell is predicted at 3 anchors. Take the mean of
  the 3 predictions, and look at what is left over. The share of variance in the left-over is the
  part that depends on position.
- **G3 (a first position-aware score).** For each anchor, average the 10 nearest real target cells
  ("local truth"). Do the same split as in G2 for the local truth. Correlate the two left-overs.
  Compare with a null in which the local truths are handed to the wrong anchors (500 times).

### 5. A small example with numbers
One gene, one source cell, three anchors. Predictions: 2.0, 2.1, 1.9. Mean 2.0. Left-overs: 0, +0.1,
−0.1. A method like `mean_shift` predicts 2.0, 2.0, 2.0: left-overs 0, 0, 0. It cannot be spatially
right or wrong; it does not use the position.

### 6. Outputs
`WP1/results/spatial_pilot_shuffle_invariance_summary.csv`, `spatial_pilot_anchor_variance.csv`,
`spatial_pilot_anchor_effect.csv`; figure `fig9_spatial_specificity_pilot.png`.

### 7. How to read the result
- **G1:** after moving about 90 % of the predictions, MSE and Pearson delta are identical to the
  last digit. Energy distance changes by at most 1.4 %, and only because the metric draws a random
  sub-sample of cells.
- **G2:** position explains 0 % of the prediction for three methods and at most 3.8 % for the
  others.
- **G3:** correlations of 0.014 to 0.035. Slightly above the null, but tiny.

### 8. Where the code is
`WP1/scripts/06_spatial_pilot.py`.

### 9. Why the conclusion follows
If a score is identical after the predictions are moved, the score cannot depend on where they
were. So the current metrics measure "does the group of predictions look like the group of target
cells", not "is the right prediction at the right place".

### 10. What it does not show
- It does not show that position *should* matter in this data. Maybe cells of one type are similar
  everywhere in the cortex.
- G3 is a sketch of a metric. It has not been validated, and we ran 16 tests without correction.
- No method was shown to have learned real spatial structure.

---

## The conclusion in plain words

1. The QC report was wrong because of a bug. The negative scores are real.
2. A negative score has a clear meaning: "worse than predicting no change". That is useful
   information, and the right reaction is to show it, not to hide it.
3. We tried to build a weaker zero point. Every candidate was *better* than `no_change` in at least
   one case, so none can be the zero point.
4. Clipping negative scores to zero before averaging hides bad failures in the leaderboard.
5. A shuffled-gene null answers a different, useful question ("right genes?") and fits best as an
   extra diagnostic.

## Small glossary

| word | meaning |
|---|---|
| anchor | the target position at which a prediction is asked for |
| clipping | replacing values below 0 by 0 and above 1 by 1 |
| control | a simple reference "method" with a known meaning |
| draw | one of the 3 anchors assigned to each source cell |
| floor | a control that every sensible method should beat |
| null distribution | the scores you get when the thing you test for is destroyed on purpose |
| query | one task instance: a cell type, a source context and a target context |
| scaled (calibrated) score | a metric value put on the ruler 0 = negative control, 1 = positive control |
| seed | the number that fixes a random choice so it can be repeated |
| skill score | a scaled score where 0 is a simple reference forecast and negative values are allowed |
| split evaluation | one of the 10 ways the cells are divided into halves for scoring |
| z-score | distance from the mean of a distribution, in standard deviations |
