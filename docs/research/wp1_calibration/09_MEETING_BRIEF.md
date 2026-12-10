# 09 — Meeting brief for Philipp (10 December 2026)

One page. Details and evidence: [06_RESULTS_AND_FINDINGS.md](06_RESULTS_AND_FINDINGS.md).
Scope of every number below: the two CI queries (astrocyte and glutamatergic neuron,
Thalamus → Isocortex, one section, 128 genes), four CPU methods. **GPU methods were not run.**

## The three things to take away

1. **The QC report is wrong because of an upstream bug; the negative scores are real.**
   `generate_qc` uses `ifelse()` with a length-1 condition, so every row gets the scaled score of
   the first row (= 1). Reproduced in the pinned container. True values: `mean_shift` on astrocytes
   scores −6.05 (MSE) and −3.81 (energy distance) on the `no_change` → `technical_duplicate` scale.
   The HTML report is correct. The bug is still on upstream `main`; no issue filed yet.
2. **None of the alternative controls I tried is a floor.** A permuted response, an
   expression-matched permuted response and "wrong cell type from the target region" were each
   *better* than `no_change` in the glutamatergic-neuron query on at least one metric. The
   wrong-context control cannot be built on CI data (only two contexts).
3. **My recommendation: keep `no_change` as zero, report signed scores, do not clip.**
   Below zero then means "worse than predicting no change", which is true and useful.

## One figure to show

`experiments/wp1_calibration/figures/fig6_candidate_controls_raw.png` — all controls, methods and
candidates on the raw metric scale, both queries. Second choice: `fig3_violation_matrix.png`.

## Numbers worth quoting

| statement | number | table |
|---|---|---|
| Cells below `no_change` (method × metric × query) | 5 of 24, all in the astrocyte query, all in 10 of 10 split evaluations | `relative_to_no_change.csv` |
| `mean_shift`, astrocyte, error ÷ `no_change` | 6.8 (MSE), 4.8 (energy distance) | same |
| `mean_shift`, glutamatergic, energy distance ÷ `no_change` | 0.33 (best of the four) | same |
| Leaderboard rank of `mean_shift`, clipped vs not clipped | 2 vs 4 (mean score 0.37 vs −1.28) | `rankings_by_floor.csv` |
| `permuted_shift` at least as good as `no_change` (500 permutations, glutamatergic) | 51 % (energy distance), 32 % (MSE), 83 % (Pearson) | `permutation_null_method_positions.csv` |
| `wrong_cell_type` error ÷ `no_change` | 2.8–3.3 (astrocyte), 0.50 (glutamatergic) | `floor_summary.csv` |
| Cells below zero if `wrong_cell_type` replaced `no_change` | 13 of 24 (now 5) | `floor_decision_matrix.csv` |
| Extra MSE of the permuted control: formula without / with clipping / measured (glutamatergic) | 0.067 / 0.0097 / 0.0096 | `permutation_null_theory_check.csv` |

## Questions for Philipp

**Decisions**

1. Do you agree to close `TODO(lower-bound-control)` as: "`no_change` is the *reference*, not a
   lower bound; scores are signed"? Or do you want a true floor for another reason (for example an
   OpenProblems requirement that scores lie in [0, 1])?
2. OpenProblems clips to [0, 1] before averaging, and its QC treats scores outside [0, 1] as a
   failure. That QC is silent today only because of the bug. Once it is fixed, a run like the CI run
   fails it (astrocyte query: 2 of 6 scores outside for two metrics, threshold 10 %; with any
   candidate added to the pool still 1 of 7). Do we (a) accept a red check and document why,
   (b) ask the OpenProblems team how signed skill scores should be handled, or (c) something else?
3. Shall I file the `ifelse()` bug upstream? Draft text is in
   [02_CALIBRATION_INVESTIGATION.md](02_CALIBRATION_INVESTIGATION.md), section 8.
4. Is a permutation-null diagnostic ("right genes, or any change of that size?") worth adding as a
   fourth reported quantity? If yes: as a metric component, or as a post-processing step?

**Science**

5. Is `pearson_delta = 0` for `no_change` the convention you want? It makes any random prediction
   "better than `no_change`" about half the time on that metric.
6. `mean_shift` is catastrophic for astrocytes and among the best for glutamatergic neurons.
   My guess is region composition (the global shift is mostly "more neurons"). Does that match your
   expectation, and should `mean_shift` stay a method or become a documented naive baseline?
7. The three population metrics do not change when predictions are moved to other anchors
   (pilot, exact for MSE and Pearson delta). Is spatial specificity within a context in scope for
   this task, or is "context" deliberately the only spatial unit?
8. Should the permuted-response null be defined from `ct_mean_shift`'s estimate (as now), or from
   each method's own predicted response?

**Practical**

9. May I run the GPU benchmark and the full brain atlas on the H100 machine? A run script is
   prepared but untested, and I have not accessed the machine. Who else uses that GPU?
10. `src/metrics/pearson_delta/config.vsh.yaml` cites the Steamboat DOI for the Nicol et al.
    argument. Shall I correct it to `10.64898/2026.05.07.723486`?
11. Commit `4a38ebb` tracks 113 Zarr files under `experiments/{mean_shift,no_change,technical_duplicate}`.
    Intended?

## What I did not do

- No GPU methods, no full datasets, no remote access.
- No production component (the results do not support one). No change to `src/`, the benchmark
  configuration or `no_change`.
- Nothing committed or pushed. No upstream issue filed.
- The wrong-context control is untested.

## Suggested next steps (if you agree)

1. Remote: CI queries with all 9 methods → full brain atlas (tests the wrong-context control and
   gives a real count of below-`no_change` cases). Commands: [08_REPRODUCIBILITY.md](08_REPRODUCIBILITY.md), section 5.
2. File the upstream bug.
3. Add an unclipped, signed summary table to our own reporting.
