# 04 — Candidate negative controls

Status of everything in this document: **research prototype**. None of it is part of the production
benchmark. Code: `experiments/wp1_calibration/scripts/candidate_controls.py`.
Results: [06_RESULTS_AND_FINDINGS.md](06_RESULTS_AND_FINDINGS.md), Findings 4–6.

## 1. Why look for another control at all

`no_change` copies each source cell's profile and calls it the prediction. In the task specification
it is the candidate lower-bound control, with an open TODO (`TODO(lower-bound-control)`, section 4.1
of `docs/task_specification/openproblems_task1.tex`). In the first benchmark run some methods scored
*below* it. Two readings are possible:

- **A.** `no_change` is not a floor at all. It is a sensible baseline ("the context has no effect")
  that a bad model can lose against. Then negative scores are correct and useful.
- **B.** The benchmark needs a weaker control, something that is "wrong on purpose", to define zero.

The candidates below were built to test reading B fairly. `no_change` stays in every comparison.

## 2. Rules every candidate had to follow

| rule | how it is enforced |
|---|---|
| No information from the held-out target cells | Training-only candidates receive only `train` and `test`, exactly like a method. The one candidate that reads `solution` is tagged `solution_dependent` and reported separately. |
| Same output contract as a method | `to_prediction_adata()` writes `layers["prediction"]`, `obs[source_cell_id, draw]`, `uns[dataset_id, normalization_id, method_id]`. |
| Never use `control_mode` | Asserted. That tag belongs to `technical_duplicate` and switches the metrics to a different scoring path. |
| Rows and genes aligned with `test` | Checked on the file read back from disk, for every candidate and seed. |
| Deterministic, recorded seeds | `SeedSequence([20261209, crc32(dataset_id), crc32(candidate_id), seed])`. Building twice with the same seed must give identical matrices (checked). |
| No tuning toward a wanted result | All parameters (16 genes per bin, 5 library-size bins, ≥ 30 cells per group as in `ct_mean_shift`) were fixed before the first score was looked at and never changed. |
| Not arbitrarily terrible | No candidate predicts zeros, noise or constants. Each one is a *plausible wrong answer* with a stated meaning. |
| Raw metrics untouched | Candidates are scored with the repository's own three metric scripts. |

Checks run: 794 contract and determinism checks, 0 failures (`results/candidate_checks.csv`).

## 3. The candidates

### 3.1 `permuted_shift` — the right amount of change on the wrong genes

- **Information class:** training-only. **Stochastic:** yes (one gene permutation per seed).
- **Null hypothesis it represents:** "A context response exists and has the size a simple model
  would estimate, but *which gene* changes carries no information."
- **Construction:**
  1. Estimate the response vector δ exactly as `ct_mean_shift` does: for every non-focal cell type
     with at least 30 training cells in both contexts, take mean(target context) − mean(source
     context); average over cell types; per section.
  2. Draw one random permutation of the genes and reorder the entries of δ with it.
  3. Prediction = max(source profile + permuted δ, 0) for every test row.
- **Preserved:** each source cell's own profile; cell-to-cell covariance; the exact set of shift
  values (so the size ‖δ‖, the number of up- and down-shifts and their sparsity).
- **Destroyed:** the link between a shift value and its gene.
- **Expected behaviour:** MSE and energy distance worse than `no_change` by roughly ‖δ‖²/G;
  Pearson delta scattered around 0 with SD ≈ 1/√(G − 1).
- **Known failure modes:**
  - *Clipping.* A negative shift on a lowly expressed gene is cut off at zero, so the applied shift
    is smaller than δ and is no longer random with respect to expression level. This turned out to
    matter a lot (Finding 5).
  - *Depends on one estimator.* It permutes the response of `ct_mean_shift`. If that estimate is
    much too small (it was 2.5 times too small in the glutamatergic query: ‖δ‖ = 2.95 versus a true
    ‖Δ‖ = 7.46), the control is too gentle.
  - *Few genes.* With 128 genes a random permutation correlates with the truth at ±0.1–0.3 by chance.
- **Guard:** with the identity permutation the code must reproduce `ct_mean_shift` exactly
  (maximum absolute difference 0; asserted in `02_run_candidates.py`).

### 3.2 `permuted_shift_binned` — the same, but expression-matched

- **Information class:** training-only. **Stochastic:** yes.
- **Null hypothesis:** "Which gene changes carries no information *beyond its expression level*."
- **Construction:** as 3.1, but genes are first ranked by their mean expression in the training
  source cells (`obs["is_source"]`) and cut into groups of 16; the permutation only swaps genes
  inside a group.
- **Why it was included:** it avoids putting large negative shifts on genes that are not expressed,
  which makes the control more "biologically plausible" and reduces the clipping artefact.
- **Preserved / destroyed:** as 3.1, plus it preserves the relation between a gene's expression
  level and the size of its shift.
- **Failure mode (observed):** highly expressed genes are also the genes that change most between
  contexts (correlation of |true shift| with source expression: 0.43 and 0.51). Keeping that
  relation keeps real signal. In the glutamatergic query this "null" has a mean Pearson delta of 0.46.

### 3.3 `wrong_context_shift` — the response toward an unrelated context

- **Information class:** training-only. **Stochastic:** no.
- **Null hypothesis:** "The method captures *a* region effect, but not the effect of *this* target."
- **Construction:** as `ct_mean_shift`, but the shift points to a third context that is neither
  the source nor the target (by default the one with the most training cells).
- **Status: not executed.** The CI dataset has exactly two annotated contexts. The function raises
  `CandidateUnavailable`; it never borrows a context from another dataset or invents a label.
  Both attempts are recorded with status `unavailable` in `results/candidate_runs.csv`.
- **Expected behaviour (untested):** it could be *better* than `no_change` when the third context
  is biologically close to the target, so it is unlikely to be a floor either. It needs the full
  brain atlas to test.

### 3.4 `wrong_cell_type` — real cells of another type from the target region

- **Information class:** training-only. **Stochastic:** yes (which donor cell is drawn).
- **Null hypothesis:** "A realistic profile from the right place is enough; cell identity does not
  matter."
- **Construction:** for every test row, copy the normalised profile of a randomly drawn training
  cell that (i) is not the focal cell type, (ii) lies in the target context, (iii) is in the same
  section, (iv) falls in the same library-size fifth as the source cell.
- **Preserved:** a real single-cell profile (realistic sparsity and noise), the target context, the
  section, the library-size class, the normalisation.
- **Destroyed:** the focal cell type and the source cell's own state.
- **Technical comparability (observed):** median library size of donors versus query cells: 136
  versus 138.5 (astrocyte) and 191 versus 201 (glutamatergic). No row needed the fallback pool.
- **Failure mode (observed):** the control has opposite signs in the two queries. For astrocytes
  it is about three times worse than `no_change`; for glutamatergic neurons it is twice as good.
  Donor draws at seed 0: astrocyte query, 357 glutamatergic neurons, 107 endothelial cells and
  60 GABAergic neurons among 654; glutamatergic query, 657 astrocytes, 604 GABAergic neurons and
  339 endothelial cells among 2043.
- **Hypothesis (not tested):** thalamic and cortical glutamatergic neurons differ so strongly
  (true shift ‖Δ‖ = 7.46, twice the astrocyte value of 3.76) that `no_change` is a very poor
  prediction there, and any profile from the cortex, a third of them from GABAergic neurons, is closer
  on average. The usefulness of this control would then depend on how large the true context effect
  is, which is exactly what a control should not depend on.

### 3.5 `oracle_permuted_true_shift` — a solution-dependent reference (not a fair control)

- **Information class:** **solution-dependent**. It reads the held-out target cells.
- **Purpose:** to answer one question about 3.1: "Is `permuted_shift` gentle only because the
  estimated response is too small?" It permutes the *true* mean response (target mean − source mean
  from the solution) within expression bins.
- **How it is kept separate:** its own info class in every table, its own colour in every figure,
  never used to compute a method's score in any recommendation.
- **Result:** even with the true response size it is better than `no_change` in the glutamatergic
  query. The weakness of the permuted control is not just an estimation problem.

## 4. Comparison (observed, two CI queries, 10 seeds)

| criterion | `no_change` | `permuted_shift` | `permuted_shift_binned` | `wrong_cell_type` |
|---|---|---|---|---|
| training-only | yes | yes | yes | yes |
| deterministic | yes | no | no | no |
| worse than `no_change` in all 10 seeds, per query × metric cell | — | 2 of 6 cells | 2 of 6 cells | 2 of 6 cells |
| better than `no_change` somewhere | — | yes (Pearson; tie on ED/MSE in one query) | yes (all metrics, one query) | yes (all metrics, one query) |
| cells below the reference (of 24), if it replaces `no_change` | 5 | 3 | 8 | 13 |
| largest seed SD of a scaled score | 0 | 0.21 | 0.69 | 0.05 |
| contains `mean_shift` on the astrocyte query | no | no | no | no |
| changes the aggregated ranking | — | no | no | yes |
| degenerate scaling (zero denominator) | none | none | none | none |
| cost per query (build + 3 metrics) | — | about 5 s | about 5 s | about 5 s |
| meaning of "0" | no context effect | right size, random genes | unclear (keeps signal) | depends on cell-type similarity |

## 5. Verdict

- No candidate is a defensible replacement for `no_change` as the zero point.
- `permuted_shift` is the only candidate with a clean statistical meaning. Its useful role is a
  **diagnostic null distribution** (z-score or empirical p-value), not a scaling anchor.
- `permuted_shift_binned` and `wrong_cell_type` should not be used as controls. They are kept in the
  repository because the negative result is informative.
- `wrong_context_shift` remains untested.

## 6. What was deliberately not tried

- Zeros, uniform noise, shuffled cells across everything: these are "arbitrarily terrible". They
  would produce a floor by construction and say nothing about the task.
- A sign-flipped response (−δ). It is strictly solution-free, but its score is a mirror image of
  `ct_mean_shift`, so it would make the scale depend on how good one particular method is. It could
  still be discussed as an "anti-oracle".
- Any search over parameters to make a candidate land below `no_change`.
