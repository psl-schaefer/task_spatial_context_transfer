# 06 — Results and findings

Everything in this document was measured on the two CI queries of `whole_brain_atlas_test`
(one tissue section, 128 genes, source context Thalamus, target context Isocortex):

| short name | dataset id | source cells | test rows (3 draws) |
|---|---|---|---|
| astrocyte | `whole_brain_atlas_test__astrocyte__Thalamus__Isocortex` | 218 | 654 |
| glutamatergic neuron | `whole_brain_atlas_test__glutamatergic-neuron__Thalamus__Isocortex` | 681 | 2043 |

Methods: the four CPU methods (`mean_shift`, `ct_mean_shift`, `ridge_expression`, `ridge_composition`).
The three GPU methods (`cellina`, `steamboat`, `spatialprop`) were **not run**.

Each statement below is labelled:

- **Observed** — a number we measured; the table that holds it is named.
- **Hypothesis** — an explanation that fits the numbers but was not tested directly.
- **Illustration** — a made-up example to explain an idea; not data.

Tables are in `experiments/wp1_calibration/results/`, figures in `experiments/wp1_calibration/figures/`.
Scaled scores use `scaled = (value − no_change) / (technical_duplicate − no_change)`, which already
handles "lower is better" metrics correctly, and are **not clipped** unless stated.

---

## Finding 1 — The QC report was wrong because of a bug, not because the scores are fine

**Observed.** The pinned OpenProblems `generate_qc` component reports 0 % of scaled scores outside
[0, 1] for the astrocyte run. The true figures are 2 of 6 for energy distance, 2 of 6 for MSE and
1 of 6 for Pearson delta. The cause is one line of R code (`ifelse()` with a length-1 condition) that
gives every row the scaled score of the first row. Details and the reproduction inside the pinned
container: [02_CALIBRATION_INVESTIGATION.md](02_CALIBRATION_INVESTIGATION.md).
Tables: `repro_qc/output/qc_scaling_summary.csv`, `results/openproblems_comparison.csv`.

![QC versus report](../../../experiments/wp1_calibration/figures/fig5_openproblems_qc_vs_report.png)

**Observed.** The HTML report computes the scaling correctly. Its values differ from ours only in
the 3rd–4th decimal (largest difference 0.0037, for `mean_shift` MSE: −6.0473 in the report versus
−6.0509 from full-precision scores). That gap comes from `results.json` storing metric values rounded
to 4 significant digits.

---

## Finding 2 — Scores below `no_change` are real, and they are specific to one method and one query

![Raw scores](../../../experiments/wp1_calibration/figures/fig1_raw_scores.png)

**Observed** (`results/relative_to_no_change.csv`, `results/violations_summary.csv`):

| query | method | energy distance | MSE | Pearson delta |
|---|---|---|---|---|
| astrocyte | `ct_mean_shift` | +0.41 | +0.33 | +0.67 |
| astrocyte | `ridge_expression` | +0.03 | +0.04 | +0.23 |
| astrocyte | `ridge_composition` | **−0.004** | **−0.003** | **−0.09** |
| astrocyte | `mean_shift` | **−3.81** | **−6.05** | +0.29 |
| glutamatergic neuron | `ct_mean_shift` | +0.42 | +0.47 | +0.83 |
| glutamatergic neuron | `ridge_expression` | +0.14 | +0.19 | +0.52 |
| glutamatergic neuron | `ridge_composition` | +0.02 | +0.03 | +0.37 |
| glutamatergic neuron | `mean_shift` | +0.69 | +0.42 | +0.80 |

(unclipped calibrated score: 0 = `no_change`, 1 = `technical_duplicate`; bold = below `no_change`)

- 5 of the 24 method × metric × query cells are below `no_change`. All 5 are in the astrocyte query.
  In the glutamatergic-neuron query every method beats `no_change` on every metric.
- `mean_shift` in the astrocyte query has an MSE **6.8 times** and an energy distance **4.8 times**
  that of `no_change`. The *same method* in the glutamatergic-neuron query has the **best** energy
  distance of all four methods (0.33 times `no_change`).
- `ridge_composition` in the astrocyte query is worse than `no_change` by only 0.3–0.4 % (energy
  distance, MSE), but the direction is the same in all 10 of the 10 split evaluations.
- All 5 below-`no_change` cells have the same direction in 10 of 10 split evaluations; all 19 other
  cells are better than `no_change` in 10 of 10.

![Error ratio](../../../experiments/wp1_calibration/figures/fig2_error_ratio_vs_no_change.png)
![Violation matrix](../../../experiments/wp1_calibration/figures/fig3_violation_matrix.png)
![Calibrated scores](../../../experiments/wp1_calibration/figures/fig4_calibrated_scores_unclipped.png)

**How to read "10 of 10".** The 10 split evaluations (5 repeats × 2 orientations) reuse the same
cells in different halves. They show that a result does not depend on one lucky split. They are
**not** 10 independent experiments, so no p-value is derived from them.

**Hypothesis** (not tested). `mean_shift` adds the difference between the average of *all* cells in
the two contexts. That difference mostly reflects which cell types live in each region (the cortex
is dominated by neurons). Added to astrocytes, it pushes them toward a neuron-like profile.
For neurons the same vector happens to be useful. This would explain why the failure is specific to
the astrocyte query.

**Relative percentages.** For MSE and energy distance a "% worse than `no_change`" is meaningful
(both are ≥ 0 and `no_change` is > 0). For Pearson delta it is **not defined**: correlation is not a
ratio scale and `no_change` is 0 by convention. The table therefore leaves it empty and
`results/integrity_report.csv` records the two affected cells.

---

## Finding 3 — Clipping to [0, 1] hides the failure in the aggregated leaderboard

The OpenProblems report clips every scaled score to [0, 1] before it averages over metrics and
datasets (see [02](02_CALIBRATION_INVESTIGATION.md), section 3b).

**Observed** (`results/rankings_by_floor.csv`, rows with `floor = no_change`):

| method | mean score, clipped | rank | mean score, not clipped | rank |
|---|---|---|---|---|
| `ct_mean_shift` | 0.521 | 1 | 0.521 | 1 |
| `mean_shift` | 0.367 | **2** | −1.276 | **4** |
| `ridge_expression` | 0.192 | 3 | 0.192 | 2 |
| `ridge_composition` | 0.069 | 4 | 0.052 | 3 |

With clipping, `mean_shift` is the second-best method although it is 4–7 times worse than doing
nothing in one of the two queries. Its astrocyte score is clipped from −3.19 to 0.10 (the mean of
0, 0 and 0.29). Without clipping it is last.

This is an observation about two queries and four methods. It shows the *mechanism*; it does not say
how often this happens in the full benchmark.

---

## Finding 4 — None of the candidate controls is a reliable "floor"

A floor would have to be worse than `no_change` (and worse than every sensible method) in every
query, on every metric, for every random seed. Design of the candidates:
[04_CANDIDATE_CONTROLS.md](04_CANDIDATE_CONTROLS.md).

![Candidate controls](../../../experiments/wp1_calibration/figures/fig6_candidate_controls_raw.png)

**Observed** (`results/floor_summary.csv`; 10 seeds each; "ratio" = candidate mean ÷ `no_change`,
so above 1 means *worse* than `no_change`):

| candidate | query | energy distance ratio | MSE ratio | Pearson delta (mean, range) | seeds worse than `no_change` (ED / MSE / Pearson) |
|---|---|---|---|---|---|
| `permuted_shift` | astrocyte | 1.29 | 1.51 | 0.02 (−0.06 … 0.11) | 10 / 10 / 4 |
| `permuted_shift` | glutamatergic | 1.00 | 1.03 | 0.07 (−0.09 … 0.18) | 5 / 8 / 2 |
| `permuted_shift_binned` | astrocyte | 1.29 | 1.57 | 0.07 (−0.18 … 0.34) | 10 / 10 / 2 |
| `permuted_shift_binned` | glutamatergic | **0.82** | **0.80** | **0.46** (0.35 … 0.56) | 0 / 0 / 0 |
| `wrong_cell_type` | astrocyte | 2.83 | 3.32 | 0.26 (0.26 … 0.27) | 10 / 10 / 0 |
| `wrong_cell_type` | glutamatergic | **0.49** | **0.50** | **0.72** (0.72 … 0.73) | 0 / 0 / 0 |
| `oracle_permuted_true_shift` (solution-dependent) | astrocyte | 1.43 | 1.68 | 0.03 (−0.19 … 0.28) | 9 / 10 / 4 |
| `oracle_permuted_true_shift` (solution-dependent) | glutamatergic | **0.63** | **0.77** | **0.56** (0.50 … 0.62) | 0 / 0 / 0 |
| `wrong_context_shift` | both | not available: the CI data has only two contexts | | | |

What the table says, candidate by candidate:

1. **`permuted_shift`** (a response of the right size on random genes). Worse than `no_change` in the
   astrocyte query, but **tied** with it in the glutamatergic-neuron query. On Pearson delta it is
   *better* than `no_change` in most seeds, because `no_change` scores exactly 0 by convention and a
   random number is above 0 about half the time.
2. **`permuted_shift_binned`** (same, but genes only swap with genes of similar expression). In the
   glutamatergic-neuron query it is clearly **better** than `no_change` on all three metrics. So the
   expression-matched permutation keeps real signal; it is not a null.
3. **`wrong_cell_type`** (real profiles of other cell types in the target region). Much worse than
   `no_change` for astrocytes, but **twice as good** as `no_change` for glutamatergic neurons, where
   it also beats three of the four methods on energy distance and all four on MSE.
4. **`oracle_permuted_true_shift`** uses the held-out truth (it is not a fair control and is
   reported only as a reference). Even this one is better than `no_change` in the glutamatergic
   query. Knowing the true size of the response does not produce a floor either.
5. **`wrong_context_shift`** could not be built. The code raises `CandidateUnavailable` instead of
   substituting something else.

**Observed.** No candidate contains `mean_shift` in the astrocyte query. With any candidate as the
zero point, the worst scaled score is still far below zero (`results/floor_decision_matrix.csv`,
row `worst_scaled_score`): −3.62 (`permuted_shift`), −3.51 (`permuted_shift_binned`),
−1.43 (`wrong_cell_type`, replacing `no_change`). So a new floor would not bring the scores into
[0, 1] in the case that started this investigation.

---

## Finding 5 — The permutation null, 500 permutations

Ten seeds give a mean; they do not show a distribution. We therefore drew 500 gene permutations per
query (`results/permutation_null.csv`). The first ten reproduce the scripted runs to 2 × 10⁻¹⁵.

![Permutation null](../../../experiments/wp1_calibration/figures/fig7_permutation_null.png)

**Observed** (`results/permutation_null_summary.csv`, `results/permutation_null_method_positions.csv`):

| query | metric | null mean ± SD (`permuted_shift`) | `no_change` | share of permutations at least as good as `no_change` |
|---|---|---|---|---|
| astrocyte | energy distance | 2.87 ± 0.31 | 2.21 | 1.2 % |
| astrocyte | MSE | 0.172 ± 0.016 | 0.113 | 0 % |
| astrocyte | Pearson delta | 0.029 ± 0.102 | 0 | 62 % |
| glutamatergic | energy distance | 7.62 ± 0.32 | 7.63 | 51 % |
| glutamatergic | MSE | 0.451 ± 0.022 | 0.441 | 32 % |
| glutamatergic | Pearson delta | 0.085 ± 0.093 | 0 | 83 % |

- The spread of the Pearson-delta null (0.102 and 0.093) is close to the textbook value for the
  correlation of two unrelated vectors of 128 numbers, 1/√127 = 0.089.
- For the expression-matched variant in the glutamatergic query, **all 500** permutations are better
  than `no_change` on all three metrics (null mean of Pearson delta: 0.46).

**Observed — why the permuted control is not clearly worse than `no_change`**
(`results/permutation_null_theory_check.csv`). If you add a shift δ to the wrong genes, simple
algebra says the MSE should grow by about ‖δ‖²/G. That predicts +0.110 (astrocyte) and +0.067
(glutamatergic). We measured only +0.059 and +0.010. The difference is fully explained by one step
of the prediction rule: predictions are **clipped at zero**. Repeating the calculation with clipping
(same 500 permutations, whole-population means) gives +0.0587 and +0.0097, which matches the measured
+0.0586 and +0.0096.

| quantity (mean over 500 permutations) | astrocyte | glutamatergic |
|---|---|---|
| ‖δ‖²/G before clipping | 0.109 | 0.068 |
| ‖realised shift‖²/G after clipping | 0.059 | 0.038 |
| cross term with the true difference | −0.0003 | −0.028 |
| predicted extra MSE (sum of the two rows above) | 0.0587 | 0.0097 |
| measured extra MSE | 0.0586 | 0.0096 |

In words: a negative shift cannot push a gene below zero, so on lowly expressed genes only the
positive part of a random shift survives. The surviving shift is no longer random with respect to
the truth. In the glutamatergic query this "free" help (−0.028) cancels most of the damage (+0.038).

**Hypothesis.** The same effect explains why the Pearson-delta null is centred slightly above zero
(0.03 and 0.08) rather than at zero. We verified the mechanism for MSE only.

**What the null is good for.** It answers a different question from `no_change`:

| | question it answers |
|---|---|
| `no_change` | "Is predicting a change better than predicting none?" |
| permutation null | "Does the method put the change on the *right genes*, or would any change of that size score the same?" |

**Observed** (z = distance from the null mean in null SDs, positive = better than the null):

| method | astrocyte ED / MSE / Pearson | glutamatergic ED / MSE / Pearson |
|---|---|---|
| `ct_mean_shift` | +5.0 / +5.9 / +6.0 | +9.8 / +9.6 / +7.8 |
| `mean_shift` | −24.5 / −37.3 / +2.5 | +16.1 / +8.7 / +7.5 |
| `ridge_expression` | +2.3 / +3.9 / +1.9 | +3.4 / +4.1 / +4.6 |
| `ridge_composition` | +2.1 / +3.7 / −1.1 | +0.3 / +0.9 / +3.0 |
| `no_change` | +2.1 / +3.7 / −0.3 | −0.0 / +0.4 / −0.9 |

Two things stand out. `ridge_composition` is indistinguishable from the null on energy distance and
MSE in the glutamatergic query (z = 0.3 and 0.9), although it "beats `no_change`" there. And in the
astrocyte query `mean_shift` gets the gene pattern partly right (Pearson z = +2.5) while its
magnitude is disastrous. Neither reading is available from the `no_change`-anchored score alone.

The null used here permutes the response estimated by one specific rule (`ct_mean_shift`). It is
*a* null, not *the* null.

---

## Finding 6 — Effect of the negative reference on scores and rankings

Two ways to use a candidate were compared (`results/scaled_by_floor.csv`):

- **replace**: the candidate is the zero point; `no_change` becomes an ordinary entry.
- **pool**: OpenProblems behaviour. The candidate joins the control pool; zero is whichever control
  is worst, one is whichever is best.

**A fact that follows from the formula (not an empirical result).** Inside one query and one metric,
changing the negative reference stretches and moves all scores by the same rule (an affine map with
positive slope). The order of the methods inside that cell cannot change. But the stretch factor is
different in every cell, so after averaging over metrics and queries the order *can* change.

**Illustration** (invented numbers). Two cells. Method A scores 0.6 and 0.1 (mean 0.35); method B
scores 0.3 and 0.3 (mean 0.30). A is ahead. Now cell 1 gets a much weaker floor, located at −1 on the
old scale. Every old score s in cell 1 becomes (s + 1) / 2: A gets 0.80, B gets 0.65. A is still
ahead inside cell 1, but its lead shrank from 0.30 to 0.15. Cell 2 is unchanged. New means: A 0.45,
B 0.475. Now B is ahead, although neither cell changed its internal order.

![Rankings by reference](../../../experiments/wp1_calibration/figures/fig8_rankings_by_reference.png)

**Observed** (`results/floor_decision_matrix.csv`, `results/rankings_by_floor.csv`):

| reference option | cells below zero (of 24) | worst scaled score | largest seed SD of a scaled score | where `no_change` lands (min … max over cells) | rank order changes? |
|---|---|---|---|---|---|
| `no_change` (current) | 5 | −6.05 | 0 (deterministic) | 0 | — |
| `permuted_shift`, replace | 3 | −3.62 | 0.21 | −0.09 … +0.35 | no |
| `permuted_shift`, pool | 3 | −3.62 | 0.21 | +0.01 … +0.35 | no |
| `permuted_shift_binned`, replace | 8 | −3.51 | 0.69 | −0.92 … +0.36 | no |
| `permuted_shift_binned`, pool | 3 | −3.51 | 0.69 | 0 … +0.36 | no |
| `wrong_cell_type`, replace | 13 | −1.43 | 0.05 | −2.86 … +0.71 | **yes** |
| `wrong_cell_type`, pool | 3 | −1.06 | 0.03 | 0 … +0.71 | **yes** |
| oracle (solution-dependent), replace | 9 | −3.20 | 0.66 | −1.36 … +0.41 | no |

- Replacing `no_change` by `wrong_cell_type` more than doubles the number of cells below zero
  (13 instead of 5), because that candidate is *better* than `no_change` in one query.
- With `permuted_shift` in the pool, the control that defines zero switches between `no_change`
  and the candidate from seed to seed in 4 of the 6 query × metric cells. The meaning of "0" would
  then depend on a random seed.
- With `wrong_cell_type`, the clipped ranking changes from (`ct_mean_shift`, `mean_shift`,
  `ridge_expression`, `ridge_composition`) to (`ct_mean_shift`, `ridge_expression`, `mean_shift`,
  `ridge_composition`) in pool mode and to (`ct_mean_shift`, `ridge_expression`,
  `ridge_composition`, `mean_shift`) in replace mode.
- Ranks were identical across all 10 seeds for every option.

---

## Finding 7 — Spatial specificity pilot (optional Task G)

![Spatial pilot](../../../experiments/wp1_calibration/figures/fig9_spatial_specificity_pilot.png)

**G1. Observed** (`results/spatial_pilot_shuffle_invariance_summary.csv`). We moved every predicted
profile to a different row, in a way that keeps each profile inside the same evaluation half in
every split (20 shuffles; 87 % of rows changed in the astrocyte query, 96 % in the glutamatergic
query). MSE and Pearson delta did not change at all (difference exactly 0). Energy distance did not
change in the glutamatergic query and changed by at most 1.4 % in the astrocyte query; that residual
comes from the random sub-sample the metric draws, not from the spatial position.
Conclusion: the three metrics compare *populations*. They cannot see whether the right profile was
predicted at the right place.

**G2. Observed** (`results/spatial_pilot_anchor_variance.csv`). Share of a prediction's variance that
depends on the target position (the anchor): 0 % for `no_change`, `mean_shift` and `ct_mean_shift`
(they ignore the anchor by design); 0.22 % and 3.8 % for `ridge_expression`; 0.06 % and 1.1 % for
`ridge_composition` (astrocyte and glutamatergic query).

**G3. Observed** (`results/spatial_pilot_anchor_effect.csv`). A first neighbourhood-conditioned
score: for each source cell, does the *difference* between its predictions at different anchors
correlate with the difference between the real cells around those anchors? With 10 neighbours the
correlation is 0.035 (`ridge_expression`, astrocyte), 0.022 (`ridge_composition`, astrocyte), and
0.014 for both methods in the glutamatergic query. A null that reassigns the local truth among
anchors gives SD 0.006–0.010, so these values are at the upper edge of the null (empirical p between
0.002 and 0.02), but they are tiny, they depend on the number of neighbours (with 1 neighbour: p
between 0.04 and 0.38), and 16 tests were run without correction.

**What this pilot does not establish.** It does not show that any method has learned real spatial
structure. It shows that the present metrics cannot reward it, and that the two ridge methods place
almost no anchor-dependent signal. The proposed score is a sketch for discussion, not a validated
metric.

---

## Interpretation and recommendation

1. **Keep `no_change` as the zero point and report signed, unclipped scores.**
   - It is deterministic, has a clear meaning ("no context effect"), needs no tuning and exists for
     every dataset.
   - "Below zero" is then information: the method is worse than doing nothing. This is the standard
     reading of a *skill score* (see [03_LITERATURE_REVIEW.md](03_LITERATURE_REVIEW.md), section 2.11).
   - Evidence: Findings 2, 3 and 4.
2. **Do not add any of the tested candidates as a calibration anchor.** Each one is better than
   `no_change` in at least one query × metric cell, so none is a floor. Evidence: Findings 4 and 6.
3. **Do not clip before averaging**, or at least show the number of below-reference cells next to
   every aggregated score. Evidence: Finding 3. (The clipping is done by the OpenProblems reporting
   code, so this is a discussion point with the OpenProblems team, not a change in our repository.)
4. **Consider the permutation null as a second, separate diagnostic** ("right genes or just any
   change?"), reported as a z-score or an empirical p-value, never as a 0–1 anchor.
   Evidence: Finding 5.
5. **Report the QC bug upstream** so that the automatic check can flag out-of-range scores again.
   A draft is in [02](02_CALIBRATION_INVESTIGATION.md), section 8. Nothing has been filed.
6. **No Viash component was added** (Task F). The results do not support a candidate as a
   production control. The prototypes stay in `experiments/wp1_calibration/scripts/` and are marked
   as research code.

**A cost of this recommendation that must be discussed.** OpenProblems reads "scaled score outside
[0, 1]" as a QC failure (threshold: at most 10 % of scores). Today that check is silent only because
of the bug in Finding 1. Once the bug is fixed upstream, a run like our CI run (astrocyte query
only) will fail it: 2 of 6 scores (33 %) are outside for energy distance and for MSE. Keeping
`no_change` as zero therefore means either accepting a red QC check and explaining it, or agreeing
with the OpenProblems team on how a signed skill score should be handled. A weaker control would not
avoid this. With any tested candidate added to the control pool, `mean_shift` is still outside in
every seed: 1 of 7 scores (14 %) for energy distance and for MSE (`results/scaled_by_floor.csv`,
`semantics = pool`). Whether the *full* benchmark passes depends on the share of out-of-range
scores over all datasets, which is unknown until it is run.

These recommendations rest on two queries from one tissue section with 128 genes and four simple
methods. See [07_LIMITATIONS.md](07_LIMITATIONS.md) before generalising.
