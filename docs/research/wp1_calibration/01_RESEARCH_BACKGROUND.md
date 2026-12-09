# 01 — Research background in plain language

This file explains the ideas the rest of the folder relies on. No results here; those are in
`06_RESULTS_AND_FINDINGS.md`.

## 1. The task: spatial context transfer

A tissue section contains many cell types, and each cell sits in an annotated region — a
*context* (for the brain data: Thalamus, Isocortex, …).

The question the benchmark asks:

> Take astrocytes that live in the Thalamus. If those same cells lived in the Isocortex, what would
> their gene expression look like?

A *query* is the triple (focal cell type, source context, target context), for example
`astrocyte__Thalamus__Isocortex`.

To make this a fair test, the benchmark hides the answer. All astrocytes in the Isocortex are
removed from the training data (plus a 200 µm safety buffer). A method may look at everything
else: astrocytes in the Thalamus, and every *other* cell type in both regions. It must then predict
Isocortex-like astrocyte expression for each Thalamus astrocyte.

**Important caveat — this is observational data.** Nobody moved a cell. Thalamus astrocytes and
Isocortex astrocytes are different cells, possibly different subtypes. A difference between them is
a *context-associated* difference, not a proven causal effect of the environment. The benchmark
measures how well a method predicts the observed target population, not how well it predicts an experiment.

## 2. Why there is no per-cell truth

For a given Thalamus astrocyte there is no "same cell in the Isocortex". So predictions are compared
with the real Isocortex astrocytes as a **population**: does the cloud of predicted cells look like
the cloud of observed target cells?

Everything is done in normalized expression `phi = log(1 + counts / total × median_total)`.

## 3. The three metrics

Let `S` be source cells, `T` target cells, `Ŝ` the predictions for the source cells.

| Metric | What it compares | Better is | Intuition |
|---|---|---|---|
| `mse` | the **average** predicted profile with the average target profile, squared difference averaged over genes | lower | "Is the centre of the predicted cloud in the right place?" |
| `energy_distance` | the whole **distribution** of predicted cells with the distribution of target cells, in a 50-dimensional PCA space | lower | "Do the two clouds overlap, including their spread?" |
| `pearson_delta` | the predicted **change** (prediction mean − source mean) with the observed change (target mean − source mean), correlated across genes | higher | "Did the method move the right genes in the right direction?" |

A small numeric example with three genes:

| | gene A | gene B | gene C |
|---|---:|---:|---:|
| source mean | 1.0 | 2.0 | 0.5 |
| target mean (truth) | 1.5 | 1.0 | 0.5 |
| true change | +0.5 | −1.0 | 0.0 |
| method predicts mean | 1.4 | 1.3 | 0.6 |
| predicted change | +0.4 | −0.7 | +0.1 |

- MSE = ((1.4−1.5)² + (1.3−1.0)² + (0.6−0.5)²) / 3 = 0.037.
- Pearson delta = correlation of (+0.4, −0.7, +0.1) with (+0.5, −1.0, 0.0) = 0.99.

The two can disagree. A method that predicts the right direction but ten times too large has a
high Pearson delta and a terrible MSE.

### The split-half trick

The data are split into spatial halves several times (5 repeats × 2 orientations = 10 evaluations):

- source halves `S1` and `S2`, target halves `TA` and `TB`;
- predictions for `S2` are scored against `TA`;
- the "true change" uses `S1`, the "predicted change" uses `S2`, so the two changes never share the
  same noisy source average (this avoids an artificial positive correlation);
- `TB` is kept aside for the positive control.

The final score averages those 10 evaluations (and the 3 anchor draws per source cell).
**These 10 evaluations reuse the same cells, so they are not 10 independent experiments.** They
tell us how sensitive a score is to the split, nothing more.

## 4. Prediction methods (the four that ran on CPU)

| Method | Idea in one sentence |
|---|---|
| `mean_shift` | Compare *all* cells in the target region with all cells elsewhere, and apply that one ratio to every source cell (on counts). |
| `ct_mean_shift` | For each *other* cell type, measure how it differs between target and source region; average those differences and add them to every source cell. |
| `ridge_expression` | Learn a regression from "what my neighbours express" to "what I express", then swap in the target neighbourhood. |
| `ridge_composition` | The same, but the neighbourhood is described by its cell-type proportions. |

Three more methods (`cellina`, `steamboat`, `spatialprop`) need a GPU and have not been run here.

## 5. Controls

A control is not a competitor. It is a reference point with a known meaning.

**Positive control — `technical_duplicate`.** "What score would a *perfect* method get?" Even a
perfect method cannot match the target cells exactly, because two samples of real target cells
differ from each other by chance. So the positive control scores one half of the real target cells
(`TB`) against the other half (`TA`). This is the *noise ceiling*. It deliberately uses the answer.

**Negative control — `no_change`.** "What score do you get by doing nothing?" It returns every
source cell unchanged. Scientifically it is the hypothesis *"context has no effect on expression"*.

For `no_change` the predicted change is exactly zero for every gene. A correlation with a constant
is undefined, so the metric code returns `pearson_delta = 0.0` **by convention**.

## 6. Calibration

Raw scores are hard to compare: is an MSE of 0.077 good? Calibration puts every metric on a common
scale using the two controls:

```
scaled = (score − negative_control) / (positive_control − negative_control)
```

- scaled = 0 → as good as the negative control (doing nothing);
- scaled = 1 → as good as the positive control (noise ceiling);
- scaled = 0.4 → 40% of the way from "nothing" to "perfect".

The same formula works for "lower is better" and "higher is better" metrics, because the positive
control is always the better one.

Example (astrocyte query, MSE): `no_change` = 0.113, `technical_duplicate` = 0.005,
`ct_mean_shift` = 0.077 → (0.077 − 0.113)/(0.005 − 0.113) = 0.33.

OpenProblems does this automatically. It takes the best and worst score among all components
labelled `control_method` and scales between them. On the leaderboard it then **clips** every
scaled score to the interval [0, 1] before averaging.

## 7. The problem this work package is about

`mean_shift` on the astrocyte query has MSE 0.765. Plug it in:

(0.765 − 0.113)/(0.005 − 0.113) = **−6.05**.

The method is not 0% of the way to perfect. It is six "units" in the wrong direction: it makes the
prediction far worse than not predicting at all.

That creates two difficulties:

1. **A scale meant to run from 0 to 1 does not.** OpenProblems treats scores outside the control
   range as a sign that a control is inappropriate.
2. **Clipping throws the information away.** After clipping, −6.05 and −0.003 are both 0.

Philipp's specification marks this as `TODO(lower-bound-control)` and suggests one possible fix:
make `no_change` an ordinary method and introduce a *weaker* negative control (a "permuted floor")
so that bad methods land inside [0, 1].

## 8. What "a weaker floor" would have to be

A good negative control should be:

- **meaningful** — it represents a clear "no information" hypothesis, so that 0 means something;
- **stable** — it gives nearly the same value whenever it is recomputed;
- **consistently bad** — worse than real methods and worse than `no_change`, in every query and metric;
- **not arbitrary** — it should not be chosen just because it is terrible enough.

There is a tension here. A floor weak enough to sit below `mean_shift` on the astrocyte query must
be more than six times worse than doing nothing. Using such a floor squeezes every sensible method
into a narrow band near the top of the scale, which makes them harder to tell apart.

The alternative view: `no_change` is exactly the right zero, and a negative score is a legitimate,
informative result — "this method does harm". Weather forecasters have used exactly this convention
for decades (a *skill score* below zero means "worse than the reference forecast").

Deciding between these views with evidence is the goal of this work package.

## 9. One mathematical fact worth knowing early

Changing the negative reference is a *linear rescaling* of each metric. Within one query and one
metric, the order of methods can never change — the best stays best. But:

- different metrics are rescaled by different amounts, so an **average over metrics** can change order;
- **clipping** is not linear, so it can change order too;
- if the new reference is random (a permutation), every scaled score inherits that randomness.

A toy example of the first point. Two methods, two metrics, scaled scores under floor 1:

| | metric X | metric Y | mean |
|---|---:|---:|---:|
| method A | 0.60 | 0.10 | 0.35 |
| method B | 0.20 | 0.40 | 0.30 |

A wins. Now a weaker floor for metric X only compresses it: every X score `x` becomes `0.9 + 0.1x`.

| | metric X | metric Y | mean |
|---|---:|---:|---:|
| method A | 0.96 | 0.10 | 0.53 |
| method B | 0.92 | 0.40 | 0.66 |

B wins, although nothing about either method changed. So the choice of negative control is not
cosmetic: it decides how much each metric counts in the overall ranking.
