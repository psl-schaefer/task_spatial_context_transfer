# 00 — Executive summary

Work package 1: negative controls and calibration for the Spatial Context Transfer benchmark.
Date: 9 December 2026. Branch `feat/negative-control-calibration`. Nothing committed or pushed.

## Question

Some methods scored below the `no_change` control, yet the OpenProblems quality-control (QC) report
said that no scaled score was outside the control range. Is the QC report right? And does the
benchmark need a different negative control?

## Answers

1. **The QC report is wrong; the scores are right.** A bug in the pinned OpenProblems
   `generate_qc` component gives every row the scaled score of the first row. It was reproduced in
   the pinned container. With the bug fixed, 5 of 18 scaled scores of the astrocyte run are outside
   [0, 1], the worst at −6.05. The HTML report already shows the correct values.
2. **Scores below `no_change` are real, large, and specific.** `mean_shift` is 4.8–6.8 times worse
   than `no_change` for astrocytes, and among the best methods for glutamatergic neurons. Of 24
   method × metric × query cells, 5 are below `no_change`; all are in the astrocyte query.
3. **No tested alternative control is a floor.** Three training-only candidates (permuted response,
   expression-matched permuted response, wrong cell type) were each better than `no_change` in at
   least one query × metric cell. None would bring `mean_shift` back above zero. A fourth candidate
   (wrong-context response) cannot be built on the CI data.
4. **Clipping hides the failure.** With the OpenProblems rule "clip to [0, 1], then average",
   `mean_shift` ranks 2nd of 4. Without clipping it ranks last.

## Recommendation

Keep `no_change` as the zero point and `technical_duplicate` as the one point. Report **signed,
unclipped** scores. Treat a negative score as a finding ("worse than predicting no change"), not as
a calibration error. Use a permutation null only as an additional diagnostic. Report the QC bug
upstream. Do not add a new control component now.

One cost to discuss: OpenProblems treats scaled scores outside [0, 1] as a QC failure. That check
is silent today only because of the bug. After an upstream fix, a run like the CI run fails it on
the astrocyte query, with `no_change` alone and also with any tested candidate added to the control
pool. Whether the full benchmark fails is unknown until it is run.

## How strong is the evidence

| claim | strength |
|---|---|
| Root cause of the QC discrepancy | strong: reproduced with the executed code in the pinned container; one-line change removes it; order dependence shown |
| Below-`no_change` scores exist and are stable across splits | strong for these two queries |
| No candidate is a floor | strong as a negative result (one counter-example suffices); limited to two queries |
| Clipping changes the ranking | exact arithmetic on four methods and two queries; size of the effect in the full benchmark unknown |
| Why `mean_shift` fails; why `wrong_cell_type` helps in one query | hypotheses, not tested |
| Spatial pilot | exploratory |

Main limits: one tissue section, 128 genes, two queries, four CPU methods, no GPU methods, no full
dataset. See [07_LIMITATIONS.md](07_LIMITATIONS.md).

## What exists

| item | location |
|---|---|
| Documentation (this folder) | `docs/research/wp1_calibration/` |
| Meeting brief | [09_MEETING_BRIEF.md](09_MEETING_BRIEF.md) |
| Step-by-step teaching document | [10_TEACH_ME.md](10_TEACH_ME.md) |
| Code, tables, figures | `experiments/wp1_calibration/` (`scripts/`, `results/`, `figures/`) |
| Claim → table → figure → code | `experiments/wp1_calibration/MANIFEST.md` |
| QC bug reproduction | `experiments/wp1_calibration/repro_qc/` |
| Remote run plan (prepared, not executed) | `experiments/wp1_calibration/remote/` |
| Notebook | `notebooks/02_negative_control_calibration.ipynb` |

## Reading order

1. This page.
2. [09_MEETING_BRIEF.md](09_MEETING_BRIEF.md) for the discussion.
3. [06_RESULTS_AND_FINDINGS.md](06_RESULTS_AND_FINDINGS.md) for the evidence.
4. [10_TEACH_ME.md](10_TEACH_ME.md) to understand each experiment.
5. [02](02_CALIBRATION_INVESTIGATION.md), [04](04_CANDIDATE_CONTROLS.md),
   [05](05_EXPERIMENTAL_PROTOCOL.md), [07](07_LIMITATIONS.md), [08](08_REPRODUCIBILITY.md),
   [03](03_LITERATURE_REVIEW.md), [01](01_RESEARCH_BACKGROUND.md) as needed.
