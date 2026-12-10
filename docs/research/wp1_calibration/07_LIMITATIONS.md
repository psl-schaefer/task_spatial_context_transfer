# 07 — Limitations and unverified assumptions

Read this before quoting any number from [06_RESULTS_AND_FINDINGS.md](06_RESULTS_AND_FINDINGS.md).

## 1. Data

| limitation | consequence |
|---|---|
| Only the CI subset was used: **one tissue section**, **128 genes**, two contexts. | Every result is about two queries from one mouse brain section. Nothing is known yet about the full atlas, the ovarian or the colorectal dataset. |
| **Two queries**, both Thalamus → Isocortex. | "Query-specific" means "differs between these two queries". With n = 2 there is no estimate of how often each pattern occurs. |
| 128 genes. | Correlations over genes are noisy (null SD ≈ 0.09). A method needs a Pearson delta above about 0.2 before it stands out from a random gene assignment. Datasets with thousands of genes will behave differently. |
| One section. | The per-section code paths (reliability gate, section fallbacks, averaging over sections) ran with a single section. They were not stress-tested. |
| The second query (glutamatergic neuron) was built by us with the repository's `process_dataset`. | It is not one of the pre-built CI resources. The first query was verified against them; the second could not be. |

## 2. Methods

- Only the four CPU methods ran. `cellina`, `steamboat` and `spatialprop` need a GPU and were **not
  run**. The statements "all methods beat `no_change` in the glutamatergic query" and "ranks do not
  change" refer to four simple baselines.
- No method has tuned hyper-parameters; each ran once with its default parameter set.

## 3. Statistics

- **No independent replicates.** The 10 split evaluations reuse the same cells; the 3 anchor draws
  share a source cell; the 10 seeds of a stochastic control share the dataset. They measure
  stability of a number, not uncertainty about a population. No confidence interval or p-value for a
  method-versus-`no_change` difference is claimed.
- The "9 of 10 splits" verdict rule is a heuristic that we fixed in advance. It has no stated
  error rate.
- Empirical p-values against the permutation null use 500 permutations, so the smallest possible
  value is 1/501 ≈ 0.002. They test one specific null (see next section) and were not corrected for
  the number of methods, metrics and queries.
- The spatial pilot ran 16 tests (2 methods × 2 queries × 4 neighbourhood sizes) without correction.
  Its effect sizes are tiny (correlation ≤ 0.035).

## 4. Candidate controls

- `permuted_shift` permutes the response estimated by the `ct_mean_shift` rule. A different
  estimator would give a different null. In the glutamatergic query that estimate is 2.5 times
  smaller than the true response.
- The clipping explanation (Finding 5) was verified numerically for MSE. For energy distance and
  Pearson delta it is a plausible extension, not a verified result.
- `wrong_context_shift` was **not executed** (no third context in the CI data).
- The explanation of why `wrong_cell_type` helps in one query and hurts in the other is a
  hypothesis.
- Parameters (16 genes per bin, 5 library-size bins) were chosen once and not varied. We do not
  know how sensitive the results are to them.
- `oracle_permuted_true_shift` reads the held-out solution. It appears in the tables for
  interpretation only.

## 5. Calibration and the OpenProblems reporting code

- The QC bug was reproduced in the pinned container (`generate_qc:build_main`,
  digest `sha256:67b2825b…`). That the same line exists on upstream `main` was checked by reading
  the file online on 2026-12-09; the upstream version was not executed.
- We searched the upstream issue tracker and found no report of this bug. A search can miss things.
  Nothing has been filed.
- "The report clips before averaging" was read from the pinned `report.qmd` / `functions.R`. We did
  not regenerate the HTML report with a modified aggregation.
- The clipped ranks in Finding 3 were computed by our re-implementation of that aggregation
  (`calibration.openproblems_aggregate`), not by the OpenProblems code itself.

## 6. Mechanistic explanations that are hypotheses

- Why `mean_shift` fails for astrocytes (cell-type composition of the regions).
- Why the Pearson-delta null is centred slightly above zero.
- Why `wrong_cell_type` is better than `no_change` for glutamatergic neurons.

Each is marked "Hypothesis" where it appears.

## 7. Literature

See [03_LITERATURE_REVIEW.md](03_LITERATURE_REVIEW.md), sections 5 and 6. In short: several papers
were read only as abstracts or summaries; Murphy (1988) on skill scores is cited from secondary
knowledge and was not opened; "we did not find X" statements describe our search, not the field.

## 8. Software and reproducibility

- All new experiments ran natively in the project's virtual environment, not in containers.
  Equivalence was shown for the astrocyte query (18 scores identical). Container and native
  environments could still differ in library versions on other data.
- The remote run script and its Nextflow configuration were **never executed**. They are assembled
  from commands used elsewhere in the repository. Only the `run_benchmark` call with stored
  predictions and the import of its output were tested locally (CPU methods, CI data). Assumptions that could not be checked: Docker with
  the NVIDIA container toolkit is installed; the user is in the `docker` group; `uv`, `viash`,
  `nextflow` and Java are installed; the machine has read access to the LaminDB instance
  `openproblems-bio/openproblems-staging`.
- `05_figures.py` is laid out for the two CI queries and the four CPU methods. It needs adapting
  for other studies. Steps 00 and 02–04 and 06 discover datasets automatically; they were tested
  only on the CI data.
- The analysis assumes one parameter set per method (`default`). `00_import_nextflow_run.py` stops
  with an error if it meets another one.

## 9. Things noticed but deliberately not changed

- `src/metrics/pearson_delta/config.vsh.yaml` (line 18) cites DOI `10.1101/2025.04.06.647437`, which
  belongs to the Steamboat preprint, for the shared-reference argument of Nicol et al.
  (`10.64898/2026.05.07.723486`). Left as is; see [02](02_CALIBRATION_INVESTIGATION.md), section 9.
- Commit `4a38ebb` already tracks 113 files of Zarr prediction stores under
  `experiments/{mean_shift,no_change,technical_duplicate}`. The task brief asks not to commit Zarr
  stores. We did not touch them.
- `pearson_delta` returns exactly 0 for `no_change` by a code convention (a constant prediction has
  no defined correlation). The "0" of that metric is therefore a definition, not a measurement.
