# WP1 calibration — progress log

Branch: `feat/negative-control-calibration`. **Nothing was committed, pushed, reset or deleted by
this work.** All paths are relative to the repository root. Last update: 2026-12-09.

## Status by task

| task | status | where |
|---|---|---|
| A. QC calibration discrepancy | **done, root cause reproduced** | [02](02_CALIBRATION_INVESTIGATION.md), `experiments/wp1_calibration/repro_qc/` |
| B. Raw scores and violations analysis | **done** (two CI queries, four CPU methods) | [06](06_RESULTS_AND_FINDINGS.md) Findings 2–3, figures 1–5 |
| C. Literature review | **done**, with verification level per source | [03](03_LITERATURE_REVIEW.md) |
| D. Candidate control designs | **done** (4 designs + 1 solution-dependent reference) | [04](04_CANDIDATE_CONTROLS.md) |
| E. Prototype and evaluation | **done** for 3 candidates + reference, 10 seeds, 2 queries; 500-permutation null. `wrong_context_shift` **not executable** on CI data | [06](06_RESULTS_AND_FINDINGS.md) Findings 4–6 |
| F. Viash component | **deliberately not built**: no candidate is supported by the results | [06](06_RESULTS_AND_FINDINGS.md), recommendation 6 |
| G. Spatial specificity pilot | **done as a pilot** | [06](06_RESULTS_AND_FINDINGS.md) Finding 7 |
| Remote H100 plan | **prepared, not executed**; remote machine not accessed | [08](08_REPRODUCIBILITY.md) section 5, `experiments/wp1_calibration/remote/` |
| Documentation set 00–10 | **done** | this folder |
| Notebook | **extended** (original 14 cells unchanged, 22 cells appended, runs top to bottom) | `notebooks/02_negative_control_calibration.ipynb` |
| Manifest | **done** | `experiments/wp1_calibration/MANIFEST.md` |

## Milestones

### 1 — Repository inspection
- Read the task specification, `_viash.yaml`, `src/api/`, all control, method and metric scripts,
  `src/shared/spatial_context_utils.py`, the benchmark workflow and the existing notebook.
- No `CLAUDE.md` exists in the repository.
- The CI common dataset has two annotated contexts, one section and 128 genes.

### 2 — Calibration discrepancy (Task A)
- Root cause: `ifelse(maximize, scaled_value, 1 - scaled_value)` with a length-1 condition in
  `check_metric_scaling()` of the pinned OpenProblems `reporting/generate_qc`
  (`build/main`, commit `15d4854a`). Every row receives the first row's scaled value.
- Reproduced in the pinned container; one-line fix restores the hand-calculated values; the result
  of the unfixed code depends on row order.
- The HTML report is correct. The line is still on upstream `main` (read online 2026-12-09).
  No upstream issue found; none filed.

### 3 — Both CI queries built and scored
- Native execution reproduces the Nextflow scores exactly (18 values, max abs diff 0).
- Second query (glutamatergic neuron) built with the repository's `process_dataset`.

### 4 — Candidate controls
- `permuted_shift`, `permuted_shift_binned`, `wrong_cell_type`, `oracle_permuted_true_shift`
  (solution-dependent reference) run with 10 seeds on both queries. 794 checks, 0 failed.
- `wrong_context_shift` raises `CandidateUnavailable` (no third context).

### 5 — Permutation null and analysis
- 500 permutations per query and variant; seeds 0–9 match the scripted runs (1.8 × 10⁻¹⁵).
- 14 result tables; closed-form check of the null with and without clipping.

### 6 — Figures
- Nine figures; each opened and corrected for overlapping labels.

### 7 — Spatial pilot
- First version used a row-level null (pseudo-replication). Replaced by a null over unique anchors
  and re-run.

### 8 — Generalisation and remote plan
- Scripts 00, 02, 03, 04, 06 discover datasets and accept `WP1_OUT` / `WP1_METHODS`.
- `00_import_nextflow_run.py` imports a finished Nextflow run.
- Step 02 re-run into an empty directory after the refactor: 246 rows, max abs diff 1.0 × 10⁻¹².
- Remote run script and Nextflow config written; `bash -n` only.
- Local check of the part that can be checked without a GPU: a CI-sized Nextflow run with
  `store_steps: "method"` (scratch directory outside the repository) and the import of its output;
  6 predictions linked, 18 scores identical to the native ones.

### 9 — Documentation, notebook, manifest
- Documents 00–10 written; notebook extended and executed.

## Problems met and how they were handled

| problem | handling |
|---|---|
| Local R has no `dplyr` | Ran the reproduction inside the pinned container instead of installing packages |
| Two jobs at once overloaded the 8-thread laptop | Killed, restarted with capped BLAS threads |
| Spatial pilot null treated rows as independent | Replaced by an anchor-level null, re-run |
| Simple formula for the permuted control's MSE did not match the measurement (0.110 vs 0.059; 0.067 vs 0.010) | Not hidden: traced to clipping at zero, verified numerically, reported as Finding 5 |
| CI data has no third context | `wrong_context_shift` recorded as `unavailable`; needs the full atlas |
| No GPU on the laptop | GPU methods listed as `not_run_gpu_required`; remote plan prepared |

## Blockers (need a decision or authorisation)

1. **Remote machine.** Not accessed. Needs explicit permission, and the branch must reach it
   (it is not pushed).
2. **Upstream bug report.** Draft ready; filing it is an outward-facing action left to the user.
3. **Production changes.** None made. Any change to `no_change`, the benchmark configuration, the
   DOI in `pearson_delta/config.vsh.yaml` or the tracked Zarr stores needs Philipp's agreement.

## Not done

- GPU methods; full brain atlas; ovarian and colorectal datasets.
- `wrong_context_shift` evaluation.
- Viash component and `viash ns test` (not applicable: no component added).
- Sensitivity of candidate parameters (bin size, library-size classes).
- Regenerating the OpenProblems HTML report without clipping.
