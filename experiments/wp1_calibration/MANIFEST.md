# WP1 calibration — manifest

Links every claim to the table that holds the number, the figure that shows it and the code that
produced it. Paths are relative to `experiments/wp1_calibration/`.
Documentation: `docs/research/wp1_calibration/` (start with `00_EXECUTIVE_SUMMARY.md`).

Status of all code here: **research prototype**. Nothing in this directory is part of the production
benchmark.

## Claims

| # | claim | table(s) in `results/` | figure in `figures/` | code in `scripts/` |
|---|---|---|---|---|
| 1 | The pinned `generate_qc` reports 0 % outside [0, 1]; the corrected calculation gives 2/6, 2/6, 1/6 (worst −3.81, −6.05, −0.09) | `../repro_qc/output/qc_scaling_summary.csv`, `qc_scaling_per_row.csv` | `fig5_openproblems_qc_vs_report.png` | `../repro_qc/run_repro.sh`, `repro_generate_qc_scaling.R` |
| 2 | The pinned QC result depends on row order | `../repro_qc/output/qc_scaling_order_dependence.csv` | — | same |
| 3 | The HTML report agrees with our full-precision scaling to within 0.004 | `openproblems_comparison.csv` | `fig5_…` | `04_analysis.py::openproblems_comparison` |
| 4 | Native script execution reproduces the Nextflow scores exactly (18 values) | `validation_native_vs_nextflow.csv` | — | `01_prepare_queries.py` |
| 5 | Raw scores of controls and four CPU methods on two queries | `baseline_scores.csv`, `all_scores.csv` | `fig1_raw_scores.png` | `01_prepare_queries.py` |
| 6 | 5 of 24 method × metric × query cells are below `no_change`, all in the astrocyte query, each in 10 of 10 split evaluations | `relative_to_no_change.csv`, `violations_summary.csv`, `per_evaluation.csv` | `fig3_violation_matrix.png`, `fig4_calibrated_scores_unclipped.png` | `04_analysis.py::relative_to_no_change`, `evaluation_detail.py` |
| 7 | `mean_shift`: 6.8× (MSE) and 4.8× (energy distance) the `no_change` error for astrocytes; 0.33× energy distance for glutamatergic neurons | `relative_to_no_change.csv` | `fig2_error_ratio_vs_no_change.png` | same |
| 8 | The score table has no duplicated keys, non-finite values, invalid control ordering or zero denominators; 24 runs did not succeed (18 GPU, 6 unavailable control) | `integrity_report.csv` | — | `calibration.py::integrity_report` |
| 9 | Clipping moves `mean_shift` from rank 4 to rank 2 (mean score −1.28 → 0.37) | `rankings_by_floor.csv` (rows `floor = no_change`) | `fig8_rankings_by_reference.png` | `04_analysis.py::rankings_by_floor`, `calibration.py::openproblems_aggregate` |
| 10 | Every candidate control is at least as good as `no_change` in some query × metric cell | `candidate_runs.csv`, `floor_summary.csv` | `fig6_candidate_controls_raw.png` | `candidate_controls.py`, `02_run_candidates.py` |
| 11 | 794 contract and determinism checks on candidates, 0 failed | `candidate_checks.csv` | — | `02_run_candidates.py` |
| 12 | `wrong_context_shift` is unavailable on CI data | `candidate_runs.csv` (status `unavailable`) | — | `candidate_controls.py::wrong_context_shift` |
| 13 | Permutation null (500): mean, SD and quantiles; share of permutations at least as good as `no_change` | `permutation_null.csv`, `permutation_null_summary.csv`, `permutation_null_method_positions.csv` | `fig7_permutation_null.png` | `03_permutation_null.py`, `04_analysis.py::permutation_null_tables` |
| 14 | The expression-matched permutation keeps real signal (glutamatergic: all 500 better than `no_change`) | same | `fig7_…` | same |
| 15 | Clipping at zero explains the small MSE penalty of the permuted control (predicted 0.0587 / 0.0097, measured 0.0586 / 0.0096) | `permutation_null_theory_check.csv` | — | `04_analysis.py::permutation_null_tables` |
| 16 | No candidate brings `mean_shift` (astrocyte) above zero; worst scaled score −1.1 to −3.6 | `floor_decision_matrix.csv` | `fig8_…` | `04_analysis.py::floor_decision_matrix` |
| 17 | Replacing `no_change` by `wrong_cell_type` raises the below-zero count from 5 to 13 of 24 and changes the ranking | `floor_decision_matrix.csv`, `rankings_by_floor.csv`, `scaled_by_floor.csv` | `fig8_…` | `04_analysis.py::scaled_by_floor` |
| 18 | In pool mode the zero-defining control switches with the seed in 4 of 6 cells for `permuted_shift` | `floor_decision_matrix.csv` (`n_query_metric_with_floor_identity_switch`) | — | same |
| 19 | Ranks are identical across the 10 seeds for every reference option | `rankings_by_floor.csv`, `rankings_by_floor_per_seed.csv` | — | `04_analysis.py::rankings_by_floor` |
| 20 | MSE and Pearson delta are exactly invariant to a split-preserving shuffle of predictions; energy distance changes ≤ 1.4 % | `spatial_pilot_shuffle_invariance.csv`, `…_summary.csv` | `fig9_spatial_specificity_pilot.png` (G1) | `06_spatial_pilot.py` |
| 21 | Anchor-dependent share of prediction variance: 0 % for three methods, ≤ 3.8 % for the ridge methods | `spatial_pilot_anchor_variance.csv` | `fig9_…` (G2) | same |
| 22 | Anchor-effect correlation with local truth is 0.014–0.035 at k = 10 | `spatial_pilot_anchor_effect.csv` | `fig9_…` (G3) | same |

## Files

| path | content | regenerate with |
|---|---|---|
| `results/*.csv` | all tables above | steps 01–04, 06 |
| `figures/fig1…fig9*.png` | all figures; each is drawn only from CSV files in `results/` | `05_figures.py` |
| `logs/` | stdout of each step; one log per native component run | — |
| `repro_qc/` | QC bug reproduction: script, extracted pinned functions, log, output tables | `repro_qc/run_repro.sh` |
| `remote/` | **prepared, not executed** run script and Nextflow config for the H100 machine | — |
| `data/`, `predictions/`, `scores/` | regenerated inputs and intermediate outputs (git-ignored, about 52 MB) | steps 01–02 |

## Not executed

- GPU methods (`cellina`, `steamboat`, `spatialprop`).
- Full `whole_brain_atlas`, `ovarian_cancer_xenium`, `colorectal_cancer_atlas`.
- `wrong_context_shift` (needs a third context).
- `remote/run_remote_h100.sh` (syntax check only; its `run_benchmark` call with stored predictions
  and the import step were tested locally on CI data).
- `viash ns test` (no component was added or changed).
