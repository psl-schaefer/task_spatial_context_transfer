# Spatial Context Transfer — Practical Command Handbook

**Project:** `task_spatial_context_transfer`  
**Environment:** Bash / WSL, Viash 0.9.7, Docker, Nextflow, uv  
**Last updated:** 8 December 2026

A reusable reference for developing, testing and running this OpenProblems benchmark. Start with the small CI dataset, then scale up only when necessary.

**Status key:** Commands marked *observed* are based on commands or interfaces used in our tutorial and the supplied local runner. *Reusable* commands generalize those interfaces. *Check first* means the option has not been confirmed in this repository; inspect the configuration before using it. The private repository has not been independently inspected in full.

## Quick navigation

- [1. Daily setup and repository inspection](#1-daily-setup-and-repository-inspection)
- [2. Download and prepare datasets](#2-download-and-prepare-datasets)
- [3. Run selected prediction methods](#3-run-selected-prediction-methods)
- [4. Run selected metrics](#4-run-selected-metrics)
- [5. Run control methods](#5-run-control-methods)
- [6. Component tests and fixtures](#6-component-tests-and-fixtures)
- [7. Build Nextflow components](#7-build-nextflow-components)
- [8. Run selected benchmarks](#8-run-selected-benchmarks)
- [9. Inspect results and verify success](#9-inspect-results-and-verify-success)
- [10. Troubleshooting](#10-troubleshooting)
- [11. Development and PR workflow](#11-development-and-pr-workflow)
- [12. Which command should I use?](#12-which-command-should-i-use)

## 1. Daily setup and repository inspection

Run commands from the repository root. Set these variables again in each new terminal, or save this block in a personal shell script and source it.

```bash
cd ~/projects/bioinformatics/Hackathons/task_spatial_context_transfer

STUDY=whole_brain_atlas_test
QUERY=astrocyte__Thalamus__Isocortex
ID="${STUDY}__${QUERY}"
INPUT="resources_test/common/$STUDY/dataset.anndata.zarr"
DATA="resources_test/task_spatial_context_transfer/$ID"
EXP="experiments/$ID"

export NXF_SYNTAX_PARSER=v1
```

`EXP` is a recommended query-specific experiment directory, preventing accidental overwrites when switching datasets. Earlier tutorial predictions are in `experiments/mean_shift/`, `experiments/no_change/` and `experiments/technical_duplicate/` and remain usable.

Check tools if the environment changes:

```bash
java -version
viash --version
nextflow -version
docker info
uv --version
```

Useful repository inspection commands:

```bash
pwd
git status --short
find src -name config.vsh.yaml
ls scripts/run_benchmark/
ls scripts/create_resources/ scripts/create_test_resources/
cat scripts/run_benchmark/run_test_local.sh
cat src/workflows/run_benchmark/config.vsh.yaml
cat src/workflows/run_benchmark/main.nf
```

Component CLI arguments are documented by Viash; use `-- --help` before running an unfamiliar component:

```bash
viash run src/methods/mean_shift/config.vsh.yaml -- --help
```

For workflow parameters, read the workflow YAML and Nextflow source instead. A workflow with a Nextflow-only runner may not support `viash run`.

## 2. Download and prepare datasets

### 2.1 Fetch the small test dataset — observed

```bash
uv run scripts/fetch_test_dataset.py
```

This retrieved the LaminDB staging test dataset during the tutorial. Avoid downloading large studies when testing infrastructure or a new component.

```bash
ls -ld "$INPUT"
```

### 2.2 Prepare one selected query — observed

```bash
mkdir -p "$DATA"
viash run src/data_processors/process_dataset/config.vsh.yaml -- \
    --input "$INPUT" \
    --query_id "$QUERY" \
    --output_train "$DATA/train.anndata.zarr" \
    --output_test "$DATA/test.anndata.zarr" \
    --output_solution "$DATA/solution.anndata.zarr" \
    --buffer_um 200
```

The tutorial produced 3,254 training cells, 654 prediction rows and 364 solution cells for this query. The test data has three anchor draws per source cell. `solution` contains observed source and target populations, not paired per-cell ground truth. Keep the 200 µm holdout buffer for comparisons using the specification; changes define a different experimental setup.

### 2.3 Select a different query or study — reusable

First identify valid query IDs and available dataset paths. In a notebook using the repository environment:

```python
from pathlib import Path
import anndata as ad

ROOT = Path.cwd()
if ROOT.name == "notebooks":
    ROOT = ROOT.parent
adata = ad.read_zarr(ROOT / "resources_test/common/whole_brain_atlas_test/dataset.anndata.zarr")
print(adata.uns.get("queries_json"))
```

For another query, set `QUERY` to an actual supported query ID, then recompute `ID`, `DATA`, and `EXP` using the setup block. Run section 2.2 for that query only. For another study, update `STUDY` and `INPUT` to the actual local dataset path as well.

For full studies, inspect `scripts/create_resources/` and the fetch scripts before downloading. The exact full-study retrieval interface was not verified. Do not assume the CI fetch script downloads all studies.

To discover already prepared queries:

```bash
find resources_test resources -type d -name train.anndata.zarr 2>/dev/null
```

The benchmark runner consumes **one processed query** per invocation. You do not need to preprocess or run every dataset just to evaluate a new method.

## 3. Run selected prediction methods

| Method ID | Initial development mode |
|---|---|
| `mean_shift` | CPU; fastest starting baseline |
| `ct_mean_shift` | CPU |
| `ridge_expression` | CPU |
| `ridge_composition` | CPU |
| `cellina` | GPU-oriented; exclude from initial CPU run |
| `steamboat` | GPU-oriented; exclude from initial CPU run |
| `spatialprop` | GPU-oriented; exclude from initial CPU run |

### 3.1 Run one method — observed interface

```bash
METHOD=mean_shift
mkdir -p "$EXP/$METHOD"
viash run "src/methods/$METHOD/config.vsh.yaml" -- \
    --input_train "$DATA/train.anndata.zarr" \
    --input_test "$DATA/test.anndata.zarr" \
    --output "$EXP/$METHOD/prediction.anndata.zarr"
```

Ordinary prediction methods must not receive the solution. For another method, change `METHOD` and inspect its `--help` first; the other methods may expose additional options.

### 3.2 Run only selected CPU methods — reusable

After checking their interfaces, edit the list in the loop. Unlisted methods are not run. The loop stops if a component fails.

```bash
for METHOD in mean_shift ct_mean_shift ridge_expression ridge_composition; do
    mkdir -p "$EXP/$METHOD"
    viash run "src/methods/$METHOD/config.vsh.yaml" -- \
        --input_train "$DATA/train.anndata.zarr" \
        --input_test "$DATA/test.anndata.zarr" \
        --output "$EXP/$METHOD/prediction.anndata.zarr" || break
done
```

### 3.3 Inspect a prediction in a notebook

```python
from pathlib import Path
import anndata as ad

ROOT = Path.cwd()
if ROOT.name == "notebooks":
    ROOT = ROOT.parent
ID = "whole_brain_atlas_test__astrocyte__Thalamus__Isocortex"
data = ROOT / "resources_test/task_spatial_context_transfer" / ID
test = ad.read_zarr(data / "test.anndata.zarr")
pred = ad.read_zarr(ROOT / "experiments" / ID / "mean_shift/prediction.anndata.zarr")
print(pred)
assert pred.shape == test.shape
assert pred.var_names.equals(test.var_names)
assert pred.obs["source_cell_id"].tolist() == test.obs["source_cell_id"].tolist()
assert pred.obs["draw"].tolist() == test.obs["draw"].tolist()
```

Use the earlier `experiments/mean_shift/prediction.anndata.zarr` path instead if inspecting the original tutorial output.

## 4. Run selected metrics

| Metric ID | Direction | Measures |
|---|---|---|
| `mse` | Lower | Difference between population mean expression profiles |
| `pearson_delta` | Higher | Correlation of predicted and observed expression changes |
| `energy_distance` | Lower | Difference between expression distributions in evaluation PCA space |

### 4.1 Run one metric on one existing prediction — observed

No retraining is needed.

```bash
METHOD=mean_shift
METRIC=mse
PRED="$EXP/$METHOD/prediction.anndata.zarr"
mkdir -p "$EXP/$METHOD/metrics"
viash run "src/metrics/$METRIC/config.vsh.yaml" -- \
    --input_solution "$DATA/solution.anndata.zarr" \
    --input_prediction "$PRED" \
    --output "$EXP/$METHOD/metrics/$METRIC.json"
cat "$EXP/$METHOD/metrics/$METRIC.json"
```

For the original tutorial output, set `PRED=experiments/mean_shift/prediction.anndata.zarr`.

### 4.2 Run all metrics (or a chosen subset) — observed interface

```bash
METHOD=mean_shift
PRED="$EXP/$METHOD/prediction.anndata.zarr"
mkdir -p "$EXP/$METHOD/metrics"
for METRIC in mse pearson_delta energy_distance; do
    viash run "src/metrics/$METRIC/config.vsh.yaml" -- \
        --input_solution "$DATA/solution.anndata.zarr" \
        --input_prediction "$PRED" \
        --output "$EXP/$METHOD/metrics/$METRIC.json" || break
done
```

For a subset, change the list, e.g. `for METRIC in mse pearson_delta; do`. This is the reliable way to skip metrics without depending on optional Nextflow workflow parameters.

### 4.3 Evaluate multiple existing methods

```bash
for METHOD in mean_shift ct_mean_shift; do
    PRED="$EXP/$METHOD/prediction.anndata.zarr"
    if [ ! -d "$PRED" ]; then
        echo "Skipping $METHOD: no prediction found"
        continue
    fi
    mkdir -p "$EXP/$METHOD/metrics"
    for METRIC in mse pearson_delta energy_distance; do
        viash run "src/metrics/$METRIC/config.vsh.yaml" -- \
            --input_solution "$DATA/solution.anndata.zarr" \
            --input_prediction "$PRED" \
            --output "$EXP/$METHOD/metrics/$METRIC.json" || break
    done
done
```

Only list methods whose predictions you want to evaluate. Inspect errors rather than treating a partially completed loop as a successful benchmark.

## 5. Run control methods

- `no_change`: copies observed source expression, providing a no-change baseline.
- `technical_duplicate`: uses the observed target population to evaluate disjoint target samples, providing an empirical positive reference. Its special `control_mode` is used by metrics.

Check interfaces:

```bash
viash run src/control_methods/no_change/config.vsh.yaml -- --help
viash run src/control_methods/technical_duplicate/config.vsh.yaml -- --help
```

Run the positive control (observed interface):

```bash
CONTROL=technical_duplicate
mkdir -p "$EXP/$CONTROL"
viash run "src/control_methods/$CONTROL/config.vsh.yaml" -- \
    --input_train "$DATA/train.anndata.zarr" \
    --input_test "$DATA/test.anndata.zarr" \
    --input_solution "$DATA/solution.anndata.zarr" \
    --output "$EXP/$CONTROL/prediction.anndata.zarr"
```

Run the negative control by changing `CONTROL=no_change` and using the same invocation if its help confirms those three inputs. If it does not accept `--input_solution`, omit that argument. `no_change` scientifically needs only the source expression; providing a solution to a control is an interface detail, not permission for ordinary methods to access it.

Evaluate controls using section 4 with `METHOD=technical_duplicate` or `METHOD=no_change`.

### Reference results from the first manual tutorial query

| Method | MSE ↓ | Pearson delta ↑ | Energy distance ↓ |
|---|---:|---:|---:|
| `mean_shift` | 0.765489593 | 0.279040391 | 10.517761906 |
| `no_change` | 0.112958207 | 0.000000000 | 2.208775435 |
| `technical_duplicate` | 0.005118451 | 0.956248197 | 0.025327998 |

These are observed raw scores, not normalized leaderboard scores. Mean Shift was worse than no-change for MSE and energy distance. Pearson delta returns zero for no-change by design. This reproduces the ordering issue described in the benchmark specification; it does not establish how the report scales or clips those scores.

## 6. Component tests and fixtures

### 6.1 Test only the component you changed — observed

```bash
viash test src/methods/mean_shift/config.vsh.yaml
viash test src/metrics/mse/config.vsh.yaml
viash test src/control_methods/technical_duplicate/config.vsh.yaml
```

The standardized tests observed in the tutorial check execution, expected files and data contracts, and component metadata/runner configuration. A passing test does not prove scientific accuracy.

### 6.2 Test a namespace or a selected group — reusable

```bash
viash ns test --help
viash ns test -s src/metrics
viash ns test -s src/control_methods
```

Filter by namespace (`-n`) or namespace/component (`-q`), using regular expressions. Confirm names in your resolved configs before using filters:

```bash
viash ns list -q '^methods/(mean_shift|ct_mean_shift|ridge_expression|ridge_composition)$'
viash ns test -q '^methods/(mean_shift|ct_mean_shift|ridge_expression|ridge_composition)$'
```

For a full test sweep, the supplied `scripts/project/test_all_components.sh` invokes `viash ns test --parallel`. Use it only when the machine can handle the full set of components; sequential targeted tests are preferred on a laptop. Not every method has been individually tested in our tutorial.

### 6.3 Fix a missing metric test prediction — observed local workaround

**Error:** `AssertionError: Input file .../prediction.anndata.zarr does not exist`.

The shared prediction API example points to a specific CI query directory. Automated metric tests expect one schema-valid prediction fixture there, not a separate fixture for every method.

```bash
FIXTURE_DIR=resources_test/task_spatial_context_transfer/whole_brain_atlas_test__astrocyte__Thalamus__Isocortex
FIXTURE_SOURCE=experiments/mean_shift/prediction.anndata.zarr
# If using the new experiment layout, point FIXTURE_SOURCE to the matching CI prediction.
if [ -d "$FIXTURE_SOURCE" ] && [ ! -e "$FIXTURE_DIR/prediction.anndata.zarr" ]; then
    cp -a "$FIXTURE_SOURCE" "$FIXTURE_DIR/prediction.anndata.zarr"
fi
ls -ld "$FIXTURE_DIR/prediction.anndata.zarr"
viash test src/metrics/mse/config.vsh.yaml
```

Use a prediction from the **same CI query**, with matching rows, genes and metadata. Do not change the shared `file_prediction.yaml` contract just to fix a missing file. Do not overwrite an existing fixture without checking it. Inspect the intended fixture-generation scripts before committing a permanent repository fix.

### 6.4 Locate tests and inherited configuration

```bash
git grep -n -E 'test_run_and_check_output|test_check_config|test_resources|__merge__'
cat src/methods/mean_shift/config.vsh.yaml
```

The observed execution test comes from `openproblems.project.component_tests.run_and_check_output` in the Docker environment. Viash creates temporary test directories under `/tmp`; successful test runs clean them up. The repository's test-all shell script is a runner, not the underlying test implementation.

## 7. Build Nextflow components

`viash run` runs one component; `viash test` runs its configured tests; `viash ns build` generates component runners and can build Docker images; `nextflow run` orchestrates a workflow.

### 7.1 Build the project — observed runner instruction

```bash
viash ns build --parallel --setup cachedbuild
```

This is the repository's recommended full build. It may download large GPU dependencies and use significant disk/RAM. Cached layers can be reused. On a constrained machine, omit `--parallel` to reduce concurrent builds.

### 7.2 CPU-oriented build — reusable; inspect selection first

Generate the runner files for all components without requesting image setup:

```bash
viash ns build
```

Then select components to build images for, excluding the three GPU-oriented methods:

```bash
FILTER='^(?!methods/(cellina|steamboat|spatialprop)$).*'
viash ns list -q "$FILTER"
viash ns build -q "$FILTER" --setup cachedbuild
```

Check the list before building. This approach assumes the repository uses the `methods` namespace; workflow runners can still reference excluded components, which is why the first command generates all runners. Check `viash ns build --help` if the installed CLI behaves differently. Do not delete the build cache just to rerun a benchmark.

Verify the required workflow runner exists:

```bash
ls -l target/nextflow/workflows/run_benchmark/main.nf
```

Rebuild after editing components or their configuration; Nextflow runs the generated runners, not necessarily your current source files. A selective component rebuild is useful for targeted changes, but rebuild dependent workflow runners if their imports or selection logic changed.

## 8. Run selected benchmarks

### 8.1 Run the default CI benchmark — supplied runner

```bash
bash scripts/run_benchmark/run_test_local.sh
```

The script uses the prepared astrocyte Thalamus → Isocortex query, Docker, `-resume`, the CI resource labels, a timestamped publish directory, and `NXF_SYNTAX_PARSER=v1`. It excludes GPU-oriented methods automatically if `nvidia-smi` is not found. The presence of `nvidia-smi` alone does not establish Docker GPU access.

### 8.2 Run CPU methods only — supplied runner's exclusion option

```bash
bash scripts/run_benchmark/run_test_local.sh \
    --methods_exclude 'cellina;steamboat;spatialprop'
```

Always quote semicolon-separated lists. This explicitly excludes the GPU-oriented methods even when NVIDIA tools are present. The tutorial end-to-end run reported 36 successful process executions; the trace must be inspected to establish exactly which methods ran.

### 8.3 Run only Mean Shift using the known exclusion option

```bash
bash scripts/run_benchmark/run_test_local.sh \
    --methods_exclude 'ct_mean_shift;ridge_expression;ridge_composition;cellina;steamboat;spatialprop'
```

This excludes the other six ordinary methods known at the time of writing. If new methods are added, update the exclusion list. Controls may still run according to workflow logic; do not assume that excluding ordinary methods excludes controls. On systems without `nvidia-smi`, the runner may supply a default exclusion list before your override; inspect the trace to confirm the effective selection.

### 8.4 Include/exclude specific metrics or methods in Nextflow — check first

The supplied local runner confirms `--methods_exclude`. Other filter names are **not verified in this private task**. Inspect the actual declarations and implementation:

```bash
grep -nE 'methods_include|methods_exclude|metrics_include|metrics_exclude|control_methods' \
    src/workflows/run_benchmark/config.vsh.yaml \
    src/workflows/run_benchmark/main.nf
```

Only if the workflow actually declares and uses these parameters with semicolon-separated IDs, examples would be:

```bash
# Conditional examples — not confirmed for this task
bash scripts/run_benchmark/run_test_local.sh --methods_include 'mean_shift;ridge_expression'
bash scripts/run_benchmark/run_test_local.sh --metrics_include 'mse;pearson_delta'
bash scripts/run_benchmark/run_test_local.sh --metrics_exclude 'energy_distance'
```

Do not assume an unknown Nextflow parameter will fail loudly: it may simply be ignored. Verify selection in the trace and results. If the workflow lacks metric filtering, use section 4 to run only the desired metrics on existing predictions. For a small method+metric experiment, manual Viash execution is often faster and simpler than rebuilding or rerunning the full reporting pipeline.

### 8.5 Run a different prepared dataset/query — reusable

The local runner hardcodes the CI query. To avoid editing it, reuse its underlying Nextflow command with your selected `ID` and `DATA` (section 1, updated as needed):

```bash
export NXF_SYNTAX_PARSER=v1
PUBLISH_DIR="temp/results/testrun_$(date +%Y-%m-%d_%H-%M-%S)_$ID"
mkdir -p "$PUBLISH_DIR"
nextflow run . \
    -main-script target/nextflow/workflows/run_benchmark/main.nf \
    -profile docker \
    -resume \
    -with-trace "$PUBLISH_DIR/trace.txt" \
    -c common/nextflow_helpers/labels_ci.config \
    --id "$ID" \
    --input_train "$DATA/train.anndata.zarr" \
    --input_test "$DATA/test.anndata.zarr" \
    --input_solution "$DATA/solution.anndata.zarr" \
    --output_state state.yaml \
    --publish_dir "$PUBLISH_DIR" \
    --methods_exclude 'cellina;steamboat;spatialprop'
```

This is derived from the supplied local runner. The CI resource profile is appropriate for small test data, not necessarily full studies. For large datasets, inspect the project's resource profiles before execution. Repeat only for the prepared query IDs you actually want; there is no need to run unselected datasets. Each run gets its own publish directory.

### 8.6 Resume an interrupted or failed run

Rerun the same command after fixing the problem. The local runner already includes `-resume`. Nextflow can reuse successful cached tasks if the inputs, task definition, cache metadata and work directories remain available. A new timestamped results directory does not itself guarantee a fresh computation. Inspect `trace.txt` to see which tasks were cached versus newly executed.

For a deliberately fresh experiment, use the direct command in section 8.5 without `-resume`. Do not delete `work/` or `.nextflow/` just to force a new run.

## 9. Inspect results and verify success

### 9.1 Locate the most recent local run — observed

```bash
ls -lt temp/results/
RESULT=$(ls -td temp/results/testrun_* | head -n 1)
echo "$RESULT"
find "$RESULT" -maxdepth 3 -type f
```

A newer directory might contain a failed or incomplete run. Set `RESULT` explicitly when comparing completed runs.

### 9.2 Open the HTML report (WSL)

```bash
explorer.exe "$(wslpath -w "$RESULT/report/")"
```

Open `report.html` in the browser. Inspect scores and quality control, especially when comparing methods with controls.

```bash
python -m json.tool "$RESULT/report/quality_control.json"
python -m json.tool "$RESULT/report/results.json"
less "$RESULT/results/score_uns.yaml"
```

Use `uv run python` instead if `python` is unavailable in your shell. `score_uns.yaml` is useful for checking the collected raw metric information before interpreting normalized report scores. Inspect actual contents; do not assume a particular JSON schema or calibration rule.

### 9.3 Verify which components ran

```bash
head -n 1 "$RESULT/trace.txt"
cat "$RESULT/trace.txt"
```

If the trace uses the standard `name` and `status` headers, this prints a compact process/status view:

```bash
awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++){if($i=="name") n=i;if($i=="status") s=i} if(!n||!s) exit 1; next} {print $s "\t" $n}' "$RESULT/trace.txt"
```

Check the selected method IDs, metric IDs, controls, status and expected score records. A successful Nextflow summary does not prove every intended method ran or that every QC check passed.

## 10. Troubleshooting

| Symptom | What to check/do |
|---|---|
| Docker image cannot be pulled | Viash may build it locally automatically. Read the final output; the initial pull warning is not necessarily a failure. |
| Build seems stuck at `Exporting ...` | These lines describe runner generation, not model training. Open another terminal and check Docker/build processes. |
| Metric test fails before execution | Check the CI prediction fixture (section 6.3), not the metric formula. |
| Wrong query or prediction path | Print `ID`, `DATA`, `PRED` and verify dataset/method metadata. |
| Nextflow syntax mismatch | Set `NXF_SYNTAX_PARSER=v1` as the supplied runner does. |
| GPU-related failure or slow run | Use explicit CPU-only exclusions; inspect the trace. |
| Changes in source not reflected | Rebuild relevant generated components and inspect cached task status. |
| Metric missing from report | Check the trace, score records, quality-control JSON and actual filter settings. |

Useful diagnostic commands:

```bash
printf 'ID=%s\nDATA=%s\nPRED=%s\n' "$ID" "$DATA" "${PRED:-unset}"
docker ps
ps aux | grep -E 'docker|buildkit|viash|nextflow'
docker system df
df -h .
free -h
tail -n 100 .nextflow.log
```

Docker builds do not necessarily appear in `docker ps`. If a Nextflow failure reports a work directory, inspect it without changing generated files:

```bash
# Replace with the exact path reported by Nextflow.
WORK_DIR='work/REPLACE_WITH_REPORTED_HASH_PATH'
ls -la "$WORK_DIR"
cat "$WORK_DIR/.command.err"
cat "$WORK_DIR/.command.log"
cat "$WORK_DIR/.command.sh"
```

Avoid destructive Docker pruning or removing `work/` during active development; this can discard useful images and resume data.

## 11. Development and PR workflow

Before implementing a research task, confirm ownership with the task lead and create a feature branch according to the project's contribution conventions.

```bash
git status --short
git switch -c feature/your-task-name
```

Recommended iteration: inspect the component → implement in source/notebook → run a small query → run relevant metrics → run targeted tests → rebuild → run selected Nextflow benchmark → inspect results → review diff.

```bash
git diff
git diff --check
git status --short
```

Stage only intended files; do not blindly stage datasets, Zarr outputs, local fixtures, `work/`, Docker artifacts or secrets. Add algorithm-specific tests for scientific behavior when the shared tests only validate interfaces.

```bash
# Replace the placeholder with actual edited source/test/doc paths.
git add path/to/changed_file
git diff --cached --stat
git commit -m "Describe the scientific or technical change"
git push -u origin HEAD
```

Push only when you are ready and have the appropriate repository permissions. Open a PR with a concise motivation, changes, test results, benchmark comparisons and limitations. Keep the report or scores as evidence, without committing large data files unless explicitly agreed.

## 12. Which command should I use?

| Situation | Recommended route |
|---|---|
| Test a new method quickly | One CI query → `viash run` method → selected metrics |
| Compare two methods only | Edit method list in section 3.2; evaluate with section 4.3 |
| Skip an expensive metric | Run the chosen metrics manually; use Nextflow metric filters only if confirmed |
| Test a new metric | Reuse an existing prediction and matching solution; `viash test` that metric |
| Test a new control | Generate control prediction → evaluate → targeted component test |
| Run only one dataset/query | Prepare only that query; use section 8.5 |
| Run a full local CPU benchmark | Section 8.2 |
| Run only one ordinary method in Nextflow | Section 8.3; verify controls and trace |
| Resume after a failure | Fix cause and rerun with `-resume` |
| Validate a change before a PR | Targeted tests + selective benchmark + QC and trace review |

### References and verification scope

- Repository evidence: supplied component help output, test logs, prediction API YAML, `scripts/run_benchmark/run_test_local.sh`, manual scores and completed Nextflow run (8 December 2026).
- Benchmark specification: Spatial Context Transfer, OpenProblems v2; task-specific design and controls discussed during the tutorial.
- Viash [batch processing](https://viash.io/guide/project/batch-processing.html), [namespace testing](https://viash.io/reference/cli/ns_test.html), [quickstart](https://viash.io/quickstart/).
- OpenProblems [task structure](https://www.openproblems.bio/documentation/reference/task-structure/) and [dataset processor](https://openproblems.bio/documentation/create_task/dataset-processor/).

The actual private workflow configuration and full-study scripts were not supplied in full. Additional Nextflow include/exclude options, GPU execution, full-study retrieval and the permanent test-fixture generation procedure remain to be verified locally. This handbook deliberately avoids speculative cloud execution, deployment, registry publishing and unrelated maintenance commands.
