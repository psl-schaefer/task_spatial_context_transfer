#!/usr/bin/env bash
# WP1 calibration study on a single-GPU Docker host (H100 80 GB, 16 CPUs, 200 GiB RAM, 1.2 TB disk).
#
# STATUS: PREPARED, NOT EXECUTED. Nobody has run this script on the remote machine. It is assembled
# from commands that are in use elsewhere in this repository:
#   scripts/run_benchmark/run_overnight_workstation.sh   (Podman variant; dataset fetch, param files)
#   scripts/run_benchmark/run_full_local.sh              (Docker profile, -resume, -entry auto)
# Tested on the laptop (CPU, CI data) only: the run_benchmark call with `store_steps: "method"`,
# the import of its output (00_import_nextflow_run.py) and the WP1 analysis steps. Not tested:
# preflight, build, the LaminDB fetch, process_datasets, the GPU label, anything on the remote host.
#
# Design rules
#   * No sudo, no package installation, no credentials handled here.
#   * Every stage is resumable: Nextflow runs with -resume, finished stages leave a marker file.
#   * One GPU training job at a time (maxForks = 1 for the label `gpu`, see h100_docker_gpu.config).
#   * Predictions are published with --store_steps method and are never deleted by this script.
#   * Nothing is written inside the git checkout except the Viash build output in target/.
#
# Usage
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh preflight
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh build
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh benchmark test        # both CI queries, all 9 methods
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh wp1 test              # controls study on that run
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh benchmark brain       # full brain atlas
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh wp1 brain
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh benchmark ovarian     # first query only (profiling)
#   bash experiments/wp1_calibration/remote/run_remote_h100.sh benchmark crc         # first query only (profiling)
#
# Environment
#   WP1_REMOTE_ROOT  where everything large goes         (default: $HOME/wp1_runs)
#   OP_GPU_DEVICE    GPU index handed to the containers  (default: 0)
#   WP1_ALLOW_BUSY_GPU=1   skip the "GPU is already in use" stop (only after agreeing with the other users)
#   WP1_QUERIES      optional ';'-separated query ids to restrict a study to
#   WP1_NULL_PERMUTATIONS  size of the permutation null (default 500)

set -euo pipefail

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

export NXF_SYNTAX_PARSER=v1          # Viash 0.9.7 emits Nextflow v1 config syntax
export ANNDATA_AUTO_SHARD_ZARR_V3=1  # as in run_overnight_workstation.sh
export OP_GPU_DEVICE="${OP_GPU_DEVICE:-0}"

ROOT="${WP1_REMOTE_ROOT:-$HOME/wp1_runs}"
CONFIG="experiments/wp1_calibration/remote/h100_docker_gpu.config"
WP1_SCRIPTS="$REPO_ROOT/experiments/wp1_calibration/scripts"
mkdir -p "$ROOT"/{common,datasets,published,work,logs,markers}
export NXF_WORK="$ROOT/work"

# study key -> "<study_id> <LaminDB artifact uid> <default query filter>"   (uids from run_overnight_workstation.sh)
study_spec() {
  case "$1" in
    test)    echo "whole_brain_atlas_test JXXl6AKBD6hBfyaS0000 ALL" ;;
    brain)   echo "whole_brain_atlas wbmorNzHvsq3yUDQ0000 ALL" ;;
    ovarian) echo "ovarian_cancer_xenium KRRiK6AmEOORuJVW0000 FIRST" ;;
    crc)     echo "colorectal_cancer_atlas 4KawUGShluIXdEDl0000 FIRST" ;;
    *) echo "unknown study '$1' (use: test | brain | ovarian | crc)" >&2; exit 2 ;;
  esac
}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$ROOT/logs/wp1_remote.log"; }

preflight() {
  log "== preflight on $(hostname), commit $(git rev-parse HEAD), branch $(git rev-parse --abbrev-ref HEAD)"
  local missing=0
  for tool in docker nextflow viash java uv nvidia-smi; do
    if command -v "$tool" >/dev/null 2>&1; then log "found $tool"; else log "MISSING: $tool"; missing=1; fi
  done
  [ "$missing" = 0 ] || { log "install the missing tools first (not done by this script)"; exit 1; }
  docker info >/dev/null 2>&1 || { log "cannot talk to the Docker daemon as $(id -un) (is the user in the docker group?)"; exit 1; }
  log "disk: $(df -h --output=avail "$ROOT" | tail -1 | tr -d ' ') free under $ROOT"
  log "memory: $(free -g | awk '/^Mem:/ {print $7}') GiB available; CPUs: $(nproc)"
  nvidia-smi --query-gpu=index,name,memory.used,memory.total,utilization.gpu --format=csv | tee -a "$ROOT/logs/wp1_remote.log"
  local used
  used=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -i "$OP_GPU_DEVICE" | tr -d ' ')
  if [ "${used:-0}" -gt 2000 ] && [ "${WP1_ALLOW_BUSY_GPU:-0}" != 1 ]; then
    log "GPU $OP_GPU_DEVICE already has ${used} MiB in use. The GPU is not exclusively ours: stopping."
    log "Agree with the other users first, then re-run with WP1_ALLOW_BUSY_GPU=1."
    exit 1
  fi
  docker run --rm --gpus "device=$OP_GPU_DEVICE" ubuntu:24.04 nvidia-smi -L \
    || { log "containers cannot see the GPU (NVIDIA container toolkit not configured?)"; exit 1; }
  log "preflight passed"
}

build() {
  log "== building Viash components and container images"
  viash ns build --parallel --setup cachedbuild > "$ROOT/logs/build.log" 2>&1 \
    || { log "build FAILED - see $ROOT/logs/build.log"; exit 1; }
  uv sync --frozen > "$ROOT/logs/uv_sync.log" 2>&1
  log "build finished"
}

fetch_dataset() {  # <lamin uid> <destination>; needs read access to openproblems-bio/openproblems-staging
  local uid="$1" dest="$2"
  if [ -d "$dest" ]; then log "dataset already present: $dest"; return 0; fi
  LAMIN_UID="$uid" DEST_PATH="$dest" uv run python - <<'PY'
import os, shutil
from pathlib import Path
import lamindb as ln

dest = Path(os.environ["DEST_PATH"])
dest.parent.mkdir(parents=True, exist_ok=True)
ln.connect("openproblems-bio/openproblems-staging")
cached = Path(ln.Artifact.get(os.environ["LAMIN_UID"]).cache())
shutil.copytree(cached, dest)
print(f"fetched {os.environ['LAMIN_UID']} -> {dest}")
PY
}

first_query_id() {
  ZARR_PATH="$1" uv run python - <<'PY'
import json, os
import anndata as ad, zarr
uns = ad.io.read_elem(zarr.open(os.environ["ZARR_PATH"], mode="r")["uns"])
print(json.loads(str(uns["queries_json"]))[0]["query_id"])
PY
}

benchmark() {
  local key="$1"; read -r study uid default_filter <<<"$(study_spec "$key")"
  local common="$ROOT/common/$study/dataset.anndata.zarr"
  local proc_dir="$ROOT/datasets/$key" pub_dir="$ROOT/published/$key"
  preflight
  fetch_dataset "$uid" "$common"

  local queries="${WP1_QUERIES:-}"
  if [ -z "$queries" ] && [ "$default_filter" = FIRST ]; then
    queries=$(first_query_id "$common" | tail -n 1)
    log "[$key] profiling run restricted to the first query: $queries (set WP1_QUERIES to change)"
  fi

  if [ ! -f "$ROOT/markers/$key.process_datasets.done" ]; then
    {
      echo "param_list:"
      echo "  - id: $study"
      echo "    input: $common"
      if [ -n "$queries" ]; then
        echo "    queries_include:"
        tr ';' '\n' <<<"$queries" | sed 's/^/      - /'
      fi
      echo "output_state: '\$id/state.yaml'"
      echo "settings: '{\"output_train\": \"\$id/train.anndata.zarr\", \"output_test\": \"\$id/test.anndata.zarr\", \"output_solution\": \"\$id/solution.anndata.zarr\"}'"
      echo "publish_dir: $proc_dir"
    } > "$ROOT/$key.process_datasets.params.yaml"
    log "[$key] process_datasets"
    nextflow run . -main-script target/nextflow/workflows/process_datasets/main.nf \
      -profile docker -resume -c "$CONFIG" -params-file "$ROOT/$key.process_datasets.params.yaml" \
      > "$ROOT/logs/$key.process_datasets.log" 2>&1 \
      || { log "[$key] process_datasets FAILED - see $ROOT/logs/$key.process_datasets.log"; exit 1; }
    touch "$ROOT/markers/$key.process_datasets.done"
  fi

  cat > "$ROOT/$key.run_benchmark.params.yaml" <<EOF
input_states: $proc_dir/**/state.yaml
rename_keys: 'input_train:output_train;input_test:output_test;input_solution:output_solution'
output_state: "state.yaml"
publish_dir: "$pub_dir"
store_steps: "method"
EOF
  log "[$key] run_benchmark (all methods, predictions stored, GPU $OP_GPU_DEVICE, one GPU job at a time)"
  nextflow run . -main-script target/nextflow/workflows/run_benchmark/main.nf \
    -profile docker -resume -entry auto -with-trace "$pub_dir/trace.txt" \
    -c "$CONFIG" -params-file "$ROOT/$key.run_benchmark.params.yaml" \
    > "$ROOT/logs/$key.run_benchmark.log" 2>&1 \
    || { log "[$key] run_benchmark FAILED - see $ROOT/logs/$key.run_benchmark.log (re-run the same command to resume)"; exit 1; }
  touch "$ROOT/markers/$key.run_benchmark.done"
  log "[$key] benchmark finished: results in $pub_dir"
}

wp1() {
  local key="$1"
  [ -f "$ROOT/markers/$key.run_benchmark.done" ] || { log "[$key] run 'benchmark $key' first"; exit 1; }
  export WP1_OUT="$ROOT/wp1/$key"
  # methods the analysis compares; every one of them needs a stored prediction for every query
  export WP1_METHODS="${WP1_METHODS:-mean_shift,ct_mean_shift,ridge_expression,ridge_composition,cellina,steamboat,spatialprop}"
  export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONWARNINGS=ignore PYTHONUNBUFFERED=1
  mkdir -p "$WP1_OUT/logs"
  cd "$WP1_SCRIPTS"
  log "[$key] WP1 study -> $WP1_OUT"
  uv run python 00_import_nextflow_run.py --datasets_dir "$ROOT/datasets/$key" --benchmark_dir "$ROOT/published/$key" 2>&1 | tee "$WP1_OUT/logs/00_import.log"
  uv run python 02_run_candidates.py 2>&1 | tee "$WP1_OUT/logs/02_run_candidates.log"            # CPU only
  uv run python 03_permutation_null.py "${WP1_NULL_PERMUTATIONS:-500}" 2>&1 | tee "$WP1_OUT/logs/03_permutation_null.log"
  uv run python 04_analysis.py 2>&1 | tee "$WP1_OUT/logs/04_analysis.log"
  uv run python 06_spatial_pilot.py 2>&1 | tee "$WP1_OUT/logs/06_spatial_pilot.log"
  log "[$key] WP1 study finished: tables in $WP1_OUT/results"
  log "[$key] note: 05_figures.py is laid out for the two CI queries; adapt it before using it on other studies"
}

case "${1:-}" in
  preflight) preflight ;;
  build)     build ;;
  benchmark) benchmark "${2:?study key missing}" ;;
  wp1)       wp1 "${2:?study key missing}" ;;
  *) sed -n '2,32p' "$0"; exit 2 ;;
esac
