#!/usr/bin/env bash
# Full 37-query benchmark on the NixOS workstations (Beauty / Beast) using
# rootless Podman + NVIDIA CDI. Work dirs and container builds live on
# node-local NVMe (/tmp); final results are archived to $RESULTS_HOME on the
# shared NFS home. If OP_GPU_DEVICE is unset, waits until one of the two GPUs
# has been idle for 3 consecutive minutes and claims it.
#
# Stages: [1] viash ns build  [2] fetch Common Datasets  [3] process_datasets
#         [4] acquire GPU     [5] smoke run (test study)  [6] full benchmark
#         [7] leaderboard + archive
set -uo pipefail

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"
git submodule update --init --recursive

export PATH="$HOME/.pixi/bin:$HOME/.local/bin:/run/wrappers/bin:/run/current-system/sw/bin:$PATH"
export LD_LIBRARY_PATH="/run/opengl-driver/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export ANNDATA_AUTO_SHARD_ZARR_V3=1
export NXF_SYNTAX_PARSER=v1

# Rootless podman socket so viash container builds work without docker
if ! id -nG 2>/dev/null | grep -qw docker; then
  systemctl --user start podman.socket 2>/dev/null || true
  if [ -S "/run/user/$(id -u)/podman/podman.sock" ]; then
    export DOCKER_HOST="unix:///run/user/$(id -u)/podman/podman.sock"
    export DOCKER_BUILDKIT=0
  fi
fi

HOST_SHORT=$(hostname)
RUN_ID="${RUN_ID:-run_${HOST_SHORT}_$(date +%Y-%m-%d_%H-%M-%S)}"
export LOCAL_ROOT="/tmp/pschaefer-op-rerun/${RUN_ID}"
RESULTS_HOME="${RESULTS_HOME:-$HOME/op_results/${RUN_ID}}"
mkdir -p "$LOCAL_ROOT"/{logs,work,common,datasets,published} "$RESULTS_HOME"
export NXF_WORK="$LOCAL_ROOT/work"
export NXF_TEMP="$LOCAL_ROOT"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$RESULTS_HOME/run.log"; }

fail() {
  log "FAILED: $1 — logs in $LOCAL_ROOT/logs (copied to $RESULTS_HOME)"
  cp -f "$LOCAL_ROOT"/logs/*.log "$RESULTS_HOME/" 2>/dev/null || true
  exit 1
}

# Copy repo to node-local NVMe (rootless podman bind-mounts on NFS are slow/fragile)
LOCAL_REPO="$LOCAL_ROOT/repo"
mkdir -p "$LOCAL_REPO"
tar -C "$REPO_ROOT" --exclude='.git' --exclude='target' --exclude='work' \
  --exclude='temp' --exclude='resources*' --exclude='.venv' -cf - . \
  | tar -C "$LOCAL_REPO" -xf -
cp -r "$REPO_ROOT/.git" "$LOCAL_REPO/.git"
cd "$LOCAL_REPO"

export UV_PROJECT_ENVIRONMENT="$LOCAL_ROOT/.venv"
export UV_CACHE_DIR="/tmp/pschaefer-uv-cache"
log "Syncing uv environment onto NVMe..."
uv sync --frozen >/dev/null 2>&1 || fail "uv sync"

log "=== ${RUN_ID} on ${HOST_SHORT} (commit $(git rev-parse --short HEAD)) ==="
log "Java: $(java -version 2>&1 | head -n1) | Viash: $(viash --version) | Nextflow: $(nextflow -version 2>/dev/null | grep version | head -n1)"

log "=== [1/7] viash ns build --parallel --setup cachedbuild ==="
viash ns build --parallel --setup cachedbuild > "$LOCAL_ROOT/logs/viash_build.log" 2>&1 \
  || fail "viash ns build (see viash_build.log)"
log "Container build complete."

log "=== [2/7] Fetching Common Datasets from LaminDB (anonymous) ==="
uv run python - <<'PY' 2>&1 | tee -a "$RESULTS_HOME/run.log"
import os
import shutil
from pathlib import Path
import anndata as ad
import lamindb as ln

ln.connect("openproblems-bio/openproblems-staging")
datasets = [
    ("whole_brain_atlas_test", "JXXl6AKBD6hBfyaS0000"),
    ("whole_brain_atlas", "wbmorNzHvsq3yUDQ0000"),
    ("ovarian_cancer_xenium", "KRRiK6AmEOORuJVW0000"),
    ("colorectal_cancer_atlas", "4KawUGShluIXdEDl0000"),
    ("spac_seq", "OMolcBz70V1z2Yly0002"),
]
root = Path(os.environ["LOCAL_ROOT"]) / "common"
for study_id, uid in datasets:
    dest = root / study_id / "dataset.anndata.zarr"
    if dest.exists():
        print(f"Already present: {dest}")
        continue
    dest.parent.mkdir(parents=True, exist_ok=True)
    cached = Path(ln.Artifact.get(uid).cache())
    shutil.copytree(cached, dest)
    print(f"Fetched {study_id} ({uid}) -> {dest} {ad.read_zarr(dest).shape}")
PY
[ ${PIPESTATUS[0]} -eq 0 ] || fail "LaminDB fetch"

log "=== [3/7] process_datasets: 4 real studies (37 queries) + test study ==="
cat > "$LOCAL_ROOT/proc_params.yaml" <<EOF
param_list:
  - id: whole_brain_atlas
    input: ${LOCAL_ROOT}/common/whole_brain_atlas/dataset.anndata.zarr
  - id: ovarian_cancer_xenium
    input: ${LOCAL_ROOT}/common/ovarian_cancer_xenium/dataset.anndata.zarr
  - id: colorectal_cancer_atlas
    input: ${LOCAL_ROOT}/common/colorectal_cancer_atlas/dataset.anndata.zarr
  - id: spac_seq
    input: ${LOCAL_ROOT}/common/spac_seq/dataset.anndata.zarr
output_state: '\$id/state.yaml'
settings: '{"output_train": "\$id/train.anndata.zarr", "output_test": "\$id/test.anndata.zarr", "output_solution": "\$id/solution.anndata.zarr"}'
publish_dir: ${LOCAL_ROOT}/datasets
EOF
cat > "$LOCAL_ROOT/proc_test_params.yaml" <<EOF
param_list:
  - id: whole_brain_atlas_test
    input: ${LOCAL_ROOT}/common/whole_brain_atlas_test/dataset.anndata.zarr
output_state: '\$id/state.yaml'
settings: '{"output_train": "\$id/train.anndata.zarr", "output_test": "\$id/test.anndata.zarr", "output_solution": "\$id/solution.anndata.zarr"}'
publish_dir: ${LOCAL_ROOT}/datasets_test
EOF
for params in proc_params proc_test_params; do
  nextflow run . \
    -main-script target/nextflow/workflows/process_datasets/main.nf \
    -profile podman \
    -resume \
    -c scripts/run_benchmark/workstation_podman_gpu.config \
    -params-file "$LOCAL_ROOT/${params}.yaml" \
    > "$LOCAL_ROOT/logs/${params}.log" 2>&1 \
    || fail "process_datasets (${params}, see ${params}.log)"
done
N_STATES=$(find "$LOCAL_ROOT/datasets" -name "state.yaml" | wc -l | tr -d ' ')
log "Processed ${N_STATES} real query datasets (expected 37)."
[ "$N_STATES" -eq 37 ] || fail "expected 37 state.yaml, got ${N_STATES}"

if [ -z "${OP_GPU_DEVICE:-}" ]; then
  log "=== [4/7] Waiting for a GPU idle 3 consecutive minutes ==="
  declare -A streak=([0]=0 [1]=0)
  while :; do
    for g in 0 1; do
      line=$(nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv,noheader,nounits -i "$g")
      util=${line%%,*}; mem=${line##*, }
      if [ "${util:-100}" -lt 5 ] && [ "${mem:-99999}" -lt 2000 ]; then
        streak[$g]=$(( ${streak[$g]} + 1 ))
      else
        streak[$g]=0
      fi
      if [ "${streak[$g]}" -ge 3 ]; then
        export OP_GPU_DEVICE=$g
        break 2
      fi
    done
    sleep 60
  done
fi
log "=== [4/7] Using GPU ${OP_GPU_DEVICE} ==="
podman run --rm --device "nvidia.com/gpu=${OP_GPU_DEVICE}" ubuntu:24.04 nvidia-smi -L 2>&1 | tee -a "$RESULTS_HOME/run.log"

log "=== [5/7] Smoke run: whole_brain_atlas_test (2 queries x 12 methods x 3 metrics) ==="
cat > "$LOCAL_ROOT/smoke_params.yaml" <<EOF
input_states: ${LOCAL_ROOT}/datasets_test/**/state.yaml
rename_keys: 'input_train:output_train;input_test:output_test;input_solution:output_solution'
output_state: "state.yaml"
publish_dir: "${LOCAL_ROOT}/published/smoke"
EOF
nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile podman \
  -resume \
  -entry auto \
  -with-trace "$LOCAL_ROOT/published/smoke/trace.txt" \
  -c scripts/run_benchmark/workstation_podman_gpu.config \
  -params-file "$LOCAL_ROOT/smoke_params.yaml" \
  > "$LOCAL_ROOT/logs/smoke.log" 2>&1 \
  || fail "smoke run (see smoke.log)"
cp -r "$LOCAL_ROOT/published/smoke" "$RESULTS_HOME/smoke"
log "Smoke run succeeded."

log "=== [6/7] Full benchmark: 37 queries x 12 methods x 3 metrics ==="
PUB_DIR="$LOCAL_ROOT/published/$RUN_ID"
cat > "$LOCAL_ROOT/bench_params.yaml" <<EOF
input_states: ${LOCAL_ROOT}/datasets/**/state.yaml
rename_keys: 'input_train:output_train;input_test:output_test;input_solution:output_solution'
output_state: "state.yaml"
publish_dir: "${PUB_DIR}"
EOF
nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile podman \
  -resume \
  -entry auto \
  -with-trace "$PUB_DIR/trace.txt" \
  -c scripts/run_benchmark/workstation_podman_gpu.config \
  -params-file "$LOCAL_ROOT/bench_params.yaml" \
  > "$LOCAL_ROOT/logs/benchmark.log" 2>&1 \
  || fail "full benchmark (see benchmark.log)"

log "=== [7/7] Rendering leaderboard and archiving to $RESULTS_HOME ==="
uv run python scripts/render_leaderboard.py "$PUB_DIR" \
  --output-md "$PUB_DIR/SUMMARY.md" 2>&1 | tee -a "$RESULTS_HOME/run.log"
cp -r "$PUB_DIR"/. "$RESULTS_HOME/"
cp -f "$LOCAL_ROOT"/logs/*.log "$RESULTS_HOME/" 2>/dev/null || true
log "=== DONE: results in $RESULTS_HOME ==="
