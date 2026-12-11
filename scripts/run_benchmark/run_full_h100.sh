#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

export NXF_SYNTAX_PARSER=v1
export ANNDATA_AUTO_SHARD_ZARR_V3=1

RUN_ID="${RUN_ID:-run_h100_$(date +%Y-%m-%d_%H-%M-%S)}"
PUBLISH_DIR="resources/results/${RUN_ID}"
mkdir -p resources/common resources/datasets "$PUBLISH_DIR"

echo "=== [1/3] Fetching 4 full Common Datasets anonymously from openproblems-bio/openproblems-staging ==="
uv run python - <<'PY'
import shutil
from pathlib import Path
import anndata as ad
import lamindb as ln

db = ln.DB("openproblems-bio/openproblems-staging")
datasets = [
    ("whole_brain_atlas", "wbmorNzHvsq3yUDQ0000"),
    ("ovarian_cancer_xenium", "KRRiK6AmEOORuJVW0000"),
    ("colorectal_cancer_atlas", "4KawUGShluIXdEDl0000"),
    ("spac_seq", "OMolcBz70V1z2Yly0002"),
]
for study_id, uid in datasets:
    dest = Path("resources/common") / study_id / "dataset.anndata.zarr"
    if dest.exists():
        print(f"Already present: {dest} {ad.read_zarr(dest).shape}")
        continue
    dest.parent.mkdir(parents=True, exist_ok=True)
    cached = Path(db.Artifact.get(uid).cache())
    shutil.copytree(cached, dest)
    print(f"Fetched {study_id} ({uid}) -> {dest} {ad.read_zarr(dest).shape}")
PY

echo "=== [2/3] Running process_datasets across all 4 studies (37 real queries) ==="
# process_dataset code changed since the last run; discard previously
# processed datasets and run without -resume so nothing stale is reused.
echo "Removing previously processed datasets under resources/datasets/"
rm -rf resources/datasets
mkdir -p resources/datasets

cat > /tmp/h100_process_datasets_params.yaml <<'EOF'
param_list:
  - id: whole_brain_atlas
    input: resources/common/whole_brain_atlas/dataset.anndata.zarr
  - id: ovarian_cancer_xenium
    input: resources/common/ovarian_cancer_xenium/dataset.anndata.zarr
  - id: colorectal_cancer_atlas
    input: resources/common/colorectal_cancer_atlas/dataset.anndata.zarr
  - id: spac_seq
    input: resources/common/spac_seq/dataset.anndata.zarr
output_state: '$id/state.yaml'
settings: '{"output_train": "$id/train.anndata.zarr", "output_test": "$id/test.anndata.zarr", "output_solution": "$id/solution.anndata.zarr"}'
publish_dir: resources/datasets
EOF

# Note: param_list uses Viash's default entrypoint (do NOT pass -entry auto here)
nextflow run . \
  -main-script target/nextflow/workflows/process_datasets/main.nf \
  -profile docker \
  -c scripts/run_benchmark/docker_gpu.config \
  -params-file /tmp/h100_process_datasets_params.yaml

N_STATES=$(find resources/datasets -name "state.yaml" | wc -l | tr -d ' ')
echo "Generated ${N_STATES} query datasets under resources/datasets/ (expected: 37)."
[ "$N_STATES" -eq 37 ]

echo "=== [3/3] Running run_benchmark across all 37 queries x 12 methods x 3 metrics ==="
RUN_ID="$RUN_ID" ./scripts/run_benchmark/run_full_local.sh "$@"

echo "=== Rendering leaderboard ==="
uv run python scripts/render_leaderboard.py "$PUBLISH_DIR" \
  --output-md "$PUBLISH_DIR/SUMMARY.md"
echo "Leaderboard: $PUBLISH_DIR/leaderboard.html"
