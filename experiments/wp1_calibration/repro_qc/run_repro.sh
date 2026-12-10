#!/usr/bin/env bash
# Reproduce the generate_qc scaling discrepancy inside the pinned OpenProblems container.
# Read-only with respect to target/, work/ and the benchmark results.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
HERE="$REPO/experiments/wp1_calibration/repro_qc"
RUN="${RUN:-$REPO/temp/results/testrun_2026-12-08_17-07-33}"
QC_WORK="${QC_WORK:-$REPO/work/e3/b742ddcf550683af7c9151d138c757}"
IMAGE="${IMAGE:-ghcr.io/openproblems-bio/openproblems/reporting/generate_qc:build_main}"

# Copy only the FUNCTIONS block of the script that Nextflow actually executed.
awk '/^#                               FUNCTIONS/{f=1} /^#                              MAIN SCRIPT/{f=0} f' \
  "$QC_WORK/.viash_script.R" | sed '$d' > "$HERE/pinned_functions.R"
echo "pinned functions: $(wc -l < "$HERE/pinned_functions.R") lines, sha256 $(sha256sum "$HERE/pinned_functions.R" | cut -c1-16)"

docker run --rm \
  -v "$HERE":/repro \
  -v "$RUN/report":/report:ro \
  --entrypoint Rscript "$IMAGE" \
  /repro/repro_generate_qc_scaling.R /repro/pinned_functions.R \
  /report/results.json /report/method_info.json /report/metric_info.json /repro/output \
  2>&1 | tee "$HERE/repro_output.log"
