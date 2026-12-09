#!/usr/bin/env bash
# Launch bounded comparison jobs; live checkpoints and acquisition are untouched.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
(cd "$ROOT" && sha256sum -c replay-bin/DETECTION_SHA256SUMS)
if [[ ! -f /media/analysis/validation/full-mode-v3-20261209/mode-audit.h5 ]]; then
systemd-run --user --unit=pansy-v3-mode-audit-20261209 \
  --property=CPUQuota=100% --property=MemoryMax=1500M --property=Nice=19 --property=RuntimeMaxSec=300 \
  --setenv=PYTHONPATH=/home/radar/src/git/pansy_receiver --setenv=OPENBLAS_NUM_THREADS=1 \
  --working-directory="$ROOT" /bin/bash "$ROOT/receiver/validate_native_mode.sh" /media/analysis/validation/full-mode-v3-20261209
fi
systemd-run --user --unit=pansy-v3-holdout-20261209-0900b \
  --property=CPUQuota=100% --property=MemoryMax=1500M --property=Nice=19 --property=RuntimeMaxSec=2400 \
  --setenv=PYTHONPATH=/home/radar/src/git/pansy_receiver --setenv=OPENBLAS_NUM_THREADS=1 \
  --working-directory="$ROOT" /home/radar/testenv/bin/python meteor/consensus/validate_sensitive_pipeline.py \
  --start 1796806800 --seconds 300 --exhaustive --radial-v3 --output /media/analysis/validation/radial-v3-holdout-20261209-0900b
