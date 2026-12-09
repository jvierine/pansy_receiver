#!/usr/bin/env bash
# Install only isolated v3 shadow and display publication; acquisition is untouched.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
(cd "$ROOT" && sha256sum -c replay-bin/DETECTION_SHA256SUMS)
mkdir -p /media/analysis/shadow/pansy_detection_v3 "$HOME/.config/systemd/user" "$ROOT/logs"
touch /tmp/pansy_mf_metadata.lock
sed -e "s#__PANSY_RECEIVER_REPO__#$ROOT#g" \
    -e 's/pansy_detection_v2/pansy_detection_v3/g' \
    -e 's/RuntimeDirectory=pansy-sensitive-shadow/RuntimeDirectory=pansy-sensitive-v3-shadow/' \
    -e 's/CPUQuota=50%/CPUQuota=100%/' \
    -e 's/TimeoutStartSec=55/TimeoutStartSec=90/' \
    -e "s#run_sensitive_shadow.py\$#run_sensitive_shadow.py --output /media/analysis/shadow/pansy_detection_v3 --bin-dir $ROOT/replay-bin --radial-short --diagnostics --independent-mode#" \
    "$ROOT/receiver/systemd/pansy-sensitive-shadow.service" > "$HOME/.config/systemd/user/pansy-sensitive-v3-shadow.service"
sed 's/pansy-sensitive-shadow/pansy-sensitive-v3-shadow/g' "$ROOT/receiver/systemd/pansy-sensitive-shadow.timer" > "$HOME/.config/systemd/user/pansy-sensitive-v3-shadow.timer"
for name in pansy-detection-diagnostics.service pansy-detection-diagnostics.timer; do
    sed "s#__PANSY_RECEIVER_REPO__#$ROOT#g" "$ROOT/receiver/systemd/$name" > "$HOME/.config/systemd/user/$name"
done
systemctl --user daemon-reload
# Avoid running both diagnostic samplers; preserve the previous outputs/config.
systemctl --user disable --now pansy-sensitive-shadow.timer
systemctl --user stop pansy-sensitive-shadow.service
systemctl --user start pansy-sensitive-v3-shadow.service
systemctl --user enable --now pansy-sensitive-v3-shadow.timer pansy-detection-diagnostics.timer
systemctl --user start pansy-detection-diagnostics.service
systemctl --user --no-pager list-timers 'pansy-*shadow*' pansy-detection-diagnostics.timer
