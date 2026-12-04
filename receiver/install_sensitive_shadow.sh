#!/usr/bin/env bash
# Install only the bounded shadow detector; acquisition and current detection stay running.
set -euo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
case "${1:-enable}" in
  disable)
    systemctl --user disable --now pansy-sensitive-shadow.timer
    systemctl --user stop pansy-sensitive-shadow.service
    exit 0
    ;;
  enable) ;;
  *) echo "usage: $0 [enable|disable]" >&2; exit 2 ;;
esac
for name in raw_sensitive-x86_64 select_sensitive-x86_64; do
  test -x "$REPO_DIR/replay-bin/$name"
done
(cd "$REPO_DIR" && sha256sum -c replay-bin/SHA256SUMS)
mkdir -p /media/analysis/shadow/pansy_detection_v2 "$HOME/.config/systemd/user" "$REPO_DIR/logs"
touch /tmp/pansy_mf_metadata.lock
for unit in pansy-sensitive-shadow.service pansy-sensitive-shadow.timer; do
  sed "s#__PANSY_RECEIVER_REPO__#$REPO_DIR#g" "$REPO_DIR/receiver/systemd/$unit" > "$HOME/.config/systemd/user/$unit"
done
systemctl --user daemon-reload
systemctl --user start pansy-sensitive-shadow.service
systemctl --user enable --now pansy-sensitive-shadow.timer
systemctl --user --no-pager list-timers pansy-sensitive-shadow.timer
