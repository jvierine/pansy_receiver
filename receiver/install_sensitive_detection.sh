#!/usr/bin/env bash
# Enable only after a bounded replay has added real detections AND voltage cuts.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODE="${1:-}"
PACKAGE="${2:-}"
VALIDATION="${3:-}"
CONFIG="${PANSY_RECEIVER_CONFIG:-$HOME/.config/pansy-receiver/pansy-receiver.env}"
if [[ "$MODE" != enable && "$MODE" != disable ]]; then
  echo "usage: $0 enable PACKAGE_CHECKOUT VALIDATION_DIRECTORY | disable" >&2
  exit 2
fi
if [[ "$MODE" == enable ]]; then
  [[ -d "$PACKAGE/.git" || -f "$PACKAGE/.git" ]]
  (cd "$PACKAGE" && sha256sum -c replay-bin/DETECTION_SHA256SUMS)
  PYTHON="${PANSY_SENSITIVE_INSTALL_PYTHON:-$HOME/testenv/bin/python}"
  "$PYTHON" -c 'import h5py,sys; h=h5py.File(sys.argv[1],"r"); assert len(h["new_detection_keys"])>0 and len(h["new_cut_keys"])>0, "validation has no recovered detections and cuts"' "$VALIDATION/summary.h5"
fi
[[ -f "$CONFIG" ]]
cp -p "$CONFIG" "$CONFIG.pre-sensitive-$(date -u +%Y%m%dT%H%M%SZ)"
TEMP="$(mktemp "${CONFIG}.XXXXXX")"
trap 'rm -f "$TEMP"' EXIT
awk '!/^(export )?PANSY_SENSITIVE_(DETECTION|BIN_DIR|SOURCE_ROOT|AUDIT_ROOT)=/' "$CONFIG" > "$TEMP"
if [[ "$MODE" == enable ]]; then
  printf '\nexport PANSY_SENSITIVE_DETECTION=1\nexport PANSY_SENSITIVE_BIN_DIR=%q\n' "$PACKAGE/replay-bin" >> "$TEMP"
else
  printf '\nexport PANSY_SENSITIVE_DETECTION=0\n' >> "$TEMP"
fi
chmod 600 "$TEMP"
mv "$TEMP" "$CONFIG"
# Keep the already moved legacy module runnable on its next service restart.
MESO_UNIT="$HOME/.config/systemd/user/pansy-meso-xc.service"
if [[ -f "$MESO_UNIT" ]] && grep -q -- '-- python3 meso_xc.py' "$MESO_UNIT"; then
  sed 's/-- python3 meso_xc.py/-- python3 -m python.obsolete.meso_xc/' "$MESO_UNIT" > "${MESO_UNIT}.new"
  mv "${MESO_UNIT}.new" "$MESO_UNIT"
  systemctl --user daemon-reload
fi
systemctl --user restart pansy-cluster-mf.service pansy-cut-meteors.service
systemctl --user is-active pansy-cluster-mf.service pansy-cut-meteors.service
printf 'Sensitive detection %sd in %s\n' "$MODE" "$ROOT"
