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
  "$PYTHON" -c 'import h5py,sys,pathlib
root=pathlib.Path(sys.argv[1])
with h5py.File(root/"summary.h5","r") as h:
 assert len(h["new_detection_keys"])>0 and len(h["new_cut_keys"])>0, "validation has no recovered detections and cuts"
with h5py.File(root/"deployment_review.h5","r") as h:
 assert h.attrs["algorithm"]=="pansy-sensitive-v3.1-radial-short"
 assert h.attrs["binary_checksums"]==(pathlib.Path(sys.argv[2])/"replay-bin/DETECTION_SHA256SUMS").read_text(), "reviewed native binaries differ"
 for name in ("equal_exposure_review_passed","identity_review_passed","bounded_shadow_passed","live_trigger_capacity_passed"):
  assert bool(h.attrs[name]), name
 assert int(h.attrs["reviewed_additional_heads"])>0, "no reviewed improvement"
' "$VALIDATION" "$PACKAGE"
fi
[[ -f "$CONFIG" ]]
cp -p "$CONFIG" "$CONFIG.pre-sensitive-$(date -u +%Y%m%dT%H%M%SZ)"
TEMP="$(mktemp "${CONFIG}.XXXXXX")"
trap 'rm -f "$TEMP"' EXIT
awk '!/^(export )?PANSY_SENSITIVE_(DETECTION|BIN_DIR|SOURCE_ROOT|AUDIT_ROOT|PROFILE)=/' "$CONFIG" > "$TEMP"
if [[ "$MODE" == enable ]]; then
  printf '\nexport PANSY_SENSITIVE_DETECTION=1\nexport PANSY_SENSITIVE_BIN_DIR=%q\n' "$PACKAGE/replay-bin" >> "$TEMP"
  printf 'export PANSY_SENSITIVE_SOURCE_ROOT=%q\nexport PANSY_SENSITIVE_PROFILE=radial_v3\nexport PANSY_SENSITIVE_AUDIT_ROOT=/media/analysis/sensitive_detection_v3\n' "$PACKAGE" >> "$TEMP"
else
  printf '\nexport PANSY_SENSITIVE_DETECTION=0\n' >> "$TEMP"
fi
chmod 600 "$TEMP"
mv "$TEMP" "$CONFIG"
if [[ "$MODE" == enable ]]; then
  for unit in pansy-detector-health-guard.service pansy-detector-health-guard.timer; do
    sed "s|__PANSY_RECEIVER_REPO__|$ROOT|g" "$ROOT/receiver/systemd/$unit" > "$HOME/.config/systemd/user/$unit"
  done
  systemctl --user daemon-reload
  systemctl --user enable --now pansy-detector-health-guard.timer
fi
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
