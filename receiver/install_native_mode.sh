#!/usr/bin/env bash
# Enable only the verified mode indexer. Never restart acquisition or reset cursors.
set -euo pipefail
PACKAGE="${1:?Pass the verified native package checkout}"
VALIDATION="${2:?Pass the complete-code mode validation directory}"
CONFIG="${PANSY_RECEIVER_CONFIG:-$HOME/.config/pansy-receiver/pansy-receiver.env}"
(cd "$PACKAGE" && sha256sum -c replay-bin/DETECTION_SHA256SUMS)
/home/radar/testenv/bin/python - "$VALIDATION" <<'PY'
import h5py,sys
from pathlib import Path
p=Path(sys.argv[1])
with h5py.File(p/'tx-input.h5') as old,h5py.File(p/'mode-audit.h5') as new:
    assert new.attrs['full_twenty_pulse_verification']==1
    previous=len(old['indexed_start_sample'])
    recovered=len(new['unindexed_start_sample'])
    assert len(new['native_start_sample'])-recovered==previous and recovered>0
    print('Verified mode comparison:',previous,'previous cycles preserved;',recovered,'additional complete cycles')
PY
cp -p "$CONFIG" "$CONFIG.pre-native-mode-$(date -u +%Y%m%dT%H%M%SZ)"
TEMP="$(mktemp "${CONFIG}.XXXXXX")"
trap 'rm -f "$TEMP"' EXIT
awk '!/^(export )?PANSY_MODE_(BACKEND|RUST_LIBRARY)=/' "$CONFIG" > "$TEMP"
printf '\nexport PANSY_MODE_BACKEND=rust\nexport PANSY_MODE_RUST_LIBRARY=%q\n' "$PACKAGE/replay-bin/libpansy_meteor_consensus.so" >> "$TEMP"
chmod 600 "$TEMP"
mv "$TEMP" "$CONFIG"
systemctl --user restart pansy-find-mode-starts.service
systemctl --user is-active pansy-find-mode-starts.service pansy-uhd-rx.service
