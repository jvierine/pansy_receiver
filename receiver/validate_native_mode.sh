#!/usr/bin/env bash
# Bounded raw-data comparison only; never modifies production mode metadata.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUTPUT="${1:?Pass a new validation output directory}"
PYTHON="${PANSY_VALIDATION_PYTHON:-/home/radar/testenv/bin/python}"
mkdir "$OUTPUT"
cd "$ROOT"
"$PYTHON" meteor/consensus/export_tx_scan.py "$OUTPUT/tx-input.h5" --start 1796603519800000 --seconds 2
replay-bin/audit_mode-x86_64 "$OUTPUT/tx-input.h5" "$OUTPUT/mode-audit.h5"
"$PYTHON" meteor/consensus/export_raw_replay.py "$OUTPUT/event-input.h5" --start 1796603520800000 --independent-mode
replay-bin/raw_sensitive-x86_64 "$OUTPUT/event-input.h5" "$OUTPUT/event-profiles.h5" --rti
replay-bin/select_sensitive-x86_64 "$OUTPUT/event-profiles.h5" "$OUTPUT/event-selection.h5" --short-arc-trial --radial-only
replay-bin/diagnostic_packet-x86_64 "$OUTPUT/event-profiles.h5" "$OUTPUT/event-selection.h5" "$OUTPUT/frame-1796603520800000.json"
