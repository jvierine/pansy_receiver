"""Render a bounded raw-voltage close-up around the latest published recovery."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
import h5py

ROOT = Path(__file__).resolve().parents[1]


def main():
    audit = Path(os.environ.get('PANSY_SENSITIVE_AUDIT_ROOT', '/media/analysis/sensitive_detection_v3'))
    output = Path('/media/analysis/shadow/pansy_detection_v3')
    state = output/'event-state.h5'
    previous = 0
    if state.exists():
        with h5py.File(state) as h: previous = int(h['last_record_key'][()])
    # Closed evidence files are immutable; no production metadata is changed.
    newest = 0
    for path in sorted(audit.glob('sensitive-*-published.h5'), key=lambda p: p.stat().st_mtime, reverse=True)[:60]:
        with h5py.File(path) as h:
            for name in h:
                newest = max(newest, int(h[name].attrs.get('record_key', h[name]['tx_idx'][0])))
    if newest <= previous:
        print('EVENT_DIAGNOSTIC waiting for a new published recovery', flush=True)
        return
    source = Path(os.environ['PANSY_SENSITIVE_SOURCE_ROOT'])
    binaries = Path(os.environ['PANSY_SENSITIVE_BIN_DIR'])
    day = output/datetime.fromtimestamp(newest/1e6, timezone.utc).strftime('%Y%m%d')
    day.mkdir(parents=True, exist_ok=True)
    candidates = day/f'sensitive-{newest}-candidates.h5'
    selection = day/f'sensitive-{newest}-selection.h5'
    packet = day/f'frame-{newest}.json'
    with tempfile.TemporaryDirectory(prefix='pansy-event-diagnostic-') as work:
        raw = Path(work)/'raw.h5'
        commands = [
            [sys.executable, str(source/'meteor/consensus/export_raw_replay.py'), str(raw), '--start', str(newest-250_000), '--independent-mode'],
            [str(binaries/'raw_sensitive-x86_64'), str(raw), str(candidates), '--rti'],
            [str(binaries/'select_sensitive-x86_64'), str(candidates), str(selection), '--short-arc-trial', '--radial-only'],
            [str(ROOT/'monitor-bin/diagnostic_packet-x86_64'), str(candidates), str(selection), str(packet), '--metadata', '/media/analysis/metadata'],
        ]
        for command in commands: subprocess.run(command, check=True, timeout=60)
    temporary = state.with_suffix('.partial')
    with h5py.File(temporary, 'w') as h: h['last_record_key'] = newest
    temporary.replace(state)
    print(f'EVENT_DIAGNOSTIC completed record={newest}', flush=True)


if __name__ == '__main__': main()
