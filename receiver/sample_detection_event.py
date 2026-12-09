"""Render a bounded raw-voltage close-up around the latest published recovery."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import shutil
from datetime import datetime, timezone
import h5py

ROOT = Path(__file__).resolve().parents[1]


def main():
    audit = Path(os.environ.get('PANSY_SENSITIVE_AUDIT_ROOT', '/media/analysis/sensitive_detection_v3'))
    output = Path('/media/analysis/shadow/pansy_detection_v3')
    state = output/'event-state.h5'
    previous = 0
    if state.exists():
        with h5py.File(state) as h:
            if int(h.get('evidence_format_version',[0])[0])>=2:
                previous = int(h['last_record_key'][()])
    # Closed evidence files are immutable; no production metadata is changed.
    newest = 0
    evidence=None
    for path in sorted(audit.glob('sensitive-*-published.h5'), key=lambda p: p.stat().st_mtime, reverse=True)[:60]:
        with h5py.File(path) as h:
            for name in h:
                key=int(h[name].attrs.get('record_key', h[name]['tx_idx'][0]))
                if key>newest:newest,evidence=key,path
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
        work=Path(work)
        raw = work/'raw.h5'
        profiles=work/'profiles.h5'
        original=Path(str(evidence).replace('-published.h5','-candidates.h5'))
        original_selection=Path(str(evidence).replace('-published.h5','-selection.h5'))
        with h5py.File(original) as h:
            samples=h['baseline/sample_idx'][()]
            assert len(samples)%20==0
        index=work/'cycle-index.h5'
        with h5py.File(index,'w') as h:h['native_start_sample']=samples[::20]
        duration=(int(samples[-1])-int(samples[0])+1602)/1e6
        commands = [
            [sys.executable, str(source/'meteor/consensus/export_raw_replay.py'), str(raw), '--start', str(int(samples[0])), '--seconds', f'{duration:.6f}', '--native-index', str(index)],
            [str(binaries/'raw_sensitive-x86_64'), str(raw), str(profiles), '--rti'],
        ]
        for command in commands: subprocess.run(command, check=True, timeout=60)
        # Preserve the exact selection that wrote the production record. Only
        # its background image is regenerated, on its identical pulse support.
        candidate_temp=work/'candidates.h5'
        shutil.copyfile(original,candidate_temp)
        with h5py.File(profiles) as image,h5py.File(candidate_temp,'r+') as saved:
            assert image['baseline/sample_idx'][()].tobytes()==samples.tobytes(),'diagnostic pulse support changed'
            image.copy('preselection_rti',saved)
        selection_temp=work/'selection.h5'
        shutil.copyfile(original_selection,selection_temp)
        for temporary,destination in [(candidate_temp,candidates),(selection_temp,selection)]:
            staging=destination.with_suffix('.partial')
            shutil.copyfile(temporary,staging)
            staging.replace(destination)
        subprocess.run([str(ROOT/'monitor-bin/diagnostic_packet-x86_64'), str(candidates), str(selection), str(packet), '--metadata', '/media/analysis/metadata'],check=True,timeout=30)
    temporary = state.with_suffix('.partial')
    with h5py.File(temporary, 'w') as h:
        h['last_record_key'] = newest
        h['evidence_format_version']=[2]
    temporary.replace(state)
    print(f'EVENT_DIAGNOSTIC completed record={newest}', flush=True)


if __name__ == '__main__': main()
