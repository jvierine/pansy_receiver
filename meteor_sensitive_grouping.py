"""I/O bridge for native weak-track triggering, raw replay and selection.

Called synchronously by the single production grouping writer, before advancing
its completion checkpoint. Python copies arrays and launches Rust; all trigger,
DSP, fitting, classification and duplicate decisions are native.
"""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import h5py
from meteor_metadata import write_complete_record

ROOT = Path(__file__).resolve().parent

def commit_encounter_state(source, audit):
    """Stage on the destination filesystem before the atomic state commit."""
    staging=Path(audit)/f'.encounters-{os.getpid()}.partial'
    try:
        shutil.copyfile(source,staging)
        staging.replace(Path(audit)/'encounters.h5')
    finally:
        staging.unlink(missing_ok=True)


def execute(arguments):
    subprocess.run(["nice", "-n", "10", *[str(a) for a in arguments]], check=True, timeout=180)


def supplement(samples, ranges, dopplers, snr, start, end, writer, detection_root, *, exhaustive=False, unseen_trigger=False, short_arc_trial=False, radial_v3=False):
    radial_v3 = radial_v3 or os.environ.get('PANSY_SENSITIVE_PROFILE') == 'radial_v3'
    if radial_v3:
        short_arc_trial = True
        unseen_trigger = not exhaustive
    source = Path(os.environ.get('PANSY_SENSITIVE_SOURCE_ROOT', ROOT))
    binaries = Path(os.environ.get('PANSY_SENSITIVE_BIN_DIR', source/'replay-bin'))
    audit = Path(os.environ.get('PANSY_SENSITIVE_AUDIT_ROOT', '/media/analysis/sensitive_detection'))
    audit.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    added = 0
    with tempfile.TemporaryDirectory(prefix='pansy-sensitive-') as work:
        work = Path(work)
        with h5py.File(work/'observations.h5', 'x') as h:
            for name, values in [('sample_idx', samples), ('range_km', ranges),
                                 ('doppler_m_s', dopplers), ('snr_linear', snr)]:
                h.create_dataset(name, data=values)
        execute([binaries/'weak_trigger-x86_64', work/'observations.h5', work/'triggers.h5', *(['--exhaustive'] if exhaustive else []), *(['--unseen-metadata', str(detection_root)] if unseen_trigger else []), *(['--radial-head-trigger'] if radial_v3 and not exhaustive else [])])
        with h5py.File(work/'triggers.h5') as h:
            windows = list(h['replay_start_sample_idx'][:])
        if exhaustive and radial_v3:
            # Schedule raw time independently of retained MF peaks, including
            # quiet intervals and missing legacy mode-index entries.
            windows=list(range(start-800_000,end,800_000))
        for count, window in enumerate(windows):
            if exhaustive and (audit/f'sensitive-{start}-{count}-published.h5').exists():
                required=[audit/f'sensitive-{start}-{count}-{suffix}.h5' for suffix in ('candidates','selection')]
                if not all(path.exists() for path in required):
                    raise RuntimeError('completed validation marker has missing evidence')
                print(f'AUDIT_RESUME_COMPLETE start={start} frame={count}',flush=True)
                continue
            raw = work/f'raw-{count}.h5'
            candidates = work/f'candidates-{count}.h5'
            selected = work/f'selected-{count}.h5'
            merged = work/f'merged-{count}.h5'
            result = subprocess.run([sys.executable, str(source/'meteor/consensus/export_raw_replay.py'),
                                     str(raw), '--start', str(int(window)),
                                     *(['--independent-mode'] if radial_v3 else [])], timeout=90)
            if exhaustive and result.returncode == 75:
                print(f'AUDIT_NO_COMPLETE_BATCH start={int(window)}', flush=True)
                continue
            result.check_returncode()
            execute([binaries/'raw_sensitive-x86_64', raw, candidates])
            execute([binaries/'select_sensitive-x86_64', candidates, selected, *(['--short-arc-trial'] if short_arc_trial else []), *(['--radial-only'] if radial_v3 else [])])
            next_state=work/'encounters-next.h5'
            execute([binaries/'merge_sensitive-x86_64', selected, detection_root, start, end, merged,
                     *(['--encounters',audit/'encounters.h5','--next-state',next_state] if radial_v3 else [])])
            with h5py.File(merged) as h:
                for name in h:
                    group = h[name]
                    payload = {field: group[field][()] for field in group}
                    key = int(group.attrs.get('record_key',payload['tx_idx'][0]))
                    if write_complete_record(writer, detection_root, key, payload):
                        added += 1
                        print(f'SENSITIVE_ADDED sample={key} points={len(payload["tx_idx"])}', flush=True)
            if radial_v3:
                # Metadata commits precede identity-state commits. A failed or
                # interrupted writer cannot silently mark an unwritten event done.
                commit_encounter_state(next_state,audit)
            if exhaustive or radial_v3 or h5_has_records(merged):
                # Only compact evidence is retained; full raw input is transient.
                for file, suffix in [(candidates, 'candidates'), (selected, 'selection'), (merged, 'published')]:
                    destination = audit/f'sensitive-{start}-{count}-{suffix}.h5'
                    if not destination.exists():
                        shutil.copyfile(file, destination)
            raw.unlink()
    print(f'SENSITIVE_WINDOW start={start} triggers={len(windows)} added={added} elapsed_s={time.monotonic()-started:.3f}', flush=True)
    return added


def h5_has_records(path):
    with h5py.File(path) as h:
        return bool(len(h))
