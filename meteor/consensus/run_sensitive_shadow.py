"""Bounded live shadow orchestration. Python performs file I/O and launches Rust.

No numerical DSP, phase fitting or selection is done here. Output is separate
from all production metadata. A completed run samples one second, not a catalogue.
"""
import argparse
import fcntl
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone

import h5py
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from meteor_metadata import StrictDigitalMetadataReader

OWN_RESULT = re.compile(r'^sensitive-[0-9]{12,20}(?:-control)?-(?:candidates|selection)\.h5$')


def retain_recent(root, now=None):
    """Only this test's named result files inside UTC-day folders may expire."""
    cutoff = (time.time() if now is None else now)-72*3600
    removed = 0
    for folder in sorted(root.iterdir()):
        if not folder.is_dir() or folder.is_symlink() or not re.fullmatch(r'[0-9]{8}', folder.name):
            continue
        for file in folder.iterdir():
            if removed >= 200:
                return
            if OWN_RESULT.fullmatch(file.name) and file.is_file() and not file.is_symlink() and file.stat().st_mtime < cutoff:
                file.unlink()
                removed += 1


def execute(argv, timeout=44):
    result = subprocess.run([str(a) for a in argv], text=True, capture_output=True, timeout=timeout)
    if result.stdout:
        print(result.stdout[-65536:], end='', flush=True)
    if result.stderr:
        print(result.stderr[-65536:], end='', file=sys.stderr, flush=True)
    if result.returncode not in (0, 75):
        raise subprocess.CalledProcessError(result.returncode, argv)
    return result.returncode


def save_state(path, key, count, heads, algorithm='pansy-sensitive-v2-beam-heldout'):
    temporary = path.with_suffix(f'.{os.getpid()}.partial')
    with h5py.File(temporary, 'x') as h:
        h['last_mf_key'] = key
        h['run_count'] = count
        h['head_candidates'] = heads
        h['completed_unix_s'] = time.time()
        h['algorithm'] = algorithm
    temporary.replace(path)


def run(args):
    root = args.output.resolve()
    if root.is_relative_to(Path(args.raw).resolve()) or root.is_relative_to(Path(args.mf).resolve()):
        raise ValueError('shadow output must be separate from raw and production metadata')
    root.mkdir(parents=True, exist_ok=True)
    with open(root/'.runner.lock', 'a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print('Shadow runner already active; skipping', flush=True)
            return
        with open('/tmp/pansy_mf_metadata.lock','a') as mf_lock:
            fcntl.flock(mf_lock,fcntl.LOCK_SH)
            key = int(StrictDigitalMetadataReader(args.mf).get_bounds()[1])
        state = root/'state.h5'
        count = 0
        if state.exists():
            with h5py.File(state, 'r') as h:
                count = int(h['run_count'][()])
                if key <= int(h['last_mf_key'][()]):
                    print('Shadow waiting for new completed MF input', flush=True)
                    return
        day = root/datetime.fromtimestamp(key/1e6, timezone.utc).strftime('%Y%m%d')
        day.mkdir(exist_ok=True)
        stem = f'sensitive-{key}'
        candidates = day/f'{stem}-candidates.h5'
        selection = day/f'{stem}-selection.h5'
        with tempfile.TemporaryDirectory(prefix='.sensitive-', dir=root) as temporary, \
             tempfile.TemporaryDirectory(prefix='raw-sensitive-', dir=os.environ.get('RUNTIME_DIRECTORY', root)) as raw_temporary:
            temporary = Path(temporary)
            raw = Path(raw_temporary)/'input.h5'
            raw_binary = args.bin_dir/'raw_sensitive-x86_64'
            select_binary = args.bin_dir/'select_sensitive-x86_64'
            for injection in ([None, [0.15, 0.25, 0.40][(count//args.controls_every) % 3]]
                              if args.controls_every and (count+1) % args.controls_every == 0 else [None]):
                suffix = '-control' if injection is not None else ''
                candidate_temp = temporary/f'candidates{suffix}.h5'
                selected_temp = temporary/f'selection{suffix}.h5'
                final_candidates = day/f'{stem}{suffix}-candidates.h5'
                final_selection = day/f'{stem}{suffix}-selection.h5'
                if final_selection.exists():
                    # Resume an interrupted control run without overwriting its
                    # completed baseline. State advances only after both finish.
                    continue
                if not final_candidates.exists():
                    if not raw.exists():
                        status = execute([sys.executable, ROOT/'meteor/consensus/export_raw_replay.py', raw,
                                          '--raw', args.raw, '--mf', args.mf, '--start', str(key-4_000_000),
                                          *(['--independent-mode'] if getattr(args,'independent_mode',False) else [])])
                        if status == 75:
                            return
                    command = [raw_binary, raw, candidate_temp]
                    if getattr(args,'diagnostics',False) and injection is None:
                        command += ['--rti']
                    if injection is not None:
                        command += ['--inject', str(injection)]
                    execute(command)
                    candidate_temp.replace(final_candidates)
                # Rust records the permanent source path in the selection file.
                # A complete candidate file is retained for retry on failure.
                execute([select_binary, final_candidates, selected_temp,
                         *(['--short-arc-trial','--radial-only'] if getattr(args,'radial_short',False) else [])])
                selected_temp.replace(final_selection)
                if getattr(args,'diagnostics',False) and injection is None:
                    display = day/f'frame-{key}.json'
                    execute([args.bin_dir/'diagnostic_packet-x86_64', final_candidates, final_selection, display])
            with h5py.File(selection, 'r') as h:
                heads = int(h.attrs['head_candidates'])
                algorithm=bytes(h['algorithm'][:]).decode() if 'algorithm' in h else 'pansy-sensitive-v2-beam-heldout'
            save_state(state, key, count+1, heads, algorithm)
            print(f'SHADOW_COMPLETE key={key} run={count+1} heads={heads} output={selection}', flush=True)
        retain_recent(root)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=Path('/media/analysis/shadow/pansy_detection_v2'))
    p.add_argument('--bin-dir', type=Path, default=ROOT/'replay-bin')
    p.add_argument('--raw', default='/media/archive')
    p.add_argument('--mf', default='/media/analysis/metadata/mf')
    p.add_argument('--controls-every', type=int, default=5)
    p.add_argument('--radial-short', action='store_true')
    p.add_argument('--diagnostics', action='store_true')
    p.add_argument('--independent-mode',action='store_true')
    args = p.parse_args()
    if args.controls_every < 0:
        p.error('controls-every must be nonnegative')
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(143))
    run(args)


if __name__ == '__main__':
    main()
