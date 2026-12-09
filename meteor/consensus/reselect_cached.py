"""I/O-only isolated selection/cutting comparison on a frozen raw-replay cache."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import digital_rf
import h5py

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from meteor_metadata import StrictDigitalMetadataReader, write_complete_record
from meteor_progress import write_progress
import cut_meteors
import pansy_config as pc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--radial-v3',action='store_true')
    args = parser.parse_args()
    cache, output = args.cache.resolve(), args.output.resolve()
    if output.exists() or output == Path(pc.metadata_dir if hasattr(pc, 'metadata_dir') else '/media/analysis/metadata') or Path('/media/analysis/metadata') in output.parents:
        parser.error('output must be a new isolated directory')
    binaries = Path(os.environ.get('PANSY_SENSITIVE_BIN_DIR', ROOT/'replay-bin'))
    with h5py.File(cache/'comparison_manifest.h5') as h:
        start, end = int(h.attrs['start_sample']), int(h.attrs['end_sample_exclusive'])
        baseline_root = h.attrs['baseline_metadata_root']
    output.mkdir(parents=True)
    evidence = output/'evidence'
    evidence.mkdir()
    shutil.copyfile(cache/'comparison_manifest.h5', output/'comparison_manifest.h5')
    with h5py.File(output/'comparison_manifest.h5', 'r+') as h:
        h.attrs['cached_raw_replay_root'] = str(cache)
        h.attrs['short_arc_trial'] = True
        h.attrs['radial_v3'] = args.radial_v3
        h.attrs['selection_source_git_commit'] = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
        h.attrs['selection_binary_checksums'] = (binaries/'DETECTION_SHA256SUMS').read_text()
    detections = output/'detections'
    detections.mkdir()
    writer = digital_rf.DigitalMetadataWriter(str(detections), 3600, 600, 1_000_000, 1, 'det')
    fields = ('tx_idx', 'xhat', 'range', 'doppler', 'snr', 'beam')
    baseline = StrictDigitalMetadataReader(str(baseline_root)).read(start-2_000_000, end+2_000_000, fields)
    for key, payload in baseline.items():
        write_complete_record(writer, detections, key, payload)
    # Chronological frame order; lexicographic order would put frame 10 before 2.
    frames = sorted((cache/'evidence').glob('*-candidates.h5'), key=lambda p: tuple(map(int, p.name.split('-')[1:3])))
    for candidate in frames:
        stem = candidate.name.removesuffix('-candidates.h5')
        selected, merged = evidence/f'{stem}-selection.h5', evidence/f'{stem}-published.h5'
        (evidence/candidate.name).symlink_to(candidate)
        block_start = int(candidate.name.split('-')[1])
        subprocess.run([str(binaries/'select_sensitive-x86_64'), str(candidate), str(selected), '--short-arc-trial',*(['--radial-only'] if args.radial_v3 else [])], check=True, timeout=180)
        next_state=output/'encounters-next.h5'
        subprocess.run([str(binaries/'merge_sensitive-x86_64'), str(selected), str(detections), str(block_start), str(block_start+10_000_000), str(merged),*(['--encounters',str(output/'encounters.h5'),'--next-state',str(next_state)] if args.radial_v3 else [])], check=True, timeout=180)
        with h5py.File(merged) as h:
            for group in h.values():
                payload = {field: group[field][()] for field in group}
                write_complete_record(writer, detections, int(group.attrs.get('record_key',payload['tx_idx'][0])), payload)
        if args.radial_v3:next_state.replace(output/'encounters.h5')
    records = StrictDigitalMetadataReader(str(detections)).read(start-1_000_000, end, fields)
    keys = sorted(set(records)-set(baseline))
    with h5py.File(output/'summary.h5', 'x') as h:
        h['new_detection_keys'] = keys
        h.attrs['baseline_records'] = len(baseline)
        h.attrs['cached_frames'] = len(frames)
        h.attrs['physical_meteor_count_reviewed'] = False
    print(f'CACHED_TRIAL frames={len(frames)} baseline={len(baseline)} added_records={len(keys)} keys={keys}', flush=True)
    pc.detections_metadata_dir, pc.cut_metadata_dir = str(detections), str(output/'cut')
    write_progress(output/'cut-progress.h5', start-1_000_000)
    write_progress(output/'grouping-progress.h5', end+2_000_000)
    os.environ['PANSY_SENSITIVE_DETECTION'] = '1'
    cut_meteors.cut_block(checkpoint=output/'cut-progress.h5', grouping_checkpoint=output/'grouping-progress.h5', short_arc_trial=True)
    cuts = StrictDigitalMetadataReader(str(output/'cut')).read(start-1_000_000, end, ['c_tx_idx'])
    available = [key in cuts for key in keys]
    with h5py.File(output/'summary.h5', 'r+') as h:
        h['new_detection_has_cut'] = available
        h['cut_record_keys'] = sorted(cuts)
        h.attrs['all_new_detections_have_cuts'] = all(available)
    if not all(available):
        raise RuntimeError('trial has detections without downstream voltage cuts')
    print(f'CACHED_TRIAL_CUTS new_records={len(keys)} all_available={all(available)}', flush=True)


if __name__ == '__main__':
    main()
