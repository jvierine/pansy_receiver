"""Bounded end-to-end replay into separate detection and cut metadata.

Python orchestrates and copies records; native binaries perform detection.
Production metadata, checkpoints and services are never written by this test.
"""
import argparse
import os
from pathlib import Path
import sys
import shutil
import subprocess
import digital_rf
import h5py
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from meteor_metadata import StrictDigitalMetadataReader, write_complete_record
from meteor_progress import write_progress
from meteor_sensitive_grouping import supplement
import cluster_mf
import cut_meteors
import pansy_config as pc


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--start', required=True, type=int, help='UTC Unix seconds')
    p.add_argument('--seconds', type=int, default=300)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--exhaustive', action='store_true', help='offline raw replay of every acquired interval, bypassing the live trigger')
    p.add_argument('--unseen-trigger', action='store_true', help='isolated comparison: replay moving proposals absent from existing detections regardless of brightness')
    p.add_argument('--short-arc-trial', action='store_true', help='isolated stricter range/phase checks for short strong-seed radial proposals')
    p.add_argument('--radial-v3',action='store_true',help='isolated radial short-arc profile with persistent phase-aware encounter identity')
    p.add_argument('--resume',action='store_true',help='resume the same fixed input with identical native binaries and calibration')
    a = p.parse_args()
    if a.exhaustive and a.unseen_trigger:
        p.error('choose exhaustive or unseen triggering')
    if a.start % 10 or not 0 < a.seconds <= 300 or a.seconds % 10:
        p.error('use ten-second aligned windows, at most five minutes')
    root = a.output.resolve()
    if (root.exists() and not a.resume) or root == Path('/media/analysis/metadata') or Path('/media/analysis/metadata') in root.parents:
        p.error('output must be a new validation directory outside production metadata')
    if a.resume and not (root/'comparison_manifest.h5').exists():p.error('resume requires an existing frozen comparison manifest')
    root.mkdir(parents=True,exist_ok=a.resume)
    start, end = a.start*1_000_000, (a.start+a.seconds)*1_000_000
    os.environ['PANSY_SENSITIVE_SOURCE_ROOT'] = str(ROOT)
    binary_root = Path(os.environ.get('PANSY_SENSITIVE_BIN_DIR', ROOT/'replay-bin'))
    calibration = root/'calibration'
    calibration.mkdir(exist_ok=a.resume)
    calibration_files = [ROOT/'data/mesocal.h5', *[ROOT/f'data/phases{i}.h5' for i in range(5)]]
    if a.resume:
        with h5py.File(root/'comparison_manifest.h5') as h:
            assert int(h.attrs['start_sample'])==start and int(h.attrs['end_sample_exclusive'])==end,'resume interval changed'
            assert bool(h.attrs['radial_v3'])==a.radial_v3 and bool(h.attrs['exhaustive_replay'])==a.exhaustive,'resume profile changed'
            assert h.attrs['binary_checksums']==(binary_root/'DETECTION_SHA256SUMS').read_text(),'resume native binaries changed'
            assert h.attrs['calibration_checksums']==subprocess.check_output(['sha256sum',*map(str,calibration_files)],text=True),'resume calibration changed'
    else:
        for file in calibration_files:shutil.copyfile(file, calibration/file.name)
    with h5py.File(root/'comparison_manifest.h5', 'a' if a.resume else 'x') as h:
        if a.resume:h.attrs['resumed_io_source_git_commit']=subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD'],text=True).strip()
        h.attrs['start_sample'] = start
        h.attrs['end_sample_exclusive'] = end
        h.attrs['exhaustive_replay'] = a.exhaustive
        h.attrs['unseen_trigger'] = a.unseen_trigger
        h.attrs['short_arc_trial'] = a.short_arc_trial
        h.attrs['radial_v3'] = a.radial_v3
        h.attrs['raw_root'] = pc.raw_voltage_dir
        h.attrs['mf_root'] = pc.mf_metadata_dir
        h.attrs['baseline_metadata_root'] = pc.detections_metadata_dir
        h.attrs['source_git_commit'] = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
        h.attrs['binary_checksums'] = (binary_root/'DETECTION_SHA256SUMS').read_text()
        h.attrs['calibration_checksums'] = subprocess.check_output(['sha256sum', *map(str, calibration_files)], text=True)
    detections, cuts = root/'detections', root/'cut'
    detections.mkdir(exist_ok=a.resume)
    writer = digital_rf.DigitalMetadataWriter(str(detections), 3600, 600, 1_000_000, 1, 'det')
    fields = ('tx_idx', 'xhat', 'range', 'doppler', 'snr', 'beam')
    source = StrictDigitalMetadataReader(pc.detections_metadata_dir)
    baseline = source.read(start-2_000_000, end+2_000_000, fields)
    for key, payload in baseline.items():
        write_complete_record(writer, detections, key, payload)
    mf = StrictDigitalMetadataReader(pc.mf_metadata_dir)
    os.environ['PANSY_SENSITIVE_AUDIT_ROOT'] = str(root/'evidence')
    for i0 in range(start, end, 10_000_000):
        _, t, r, v, s, _ = cluster_mf.read_mf_output(mf, i0-1_032_000, i0+10_000_000, snr_threshold=2)
        supplement(t, r, v, s, i0, i0+10_000_000, writer, detections, exhaustive=a.exhaustive, unseen_trigger=a.unseen_trigger, short_arc_trial=a.short_arc_trial,radial_v3=a.radial_v3)
    reader = StrictDigitalMetadataReader(str(detections))
    records = reader.read(start-1_000_000, end, fields)
    new_keys = sorted(set(records)-set(baseline))
    with h5py.File(root/'summary.h5', 'x') as h:
        h['new_detection_keys'] = new_keys
        h.attrs['baseline_records'] = len(baseline)
        h.attrs['exhaustive_replay'] = a.exhaustive
        h.attrs['unseen_trigger'] = a.unseen_trigger
        h.attrs['short_arc_trial'] = a.short_arc_trial
    print(f'VALIDATION_DETECTIONS baseline={len(baseline)} new={len(new_keys)} keys={new_keys}', flush=True)
    if not new_keys:
        raise RuntimeError('no newly recovered tracks; improvement not established')
    pc.detections_metadata_dir, pc.cut_metadata_dir = str(detections), str(cuts)
    write_progress(root/'cut-progress.h5', start-1_000_000)
    write_progress(root/'grouping-progress.h5', end+2_000_000)
    # Match the completion lag used when the supplemental detector is enabled.
    os.environ['PANSY_SENSITIVE_DETECTION'] = '1'
    cut_meteors.cut_block(checkpoint=root/'cut-progress.h5', grouping_checkpoint=root/'grouping-progress.h5', short_arc_trial=a.short_arc_trial or a.radial_v3)
    cut_reader = StrictDigitalMetadataReader(str(cuts))
    cut_records = cut_reader.read(start-1_000_000, end, 'c_tx_idx')
    recovered_cuts = [key for key in new_keys if key in cut_records]
    with h5py.File(root/'summary.h5', 'a') as h:
        h['new_cut_keys'] = recovered_cuts
    print(f'VALIDATION_CUTS new_detections={len(new_keys)} new_cuts={len(recovered_cuts)} keys={recovered_cuts}', flush=True)
    if not recovered_cuts:
        raise RuntimeError('new detections did not reach voltage cuts')


if __name__ == '__main__':
    main()
