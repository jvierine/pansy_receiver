"""Read-only check that native live recoveries reach ordinary voltage cuts."""
import argparse
from pathlib import Path
import sys
import h5py
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from meteor_metadata import StrictDigitalMetadataReader
from meteor_progress import read_progress


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--since', type=int, required=True, help='first Unix-microsecond sample to inspect')
    p.add_argument('--audit', type=Path, default=Path('/media/analysis/sensitive_detection'))
    p.add_argument('--cuts', default='/media/analysis/metadata/cut')
    a = p.parse_args()
    state = Path.home()/'.local/state/pansy_receiver'
    for name in ['mf_complete_v1.h5', 'cluster_phase_v1.h5', 'cut_complete_v1.h5', 'fit_complete_v1.h5']:
        print(f'PROGRESS {name} latest={read_progress(state/name)}')
    frontier = read_progress(state/'cut_complete_v1.h5')
    reader = StrictDigitalMetadataReader(a.cuts)
    keys = set()
    for path in sorted(a.audit.glob('sensitive-*-published.h5')):
        with h5py.File(path) as h:
            for name in h:
                sample = int(h[name].attrs.get('record_key',h[name]['tx_idx'][0]))
                if sample >= a.since:
                    keys.add(sample)
    cuts = []
    for sample in sorted(keys):
        records = reader.read(sample, sample, 'c_tx_idx')
        present = sample in records
        if present:
            cuts.append(sample)
        print(f'LIVE_RECOVERY sample={sample} cut_saved={present} cutter_completed={sample<frontier}')
    print(f'LIVE_SUMMARY additions={len(keys)} saved_cuts={len(cuts)}')
    if not cuts:
        raise SystemExit('No completed live recovery cut observed')


if __name__ == '__main__':
    main()
