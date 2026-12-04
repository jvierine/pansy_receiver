"""Compare production preselection and experimental weak-track selection offline.

Reads saved replay amplitudes only; never opens raw voltage, writes production
metadata, or modifies checkpoints. Missing phase observations are not invented.
"""
import argparse
import ctypes as ct
import hashlib
import json
from pathlib import Path
import sys
import time

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def load_observations(path):
    with h5py.File(path, 'r') as h:
        all_samples = h['sample_idx'][:]
        samples = h['phase_sample_idx'][:]
        if (all_samples.dtype.kind not in 'iu' or samples.dtype.kind not in 'iu'
                or np.any(all_samples < 0) or np.any(samples < 0)):
            raise ValueError('sample indices must be nonnegative integers')
        if np.any(np.diff(all_samples.astype(np.int64)) < 0):
            raise ValueError('saved observations must be time ordered')
        idx = np.searchsorted(all_samples, samples)
        if np.any(idx >= len(all_samples)) or not np.array_equal(all_samples[idx], samples):
            raise ValueError('phase samples must match saved observations exactly')
        arrays = [np.ascontiguousarray(samples, dtype=np.uint64),
                  np.ascontiguousarray(h['range_km'][:][idx], dtype=np.float32),
                  np.ascontiguousarray(h['doppler_m_s'][:][idx], dtype=np.float32),
                  np.ascontiguousarray(10.**(h['snr_db'][:][idx]/10.), dtype=np.float32)]
        amplitudes = np.ascontiguousarray(h['receiver_amplitudes'][:], dtype=np.complex64)
        source_count = len(all_samples)
    if len(samples) > 16384 or amplitudes.shape != (len(samples), 7):
        raise ValueError('invalid/beyond-limit phase observation shape')
    if any(not np.all(np.isfinite(a)) for a in [*arrays, amplitudes]):
        raise ValueError('non-finite replay observations')
    if np.any(arrays[1] <= 0) or np.any(arrays[3] <= 0) or np.any(abs(amplitudes) == 0):
        raise ValueError('invalid range, SNR, or receiver amplitude')
    return arrays, amplitudes, source_count


def production_mask(ranges, velocities, snr):
    """Mirror cluster_mf's SNR, Doppler and occupied-range gates, not raw TX quality.

    Replay amplitudes were previously extracted only for a subset of points.
    The histogram consequently cannot reconstruct unavailable observations.
    """
    keep = (snr > 7.) & (abs(velocities) > 3000.)
    edges = np.linspace(60., 140., 80)
    counts, _ = np.histogram(ranges[keep], edges)
    for left in edges[:-1][counts > 100]:
        keep &= (ranges > left+2.) | (ranges < left-2.)
    return keep


def native_group(library, name, arrays, amplitudes, keep):
    labels = np.full(len(arrays[0]), -1, dtype=np.int32)
    selected = [np.ascontiguousarray(a[keep]) for a in arrays]
    phase = np.ascontiguousarray(amplitudes[keep])
    if not len(phase):
        return labels, 0
    output = np.full(len(phase), -1, dtype=np.int32)
    function = getattr(library, name)
    function.argtypes = [ct.c_void_p]*5 + [ct.c_size_t, ct.c_double, ct.c_double, ct.c_void_p]
    function.restype = ct.c_int
    count = function(*[a.ctypes.data for a in selected], phase.ctypes.data,
                     len(phase), .65, .05, output.ctypes.data)
    if count < 0:
        raise RuntimeError(f'{name} failed ({count})')
    labels[keep] = output
    return labels, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('output', type=Path)
    suffix = 'dylib' if sys.platform == 'darwin' else 'so'
    parser.add_argument('--library', type=Path,
                        default=ROOT/f'meteor/consensus/target/release/libpansy_meteor_consensus.{suffix}')
    args = parser.parse_args()
    arrays, amplitudes, source_count = load_observations(args.input)
    library = ct.CDLL(str(args.library.resolve()))
    began = time.monotonic()
    old, n_old = native_group(library, 'pansy_consensus_phase', arrays, amplitudes,
                             production_mask(*arrays[1:]))
    new, n_new = native_group(library, 'pansy_consensus_phase_sensitive', arrays, amplitudes,
                             arrays[3] >= 2.)
    summary = dict(source_points=source_count, available_phase_points=len(old),
                   baseline_tracks=n_old, experimental_tracks=n_new,
                   baseline_assigned=int(np.count_nonzero(old >= 0)),
                   experimental_assigned=int(np.count_nonzero(new >= 0)),
                   added_points=int(np.count_nonzero((new >= 0) & (old < 0))),
                   removed_points=int(np.count_nonzero((new < 0) & (old >= 0))),
                   elapsed_s=time.monotonic()-began)
    with h5py.File(args.output, 'x') as out:
        for key, value in zip(('sample_idx', 'range_km', 'doppler_m_s'), arrays[:3]):
            out[key] = value
        out['snr_db'] = 10.*np.log10(arrays[3])
        out['receiver_amplitudes'] = amplitudes
        out['baseline_track_id'] = old
        out['experimental_track_id'] = new
        for key, value in summary.items():
            out.attrs[key] = value
        out.attrs['weak_seed_snr_db'] = 10.*np.log10(3.)
        out.attrs['grow_snr_db'] = 10.*np.log10(2.)
        out.attrs['weak_min_seed_points'] = 8
        out.attrs['weak_min_points'] = 12
        out.attrs['weak_min_duration_s'] = .12
        out.attrs['phase_coherence_min'] = .65
        out.attrs['phase_link_lag_s'] = .05
        out.attrs['profile'] = 'experimental-sensitive-v1-offline-only'
        out.attrs['source_replay'] = str(args.input.resolve())
        out.attrs['library'] = str(args.library.resolve())
        out.attrs['library_sha256'] = hashlib.sha256(args.library.read_bytes()).hexdigest()
        out.attrs['source_sha256'] = hashlib.sha256(args.input.read_bytes()).hexdigest()
        out.attrs['motion_range_allowance_km'] = .15
        out.attrs['motion_velocity_allowance_km_s'] = .75
        out.attrs['motion_mad_multiplier'] = 2.
        out.attrs['limitation'] = ('Previously selected phase observations only; not an unbiased '
                                  'sensitivity or PMSE false-alarm evaluation. No downstream fit test.')
    print(json.dumps(summary, sort_keys=True))


if __name__ == '__main__':
    main()
