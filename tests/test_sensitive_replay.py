"""Guard replay alignment and the production preselection comparison."""
import h5py
import numpy as np
import pytest
from meteor.consensus.replay_sensitive import load_observations, production_mask


def fixture(path, phase_samples=(100, 300)):
    with h5py.File(path, 'w') as h:
        h['sample_idx'] = [100, 200, 300]
        h['phase_sample_idx'] = phase_samples
        h['range_km'] = [80., 81., 82.]
        h['doppler_m_s'] = [-4000., -5000., -6000.]
        h['snr_db'] = [5., 10., 15.]
        h['receiver_amplitudes'] = np.ones((len(phase_samples), 7), dtype=np.complex64)


def test_saved_phase_subset_is_exactly_aligned(tmp_path):
    path = tmp_path/'replay.h5'
    fixture(path)
    arrays, amp, count = load_observations(path)
    np.testing.assert_array_equal(arrays[0], [100, 300])
    np.testing.assert_array_equal(arrays[1], [80., 82.])
    np.testing.assert_allclose(10.*np.log10(arrays[3]), [5., 15.])
    assert count == 3 and amp.shape == (2, 7)


@pytest.mark.parametrize('samples', [(100, 250), (100, 400), (-1, 300), (100., 300.5)])
def test_missing_or_invalid_phase_indices_fail_closed(tmp_path, samples):
    path = tmp_path/'replay.h5'
    fixture(path, samples)
    with pytest.raises(ValueError):
        load_observations(path)


def test_nonfinite_phase_fails_closed(tmp_path):
    path = tmp_path/'replay.h5'
    fixture(path)
    with h5py.File(path, 'r+') as h:
        h['receiver_amplitudes'][0, 1] = complex(np.nan, 0)
    with pytest.raises(ValueError, match='non-finite'):
        load_observations(path)


def test_legacy_occupied_range_gate_discards_even_fast_candidates():
    ranges = np.r_[np.full(101, 85.), 85.5, 100., 110., 120.]
    velocities = np.r_[np.full(101, -4000.), -20000., -20000., -20000., -100.]
    snr = np.r_[np.full(103, 20.), 3.5, 20.]
    keep = production_mask(ranges, velocities, snr)
    assert not keep[:102].any()  # moving candidate near layer is discarded too
    assert keep[102]
    assert not keep[103]  # weak point is removed before consensus
    assert not keep[104]  # low Doppler is removed before consensus
