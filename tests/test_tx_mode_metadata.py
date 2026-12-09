import errno
import tempfile
import subprocess
import sys
import os
from pathlib import Path
from unittest.mock import patch

import digital_rf
import h5py
import numpy as np
import pytest

from meteor_metadata import StrictDigitalMetadataReader
from tx_mode_metadata import write_mode_records


def test_partial_batch_lock_retry_is_idempotent():
    with tempfile.TemporaryDirectory() as root:
        writer = digital_rf.DigitalMetadataWriter(root, 3600, 60, 1_000_000, 1, "tx")
        original = writer.write
        calls = []

        def interrupted(samples, payload):
            calls.append(list(samples))
            if len(calls) == 1:
                original(samples[:1], {"id": payload["id"][:1]})
                raise BlockingIOError(errno.EAGAIN, "unable to lock file")
            original(samples, payload)

        writer.write = interrupted
        with patch("tx_mode_metadata.time.sleep"):
            write_mode_records(writer, root, [1, 60_000_001], 1)
            # A restart replay is also safe; conflicting IDs are not overwritten.
            write_mode_records(writer, root, [1, 60_000_001], 1)
        rows = StrictDigitalMetadataReader(root).read(1, 60_000_001)
        assert list(rows) == [1, 60_000_001]
        assert calls[1] == [60_000_001]
        with pytest.raises(ValueError, match="Conflicting TX"):
            with patch("tx_mode_metadata.time.sleep"):
                write_mode_records(writer, root, [1], 3)


def test_other_io_errors_and_retry_exhaustion_fail_closed():
    class Broken:
        def __init__(self, error):
            self.error = error
        def write(self, *args):
            raise self.error

    for error in (OSError(errno.ENOSPC, "disk full"), BlockingIOError(errno.EAGAIN, "unable to lock file")):
        with pytest.raises(OSError) as exc:
            write_mode_records(Broken(error), "unused", np.array([1]), 1, timeout=0)
        assert exc.value is error


def test_real_hdf5_reader_lock_is_retried():
    if os.environ.get("PANSY_TX_LOCK_TEST_CHILD") != "1":
        # Old workstation Digital RF disables locks globally on import. Start
        # HDF5 with locks enabled before importing that version, like Syowa.
        env = dict(os.environ, HDF5_USE_FILE_LOCKING="TRUE", PANSY_TX_LOCK_TEST_CHILD="1")
        subprocess.run(
            [sys.executable, "-c", "import h5py,tempfile,runpy,sys; t=tempfile.TemporaryFile(); f=h5py.File(t,'w'); f.close(); runpy.run_path(sys.argv[1])['test_real_hdf5_reader_lock_is_retried']()", __file__],
            env=env, check=True, timeout=15,
        )
        return
    with tempfile.TemporaryDirectory() as root:
        writer = digital_rf.DigitalMetadataWriter(root, 3600, 60, 1_000_000, 1, "tx")
        writer.write([1], {"id": np.array([1], dtype=np.uint8)})
        path = next(Path(root).glob("*/*.h5"))
        original = writer.write

        def serial_driver_write(*args):
            # Syowa's Digital RF opens with the normal HDF5 file driver.
            # Some newer builds use core, so exercise that deployed open here.
            with h5py.File(path, "a", locking=True):
                pass
            original(*args)

        writer.write = serial_driver_write
        child = subprocess.Popen(
            [sys.executable, "-c", "import h5py,sys; f=h5py.File(sys.argv[1],'r',locking=True); print('locked',flush=True); sys.stdin.readline(); f.close()", str(path)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
            env=dict(os.environ, HDF5_USE_FILE_LOCKING="TRUE"),
        )
        try:
            assert child.stdout.readline().strip() == "locked"
            with patch("tx_mode_metadata.time.sleep", side_effect=lambda _: child.communicate("release\n", timeout=5)) as retry:
                write_mode_records(writer, root, [2], 1)
            assert retry.call_count == 1
            assert list(StrictDigitalMetadataReader(root).read(1, 2)) == [1, 2]
        finally:
            if child.poll() is None:
                child.kill()
                child.wait()
