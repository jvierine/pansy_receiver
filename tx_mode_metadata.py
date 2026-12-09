"""Retry transient TX metadata contention without skipping input or duplicates."""
import errno
import time

import numpy as np

from meteor_metadata import StrictDigitalMetadataReader


def write_mode_records(writer, root, samples, mode_id, *, timeout=15.0):
    samples = np.unique(np.asarray(samples, dtype=np.int64))
    if not samples.size:
        return
    pending = samples
    deadline = time.monotonic() + timeout
    verify = False
    while True:
        try:
            if verify:
                # A batch may have committed earlier files before a later file
                # was locked. Verify those rows rather than rewriting them.
                rows = StrictDigitalMetadataReader(str(root)).read(
                    int(samples[0]), int(samples[-1])
                )
                remaining = []
                for sample in samples:
                    row = rows.get(int(sample))
                    if row is None:
                        remaining.append(sample)
                    elif "id" not in row or int(row["id"]) != mode_id:
                        raise ValueError(f"Conflicting TX mode metadata at {sample}")
                pending = np.asarray(remaining, dtype=np.int64)
            if pending.size:
                writer.write(pending, {"id": np.full(pending.size, mode_id, dtype=np.uint8)})
            return
        except OSError as exc:
            transient = exc.errno in (errno.EAGAIN, errno.EACCES) and "lock" in str(exc).lower()
            duplicate = "already in data" in str(exc)
            if not (transient or duplicate) or time.monotonic() >= deadline:
                raise
            if not verify:
                print("TX metadata contention; retrying verified batch without advancing checkpoint", flush=True)
            verify = True
            time.sleep(min(0.1, max(0, deadline - time.monotonic())))
