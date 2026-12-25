"""Publish read-only mesomode and fitted-meteor display data."""
import argparse
from pathlib import Path
import subprocess
import time

import h5py
import numpy as np

from monitor.publish import atomic_json, metadata_rows

CYCLE_US = 32_000


def completed_mode(metadata, state):
    frontiers = []
    for name in ("mf_complete_v1", "cluster_phase_v1"):
        with h5py.File(state / f"{name}.h5", "r") as handle:
            frontiers.append(int(handle["latest"][()]))
    ready = min(frontiers[0], frontiers[1] - 2_000_000)
    end_hour = ready // 3_600_000_000
    for hour in range(end_hour, end_hour - 25, -1):
        lo = max(hour * 3600, ready / 1e6 - 86400)
        hi = min((hour + 1) * 3600, ready / 1e6)
        if lo > hi:
            break
        rows = metadata_rows(metadata / "mesomode", lo, hi, ("start", "end"), strict=True)
        for _, row in reversed(list(rows)):
            start = int(np.asarray(row["start"]).item())
            stop = int(np.asarray(row["end"]).item()) + CYCLE_US
            if start < stop <= ready:
                return start, stop
    raise RuntimeError("No closed and processed mesomode in the last 24 hours of search")


def mode_packet(metadata, start, stop):
    # Keep the packet and browser field bounded even for unusually long modes.
    width = max(100_000, (stop - start + 1199) // 1200)
    nt = (stop - start + width - 1) // width
    range_lo, range_step, nr = 60., 0.6, 134
    floor = 5.
    peaks = np.full((5, nr, nt), floor, dtype=np.float32)
    coverage = np.zeros((5, nt), dtype=np.uint32)
    fields = ("tx_idxs", "max_range", "max_snr", "beam_pos_idx", "tx_pwr")
    for _, row in metadata_rows(metadata / "mf", (start - CYCLE_US) / 1e6,
                                stop / 1e6, fields, strict=True):
        t, r, snr, beam, power = (np.ravel(row[field]) for field in fields)
        if not np.all(np.isfinite(power) & (power > 1e9)):
            continue
        inside = (t >= start) & (t < stop)
        beam = beam[inside].astype(np.intp) % 5
        col = ((t[inside].astype(np.int64) - start) // width).astype(np.intp)
        np.add.at(coverage, (beam, col), 1)
        r, snr = r[inside], snr[inside]
        good = (r >= range_lo) & (r < range_lo + nr * range_step) & np.isfinite(snr) & (snr > -1)
        row_idx = ((r[good] - range_lo) / range_step).astype(np.intp)
        np.maximum.at(peaks, (beam[good], row_idx, col[good]), 10 * np.log10(1 + snr[good]))
    beams = []
    for beam in range(5):
        r, c = np.where(peaks[beam] > floor)
        values = np.round(peaks[beam, r, c].astype(float), 1)
        beams.append(dict(beam=beam, coverage=coverage[beam].tolist(),
                          cells=list(zip(c.tolist(), r.tolist(), values.tolist()))))
    detections = []
    for _, row in metadata_rows(metadata / "detections", (start - 30_000_000) / 1e6,
                                stop / 1e6, ("tx_idx", "range", "beam"), strict=True):
        t, r, beam = (np.ravel(row[field]) for field in ("tx_idx", "range", "beam"))
        valid = (t >= start) & (t < stop) & np.isfinite(r)
        if np.any(valid):
            detections.append(np.column_stack(((t[valid] - start) / 3.6e9, r[valid],
                                               beam[valid] % 5)).round(8).tolist())
    return dict(schema="pansy_mesomode_meteors_v1", epoch_unix_s=start / 1e6, end_unix_s=stop / 1e6,
                x=[min(i * width, stop - start) / 3.6e9 for i in range(nt + 1)],
                y=[range_lo + i * range_step for i in range(nr + 1)],
                beams=beams, published_tracks=detections, display_floor_db=floor)


def positions_packet(metadata, now):
    start = now - 86400
    points = []
    for _, row in metadata_rows(metadata / "simple_meteor_fit", start, now, ("r0",), strict=True):
        east, north, _ = np.ravel(row["r0"])
        if np.isfinite(east) and np.isfinite(north):
            points.append([round(float(east), 2), round(float(north), 2)])
    return dict(start_unix_s=start, end_unix_s=now, points=points)


def publish(metadata, state, output, destination):
    now = time.time()
    errors = []

    def transfer(name, packet):
        path = output / name
        atomic_json(path, packet)
        # The public SMB share rejects Unix permission and timestamp changes.
        subprocess.run(["rsync", "-rz", "--checksum", "--bwlimit=1", "--timeout=90", str(path),
                        destination], check=True, timeout=210)

    try:
        stamp = output / "positions.json"
        if not stamp.exists() or now - stamp.stat().st_mtime >= 600:
            transfer("positions.json", positions_packet(metadata, now))
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        stamp.unlink(missing_ok=True)
        errors.append(f"Positions: {exc}")

    try:
        start, stop = completed_mode(metadata, state)
        marker = output / "latest-mesomode"
        key = f"{start}:{stop}"
        if not marker.exists() or marker.read_text() != key:
            transfer("mesomode.json", mode_packet(metadata, start, stop))
            marker.write_text(key)
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        errors.append(f"Mesomode: {exc}")

    if errors:
        raise RuntimeError("; ".join(errors))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", type=Path, default=Path("/media/analysis/metadata"))
    parser.add_argument("--state", type=Path, default=Path.home() / ".local/state/pansy_receiver")
    parser.add_argument("--output", type=Path, default=Path.home() / ".local/state/pansy-meteor-views")
    parser.add_argument("--destination", default="j@juha.no:/var/www/html/pansy/detection/")
    args = parser.parse_args()
    publish(args.metadata, args.state, args.output, args.destination)
