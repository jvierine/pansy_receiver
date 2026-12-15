"""Index received MATLAB cuts for the existing Tibet analysis, without redetection."""
import argparse
import datetime as dt
from collections import defaultdict
from pathlib import Path
import zlib
import h5py
import numpy as np
from scipy.io import loadmat
from .measurements import load_tibet_cut, C


def uv(alpha, beta, frequency):
    signed = lambda value: (int(value) + 32768) % 65536 - 32768
    return np.array([-signed(alpha) / 65536 * C / frequency / 2.1,
                     -signed(beta) / 65536 * C / frequency / 3.637])


def create_group(root, records, geometry, centre):
    root.mkdir()
    (root / "cuts").mkdir()
    with h5py.File(root / "geometry.h5", "w") as h:
        for k, v in geometry.items():
            h[k] = v
        h["search_centre_uv"] = centre
        h.attrs.update(response_extent_deg=20.0, response_grid_size=535,
                       horizontal_bound_km=60.0,
                       steering_status="inferred from signed header phase increments; hardware sign and geographic orientation unconfirmed")
    with h5py.File(root / "index.h5", "w") as idx, h5py.File(root / "catalogue.h5", "w") as cat:
        ie, ce = idx.create_group("events"), cat.create_group("events")
        for record in records:
            name, path = record["name"], record["path"]
            (root / "cuts" / (name + ".h5")).symlink_to(path)
            ig, cg = ie.create_group(name), ce.create_group(name)
            ig.attrs["source_path"] = str(path)
            with h5py.File(path) as h:
                d = h["detections"]
                for k in ["pulse_index", "tx_time_us", "delay_samples", "doppler_bin", "doppler_hz", "detector_excess_over_median_db", "strongest_full_array_rx"]:
                    cg[k] = np.asarray(d[k]).reshape(-1)
                cg["matched_amplitude_re_im"] = np.concatenate([
                    d["full_array_matched_amplitude_re_im"][:], d["matched_amplitude_re_im"][:]], axis=1)
                cg["noise_power"] = np.concatenate([d["full_array_noise_power"][:], d["noise_power"][:]], axis=1)
                cg["range_km_nominal"] = np.asarray(d["delay_samples"]).reshape(-1) * C / (2 * record["fs"] * 1000)
                cg["calibration_eligible"] = np.uint8(record["head_like"] and record["tx"] == (0, 0))
                cg.attrs["source_path"] = str(path)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--pilot-source", action="append", default=[])
    a = p.parse_args()
    if a.output.exists():
        raise FileExistsError(a.output)
    a.output.mkdir(parents=True)
    records, errors, checksums, metadata_errors = [], [], {}, []
    geometry = None
    signatures = set()
    for path in sorted(a.input.rglob("event_*.h5")):
        path = path.resolve()
        try:
            if path.parent not in checksums:
                checksums[path.parent] = {}
                try:
                    c = loadmat(str(path.parent / "catalogue.mat"), simplify_cells=True)["result"]
                    files = np.atleast_1d(c.get("event_files", [])).reshape(-1)
                    sums = np.atleast_1d(c.get("event_checksums", [])).reshape(-1)
                    checksums[path.parent] = dict(zip(map(str, files), map(int, sums)))
                except Exception as exc:
                    metadata_errors.append((str(path.parent),str(exc)))
            expected = checksums[path.parent].get(path.name)
            checksum = zlib.adler32(path.read_bytes()) & 0xffffffff
            if expected is not None and checksum != expected:
                raise ValueError(f"writer checksum mismatch: expected {expected}, received {checksum}")
            cut = load_tibet_cut(path)
            d = cut["detections"]
            n = len(d["pulse_index"])
            if n < 2 or not np.all(np.diff(d["tx_time_us"]) > 0):
                raise ValueError("invalid detection timing")
            rows = np.searchsorted(cut["pulse"], d["pulse_index"])
            if np.any(rows >= len(cut["pulse"])) or not np.array_equal(cut["pulse"][rows], d["pulse_index"]):
                raise ValueError("detection pulse absent from cut")
            tx = set(zip(cut["tx_alpha"], cut["tx_beta"]))
            if len(tx) != 1:
                raise ValueError("within-cut transmit pointing changes require separate segments")
            tx = tuple(map(int, next(iter(tx))))
            t = (d["tx_time_us"].astype(np.int64) - int(d["tx_time_us"][0])) / 1e6
            r = d["delay_samples"] * C / (2 * cut["fs"])
            speed = -np.median(d["doppler_hz"]) * C / cut["frequency"] / 2
            slope = np.polyfit(t, r, 1)[0]
            # Used only to select a moving-meteor calibration ensemble and
            # prioritize work; every readable candidate remains in the index.
            head_like = bool(n >= 8 and 10000 < abs(speed) < 85000 and abs(slope - speed) < 10000)
            with h5py.File(path) as h:
                header = np.asarray(h["raw_header"]).tobytes()
                alpha = np.frombuffer(header, "<u2", 15, 428)[5:]
                beta = np.frombuffer(header, "<u2", 15, 468)[5:]
                phase = np.frombuffer(header, "<u2", 15, 508)[5:]
                amplitude = np.frombuffer(header, "<u2", 15, 548)[5:]
                signatures.add(tuple(np.r_[alpha, beta, phase, amplitude]))
                if geometry is None:
                    g = h["geometry"]
                    xy = np.asarray(g["xy_m"]).T
                    xy -= (xy.max(axis=0) + xy.min(axis=0)) / 2
                    geometry = dict(xy_m=xy, membership=np.asarray(g["membership"]).T,
                                    provisional_active_mask=np.asarray(g["provisional_active_mask"]).reshape(-1),
                                    receive_steering_uv=np.array([uv(x, y, cut["frequency"]) for x, y in zip(alpha, beta)]))
                else:
                    np.testing.assert_array_equal(np.asarray(h["geometry/membership"]).T, geometry["membership"])
            records.append(dict(name=f"event_{len(records):05d}", path=path, tx=tx, fs=cut["fs"],
                                frequency=cut["frequency"], head_like=head_like, points=n,
                                first_time_us=int(d["tx_time_us"][0]),
                                median_radial_velocity_mps=speed, coarse_range_rate_mps=slope,
                                expected_adler32=expected, received_adler32=checksum))
        except Exception as exc:
            errors.append((str(path), f"{type(exc).__name__}: {exc}"))
            print("IMPORT_ERROR", path, exc, flush=True)
    if len(signatures) != 1:
        raise ValueError(f"{len(signatures)} receive configurations; split calibration groups first")
    with h5py.File(a.output / "inventory.h5", "w") as h:
        events = h.create_group("events")
        for record in records:
            g = events.create_group(record["name"])
            for k, v in record.items():
                if k == "path":
                    g.attrs[k] = str(v)
                elif k != "name" and v is not None:
                    g[k] = v
        bad = h.create_group("errors")
        for i, (path, reason) in enumerate(errors):
            g = bad.create_group(str(i)); g.attrs.update(path=path, reason=reason)
        missing=h.create_group("catalogue_metadata_errors")
        for i,(path,reason) in enumerate(metadata_errors):
            missing.create_group(str(i)).attrs.update(path=path,reason=reason)
        h.attrs.update(readable_events=len(records), unreadable_events=len(errors),
                       purpose="format adapter and work inventory; no redetection; original voltages untouched")
    groups = defaultdict(list)
    for r in records:
        groups[r["tx"]].append(r)
    create_group(a.output / "calibration", records, geometry, [0., 0.])
    for tx, rows in groups.items():
        create_group(a.output / f"beam_{tx[0]}_{tx[1]}", rows, geometry, uv(*tx, rows[0]["frequency"]))
    hourly=defaultdict(list)
    for record in records:
        hour=dt.datetime.fromtimestamp(record["first_time_us"]/1e6,dt.timezone.utc).strftime("%Y%m%dT%H")
        hourly[(hour,record["tx"])].append(record)
    (a.output/"hourly").mkdir()
    for (hour,tx),rows in hourly.items():
        create_group(a.output/"hourly"/f"{hour}_beam_{tx[0]}_{tx[1]}",rows,geometry,uv(*tx,rows[0]["frequency"]))
    pilot = [r for r in records if any(s in str(r["path"]) for s in a.pilot_source)]
    if pilot:
        if len({r["tx"] for r in pilot}) != 1:
            raise ValueError("pilot sources must share one transmit pointing")
        create_group(a.output / "pilot", pilot, geometry, uv(*pilot[0]["tx"], pilot[0]["frequency"]))
    print("IMPORTED", len(records), "unreadable", len(errors), "pointings", {str(k): len(v) for k, v in groups.items()}, flush=True)


if __name__ == "__main__":
    main()
