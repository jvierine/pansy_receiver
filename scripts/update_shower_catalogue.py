"""Regenerate the monitor snapshot with jvierine/iau_meteor_showers installed."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlretrieve

import iau_meteor_showers as ims

BASE = "https://www.ta3.sk/IAUC22DB/MDC2022/Etc/"
OUTPUT = Path(__file__).resolve().parents[1] / "web/iau_showers.json"


def number(value):
    return value if value == value else None


def catalogue(path, established):
    rows = ims.load_showers(path)
    if not rows or any(r.status != int(established) for r in rows):
        raise ValueError(f"Unexpected IAU list in {path}")
    return [[r.code, r.name, number(r.solar_longitude_begin_deg),
             number(r.solar_longitude_end_deg), number(r.solar_longitude_peak_deg),
             r.radiant_solar_ecliptic_lon_deg, r.radiant_ecliptic_lat_deg] for r in rows]


if __name__ == "__main__":
    data = {}
    with TemporaryDirectory() as tmp:
        for key in ("established", "working"):
            path = Path(tmp) / f"stream{key}data2026.txt"
            urlretrieve(BASE + path.name, path)
            data[key] = catalogue(path, key == "established")
    OUTPUT.write_text(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")
