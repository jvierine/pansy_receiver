"""Reuse recorded weather rows and Earth orientation for offline hourly jobs."""
import argparse
import datetime as dt
from pathlib import Path
import shutil
import h5py
import numpy as np
from .atmosphere import build_profile
from .stations import TIBET_MST


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path);p.add_argument("previous_run",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    weather={};eop=[]
    for path in sorted(a.previous_run.glob("batches/*/atmosphere.h5")):
        with h5py.File(path) as h:
            date=dt.datetime.fromisoformat(h.attrs["utc"]).date().isoformat()
            weather.setdefault(date,path)
    for path in sorted(a.previous_run.glob("batches/*/earth_orientation.h5")):
        with h5py.File(path) as h:
            eop.append((path,float(np.min(h["MJD"])),float(np.max(h["MJD"]))))
    a.output.mkdir(parents=True)
    for group in sorted((a.inputs/"hourly").iterdir()):
        with h5py.File(group/"index.h5") as h:name=sorted(h["events"])[0]
        with h5py.File(group/"cuts"/(name+".h5")) as h:
            epoch=float(np.asarray(h["ipp_start_time_us"]).reshape(-1)[0])/1e6
        date=dt.datetime.fromtimestamp(epoch,dt.timezone.utc).date().isoformat()
        reference=weather[date]
        mjd=epoch/86400.+40587.
        orientation=next(path for path,lo,hi in eop if lo<mjd-1 and hi>mjd+1)
        out=a.output/group.name;out.mkdir()
        build_profile(TIBET_MST,epoch,out/"atmosphere.h5",weather_from=reference)
        shutil.copy2(orientation,out/"earth_orientation.h5")
        print("CACHED",group.name,"weather_date",date,flush=True)


if __name__=="__main__":main()
