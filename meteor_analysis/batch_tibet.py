"""Batch orchestration for the existing Tibet runner; no detector or fit logic."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import h5py
import numpy as np
from .atmosphere import build_profile, URL as WEATHER_URL
from .coordinates import configure_eop
from .stations import TIBET_MST


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--native",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--radius-points",type=int,default=31,
                   help="Initial radius grid; 31 reproduces the original Tibet atlas configuration")
    p.add_argument("--environment-cache",type=Path)
    p.add_argument("--reuse-batches",type=Path,
                   help="Reuse successful closed batches from an earlier run; failed jobs get new output files")
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    a.output.mkdir(parents=True)
    (a.output/"logs").mkdir();(a.output/"batches").mkdir()
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    def run(command,log):
        with open(log,"w") as stream:
            return subprocess.run(command,stdout=stream,stderr=subprocess.STDOUT,env=env).returncode
    calibration=a.inputs/"calibration"
    cal=calibration/"phasecal_boresight_provisional.h5"
    if not cal.exists():
        subprocess.run([str(a.native),"calibrate-catalogue",str(calibration)],check=True,env=env)
    beams=sorted(a.inputs.glob("beam_*"))
    def image(beam):
        shutil.copy2(cal,beam/cal.name)
        if (beam/"interferometry_provisional.h5").exists():return
        status=run([str(a.native),"image",str(beam),str(beam/"geometry.h5")],a.output/"logs"/(beam.name+"_image.log"))
        if status:raise RuntimeError(f"imaging {beam.name}: exit {status}")
        print("IMAGED",beam.name,flush=True)
    with ThreadPoolExecutor(max_workers=min(3,a.jobs)) as pool:
        list(pool.map(image,beams))
    jobs=sorted((a.inputs/"hourly").iterdir())
    if a.environment_cache is None:
        def download(url):
            for attempt in range(3):
                try:return urllib.request.urlopen(url,timeout=60).read()
                except OSError:
                    if attempt==2:raise
                    time.sleep(2**attempt)
        weather=download(WEATHER_URL)
        orientation=download("https://celestrak.org/SpaceData/EOP-All.csv")
        a.environment_cache=a.output/"environment"
        a.environment_cache.mkdir()
        with h5py.File(a.environment_cache/"source_tables.h5","w") as h:
            h.create_dataset("space_weather",data=np.frombuffer(weather,np.uint8),compression="gzip",shuffle=True)
            h.create_dataset("earth_orientation",data=np.frombuffer(orientation,np.uint8),compression="gzip",shuffle=True)
        for group in jobs:
            with h5py.File(group/"index.h5") as h:name=sorted(h["events"])[0]
            with h5py.File(group/"cuts"/(name+".h5")) as h:
                epoch=float(np.asarray(h["ipp_start_time_us"]).reshape(-1)[0])/1e6
            cache=a.environment_cache/group.name;cache.mkdir()
            build_profile(TIBET_MST,epoch,cache/"atmosphere.h5",weather_payload=weather)
            configure_eop(epoch,cache/"earth_orientation.h5",payload=orientation)
            print("ENVIRONMENT",group.name,flush=True)
    reuse={}
    if a.reuse_batches:
        with h5py.File(a.reuse_batches/"batch_status.h5") as h:
            reuse={name:(a.reuse_batches/g.attrs["output_relative"] if "output_relative" in g.attrs else Path(g.attrs["output"])) for name,g in h.items() if g.attrs["exit_code"]==0}
    def analyze(group):
        if group.name in reuse:
            old=reuse[group.name]
            with h5py.File(old/"catalogue.h5") as h:
                if not h.attrs.get("complete",False):raise ValueError("incomplete reused batch")
            files=sorted((old/"events").glob("*.h5"))
            if files:
                with h5py.File(files[0]) as h:
                    radius=h["profile_with_pulse_phase/radius_m"][:]
                    if not np.all([np.any(np.isclose(r,radius,rtol=1e-12,atol=1e-16)) for r in np.geomspace(1e-6,0.1,a.radius_points)]):
                        raise ValueError("reused radius grid does not match requested configuration")
            copied=a.output/"batches"/group.name
            shutil.copytree(old,copied)
            print("REUSED",group.name,flush=True)
            return group,copied,0
        beam=a.inputs/("beam_"+group.name.split("_beam_")[1])
        out=a.output/"batches"/group.name
        command=[sys.executable,"-u","-m","meteor_analysis.tibet",str(group),"--run",str(beam),
                 "--geometry",str(beam/"geometry.h5"),"--output",str(out),"--workers",str(a.workers),
                 "--radius-points",str(a.radius_points)]
        if a.environment_cache:
            command += ["--environment-from",str(a.environment_cache/group.name)]
        status=run(command,a.output/"logs"/(group.name+".log"))
        print("BATCH",group.name,"exit",status,flush=True)
        return group,out,status
    finished=[]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        futures=[pool.submit(analyze,group) for group in jobs]
        for future in as_completed(futures):
            finished.append(future.result())
            with h5py.File(a.output/"batch_status.h5","w") as h:
                for group,out,status in finished:
                    h.create_group(group.name).attrs.update(exit_code=status,output=str(out),output_relative="batches/"+group.name)
                h.attrs.update(completed_batches=len(finished),total_batches=len(jobs))
    (a.output/"events").mkdir();(a.output/"atmospheres").mkdir()
    successes=failures=0
    with h5py.File(a.output/"catalogue.h5","w") as catalog:
        events=catalog.create_group("events")
        for group,out,status in sorted(finished):
            source=out/"catalogue.h5"
            if not source.exists():continue
            with h5py.File(source) as h:
                for name,g in h["events"].items():
                    h.copy(g,events,name=name)
                    if "failure" in g:failures+=1;continue
                    successes+=1
                    event=out/"events"/(name+".h5")
                    # Keep portable event products and their matching profiles;
                    # do not depend on absolute external links to earlier runs.
                    with h5py.File(event) as old,h5py.File(a.output/"events"/(name+".h5"),"w") as new:
                        new.attrs.update(dict(old.attrs))
                        new.attrs["source_alias_in_original_run"]=old.attrs["source"]
                        new.attrs["source"]=str(Path(old.attrs["source"]).resolve())
                        for key in old:old.copy(old[key],new,name=key,expand_external=True)
                        with h5py.File(out/"atmosphere.h5") as atm:
                            profile=new.create_group("atmosphere");profile.attrs.update(dict(atm.attrs))
                            for key in atm:atm.copy(atm[key],profile,name=key,expand_external=True)
            atm=out/"atmosphere.h5"
            if atm.exists():
                shutil.copy2(atm,a.output/"atmospheres"/(group.name+".h5"))
                if not (a.output/"atmosphere.h5").exists():
                    shutil.copy2(atm,a.output/"atmosphere.h5")
                    shutil.copy2(out/"earth_orientation.h5",a.output/"earth_orientation.h5")
        catalog.attrs.update(complete=all(s==0 for _,_,s in finished),successful_fits=successes,
                             failed_fits=failures,attempted_candidates=successes+failures,
                             coordinate_status="array x/y and phase sign unconfirmed; celestial conversions conditional")
    print("FINISHED",successes,"fits",failures,"failed fits",sum(s!=0 for _,_,s in finished),"failed batches",flush=True)


if __name__=="__main__":main()
