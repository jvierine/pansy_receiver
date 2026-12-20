"""Publish native display packets only; no radar processing on the web host."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time
import h5py

# The web directory is an SMB share. Archive mode tries to preserve Unix
# permissions there and fails before the temporary file can be renamed.
# Keep atomic rsync replacement, compression and the satellite link limit.
RSYNC = ['rsync', '-rz', '--bwlimit=1', '--timeout=90']


def publish(root, output, destination):
    files=sorted(root.glob('20??????/frame-*.json'),key=lambda p:int(p.stem[6:]),reverse=True)[:30]
    event_name=None
    if (root/'event-state.h5').exists():
        with h5py.File(root/'event-state.h5') as h:
            event_name=f'frame-{int(h["last_record_key"][()])}.json'
        event_files=list(root.glob(f'20??????/{event_name}'))
        if event_files:files=event_files+[file for file in files if file.name!=event_name]
    if not files:
        print('Waiting for completed native diagnostic packets',flush=True)
        return
    output.mkdir(parents=True,exist_ok=True)
    binaries=Path(__file__).resolve().parents[1]/'monitor-bin'
    binary=binaries/'diagnostic_packet-x86_64'
    frames=[]
    for file in files:
        # Packet arithmetic and reductions were completed by Rust. This bridge
        # reads only metadata and transfers completed, noninjected display files.
        with file.open() as source: packet=json.load(source)
        if not packet.get('pipeline_finalized') or packet.get('display_encoding_version')!=3:
            key=file.stem[6:]
            subprocess.run([str(binary),str(file.parent/f'sensitive-{key}-candidates.h5'),str(file.parent/f'sensitive-{key}-selection.h5'),str(file),'--metadata','/media/analysis/metadata'],check=True,timeout=30)
            with file.open() as source:packet=json.load(source)
        if packet['controls_included']:raise ValueError('injected control cannot be a science diagnostic')
        frames.append(dict(file=file.name,epoch_unix_s=packet['epoch_unix_s'],recovered_event=file.name==event_name))
    previous=output/'published-state.json'
    done=json.loads(previous.read_text()) if previous.exists() else {}
    if isinstance(done,list):done={name:0 for name in done}
    pending=output/'pending-upload.json'
    if pending.exists():
        name=json.loads(pending.read_text())['file']
        unfinished=list(root.glob(f'20??????/{name}'))
        if unfinished:files=unfinished+[file for file in files if file.name!=name]
    started=time.monotonic()
    uploaded=0
    for file in files:
        # Reserve the remainder of the bounded service run for its index and
        # overview. A backlog must not repeatedly hide a freshly uploaded frame.
        if uploaded>=1 or time.monotonic()-started>120:break
        stamp=file.stat().st_mtime_ns
        if done.get(file.name)!=stamp:
            pending.write_text(json.dumps({'file':file.name}))
            try:
                subprocess.run([*RSYNC,'--partial','--partial-dir=.pansy-partial',str(file),destination],check=True,timeout=240)
            except subprocess.SubprocessError as error:
                print('Diagnostic transfer retained for retry:',error,flush=True)
                break
            done[file.name]=stamp
            uploaded+=1
            pending.unlink(missing_ok=True)
            temporary=previous.with_suffix('.partial')
            temporary.write_text(json.dumps(done))
            temporary.replace(previous)
    index=output/'index.json'
    sampler={}
    if (root/'state.h5').exists():
        with h5py.File(root/'state.h5') as h:
            sampler={name:int(h[name][()]) for name in ['run_count','last_mf_key','head_candidates']}
            sampler['completed_unix_s']=float(h['completed_unix_s'][()])
    frames=[frame for frame in frames if frame['file'] in done]
    if not frames:return
    health={'supplement_enabled':os.environ.get('PANSY_SENSITIVE_DETECTION')=='1'}
    state=Path.home()/'.local/state/pansy_receiver/sensitive_guard_v3.h5'
    if state.exists():
        with h5py.File(state) as h:
            for name in ['checked_unix_s','grouping_lag_seconds','rollback_completed_unix_s']:
                if name in h.attrs:health[name]=float(h.attrs[name])
            if 'reason' in h.attrs:health['reason']=str(h.attrs['reason'])
    index.write_text(json.dumps(dict(generated_unix_s=time.time(),sampler=sampler,health=health,mode=('Production supplemental radial detector' if health['supplement_enabled'] else 'Live isolated radial-detector comparison; established production detector'),frames=frames),separators=(',',':')))
    subprocess.run([*RSYNC,str(index),destination],check=True,timeout=180)
    overview=output/'overview.json'
    last_overview=overview.stat().st_mtime if overview.exists() else 0
    if time.time()-last_overview>300:
        try:
            subprocess.run([str(binaries/'search_diagnostic-x86_64'),'/media/analysis/metadata',str(Path.home()/'.local/state/pansy_receiver'),str(overview)],check=True,timeout=45)
            subprocess.run([*RSYNC,str(overview),destination],check=True,timeout=180)
        except (OSError,subprocess.SubprocessError) as error:
            print('Search overview refresh delayed:',error,flush=True)
    print(f'DIAGNOSTICS_PUBLISHED frames={len(frames)} latest={frames[0]["epoch_unix_s"]}',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('/media/analysis/shadow/pansy_detection_v3'))
    p.add_argument('--output',type=Path,default=Path.home()/'.local/state/pansy-detection-web')
    p.add_argument('--destination',default='j@juha.no:/var/www/html/pansy/detection/')
    a=p.parse_args()
    publish(a.root,a.output,a.destination)
