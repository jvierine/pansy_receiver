"""Publish native display packets only; no radar processing on the web host."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

def publish(root, output, destination):
    files=sorted(root.glob('20??????/frame-*.json'),key=lambda p:int(p.stem[6:]),reverse=True)[:30]
    if not files:
        print('Waiting for completed native diagnostic packets',flush=True)
        return
    output.mkdir(parents=True,exist_ok=True)
    frames=[]
    for file in files:
        # Packet arithmetic and reductions were completed by Rust. This bridge
        # reads only metadata and transfers completed, noninjected display files.
        with file.open() as source: packet=json.load(source)
        if packet['controls_included']:raise ValueError('injected control cannot be a science diagnostic')
        frames.append(dict(file=file.name,epoch_unix_s=packet['epoch_unix_s']))
    previous=output/'published-state.json'
    done=json.loads(previous.read_text()) if previous.exists() else []
    for file in reversed(files):
        if file.name not in done:
            subprocess.run(['rsync','-az','--bwlimit=1','--timeout=90',str(file),destination],check=True,timeout=180)
            done.append(file.name)
            temporary=previous.with_suffix('.partial')
            temporary.write_text(json.dumps(done[-500:]))
            temporary.replace(previous)
    index=output/'index.json'
    index.write_text(json.dumps(dict(generated_unix_s=time.time(),mode=('Production supplemental radial detector' if os.environ.get('PANSY_SENSITIVE_DETECTION')=='1' else 'Live isolated radial-detector comparison; established production detector'),frames=frames),separators=(',',':')))
    subprocess.run(['rsync','-az','--bwlimit=1','--timeout=90',str(index),destination],check=True,timeout=180)
    print(f'DIAGNOSTICS_PUBLISHED frames={len(frames)} latest={frames[0]["epoch_unix_s"]}',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('/media/analysis/shadow/pansy_detection_v3'))
    p.add_argument('--output',type=Path,default=Path.home()/'.local/state/pansy-detection-web')
    p.add_argument('--destination',default='j@juha.no:/var/www/html/pansy/detection/')
    a=p.parse_args()
    publish(a.root,a.output,a.destination)
