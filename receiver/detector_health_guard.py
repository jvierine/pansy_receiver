"""Bound detector backlog; rollback the supplement without resetting progress."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time
import h5py
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from meteor_progress import read_progress

def decision(lag,bad_since,now):
    if lag<=120:return 0.,False
    if not bad_since or now<bad_since:return now,False
    return bad_since,now-bad_since>=120

def check(state_root,now=None):
    now=time.time() if now is None else now
    state=Path(state_root)/'sensitive_guard_v3.h5'
    bad_since=0.
    if state.exists():
        with h5py.File(state) as h:bad_since=float(h.attrs.get('bad_since_unix_s',0))
    if os.environ.get('PANSY_SENSITIVE_DETECTION')!='1':return
    mf=read_progress(Path(state_root)/'mf_complete_v1.h5')
    grouped=read_progress(Path(state_root)/'cluster_phase_v1.h5')
    lag=max(0.,(mf-grouped)/1e6)
    bad_since,rollback=decision(lag,bad_since,now)
    temporary=state.with_suffix('.partial')
    with h5py.File(temporary,'w') as h:
        h.attrs['checked_unix_s']=now
        h.attrs['bad_since_unix_s']=bad_since
        h.attrs['grouping_lag_seconds']=lag
        h.attrs['rollback_required']=rollback
        h.attrs['mf_completion_sample']=mf
        h.attrs['grouping_completion_sample']=grouped
    temporary.replace(state)
    print(f'DETECTOR_GUARD lag_s={lag:.1f} rollback={rollback}',flush=True)
    if rollback:
        subprocess.run(['bash',str(ROOT/'receiver/install_sensitive_detection.sh'),'disable'],check=True,timeout=60)
        with h5py.File(state,'r+') as h:
            h.attrs['rollback_completed_unix_s']=time.time()
            h.attrs['reason']='Supplement disabled after grouping lag exceeded 120 s continuously for two minutes'

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--state-root',type=Path,default=Path.home()/'.local/state/pansy_receiver')
    check(parser.parse_args().state_root)
