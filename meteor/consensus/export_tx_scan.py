"""I/O-only raw TX/mode-index export for independent native coverage checks."""
import argparse
from pathlib import Path
import sys
import h5py
import numpy as np
import digital_rf
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from meteor_metadata import StrictDigitalMetadataReader
import pansy_modes

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('output',type=Path)
p.add_argument('--start',type=int,required=True)
p.add_argument('--seconds',type=float,default=2.)
a=p.parse_args()
if not 0<a.seconds<=10: p.error('bounded TX export: at most ten seconds')
stop=a.start+int(a.seconds*1e6)
reader=digital_rf.DigitalRFReader('/media/archive')
tx=reader.read_vector_1d(a.start,stop-a.start,'ch007')
rows=StrictDigitalMetadataReader('/media/analysis/metadata/tx').read(a.start,stop,['id'])
codes=pansy_modes.get_vector(pansy_modes.get_m_mode(),ncodes=20)
with h5py.File(a.output,'x') as h:
    h.attrs['start_sample']=a.start
    h['tx_iq']=np.asarray(tx,dtype=np.complex64).view(np.float32).reshape(-1,2)
    h['code_a_iq']=codes[:1600].view(np.float32).reshape(-1,2)
    h['code_b_iq']=codes[1600:3200].view(np.float32).reshape(-1,2)
    h['code_sequence_iq']=codes.view(np.float32).reshape(-1,2)
    h['indexed_start_sample']=[int(k) for k,v in rows.items() if v['id']==1]
