"""I/O-only exporter for bounded Rust raw replay. No DSP or candidate selection."""
import fcntl
import argparse
from pathlib import Path
import sys
import h5py
import numpy as np
import digital_rf
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from meteor_metadata import StrictDigitalMetadataReader


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--raw', default='/media/archive')
    p.add_argument('--mf', default='/media/analysis/metadata/mf')
    p.add_argument('--start', type=int)
    p.add_argument('--seconds', type=float, default=1.)
    p.add_argument('--native-index',type=Path,help='independently recognized raw TX cycle index for coverage validation')
    p.add_argument('--independent-mode',action='store_true',help='identify and verify raw TX cycles with Rust independently of saved MF entries')
    a = p.parse_args()
    if not 0 < a.seconds <= 1.:
        p.error('bounded replay accepts at most one second')
    md = StrictDigitalMetadataReader(a.mf)
    if a.start is None:
        with open('/tmp/pansy_mf_metadata.lock','a') as lock:
            fcntl.flock(lock,fcntl.LOCK_SH)
            start=int(md.get_bounds()[1])-int((a.seconds+3.)*1e6)
    else:
        start=a.start
    end = start+int(a.seconds*1e6)
    fields = ['tx_idxs','max_range','max_dopvel','max_snr','beam_pos_idx']
    with open('/tmp/pansy_mf_metadata.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_SH)
        records = md.read(start, end-32000, fields)
    known=set(records)
    reader = digital_rf.DigitalRFReader(a.raw)
    keys=[]
    if a.native_index and a.independent_mode:p.error('choose a frozen native index or an independent scan')
    if a.independent_mode:
        from meteor_mode import starts
        keys=starts(reader,start,end)
    elif a.native_index:
        with h5py.File(a.native_index) as index:
            keys=index['native_start_sample'][:]
    if a.native_index or a.independent_mode:
        for key in keys:
            key=int(key)
            if not start<=key<=end-32000 or any(abs(key-int(k))<=3 for k in records):continue
            records[key]=dict(tx_idxs=[key+i*1600 for i in range(20)],beam_pos_idx=list(range(20)),max_range=[float('nan')]*20,max_dopvel=[float('nan')]*20,max_snr=[float('nan')]*20)
    if not records:
        print('Waiting: no completed MF batches in requested window', flush=True)
        raise SystemExit(75)
    if len(records) > 32:
        raise RuntimeError('too many batches for one-second replay')
    n = len(records)*20
    with h5py.File(a.output, 'x') as out:
        out.attrs['offline_only'] = 1
        out.attrs['source_raw'] = str(a.raw)
        out.attrs['source_mf'] = str(a.mf)
        if a.native_index:out.attrs['source_mode_index']=str(a.native_index)
        out.attrs['independent_full_code_mode_scan']=a.independent_mode
        if a.independent_mode:out['independent_mode_cycle_idx']=keys
        out.create_dataset('saved_peak_valid',data=[int(key in known) for key in sorted(records) for _ in range(20)],dtype='u1')
        rx = out.create_dataset('rx_iq', (n,7,1600,2), dtype='f4')
        tx = out.create_dataset('tx_iq', (n,132,2), dtype='f4')
        for name, dtype in [('sample_idx','u8'),('beam_position','i4'),('saved_range_km','f4'),
                            ('saved_doppler_m_s','f4'),('saved_snr_linear','f4')]:
            out.create_dataset(name,(n,),dtype=dtype)
        with h5py.File(ROOT/'data/mesocal.h5') as cal:
            cal.copy('pwr',out,name='calibration_power')
        for beam in range(5):
            with h5py.File(ROOT/f'data/phases{beam}.h5') as cal:
                cal.copy('phasecal',out,name=f'phasecal{beam}')
        row = 0
        for key, record in sorted(records.items()):
            key = int(key)
            samples = list(record['tx_idxs'])
            if any(int(sample) != key+i*1600 for i,sample in enumerate(samples)) or len(samples) != 20:
                raise ValueError('unaligned MF batch')
            # Read a complete batch per channel; view/reshape only changes the
            # storage representation. Calibration and all arithmetic are Rust.
            for ch in range(8):
                voltage = np.asarray(reader.read_vector_1d(key,32000,f'ch{ch:03}'),dtype=np.complex64)
                for pulse in range(20):
                    lo=pulse*1600
                    if ch == 7:
                        tx[row+pulse] = voltage[lo:lo+132].view(np.float32).reshape(132,2)
                    else:
                        rx[row+pulse,ch] = voltage[lo:lo+1600].view(np.float32).reshape(1600,2)
            for name, field in [('sample_idx','tx_idxs'),('beam_position','beam_pos_idx'),
                                 ('saved_range_km','max_range'),('saved_doppler_m_s','max_dopvel'),
                                 ('saved_snr_linear','max_snr')]:
                out[name][row:row+20] = record[field]
            row += 20
        out.attrs['exported_pulses'] = n
    print(f'Exported {n} pulses to {a.output}', flush=True)


if __name__ == '__main__':
    main()
