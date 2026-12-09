"""Raw TX I/O and ctypes bridge; complementary-code detection is Rust."""
import ctypes
import os
from pathlib import Path
import numpy as np
import pansy_modes

def starts(reader,start,stop,ch='ch007'):
    bounds=reader.get_bounds(ch)
    lo=max(int(bounds[0]),int(start)-30400)
    hi=min(int(bounds[1])+1,int(stop)+32000)
    if hi<=lo:return np.empty(0,dtype=np.int64)
    voltage=np.ascontiguousarray(reader.read_vector_1d(lo,hi-lo,ch),dtype=np.complex64)
    codes=pansy_modes.get_vector(pansy_modes.get_m_mode(),ncodes=20)
    path=Path(os.environ.get('PANSY_MODE_RUST_LIBRARY',Path(__file__).resolve().parent/'replay-bin/libpansy_meteor_consensus.so'))
    lib=ctypes.CDLL(str(path))
    function=lib.pansy_m_mode_starts_v2
    complex_array=np.ctypeslib.ndpointer(dtype=np.complex64,flags='C_CONTIGUOUS')
    integer_array=np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
    function.argtypes=[complex_array,ctypes.c_size_t,complex_array,integer_array,ctypes.c_size_t]
    function.restype=ctypes.c_ssize_t
    output=np.empty(len(voltage)//1600+1024,dtype=np.uint64)
    count=function(voltage,len(voltage),codes,output,len(output))
    if count<0:raise RuntimeError(f'Native mode scan failed ({count})')
    # Index arithmetic only: map returned raw offsets into the requested range.
    return np.asarray([lo+int(t) for t in output[:count] if start<=lo+int(t)<stop],dtype=np.int64)
