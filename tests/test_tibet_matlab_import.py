"""MATLAB HDF5 vector compatibility without changing native cut interpretation."""
import h5py
import numpy as np
from meteor_analysis.measurements import load_tibet_cut
from meteor_analysis.voltage import read_iq


def test_matlab_overflow_row_vector_is_lossless(tmp_path):
    path=tmp_path/"event.h5"
    expected=np.array([[[[32768,-2147483648],[-40000,2147483647]]]],dtype=np.int32)
    with h5py.File(path,"w") as h:
        h["z_iq_i16"]=expected.astype(np.int16)
        h["z_overflow_index"]=np.arange(4,dtype=np.uint64).reshape(1,-1)
        words=np.column_stack([expected.ravel().astype(np.int16),(expected.ravel()>>16).astype(np.int16)])
        h["z_overflow_words_i16"]=words
        np.testing.assert_array_equal(read_iq(h,"z"),expected)


def test_matlab_vector_shapes_load_like_native(tmp_path):
    path=tmp_path/"event.h5"
    with h5py.File(path,"w") as h:
        h["zrx_echoes_iq_i32"]=np.zeros((3,10,80,2),np.int32)
        h["ztx_history_iq_i32"]=np.ones((3,3,32,2),np.int32)
        for name,v in [("pulse_index",np.arange(3)),("ipp_start_time_us",np.arange(3)*1280),
                       ("tx_alpha_per_pulse",np.zeros(3)),("tx_beta_per_pulse",np.zeros(3))]:
            h[name]=v.reshape(1,-1)
        for name,v in [("range_start_gate",100),("tx_start_gate",7),("sample_rate_hz",500000),("frequency_hz",50e6)]:
            h[name]=np.array([[v]])
        d=h.create_group("detections")
        for name,v in [("pulse_index",np.arange(3)),("delay_samples",np.arange(3)+120),("doppler_hz",np.ones(3)*12000)]:
            d[name]=v.reshape(-1,1)
    cut=load_tibet_cut(path)
    assert cut["pulse"].shape==(3,)
    assert cut["detections"]["pulse_index"].shape==(3,)
    assert cut["rx"].shape==(3,10,80)
    assert cut["tx"].shape==(3,32)
    assert cut["fs"]==500000
