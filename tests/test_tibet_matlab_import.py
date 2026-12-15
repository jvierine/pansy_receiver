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


def test_recorded_steering_uses_existing_element_sum(tmp_path):
    from meteor_analysis.geometry import ArrayModel
    from meteor_analysis import native
    import pytest
    if not native.LIB.exists():pytest.skip("build native library first")
    rng=np.random.default_rng(345)
    xy=rng.normal(size=(31,2))*20
    membership=(rng.random((31,10))>0.45).astype(np.int64)
    active=np.ones(31,np.uint8);active[-3:]=0
    steering=rng.normal(size=(10,2))*0.12
    path=tmp_path/"geometry.h5"
    with h5py.File(path,"w") as h:
        h["xy_m"]=xy;h["membership"]=membership;h["provisional_active_mask"]=active;h["receive_steering_uv"]=steering
    model=ArrayModel(path,6.,n=17)
    directions=np.array([[0.01,-0.02],[-0.04,0.03]])
    expected=np.empty((2,10),complex)
    for j in range(10):
        weights=membership[:,j]*active
        base=np.sum(weights*np.exp(-2j*np.pi/6.*(model.xy@steering[j])))
        expected[:,j]=np.exp(2j*np.pi/6.*((directions-steering[j])@model.xy.T))@weights/(base/abs(base))
    np.testing.assert_allclose(model.exact(directions),expected,atol=3e-13,rtol=3e-13)


def test_saved_weather_is_date_checked_and_offline(tmp_path,monkeypatch):
    import datetime as dt
    from meteor_analysis import atmosphere
    from meteor_analysis.stations import TIBET_MST
    reference=tmp_path/"weather.h5"
    with h5py.File(reference,"w") as h:
        h.attrs.update(latitude_deg=TIBET_MST.latitude_deg,longitude_deg=TIBET_MST.longitude_deg,source_sha256="original-download-hash")
        for label,date,flux in [("observation_day","2026-11-21","110.0"),("previous_day","2026-11-20","106.8")]:
            h.create_group("space_weather/"+label).attrs.update(DATE=date,**{"F10.7_OBS":flux,"F10.7_OBS_CENTER81":"112.2","AP_AVG":"3"})
    def no_network(*args,**kwargs):raise AssertionError("offline profile made a network request")
    def calculate(*args,**kwargs):
        assert kwargs["f107s"]==[106.8]
        assert kwargs["f107as"]==[112.2]
        return np.ones((1,1,1,len(args[3]),11))
    monkeypatch.setattr(atmosphere.urllib.request,"urlopen",no_network)
    monkeypatch.setattr(atmosphere.pymsis,"calculate",calculate)
    epoch=dt.datetime(2026,11,21,12,tzinfo=dt.timezone.utc).timestamp()
    atmosphere.build_profile(TIBET_MST,epoch,tmp_path/"profile.h5",weather_from=reference)
    with h5py.File(tmp_path/"profile.h5") as h:assert h.attrs["source_sha256"]=="original-download-hash"
    import pytest
    with pytest.raises(KeyError):
        atmosphere.build_profile(TIBET_MST,epoch+86400,tmp_path/"wrong-day.h5",weather_from=reference)
