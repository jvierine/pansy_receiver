//! Audit whether a published gain could be an adjacent segment of an old track.
use anyhow::{ensure, Result};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 2,
        "usage: audit_gain BASELINE_RTI.h5 EVIDENCE_DIRECTORY"
    );
    let base = hdf5::File::open(&a[0])?;
    let bt = base.dataset("production_sample_idx")?.read_raw::<u64>()?;
    let br = base.dataset("production_range_km")?.read_raw::<f64>()?;
    for entry in std::fs::read_dir(&a[1])? {
        let path = entry?.path();
        if !path
            .file_name()
            .unwrap()
            .to_string_lossy()
            .ends_with("-published.h5")
        {
            continue;
        }
        let f = hdf5::File::open(&path)?;
        for name in f.member_names()? {
            let g = f.group(&name)?;
            let t = g.dataset("tx_idx")?.read_raw::<u64>()?;
            let r = g.dataset("range")?.read_raw::<f32>()?;
            let v = g.dataset("doppler")?.read_raw::<f32>()?;
            let snr = g.dataset("snr")?.read_raw::<f32>()?;
            let mut nearest = f64::INFINITY;
            let mut adjacent = 0;
            for i in 0..t.len() {
                let mut hit = false;
                for (&s, &x) in bt.iter().zip(&br) {
                    let dt = (s as i128 - t[i] as i128) as f64 / 1e6;
                    let error = (x - r[i] as f64 - v[i] as f64 / 1000. * dt).abs();
                    if dt.abs() <= 0.5 {
                        nearest = nearest.min(error);
                        if error < 0.75 {
                            hit = true;
                        }
                    }
                }
                adjacent += hit as usize;
            }
            println!("GAIN first={} last={} points={} peak_db={:.2} adjacent_old_points={} nearest_old_extrapolated_range_error_km={nearest:.3}",t[0],t.last().unwrap(),t.len(),10.*snr.into_iter().fold(0.,f32::max).log10(),adjacent);
        }
    }
    Ok(())
}
