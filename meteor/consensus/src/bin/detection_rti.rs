//! Search-peak RTI before clustering, with actual production detections.
//! Pixels describe saved search maxima, not all range bins of raw voltage.
use anyhow::{bail, ensure, Result};
use rdigital_rf::metadata::{Numeric, Reader};
use std::path::Path;
fn floats(v: &Numeric) -> Result<Vec<f64>> {
    match v {
        Numeric::F32(v) => Ok(v.iter().map(|&x| x as f64).collect()),
        Numeric::F64(v) => Ok(v.clone()),
        _ => bail!("expected floating array"),
    }
}
fn indices(v: &Numeric) -> Result<Vec<u64>> {
    match v {
        Numeric::U64(v) => Ok(v.clone()),
        Numeric::I64(v) => v.iter().map(|&x| Ok(u64::try_from(x)?)).collect(),
        Numeric::F64(v) => v
            .iter()
            .map(|&x| {
                ensure!(
                    x.is_finite() && x >= 0. && x < 9_007_199_254_740_992. && x.fract() == 0.,
                    "inexact index"
                );
                Ok(x as u64)
            })
            .collect(),
        _ => bail!("expected index array"),
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 4,
        "usage: detection_rti METADATA_ROOT START_UNIX_S SHADOW_ROOT OUTPUT.h5"
    );
    let start = a[1].parse::<u64>()? * 1_000_000;
    ensure!(start % 60_000_000 == 0, "start must be UTC minute boundary");
    ensure!(!Path::new(&a[3]).exists(), "refusing overwrite");
    let end = start + 300_000_000;
    let (nt, nr) = (6000usize, 267usize);
    let mut image = vec![f32::NAN; nt * nr];
    let mut coverage = vec![0u32; nt];
    let reader = Reader::open(Path::new(&a[0]).join("mf"))?;
    let records = reader.read(
        start.saturating_sub(32_000)..end,
        &["tx_idxs", "max_range", "max_snr", "tx_pwr"],
    )?;
    for record in records.values() {
        if floats(&record["tx_pwr"].values)?
            .iter()
            .any(|v| !v.is_finite() || *v <= 1e9)
        {
            continue;
        }
        let t = indices(&record["tx_idxs"].values)?;
        let r = floats(&record["max_range"].values)?;
        let s = floats(&record["max_snr"].values)?;
        ensure!(t.len() == r.len() && r.len() == s.len(), "MF shapes");
        for i in 0..t.len() {
            if !(start..end).contains(&t[i]) {
                continue;
            }
            let j = ((t[i] - start) / 50_000) as usize;
            coverage[j] += 1;
            if !r[i].is_finite() || !(60.0..140.1).contains(&r[i]) || !s[i].is_finite() || s[i] < 0.
            {
                continue;
            }
            let k = ((r[i] - 60.) / 0.3).floor() as usize;
            let v = (10. * (1. + s[i]).log10()) as f32;
            image[k * nt + j] = image[k * nt + j].max(v);
        }
    }
    let det = Reader::open(Path::new(&a[0]).join("detections"))?;
    // Detection record keys may precede their last pulse by several seconds.
    let records = det.read(start.saturating_sub(30_000_000)..end, &["tx_idx", "range"])?;
    let (mut dt, mut dr) = (vec![], vec![]);
    for record in records.values() {
        let t = indices(&record["tx_idx"].values)?;
        let r = floats(&record["range"].values)?;
        ensure!(t.len() == r.len(), "detection shapes");
        for (&t, &r) in t.iter().zip(&r) {
            if (start..end).contains(&t) {
                dt.push(t);
                dr.push(r);
            }
        }
    }
    let (mut st, mut sr, mut sl, mut analyzed) = (vec![], vec![], vec![], vec![]);
    let day = chrono::DateTime::from_timestamp((start / 1_000_000) as i64, 0)
        .unwrap()
        .format("%Y%m%d")
        .to_string();
    let directory = Path::new(&a[2]).join(day);
    if directory.exists() {
        for entry in std::fs::read_dir(directory)? {
            let path = entry?.path();
            let name = path.file_name().unwrap().to_string_lossy();
            if !name.ends_with("-selection.h5") || name.contains("-control-") {
                continue;
            }
            let key = name
                .split('-')
                .nth(1)
                .and_then(|s| s.parse::<u64>().ok())
                .unwrap_or(0);
            if key < start || key > end + 5_000_000 {
                continue;
            }
            let f = hdf5::File::open(&path)?;
            let raw = hdf5::File::open(
                path.to_string_lossy()
                    .replace("-selection.h5", "-candidates.h5"),
            )?;
            let g = raw.group("experimental")?;
            let t = g.dataset("sample_idx")?.read_raw::<u64>()?;
            let r = g.dataset("range_km")?.read_raw::<f32>()?;
            let l = f.dataset("head_track_id")?.read_raw::<i32>()?;
            ensure!(t.len() == r.len() && t.len() == l.len(), "shadow shapes");
            for ((&t, &r), &l) in t.iter().zip(&r).zip(&l) {
                if (start..end).contains(&t) {
                    st.push(t);
                    sr.push(r);
                    sl.push(l);
                }
            }
            analyzed.extend(
                raw.group("baseline")?
                    .dataset("sample_idx")?
                    .read_raw::<u64>()?
                    .into_iter()
                    .filter(|t| (start..end).contains(t)),
            );
        }
    }
    let out = hdf5::File::create(&a[3])?;
    out.new_attr::<u64>()
        .create("start_unix_us")?
        .write_scalar(&start)?;
    out.new_dataset::<f32>()
        .shape([nr, nt])
        .create("peak_power_over_median_db")?
        .write_raw(&image)?;
    out.new_dataset_builder()
        .with_data(&coverage)
        .create("search_pulses_per_50ms")?;
    out.new_dataset_builder()
        .with_data(&dt)
        .create("production_sample_idx")?;
    out.new_dataset_builder()
        .with_data(&dr)
        .create("production_range_km")?;
    out.new_dataset_builder()
        .with_data(&st)
        .create("shadow_sample_idx")?;
    out.new_dataset_builder()
        .with_data(&sr)
        .create("shadow_range_km")?;
    out.new_dataset_builder()
        .with_data(&sl)
        .create("shadow_head_track_id")?;
    out.new_dataset_builder()
        .with_data(&analyzed)
        .create("shadow_analyzed_sample_idx")?;
    println!(
        "search_pulses={} production_points={} shadow_points={} shadow_analyzed_pulses={}",
        coverage.iter().sum::<u32>(),
        dt.len(),
        st.len(),
        analyzed.len()
    );
    Ok(())
}
