//! Compare accepted native tracks against the production stream before publishing.
use anyhow::{bail, ensure, Result};
use rdigital_rf::metadata::{Numeric, Reader};
fn floats(v: &Numeric) -> Result<Vec<f64>> {
    match v {
        Numeric::F32(x) => Ok(x.iter().map(|&x| x as f64).collect()),
        Numeric::F64(x) => Ok(x.clone()),
        _ => bail!("float field"),
    }
}
fn indices(v: &Numeric) -> Result<Vec<u64>> {
    match v {
        Numeric::U64(x) => Ok(x.clone()),
        Numeric::I64(x) => x.iter().map(|&x| Ok(u64::try_from(x)?)).collect(),
        Numeric::F64(x) => x
            .iter()
            .map(|&x| {
                ensure!(
                    x >= 0. && x < 9_007_199_254_740_992. && x.fract() == 0.,
                    "inexact timestamp"
                );
                Ok(x as u64)
            })
            .collect(),
        _ => bail!("index field"),
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 5,
        "usage: merge_sensitive SELECTION.h5 DETECTION_ROOT START_US END_US OUTPUT.h5"
    );
    let start = a[2].parse::<u64>()?;
    let end = a[3].parse::<u64>()?;
    let old = Reader::open(&a[1])?.read(
        start.saturating_sub(2_000_000)..end + 2_000_000,
        &["tx_idx", "range", "doppler"],
    )?;
    let mut seen = vec![];
    for record in old.values() {
        let t = indices(&record["tx_idx"].values)?;
        let r = floats(&record["range"].values)?;
        let v = floats(&record["doppler"].values)?;
        ensure!(
            t.len() == r.len() && r.len() == v.len(),
            "production shapes"
        );
        seen.extend(t.into_iter().zip(r).zip(v).map(|((t, r), v)| (t, r, v)));
    }
    let f = hdf5::File::open(&a[0])?;
    let out = hdf5::File::create(&a[4])?;
    let (mut kept, mut duplicate) = (0, 0);
    for name in f
        .member_names()?
        .into_iter()
        .filter(|n| n.starts_with("retained_"))
    {
        let g = f.group(&name)?;
        let t = g.dataset("tx_idx")?.read_raw::<u64>()?;
        let r = g.dataset("range")?.read_raw::<f32>()?;
        let v = g.dataset("doppler")?.read_raw::<f32>()?;
        if t.is_empty() || t[0] < start.saturating_sub(1_000_000) || t[0] >= end {
            continue;
        }
        let hits = (0..t.len())
            .filter(|&i| {
                seen.iter().any(|&(s, x, y)| {
                    s.abs_diff(t[i]) <= 8000
                        && (x - r[i] as f64).abs() < 0.75
                        && (y - v[i] as f64).abs() < 8000.
                })
            })
            .count();
        if hits >= 4 && hits * 3 >= t.len() {
            duplicate += 1;
            continue;
        }
        let dst = out.create_group(&format!("retained_{kept}"))?;
        dst.new_dataset_builder().with_data(&t).create("tx_idx")?;
        for name in ["range", "doppler", "snr"] {
            dst.new_dataset_builder()
                .with_data(&g.dataset(name)?.read_raw::<f32>()?)
                .create(name)?;
        }
        dst.new_dataset_builder()
            .with_data(&g.dataset("beam")?.read_raw::<i32>()?)
            .create("beam")?;
        dst.new_dataset_builder()
            .with_data(&g.dataset("xhat")?.read_raw::<f64>()?)
            .create("xhat")?;
        seen.extend(
            t.into_iter()
                .zip(r)
                .zip(v)
                .map(|((t, r), v)| (t, r as f64, v as f64)),
        );
        kept += 1;
    }
    println!("MERGE retained={kept} duplicate_tracks={duplicate}");
    Ok(())
}
