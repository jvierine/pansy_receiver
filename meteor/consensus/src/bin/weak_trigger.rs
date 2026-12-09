//! Cheap trigger only: all proposed intervals require raw-voltage validation.
use anyhow::{bail, ensure, Result};
use pansy_meteor_consensus::Point;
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
    let mut a: Vec<_> = std::env::args().skip(1).collect();
    let radial_head = a.iter().any(|s| s == "--radial-head-trigger");
    a.retain(|s| s != "--radial-head-trigger");
    let exhaustive = a.iter().any(|s| s == "--exhaustive");
    a.retain(|s| s != "--exhaustive");
    let unseen_root = if let Some(i) = a.iter().position(|s| s == "--unseen-metadata") {
        ensure!(i + 1 < a.len(), "--unseen-metadata needs a path");
        a.remove(i);
        Some(a.remove(i))
    } else {
        None
    };
    ensure!(
        !(exhaustive && unseen_root.is_some()),
        "choose exhaustive or unseen triggering"
    );
    let begin = std::time::Instant::now();
    ensure!(
        a.len() == 2 || (a.len() == 5 && a[0] == "--mf"),
        "usage: weak_trigger OBSERVATIONS.h5 OUTPUT.h5 | --mf MF_ROOT START_US END_US OUTPUT.h5"
    );
    let mut p = vec![];
    if a.len() == 5 {
        let start = a[2].parse::<u64>()?;
        let end = a[3].parse::<u64>()?;
        ensure!(
            end > start && end - start <= 300_000_000,
            "max five minutes"
        );
        let records = Reader::open(&a[1])?.read(
            start.saturating_sub(32_000)..end,
            &["tx_idxs", "max_range", "max_dopvel", "max_snr", "tx_pwr"],
        )?;
        for row in records.values() {
            if floats(&row["tx_pwr"].values)?
                .iter()
                .any(|x| !x.is_finite() || *x <= 1e9)
            {
                continue;
            }
            let t = indices(&row["tx_idxs"].values)?;
            let r = floats(&row["max_range"].values)?;
            let v = floats(&row["max_dopvel"].values)?;
            let s = floats(&row["max_snr"].values)?;
            ensure!(
                t.len() == r.len() && r.len() == v.len() && v.len() == s.len(),
                "MF shapes"
            );
            for i in 0..t.len() {
                if (start..end).contains(&t[i]) {
                    p.push(Point {
                        sample_idx: t[i],
                        range_km: r[i],
                        radial_velocity_km_s: v[i] / 1000.,
                        snr_linear: s[i],
                    });
                }
            }
        }
    } else {
        let f = hdf5::File::open(&a[0])?;
        let g = if f.link_exists("baseline") {
            f.group("baseline")?
        } else {
            f.group("/")?
        };
        let t = g.dataset("sample_idx")?.read_raw::<u64>()?;
        let r = g.dataset("range_km")?.read_raw::<f32>()?;
        let v = g.dataset("doppler_m_s")?.read_raw::<f32>()?;
        let s = if g.link_exists("snr_linear") {
            g.dataset("snr_linear")?.read_raw::<f32>()?
        } else {
            g.dataset("excess_over_median_db")?
                .read_raw::<f32>()?
                .into_iter()
                .map(|x| 10f32.powf(x / 10.))
                .collect()
        };
        ensure!(
            t.len() == r.len() && r.len() == v.len() && v.len() == s.len(),
            "shapes"
        );
        p = (0..t.len())
            .map(|i| Point {
                sample_idx: t[i],
                range_km: r[i] as f64,
                radial_velocity_km_s: v[i] as f64 / 1000.,
                snr_linear: s[i] as f64,
            })
            .collect();
    }
    let epochs = if exhaustive {
        pansy_meteor_consensus::trigger::exhaustive_windows(&p)
    } else if let Some(root) = unseen_root {
        let mut existing = vec![];
        if let (Some(first), Some(last)) = (
            p.iter().map(|p| p.sample_idx).min(),
            p.iter().map(|p| p.sample_idx).max(),
        ) {
            let rows = Reader::open(root)?.read(
                first.saturating_sub(2_000_000)..last + 2_000_000,
                &["tx_idx", "range", "doppler"],
            )?;
            for row in rows.values() {
                let t = indices(&row["tx_idx"].values)?;
                let r = floats(&row["range"].values)?;
                let v = floats(&row["doppler"].values)?;
                ensure!(t.len() == r.len() && r.len() == v.len(), "existing shape");
                existing.extend(t.into_iter().zip(r).zip(v).map(|((t, r), v)| (t, r, v)));
            }
        }
        if radial_head {
            pansy_meteor_consensus::trigger::radial_head_replay_windows(&p, &existing)?
        } else {
            pansy_meteor_consensus::trigger::unseen_replay_windows(&p, &existing)?
        }
    } else {
        pansy_meteor_consensus::trigger::replay_windows(&p)?
    };
    let out = hdf5::File::create(a.last().unwrap())?;
    out.new_dataset_builder()
        .with_data(&epochs)
        .create("replay_start_sample_idx")?;
    out.new_attr::<f64>()
        .create("elapsed_s")?
        .write_scalar(&begin.elapsed().as_secs_f64())?;
    println!(
        "TRIGGERS input={} count={} elapsed_s={:.3} windows={epochs:?}",
        p.len(),
        epochs.len(),
        begin.elapsed().as_secs_f64()
    );
    Ok(())
}
