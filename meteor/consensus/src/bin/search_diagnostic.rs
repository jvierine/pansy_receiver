//! Compact five-minute search-maxima RTI and actual written detection traces.
use anyhow::{ensure, Result};
use rdigital_rf::metadata::{Numeric, Reader};
use serde_json::json;
use std::{collections::BTreeMap, path::Path};
fn numbers(v: &Numeric) -> Vec<f64> {
    match v {
        Numeric::F32(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::F64(v) => v.clone(),
        Numeric::U64(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I64(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I8(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I16(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I32(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::U8(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::U16(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::U32(v) => v.iter().map(|&x| x as f64).collect(),
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 3,
        "usage: search_diagnostic METADATA_ROOT STATE_ROOT OUTPUT.json"
    );
    let state = Path::new(&a[1]);
    let root = Path::new(&a[0]);
    let mf = hdf5::File::open(state.join("mf_complete_v1.h5"))?
        .dataset("latest")?
        .read_scalar::<u64>()?;
    let group = hdf5::File::open(state.join("cluster_phase_v1.h5"))?
        .dataset("latest")?
        .read_scalar::<u64>()?;
    let end = mf.min(group.saturating_sub(2_000_000)) / 300_000_000 * 300_000_000;
    let start = end.saturating_sub(300_000_000);
    let rows = Reader::open(root.join("mf"))?.read(
        start.saturating_sub(32000)..end,
        &["tx_idxs", "max_range", "max_snr", "beam_pos_idx", "tx_pwr"],
    )?;
    let (nt, nr) = (3000, 267);
    let mut coverage = vec![vec![0u32; nt]; 5];
    let mut images = vec![BTreeMap::<(usize, usize), f32>::new(); 5];
    let mut rejected_tx_batches = 0;
    for row in rows.values() {
        let t = numbers(&row["tx_idxs"].values);
        let r = numbers(&row["max_range"].values);
        let s = numbers(&row["max_snr"].values);
        let b = numbers(&row["beam_pos_idx"].values);
        let power = numbers(&row["tx_pwr"].values);
        ensure!(
            t.len() == r.len()
                && t.len() == s.len()
                && t.len() == b.len()
                && t.len() == power.len(),
            "MF shape"
        );
        if power.iter().any(|&p| !p.is_finite() || p <= 1e9) {
            rejected_tx_batches += 1;
            continue;
        }
        for i in 0..t.len() {
            ensure!(
                t[i].is_finite() && t[i].fract() == 0. && t[i] >= 0. && t[i] < 9007199254740992.,
                "MF timestamp"
            );
            let time = t[i] as u64;
            if time < start || time >= end {
                continue;
            }
            let beam = (b[i] as usize) % 5;
            let col = ((time - start) / 100000) as usize;
            coverage[beam][col] += 1;
            if r[i].is_finite() && (60.0..140.1).contains(&r[i]) && s[i].is_finite() && s[i] > -1. {
                let value = (10. * (1. + s[i]).log10()) as f32;
                let range = ((r[i] - 60.) / 0.3) as usize;
                if value >= 5. && range < nr {
                    let cell = images[beam].entry((col, range)).or_insert(value);
                    *cell = cell.max(value);
                }
            }
        }
    }
    let beams:Vec<_>=(0..5).map(|b|json!({"beam":b,"coverage":coverage[b],"cells":images[b].iter().map(|(&(c,r),&v)|json!([c,r,(v as f64*10.).round()/10.])).collect::<Vec<_>>()})).collect();
    let rows = Reader::open(root.join("detections"))?.read(
        start.saturating_sub(30_000_000)..end,
        &["tx_idx", "range", "beam"],
    )?;
    let mut tracks = vec![];
    for row in rows.values() {
        let t = numbers(&row["tx_idx"].values);
        let r = numbers(&row["range"].values);
        let b = numbers(&row["beam"].values);
        ensure!(t.len() == r.len() && t.len() == b.len(), "detection shape");
        let p: Vec<_> = (0..t.len())
            .filter(|&i| t[i] >= start as f64 && t[i] < (end as f64))
            .map(|i| json!([(t[i] - start as f64) / 3.6e9, r[i], (b[i] as u8) % 5]))
            .collect();
        if !p.is_empty() {
            tracks.push(p);
        }
    }
    let count: u32 = coverage.iter().flatten().sum();
    let packet = json!({"schema":"pansy_detection_search_overview_v1","epoch_unix_s":start/1_000_000,"end_unix_s":end/1_000_000,"x":(0..=nt).map(|i|i as f64/36000.).collect::<Vec<_>>(),"y":(0..=nr).map(|i|60.+i as f64*0.3).collect::<Vec<_>>(),"beams":beams,"published_tracks":tracks,"represented_pulses":count,"rejected_tx_batches":rejected_tx_batches,"time_bin_seconds":0.1,"range_bin_km":0.3,"display_floor_db":5});
    let temporary = Path::new(&a[2]).with_extension(format!("{}.partial", std::process::id()));
    std::fs::write(&temporary, serde_json::to_vec(&packet)?)?;
    std::fs::rename(temporary, &a[2])?;
    println!(
        "SEARCH_OVERVIEW start={} pulses={} bytes={}",
        start,
        count,
        std::fs::metadata(&a[2])?.len()
    );
    Ok(())
}
