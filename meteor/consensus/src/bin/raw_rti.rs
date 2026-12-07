//! Bounded raw range/Doppler-maximum RTI, independent of track selection.
//! One pulse per beam per 20-IPP batch: five beams every 32 ms.
use anyhow::{ensure, Result};
use pansy_meteor_matched_filter::Filter;
use rdigital_rf::{
    metadata::{Numeric, Reader as Metadata},
    Reader,
};
use rustfft::num_complex::Complex32;
fn floats(x: &Numeric) -> Vec<f64> {
    match x {
        Numeric::F32(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::F64(v) => v.clone(),
        _ => vec![],
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 5,
        "usage: raw_rti RAW_ROOT MF_ROOT CALIBRATION_ROOT START_UNIX_S OUTPUT.h5"
    );
    let start = a[3].parse::<u64>()? * 1_000_000;
    let end = start + 300_000_000;
    ensure!(start % 60_000_000 == 0, "minute alignment");
    let cal = hdf5::File::open(std::path::Path::new(&a[2]).join("data/mesocal.h5"))?
        .dataset("pwr")?
        .read_raw::<f64>()?;
    ensure!(cal.len() >= 7, "calibration shape");
    let scales: Vec<f32> = cal[..7]
        .iter()
        .map(|&x| (cal[0] / x).sqrt() as f32)
        .collect();
    let c: f64 = 299792458.;
    let gates: Vec<_> = ((60. / (c / 2e9)).floor() as usize..=(170. / (c / 2e9)).floor() as usize)
        .step_by(2)
        .collect();
    let mut filter = Filter::new(gates.clone(), 132, 8, 256)?;
    let md = Metadata::open(&a[1])?;
    let rows = md.read(start..end, &["tx_pwr"])?;
    let mut rf = Reader::open([a[0].as_str()])?;
    rf.set_cache_byte_limit(64 * 1024 * 1024)?;
    let (nt, nr) = (6000, 267);
    let mut image = vec![f32::NAN; nt * nr];
    let mut coverage = vec![0u32; nt];
    let mut skipped = 0u64;
    let begin = std::time::Instant::now();
    for (&key, row) in &rows {
        let power = floats(&row["tx_pwr"].values);
        if power.is_empty() || power.iter().any(|v| !v.is_finite() || *v <= 1e9) {
            continue;
        }
        for beam in 0..5u64 {
            let sample = key + beam * 1600;
            if !(start..end).contains(&sample) {
                continue;
            }
            let read = (|| -> Result<(Vec<Complex32>, Vec<Complex32>)> {
                let tx = rf.read_complex32(sample, 132, "ch007", 0)?;
                let mut rx = vec![];
                for (ch, &scale) in scales.iter().enumerate() {
                    rx.extend(
                        rf.read_complex32(sample, 1600, &format!("ch{ch:03}"), 0)?
                            .into_iter()
                            .map(|z| z * scale),
                    );
                }
                Ok((rx, tx))
            })();
            let (rx, tx) = match read {
                Ok(x) => x,
                Err(e) => {
                    skipped += 1;
                    eprintln!("RAW_GAP sample={sample} {e}");
                    continue;
                }
            };
            let out = filter.process(&rx, 7, 1600, &tx)?;
            let j = ((sample - start) / 50_000) as usize;
            coverage[j] += 1;
            for (i, row) in out.power.chunks_exact(out.nfft).enumerate() {
                let r = gates[i] as f64 * c / 2e9;
                let k = ((r - 60.) / 0.3).floor() as isize;
                if k < 0 || k >= nr as isize {
                    continue;
                }
                let peak = row.iter().copied().fold(0., f32::max);
                let db = 10. * (peak / out.median_power).log10();
                let index = k as usize * nt + j;
                image[index] = image[index].max(db);
            }
        }
    }
    let h = hdf5::File::create(&a[4])?;
    h.new_attr::<u64>()
        .create("start_unix_us")?
        .write_scalar(&start)?;
    h.new_attr::<u64>()
        .create("raw_read_failures")?
        .write_scalar(&skipped)?;
    h.new_attr::<f64>()
        .create("elapsed_s")?
        .write_scalar(&begin.elapsed().as_secs_f64())?;
    h.new_dataset::<f32>()
        .shape([nr, nt])
        .shuffle()
        .deflate(4)
        .create("peak_power_over_median_db")?
        .write_raw(&image)?;
    h.new_dataset_builder()
        .with_data(&coverage)
        .create("search_pulses_per_50ms")?;
    h.new_attr::<u64>()
        .create("raw_range_profile")?
        .write_scalar(&1)?;
    println!(
        "RAW_RTI pulses={} gaps={skipped} elapsed_s={:.3}",
        coverage.iter().sum::<u32>(),
        begin.elapsed().as_secs_f64()
    );
    Ok(())
}
