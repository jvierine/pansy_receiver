//! Bounded offline raw-voltage replay; all numerical processing is native Rust.
use anyhow::{ensure, Result};
use pansy_meteor_consensus::{
    phase::{split_phase, split_phase_sensitive},
    Config, Point, Track,
};
use pansy_meteor_matched_filter::{receiver_voltage_scales, Filter, Peak};
use rustfft::num_complex::Complex32;
use std::{path::Path, time::Instant};
const C: f64 = 299792458.;
const IPP: usize = 1600;
const TXLEN: usize = 132;
const CHANNELS: usize = 7;
struct Input {
    rx: Vec<Complex32>,
    tx: Vec<Complex32>,
    samples: Vec<u64>,
    beams: Vec<i32>,
    gain: Vec<f32>,
    phase: Vec<Vec<f32>>,
    saved: Option<(Vec<f32>, Vec<f32>, Vec<f32>)>,
    saved_valid: Vec<bool>,
}
fn complex(values: Vec<f32>) -> Vec<Complex32> {
    values
        .chunks_exact(2)
        .map(|z| Complex32::new(z[0], z[1]))
        .collect()
}
fn load(path: &Path) -> Result<Input> {
    let f = hdf5::File::open(path)?;
    let samples = f.dataset("sample_idx")?.read_raw::<u64>()?;
    let n = samples.len();
    ensure!(n > 0 && n <= 640, "replay requires 1..640 pulses");
    ensure!(
        samples.windows(2).all(|p| p[1] > p[0]),
        "samples must increase"
    );
    ensure!(
        samples[n - 1] - samples[0] <= 1_000_000,
        "raw replay limited to one second"
    );
    ensure!(
        f.dataset("rx_iq")?.shape() == [n, CHANNELS, IPP, 2],
        "RX shape"
    );
    ensure!(f.dataset("tx_iq")?.shape() == [n, TXLEN, 2], "TX shape");
    let power = f.dataset("calibration_power")?.read_raw::<f32>()?;
    let gain = receiver_voltage_scales(&power, CHANNELS)?;
    let phase = (0..5)
        .map(|b| f.dataset(&format!("phasecal{b}"))?.read_raw::<f32>())
        .collect::<Result<Vec<_>, _>>()?;
    ensure!(
        phase
            .iter()
            .all(|v| v.len() == CHANNELS && v.iter().all(|x| x.is_finite())),
        "phase calibration"
    );
    let beams = f.dataset("beam_position")?.read_raw::<i32>()?;
    ensure!(
        beams.len() == n && beams.iter().all(|b| (0..20).contains(b)),
        "beam positions"
    );
    let saved = Some((
        f.dataset("saved_range_km")?.read_raw::<f32>()?,
        f.dataset("saved_doppler_m_s")?.read_raw::<f32>()?,
        f.dataset("saved_snr_linear")?.read_raw::<f32>()?,
    ));
    let saved_valid = if f.link_exists("saved_peak_valid") {
        f.dataset("saved_peak_valid")?
            .read_raw::<u8>()?
            .into_iter()
            .map(|v| v != 0)
            .collect()
    } else {
        vec![true; n]
    };
    ensure!(saved_valid.len() == n, "saved-peak validity shape");
    ensure!(
        saved
            .as_ref()
            .is_some_and(|(r, v, s)| r.len() == n && v.len() == n && s.len() == n),
        "saved MF shape"
    );
    Ok(Input {
        rx: complex(f.dataset("rx_iq")?.read_raw()?),
        tx: complex(f.dataset("tx_iq")?.read_raw()?),
        samples,
        beams,
        gain,
        phase,
        saved,
        saved_valid,
    })
}
fn synthetic() -> Input {
    let n = 100;
    let mut state = 0x4d4554454f52u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as f32 / u32::MAX as f32 - 0.5
    };
    let mut rx: Vec<_> = (0..n * CHANNELS * IPP)
        .map(|_| Complex32::new(random() * 0.25, random() * 0.25))
        .collect();
    let mut tx = vec![];
    for p in 0..n {
        let code: Vec<_> = (0..TXLEN)
            .map(|_| Complex32::new(if random() > 0. { 5000. } else { -5000. }, 0.))
            .collect();
        let t = p as f64 * 0.008;
        let gate = ((105. - 20. * t) / (C / 2e9)).round() as usize;
        for ch in 0..CHANNELS {
            for k in 0..TXLEN {
                let unit = code[k] / 5000.;
                rx[(p * CHANNELS + ch) * IPP + 560 + k] +=
                    unit * Complex32::from_polar(0.6, ch as f32 * 1.5);
                let phase = std::f64::consts::TAU * (-20e3 * 2. * 47e6 / C) * (t + k as f64 / 1e6)
                    + ch as f64 * 0.1;
                rx[(p * CHANNELS + ch) * IPP + gate + k] +=
                    unit * Complex32::from_polar(0.022, phase as f32);
            }
        }
        tx.extend(code);
    }
    Input {
        rx,
        tx,
        samples: (0..n)
            .map(|i| 1_746_000_000_000_000 + i as u64 * 8000)
            .collect(),
        beams: vec![0; n],
        gain: vec![1.; 7],
        phase: vec![vec![0.; 7]; 5],
        saved: None,
        saved_valid: vec![false; n],
    }
}
fn signature(peak: &Peak, phase: &[f32]) -> [f32; 14] {
    let mut out = [0.; 14];
    for ch in 0..CHANNELS {
        let z = peak.receiver_amplitudes[ch] * Complex32::from_polar(1., phase[ch]);
        out[ch * 2] = z.re;
        out[ch * 2 + 1] = z.im;
    }
    out
}
fn observation(sample: u64, peak: &Peak) -> Point {
    Point {
        sample_idx: sample,
        range_km: peak.range_sample as f64 * C / 2e9,
        radial_velocity_km_s: (peak.doppler_bin as f64 - 128.) * 1e6 / (256. * 8.) * C
            / (2. * 47e6)
            / 1000.,
        snr_linear: peak.excess_over_median as f64,
    }
}
fn labels(n: usize, tracks: &[Track]) -> Vec<i32> {
    let mut out = vec![-1; n];
    for (k, t) in tracks.iter().enumerate() {
        for &i in &t.members {
            out[i] = k as i32;
        }
    }
    out
}
fn median(values: &[f32]) -> f32 {
    let mut v = values.to_vec();
    v.sort_by(f32::total_cmp);
    (v[(v.len() - 1) / 2] + v[v.len() / 2]) * 0.5
}
fn baseline(points: &[Point], phase: &[[f32; 14]]) -> Result<Vec<Track>> {
    let mut ids: Vec<_> = (0..points.len())
        .filter(|&i| points[i].snr_linear > 7. && points[i].radial_velocity_km_s.abs() > 3.)
        .collect();
    let mut hist = [0usize; 79];
    for &i in &ids {
        let r = points[i].range_km;
        if (60. ..=140.).contains(&r) {
            let b = (((r - 60.) / (80. / 79.)).floor() as usize).min(78);
            hist[b] += 1;
        }
    }
    ids.retain(|&i| {
        !hist.iter().enumerate().any(|(b, &count)| {
            count > 100 && (points[i].range_km - (60. + b as f64 * 80. / 79.)).abs() <= 2.
        })
    });
    let p: Vec<_> = ids.iter().map(|&i| points[i]).collect();
    let s: Vec<_> = ids.iter().map(|&i| phase[i]).collect();
    let mut tracks = split_phase(
        &p,
        &s,
        0.65,
        0.05,
        &Config {
            max_points: 16384,
            ..Config::default()
        },
    )?;
    for t in &mut tracks {
        t.members = t.members.iter().map(|&i| ids[i]).collect();
    }
    Ok(tracks)
}
fn write_points(
    f: &hdf5::Group,
    points: &[Point],
    tracks: &[Track],
    branches: &[i32],
    phase: &[[f32; 14]],
    beams: &[u8],
) -> Result<()> {
    f.new_dataset_builder()
        .with_data(&points.iter().map(|p| p.sample_idx).collect::<Vec<_>>())
        .create("sample_idx")?;
    f.new_dataset_builder()
        .with_data(&points.iter().map(|p| p.range_km as f32).collect::<Vec<_>>())
        .create("range_km")?;
    f.new_dataset_builder()
        .with_data(
            &points
                .iter()
                .map(|p| (p.radial_velocity_km_s * 1000.) as f32)
                .collect::<Vec<_>>(),
        )
        .create("doppler_m_s")?;
    f.new_dataset_builder()
        .with_data(
            &points
                .iter()
                .map(|p| (10. * p.snr_linear.log10()) as f32)
                .collect::<Vec<_>>(),
        )
        .create("excess_over_median_db")?;
    f.new_dataset_builder()
        .with_data(&labels(points.len(), tracks))
        .create("track_id")?;
    f.new_dataset_builder().with_data(beams).create("beam_id")?;
    f.new_dataset_builder()
        .with_data(branches)
        .create("branch")?;
    f.new_dataset::<f32>()
        .shape([phase.len(), 14])
        .create("receiver_phase_iq")?
        .write_raw(
            &phase
                .iter()
                .flat_map(|a| a.iter().copied())
                .collect::<Vec<_>>(),
        )?;
    f.new_attr::<u64>()
        .create("tracks")?
        .write_scalar(&(tracks.len() as u64))?;
    f.new_attr::<u64>()
        .create("assigned")?
        .write_scalar(&(tracks.iter().map(|t| t.members.len()).sum::<usize>() as u64))?;
    for (k, t) in tracks.iter().enumerate() {
        let ids = &t.members;
        println!(
            "track {k}: n={} duration={:.3}s r={:.2}km v={:.2}km/s peak={:.2}dB",
            ids.len(),
            (points[*ids.last().unwrap()].sample_idx - points[ids[0]].sample_idx) as f64 / 1e6,
            t.range_at_epoch_km,
            t.radial_velocity_km_s,
            10. * ids
                .iter()
                .map(|&i| points[i].snr_linear)
                .fold(0., f64::max)
                .log10()
        );
    }
    Ok(())
}
fn run(mut input: Input, output: &Path, inject: f32, save_rti: bool) -> Result<()> {
    ensure!(!output.exists(), "refusing to overwrite replay output");
    ensure!(
        inject.is_finite() && (0. ..=1.).contains(&inject),
        "injection amplitude 0..1 noise RMS"
    );
    let started = Instant::now();
    let gates: Vec<_> = ((60. / (C / 2e9)).floor() as usize..=(170. / (C / 2e9)).floor() as usize)
        .step_by(2)
        .collect();
    let range_axis: Vec<f64> = gates.iter().map(|&g| g as f64 * C / 2e9).collect();
    let mut raw_rti = vec![];
    let mut residual_rti = vec![];
    let mut filter = Filter::new(gates, TXLEN, 8, 256)?;
    let (mut original, mut original_phase, mut all, mut phases, mut branch) =
        (vec![], vec![], vec![], vec![], vec![]);
    let mut original_beams = vec![];
    let mut all_beams = vec![];
    let mut mismatches = 0;
    let mut skipped = 0;
    let mut floors = vec![];
    let mut peak_powers = vec![];
    let mut compared = vec![];
    for p in 0..input.samples.len() {
        let tx = &input.tx[p * TXLEN..(p + 1) * TXLEN];
        let rx = &mut input.rx[p * CHANNELS * IPP..(p + 1) * CHANNELS * IPP];
        if tx.iter().map(|z| z.norm_sqr() as f64).sum::<f64>() <= 1e9 {
            skipped += 1;
            continue;
        }
        let cal = &input.phase[input.beams[p] as usize % 5];
        for ch in 0..CHANNELS {
            for z in &mut rx[ch * IPP..(ch + 1) * IPP] {
                *z *= input.gain[ch];
            }
        }
        if inject > 0. {
            let t = (input.samples[p] - input.samples[0]) as f64 / 1e6;
            let gate = ((105. - 20. * t) / (C / 2e9)).round() as usize;
            let tx_rms = (tx.iter().map(|z| z.norm_sqr()).sum::<f32>() / TXLEN as f32).sqrt();
            for ch in 0..CHANNELS {
                let noise = (rx[ch * IPP + 1400..(ch + 1) * IPP]
                    .iter()
                    .map(|z| z.norm_sqr())
                    .sum::<f32>()
                    / 200.)
                    .sqrt();
                for k in 0..TXLEN {
                    let angle =
                        std::f64::consts::TAU * (-20e3 * 2. * 47e6 / C) * (t + k as f64 / 1e6)
                            + ch as f64 * 0.1
                            - cal[ch] as f64;
                    rx[ch * IPP + gate + k] +=
                        tx[k] / tx_rms * Complex32::from_polar(inject * noise, angle as f32);
                }
            }
        }
        let plain = filter.process(rx, CHANNELS, IPP, tx)?;
        if save_rti {
            raw_rti.extend(plain.power.chunks_exact(plain.nfft).map(|row| {
                10. * (row.iter().copied().fold(0., f32::max) / plain.median_power).log10()
            }));
        }
        let peak = plain.peaks(0., 1, 4, 16)?.remove(0);
        let mut point = observation(input.samples[p], &peak);
        floors.push(plain.median_power);
        peak_powers.push((peak.excess_over_median + 1.) * plain.median_power);
        if let Some((r, v, s)) = &input.saved {
            if inject == 0. && input.saved_valid[p] {
                if (point.range_km - r[p] as f64).abs() > 0.001
                    || (point.radial_velocity_km_s * 1000. - v[p] as f64).abs() > 1.
                {
                    eprintln!("PEAK_MISMATCH sample={} saved_range_km={} replay_range_km={} saved_doppler_m_s={} replay_doppler_m_s={} saved_snr_linear={} replay_snr_linear={}",input.samples[p],r[p],point.range_km,v[p],point.radial_velocity_km_s*1000.,s[p],point.snr_linear);
                    mismatches += 1;
                }
                point.snr_linear = s[p] as f64;
            }
        }
        compared.push(input.saved.is_some() && input.saved_valid[p]);
        let sig = signature(&peak, cal);
        original.push(point);
        original_phase.push(sig);
        original_beams.push((input.beams[p] % 5) as u8);
        all_beams.push((input.beams[p] % 5) as u8);
        all.push(point);
        phases.push(sig);
        branch.push(0);
        // CLEAN a bounded number of strong near-stationary code echoes in a
        // separate voltage copy. Per-range DC rejection alone leaves their
        // range sidelobes and can still hide weak moving targets.
        let mut residual = rx.to_vec();
        let mut coarse = point;
        let mut coarse_gate = peak.range_sample;
        for _ in 0..4 {
            if coarse.radial_velocity_km_s.abs() > 3. || coarse.snr_linear <= 7. {
                break;
            }
            filter.subtract_stationary_at(&mut residual, CHANNELS, IPP, tx, coarse_gate)?;
            let out = filter.process(&residual, CHANNELS, IPP, tx)?;
            let candidate = out.peaks(0., 1, 4, 16)?.remove(0);
            coarse = observation(input.samples[p], &candidate);
            coarse_gate = candidate.range_sample;
        }
        let projected = filter.process_reject_stationary(&residual, CHANNELS, IPP, tx)?;
        if save_rti {
            residual_rti.extend(projected.power.chunks_exact(projected.nfft).map(|row| {
                10. * (row.iter().copied().fold(0., f32::max) / projected.median_power).log10()
            }));
        }
        for peak in projected.peaks(2., 4, 4, 16)? {
            let q = observation(input.samples[p], &peak);
            // Original cell is already represented by the unmodified branch.
            if peak.range_sample as f64 * C / 2e9 == point.range_km
                && (q.radial_velocity_km_s - point.radial_velocity_km_s).abs() < 0.001
            {
                continue;
            }
            all.push(q);
            phases.push(signature(&peak, cal));
            all_beams.push((input.beams[p] % 5) as u8);
            branch.push(1);
        }
    }
    ensure!(!original.is_empty(), "no TX-quality-approved pulses");
    ensure!(
        mismatches == 0,
        "unmodified MF disagrees with saved range/Doppler at {mismatches} pulses"
    );
    if input.saved.is_none() || inject > 0. || compared.iter().any(|v| !*v) {
        // Production uses a median over each twenty-pulse batch, not per pulse.
        for i in 0..original.len() {
            if compared[i] && inject == 0. {
                continue;
            }
            let lo = i / 20 * 20;
            let hi = (lo + 20).min(floors.len());
            original[i].snr_linear = (peak_powers[i] / median(&floors[lo..hi]) - 1.) as f64;
        }
        let mut oi = 0;
        for i in 0..all.len() {
            if branch[i] == 0 {
                all[i].snr_linear = original[oi].snr_linear;
                oi += 1;
            }
        }
    }
    if input.saved.is_some() && inject == 0. && skipped == 0 {
        let max_error = (0..original.len())
            .filter(|&i| compared[i])
            .map(|i| {
                let lo = i / 20 * 20;
                let hi = (lo + 20).min(floors.len());
                let value = (peak_powers[i] / median(&floors[lo..hi]) - 1.) as f64;
                (value - original[i].snr_linear).abs() / original[i].snr_linear.max(1.)
            })
            .fold(0., f64::max);
        ensure!(
            max_error < 0.001,
            "saved peak-score disagreement {max_error}"
        );
    }
    let dsp_s = started.elapsed().as_secs_f64();
    let old = baseline(&original, &original_phase)?;
    let proposed = split_phase_sensitive(&all, &phases, 0.65, 0.05)?;
    let matching_injection = |points: &[Point], tracks: &[Track]| -> u64 {
        if inject == 0. && input.saved.is_some() {
            return 0;
        }
        tracks
            .iter()
            .flat_map(|t| t.members.iter())
            .filter(|&&i| {
                let t = (points[i].sample_idx - input.samples[0]) as f64 / 1e6;
                (points[i].range_km - (105. - 20. * t)).abs() < 0.6
                    && (points[i].radial_velocity_km_s + 20.).abs() < 3.
            })
            .count() as u64
    };
    let old_hits = matching_injection(&original, &old);
    let new_hits = matching_injection(&all, &proposed);
    let temporary = output.with_extension(format!("{}.partial", std::process::id()));
    let file = hdf5::File::create(&temporary)?;
    if save_rti {
        let g = file.create_group("preselection_rti")?;
        g.new_dataset_builder()
            .with_data(&range_axis)
            .create("range_km")?;
        g.new_dataset_builder()
            .with_data(&original.iter().map(|p| p.sample_idx).collect::<Vec<_>>())
            .create("sample_idx")?;
        for (name, values) in [
            ("original_peak_power_over_median_db", &raw_rti),
            ("residual_peak_power_over_median_db", &residual_rti),
        ] {
            g.new_dataset::<f32>()
                .shape([original.len(), range_axis.len()])
                .create(name)?
                .write_raw(values)?;
        }
    }
    file.new_dataset_builder()
        .with_data(
            option_env!("PANSY_NATIVE_BUILD_REVISION")
                .unwrap_or("unrecorded-development")
                .as_bytes(),
        )
        .create("build_source_commit")?;
    println!("BASELINE");
    write_points(
        &file.create_group("baseline")?,
        &original,
        &old,
        &vec![0; original.len()],
        &original_phase,
        &original_beams,
    )?;
    println!("EXPERIMENTAL");
    write_points(
        &file.create_group("experimental")?,
        &all,
        &proposed,
        &branch,
        &phases,
        &all_beams,
    )?;
    for (name, value) in [
        ("dsp_s", dsp_s),
        ("total_s", started.elapsed().as_secs_f64()),
        ("injected_amplitude_over_tail_rms", inject as f64),
    ] {
        file.new_attr::<f64>().create(name)?.write_scalar(&value)?;
    }
    for (name, value) in [
        ("baseline_injection_hits", old_hits),
        ("experimental_injection_hits", new_hits),
        ("synthetic_input", input.saved.is_none() as u64),
        ("offline_only", 1u64),
        ("saved_peak_mismatches", mismatches),
        ("skipped_tx_pulses", skipped),
        ("input_pulses", input.samples.len() as u64),
        (
            "saved_peak_comparison_pulses",
            compared.iter().filter(|&&v| v).count() as u64,
        ),
    ] {
        file.new_attr::<u64>().create(name)?.write_scalar(&value)?;
    }
    file.flush()?;
    drop(file);
    std::fs::rename(&temporary, output)?;
    println!("INJECTION_SUPPORT baseline={old_hits} experimental={new_hits}");
    println!("SUMMARY pulses={} candidates={} baseline_tracks={} experimental_tracks={} dsp_s={dsp_s:.3} total_s={:.3} injection={inject}",original.len(),all.len(),old.len(),proposed.len(),started.elapsed().as_secs_f64());
    Ok(())
}
fn main() -> Result<()> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let save_rti = args.iter().any(|a| a == "--rti");
    args.retain(|a| a != "--rti");
    ensure!(
        args.len() == 2 || args.len() == 4,
        "usage: raw_sensitive INPUT.h5|--synthetic OUTPUT.h5 [--inject NOISE_RMS_RATIO] [--rti]"
    );
    let inject = if args.len() == 4 {
        ensure!(args[2] == "--inject", "expected --inject");
        args[3].parse()?
    } else {
        0.
    };
    let input = if args[0] == "--synthetic" {
        synthetic()
    } else {
        load(Path::new(&args[0]))?
    };
    run(input, Path::new(&args[1]), inject, save_rti)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn native_raw_pipeline_recovers_target_hidden_behind_stationary_echo() {
        let path = std::env::temp_dir().join(format!(
            "pansy-sensitive-{}-{}.h5",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        run(synthetic(), &path, 0., true).unwrap();
        let f = hdf5::File::open(&path).unwrap();
        let old = f.group("baseline").unwrap();
        let new = f.group("experimental").unwrap();
        assert_eq!(old.attr("tracks").unwrap().read_scalar::<u64>().unwrap(), 0);
        assert_eq!(new.attr("tracks").unwrap().read_scalar::<u64>().unwrap(), 1);
        let samples = new
            .dataset("sample_idx")
            .unwrap()
            .read_raw::<u64>()
            .unwrap();
        let ranges = new.dataset("range_km").unwrap().read_raw::<f32>().unwrap();
        let labels = new.dataset("track_id").unwrap().read_raw::<i32>().unwrap();
        let selected: Vec<_> = (0..labels.len()).filter(|&i| labels[i] >= 0).collect();
        assert!(selected.len() >= 40);
        let correct = selected
            .iter()
            .filter(|&&i| {
                let t = (samples[i] - 1_746_000_000_000_000) as f64 / 1e6;
                (ranges[i] as f64 - (105. - 20. * t)).abs() < 0.6
            })
            .count();
        assert!(correct as f64 >= 0.9 * selected.len() as f64);
        drop(f);
        std::fs::remove_file(path).unwrap();
    }
}
