//! Native shadow selection; accepts bounded candidate HDF5, never raw/production metadata.
use anyhow::{ensure, Result};
use pansy_meteor_consensus::{angular, detection, Point};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
    time::Instant,
};
fn main() -> Result<()> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let short_arc_trial = args.iter().any(|s| s == "--short-arc-trial");
    args.retain(|s| s != "--short-arc-trial");
    let radial_only = args.iter().any(|s| s == "--radial-only");
    args.retain(|s| s != "--radial-only");
    ensure!(
        args.len() == 2 || args.len() == 4,
        "usage: select_sensitive INPUT.h5 OUTPUT.h5 [--index RAW_INDEX.h5]"
    );
    ensure!(
        !Path::new(&args[1]).exists(),
        "refusing to overwrite selection output"
    );
    let started = Instant::now();
    let f = hdf5::File::open(&args[0])?;
    let g = f.group("experimental")?;
    let samples = g.dataset("sample_idx")?.read_raw::<u64>()?;
    let ranges = g.dataset("range_km")?.read_raw::<f32>()?;
    let v = g.dataset("doppler_m_s")?.read_raw::<f32>()?;
    let db = g.dataset("excess_over_median_db")?.read_raw::<f32>()?;
    let phase_raw = g.dataset("receiver_phase_iq")?.read_raw::<f32>()?;
    let n = samples.len();
    ensure!(
        n <= 16384
            && ranges.len() == n
            && v.len() == n
            && db.len() == n
            && phase_raw.len() == n * 14,
        "candidate shape/window limit"
    );
    let phase: Vec<[f32; 14]> = phase_raw
        .chunks_exact(14)
        .map(|x| x.try_into().unwrap())
        .collect();
    let beams: Vec<u8> = if g.link_exists("beam_id") {
        g.dataset("beam_id")?.read_raw()?
    } else {
        ensure!(
            args.len() == 4 && args[2] == "--index",
            "historical candidates require explicit beam index"
        );
        let index = hdf5::File::open(&args[3])?;
        let t = index.dataset("sample_idx")?.read_raw::<u64>()?;
        let b = index.dataset("beam_position")?.read_raw::<i32>()?;
        ensure!(
            t.len() == b.len() && b.iter().all(|x| (0..20).contains(x)),
            "beam index shape"
        );
        let map: BTreeMap<_, _> = t
            .into_iter()
            .zip(b.into_iter().map(|b| (b % 5) as u8))
            .collect();
        samples
            .iter()
            .map(|t| {
                map.get(t)
                    .copied()
                    .ok_or_else(|| anyhow::anyhow!("missing beam sample {t}"))
            })
            .collect::<Result<_>>()?
    };
    let points: Vec<_> = (0..n)
        .map(|i| Point {
            sample_idx: samples[i],
            range_km: ranges[i] as f64,
            radial_velocity_km_s: v[i] as f64 / 1000.,
            snr_linear: 10f64.powf(db[i] as f64 / 10.),
        })
        .collect();
    let pos = angular::module_positions(
        include_str!("../../../../cfg/connections.txt"),
        include_str!("../../../../cfg/antpos.csv"),
    )?;
    let mut candidates =
        detection::select_with_short_arcs(&points, &phase, &beams, &pos, short_arc_trial)?;
    // Angular-only candidates stay unresolved until real-data point-source
    // discrimination from PMSE is validated separately.
    if radial_only {
        for c in &mut candidates {
            if c.decision == detection::Decision::AngularHead
                || c.track.radial_velocity_km_s.abs() > 100.
            {
                c.decision = detection::Decision::Unresolved;
            }
        }
    }
    let mut labels = vec![-1i32; n];
    let mut accepted = vec![-1i32; n];
    let mut decisions = vec![-1i32; n];
    let mut heads = 0;
    let injection = f
        .attr("injected_amplitude_over_tail_rms")?
        .read_scalar::<f64>()?
        > 0.
        || f.attr("synthetic_input")?.read_scalar::<u64>()? > 0;
    let epoch = *samples
        .first()
        .ok_or_else(|| anyhow::anyhow!("empty candidates"))?;
    let mut truth = BTreeSet::new();
    let mut head_truth = BTreeSet::new();
    let temp = Path::new(&args[1]).with_extension(format!("{}.partial", std::process::id()));
    let out = hdf5::File::create(&temp)?;
    out.new_dataset_builder()
        .with_data(
            option_env!("PANSY_NATIVE_BUILD_REVISION")
                .unwrap_or("unrecorded-development")
                .as_bytes(),
        )
        .create("build_source_commit")?;
    out.new_dataset_builder()
        .with_data(args[0].as_bytes())
        .create("source_result_path")?;
    out.new_dataset_builder()
        .with_data(if radial_only && short_arc_trial {
            b"pansy-sensitive-v3.1-radial-short".as_slice()
        } else if short_arc_trial {
            b"pansy-sensitive-v2-short-radial-trial".as_slice()
        } else {
            b"pansy-sensitive-v2-beam-heldout".as_slice()
        })
        .create("algorithm")?;
    out.new_dataset_builder().with_data(b"0 unresolved;1 stationary-compatible;2 phase-inconsistent;3 radial-head-candidate;4 angular-head-candidate").create("decision_codes")?;
    for (k, c) in candidates.iter().enumerate() {
        let is_head = c.decision.accepted();
        let id = if is_head {
            heads += 1;
            heads - 1
        } else {
            -1
        };
        let mut local_truth = 0;
        for &i in &c.track.members {
            labels[i] = k as i32;
            decisions[i] = c.decision as i32;
            accepted[i] = id;
            let dt = (samples[i] - epoch) as f64 / 1e6;
            if injection
                && (points[i].range_km - (105. - 20. * dt)).abs() < 0.6
                && (points[i].radial_velocity_km_s + 20.).abs() < 3.
            {
                local_truth += 1;
                truth.insert(samples[i]);
                if is_head {
                    head_truth.insert(samples[i]);
                }
            }
        }
        if is_head && !injection {
            // Ready-to-write Digital Metadata payload; arithmetic stays native.
            let payload = out.create_group(&format!("retained_{id}"))?;
            let ids = &c.track.members;
            payload
                .new_dataset_builder()
                .with_data(&ids.iter().map(|&i| samples[i]).collect::<Vec<_>>())
                .create("tx_idx")?;
            for (name, data) in [
                (
                    "range",
                    ids.iter()
                        .map(|&i| points[i].range_km as f32)
                        .collect::<Vec<_>>(),
                ),
                (
                    "doppler",
                    ids.iter()
                        .map(|&i| (points[i].radial_velocity_km_s * 1000.) as f32)
                        .collect(),
                ),
                (
                    "snr",
                    ids.iter().map(|&i| points[i].snr_linear as f32).collect(),
                ),
            ] {
                payload
                    .new_dataset_builder()
                    .with_data(&data)
                    .create(name)?;
            }
            payload
                .new_dataset_builder()
                .with_data(&ids.iter().map(|&i| beams[i] as i32).collect::<Vec<_>>())
                .create("beam")?;
            payload
                .new_dataset::<f32>()
                .shape([ids.len(), 14])
                .create("receiver_phase_iq")?
                .write_raw(&ids.iter().flat_map(|&i| phase[i]).collect::<Vec<_>>())?;
            payload
                .new_dataset_builder()
                .with_data(&pansy_meteor_consensus::publication::legacy_model(
                    &c.track, &points,
                ))
                .create("xhat")?;
            payload
                .new_attr::<u64>()
                .create("epoch_sample")?
                .write_scalar(&c.track.epoch_sample)?;
        }
        let row = out.create_group(&format!("track_{k}"))?;
        row.new_attr::<i32>()
            .create("decision")?
            .write_scalar(&(c.decision as i32))?;
        row.new_attr::<u64>()
            .create("points")?
            .write_scalar(&(c.track.members.len() as u64))?;
        for (name, value) in [
            ("tested_phase_points", c.evidence.tested_points as u64),
            ("coherent_baselines", c.evidence.coherent_baselines as u64),
            (
                "strong_seed_points",
                c.track
                    .members
                    .iter()
                    .filter(|&&i| points[i].snr_linear >= 7.)
                    .count() as u64,
            ),
        ] {
            row.new_attr::<u64>().create(name)?.write_scalar(&value)?;
        }
        for (name, value) in [
            ("speed_km_s", c.speed_km_s),
            ("moving_range_error_km", c.moving_range_error_km),
            ("stationary_range_error_km", c.stationary_range_error_km),
            ("radial_velocity_km_s", c.track.radial_velocity_km_s),
            ("stationary_prediction", c.evidence.stationary_prediction),
            ("moving_prediction", c.evidence.moving_prediction),
            ("phase_rate_rms", c.evidence.rate_rms),
        ] {
            row.new_attr::<f64>().create(name)?.write_scalar(&value)?;
        }
        println!("V2 track={k} n={} decision={:?} radial={:.2}km/s speed={:.2}km/s stationary_cv={:.3} moving_cv={:.3} rate_rms={:.2}rad/s injected_points={local_truth}",c.track.members.len(),c.decision,c.track.radial_velocity_km_s,c.speed_km_s,c.evidence.stationary_prediction,c.evidence.moving_prediction,c.evidence.rate_rms);
    }
    for (name, data) in [
        ("proposal_track_id", labels),
        ("head_track_id", accepted),
        ("decision", decisions),
    ] {
        out.new_dataset_builder().with_data(&data).create(name)?;
    }
    out.new_dataset_builder()
        .with_data(&samples)
        .create("sample_idx")?;
    for (name, value) in [
        ("head_candidates", heads as u64),
        ("consolidated_candidates", candidates.len() as u64),
        ("unique_injection_pulses", truth.len() as u64),
        ("head_unique_injection_pulses", head_truth.len() as u64),
        ("shadow_only", 1u64),
    ] {
        out.new_attr::<u64>().create(name)?.write_scalar(&value)?;
    }
    out.new_attr::<f64>()
        .create("elapsed_s")?
        .write_scalar(&started.elapsed().as_secs_f64())?;
    out.flush()?;
    drop(out);
    std::fs::rename(temp, &args[1])?;
    println!("V2_SUMMARY input_points={n} consolidated={} heads={heads} unique_injection_pulses={} head_unique_injection_pulses={} elapsed_s={:.3}",candidates.len(),truth.len(),head_truth.len(),started.elapsed().as_secs_f64());
    Ok(())
}
