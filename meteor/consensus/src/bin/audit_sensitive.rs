//! Native compact-result audit: unique injection support and phase-rate motion.
use anyhow::{ensure, Result};
use pansy_meteor_consensus::angular;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};
fn median(values: &[f32]) -> f64 {
    let mut v = values.to_vec();
    v.sort_by(f32::total_cmp);
    (v[(v.len() - 1) / 2] as f64 + v[v.len() / 2] as f64) * 0.5
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    ensure!(args.len() == 2, "usage: audit_sensitive INPUT.h5 OUTPUT.h5");
    ensure!(
        !Path::new(&args[1]).exists(),
        "refusing to overwrite output"
    );
    let input = hdf5::File::open(&args[0])?;
    let output = hdf5::File::create(&args[1])?;
    let pos = angular::module_positions(
        include_str!("../../../../cfg/connections.txt"),
        include_str!("../../../../cfg/antpos.csv"),
    )?;
    output
        .new_dataset_builder()
        .with_data(args[0].as_bytes())
        .create("source_result_path")?;
    output
        .new_dataset::<f64>()
        .shape([7, 3])
        .create("receiver_positions_m")?
        .write_raw(
            &pos.iter()
                .flat_map(|p| p.iter().copied())
                .collect::<Vec<_>>(),
        )?;
    let amplitude = input
        .attr("injected_amplitude_over_tail_rms")?
        .read_scalar::<f64>()?;
    output
        .new_attr::<f64>()
        .create("injection_amplitude_vs_tail_rms_db")?
        .write_scalar(&(20. * amplitude.log10()))?;
    println!(
        "INJECTION_AMPLITUDE_VS_TAIL_RMS_DB {:.2}",
        20. * amplitude.log10()
    );
    let injection = input
        .attr("injected_amplitude_over_tail_rms")?
        .read_scalar::<f64>()?
        > 0.
        || input.attr("synthetic_input")?.read_scalar::<u64>()? > 0;
    for name in ["baseline", "experimental"] {
        let g = input.group(name)?;
        let out = output.create_group(name)?;
        let samples = g.dataset("sample_idx")?.read_raw::<u64>()?;
        let ranges = g.dataset("range_km")?.read_raw::<f32>()?;
        let velocities = g.dataset("doppler_m_s")?.read_raw::<f32>()?;
        let labels = g.dataset("track_id")?.read_raw::<i32>()?;
        let raw = g.dataset("receiver_phase_iq")?.read_raw::<f32>()?;
        ensure!(
            ranges.len() == samples.len()
                && labels.len() == samples.len()
                && velocities.len() == samples.len()
                && raw.len() == samples.len() * 14,
            "result shapes"
        );
        let phase: Vec<[f32; 14]> = raw
            .chunks_exact(14)
            .map(|v| v.try_into().unwrap())
            .collect();
        let mut tracks: BTreeMap<i32, Vec<usize>> = BTreeMap::new();
        for (i, &label) in labels.iter().enumerate() {
            if label >= 0 {
                tracks.entry(label).or_default().push(i);
            }
        }
        let (mut hits, mut head_hits) = (BTreeSet::new(), BTreeSet::new());
        let mut head_count = 0u64;
        let epoch = *samples
            .first()
            .ok_or_else(|| anyhow::anyhow!("empty result"))?;
        for (&id, ids) in &tracks {
            let t: Vec<_> = ids.iter().map(|&i| samples[i]).collect();
            let a: Vec<_> = ids.iter().map(|&i| phase[i]).collect();
            let r = median(&ids.iter().map(|&i| ranges[i]).collect::<Vec<_>>());
            let v = median(&ids.iter().map(|&i| velocities[i]).collect::<Vec<_>>()) / 1000.;
            let audit = angular::audit(&t, &a, r, v, &pos)?;
            if audit.head_like {
                head_count += 1;
            }
            for &i in ids {
                if injection {
                    let dt = (samples[i] - epoch) as f64 / 1e6;
                    if (ranges[i] as f64 - (105. - 20. * dt)).abs() < 0.6
                        && (velocities[i] as f64 / 1000. + 20.).abs() < 3.
                    {
                        hits.insert(samples[i]);
                        if audit.head_like {
                            head_hits.insert(samples[i]);
                        }
                    }
                }
            }
            println!("{name} track={id} n={} radial={v:.2}km/s transverse_lower_bound={:.2}km/s speed_lower_bound={:.2}km/s coherent_baselines={} phase_rate_rms={:.2}rad/s provisional_head_like={}",ids.len(),audit.transverse_lower_bound_km_s,audit.speed_lower_bound_km_s,audit.coherent_baselines,audit.phase_rate_rms_rad_s,audit.head_like);
            let row = out.create_group(&format!("track_{id}"))?;
            for (key, value) in [
                ("radial_velocity_km_s", v),
                ("du_s", audit.du_s),
                ("dv_s", audit.dv_s),
                (
                    "transverse_lower_bound_km_s",
                    audit.transverse_lower_bound_km_s,
                ),
                ("speed_lower_bound_km_s", audit.speed_lower_bound_km_s),
                ("phase_rate_rms_rad_s", audit.phase_rate_rms_rad_s),
            ] {
                row.new_attr::<f64>().create(key)?.write_scalar(&value)?;
            }
            row.new_attr::<u64>()
                .create("head_like")?
                .write_scalar(&(audit.head_like as u64))?;
        }
        for (key, value) in [
            ("unique_injection_pulses", hits.len() as u64),
            ("head_like_unique_injection_pulses", head_hits.len() as u64),
            ("head_like_tracks", head_count),
        ] {
            out.new_attr::<u64>().create(key)?.write_scalar(&value)?;
        }
        println!("AUDIT_SUMMARY {name} unique_injection_pulses={} head_like_unique_injection_pulses={} provisional_head_like_tracks={head_count}",hits.len(),head_hits.len());
    }
    output.flush()?;
    Ok(())
}
