//! Inspect every retained/rejected proposal; counts are components, not meteors.
use anyhow::{bail, ensure, Result};
use rdigital_rf::metadata::{Numeric, Reader};
use std::{collections::BTreeSet, path::Path};
fn floats(v: &Numeric) -> Result<Vec<f64>> {
    match v {
        Numeric::F32(x) => Ok(x.iter().map(|&x| x as f64).collect()),
        Numeric::F64(x) => Ok(x.clone()),
        _ => bail!("floating field"),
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
        a.len() == 3,
        "usage: audit_completeness VALIDATION_ROOT BASELINE_METADATA_ROOT OUTPUT.h5"
    );
    ensure!(!Path::new(&a[2]).exists(), "refusing overwrite");
    let root = Path::new(&a[0]);
    let manifest = hdf5::File::open(root.join("comparison_manifest.h5"))?;
    let start = manifest.attr("start_sample")?.read_scalar::<u64>()?;
    let end = manifest
        .attr("end_sample_exclusive")?
        .read_scalar::<u64>()?;
    let old = Reader::open(&a[1])?.read(
        start.saturating_sub(2_000_000)..end + 2_000_000,
        &["tx_idx", "range", "doppler"],
    )?;
    let mut baseline = vec![];
    let mut baseline_records = vec![];
    for (&key, row) in &old {
        let t = indices(&row["tx_idx"].values)?;
        let r = floats(&row["range"].values)?;
        let v = floats(&row["doppler"].values)?;
        ensure!(t.len() == r.len() && r.len() == v.len(), "baseline shape");
        baseline_records.push((key, t.clone()));
        baseline.extend(t.into_iter().zip(r).zip(v).map(|((t, r), v)| (t, r, v)));
    }
    let mut paths: Vec<_> = std::fs::read_dir(root.join("evidence"))?
        .map(|e| e.map(|x| x.path()))
        .collect::<std::io::Result<_>>()?;
    paths.retain(|p| {
        p.file_name()
            .unwrap()
            .to_string_lossy()
            .ends_with("-published.h5")
    });
    paths.sort();
    let mut exposure = BTreeSet::new();
    let mut rows = vec![];
    let mut selections = vec![];
    let mut decisions = [0u64; 5];
    let (mut accepted_new_components, mut review) = (0u64, vec![]);
    for (frame, path) in paths.iter().enumerate() {
        let stem = path
            .to_string_lossy()
            .trim_end_matches("-published.h5")
            .to_string();
        let raw = hdf5::File::open(format!("{stem}-candidates.h5"))?;
        let selected = hdf5::File::open(format!("{stem}-selection.h5"))?;
        ensure!(
            raw.attr("injected_amplitude_over_tail_rms")?
                .read_scalar::<f64>()?
                == 0.
                && raw.attr("synthetic_input")?.read_scalar::<u64>()? == 0,
            "not a real-data replay"
        );
        exposure.extend(
            raw.dataset("baseline/sample_idx")?
                .read_raw::<u64>()?
                .into_iter()
                .filter(|t| (start..end).contains(t)),
        );
        let t = raw.dataset("experimental/sample_idx")?.read_raw::<u64>()?;
        let r = raw.dataset("experimental/range_km")?.read_raw::<f32>()?;
        let v = raw.dataset("experimental/doppler_m_s")?.read_raw::<f32>()?;
        let db = raw
            .dataset("experimental/excess_over_median_db")?
            .read_raw::<f32>()?;
        let labels = selected.dataset("proposal_track_id")?.read_raw::<i32>()?;
        ensure!(
            t.len() == r.len()
                && t.len() == v.len()
                && t.len() == db.len()
                && t.len() == labels.len(),
            "candidate shape"
        );
        selections.push(format!("{stem}-selection.h5"));
        for name in selected
            .member_names()?
            .into_iter()
            .filter(|n| n.starts_with("track_"))
        {
            let id = name[6..].parse::<i32>()?;
            let g = selected.group(&name)?;
            let ids: Vec<_> = (0..labels.len()).filter(|&i| labels[i] == id).collect();
            ensure!(!ids.is_empty(), "empty proposal");
            let first = ids[0];
            let last = *ids.last().unwrap();
            if t[last] < start || t[first] >= end {
                continue;
            }
            let decision = g.attr("decision")?.read_scalar::<i32>()?;
            ensure!((0..5).contains(&decision), "decision code");
            decisions[decision as usize] += 1;
            let attr = |name: &str| -> Result<f64> { Ok(g.attr(name)?.read_scalar::<f64>()?) };
            let hits = ids
                .iter()
                .filter(|&&i| {
                    pansy_meteor_consensus::publication::matches_existing(
                        t[i],
                        r[i] as f64,
                        v[i] as f64,
                        &baseline,
                    )
                })
                .count();
            let matched = hits >= 4 && hits * 3 >= ids.len();
            let peak = ids
                .iter()
                .map(|&i| db[i] as f64)
                .fold(f64::NEG_INFINITY, f64::max);
            let duration = (t[last] - t[first]) as f64 / 1e6;
            let row = [
                frame as f64,
                id as f64,
                t[first] as f64,
                t[last] as f64,
                ids.len() as f64,
                decision as f64,
                r[first] as f64,
                r[last] as f64,
                attr("radial_velocity_km_s")?,
                peak,
                attr("moving_range_error_km")?,
                attr("stationary_range_error_km")?,
                attr("stationary_prediction")?,
                attr("moving_prediction")?,
                attr("phase_rate_rms")?,
                hits as f64 / ids.len() as f64,
                duration,
            ];
            if decision >= 3 && !matched {
                accepted_new_components += 1;
            }
            if decision < 3
                && !matched
                && duration >= 0.05
                && (r[last] - r[first]).abs() > 0.6
                && row[8].abs() > 5.
            {
                review.push(row);
            }
            rows.push(row);
        }
    }
    let mut exposure_us = 0u64;
    let mut previous = 0;
    for &t in &exposure {
        let end = t + 1600;
        if end > previous {
            exposure_us += end - t.max(previous);
            previous = end;
        }
    }
    let baseline_observed = baseline_records
        .iter()
        .filter(|(_, t)| t.iter().any(|t| exposure.contains(t)))
        .count();
    let out = hdf5::File::create(&a[2])?;
    for (name, value) in [
        ("complete_replay_frames", paths.len() as u64),
        ("unique_pulse_exposure_us", exposure_us),
        ("baseline_records_in_exposure", baseline_observed as u64),
        ("accepted_nonbaseline_components", accepted_new_components),
        ("moving_rejections_for_review", review.len() as u64),
    ] {
        out.new_attr::<u64>().create(name)?.write_scalar(&value)?;
    }
    out.new_dataset::<f64>()
        .shape([rows.len(), 17])
        .create("proposal_rows")?
        .write_raw(&rows.into_iter().flatten().collect::<Vec<_>>())?;
    out.new_dataset_builder().with_data(b"frame,proposal,start_us,end_us,points,decision,range_first_km,range_last_km,radial_km_s,peak_excess_db,moving_range_error_km,stationary_range_error_km,stationary_phase_prediction,moving_phase_prediction,phase_rate_rms,baseline_match_fraction,duration_s").create("proposal_columns")?;
    out.new_dataset_builder()
        .with_data(&decisions)
        .create("components_by_decision")?;
    out.new_dataset_builder()
        .with_data(selections.join("\n").as_bytes())
        .create("selection_paths_utf8")?;
    review.sort_by(|a, b| b[9].total_cmp(&a[9]));
    out.new_dataset::<f64>()
        .shape([review.len(), 17])
        .create("moving_rejections_weakest_last")?
        .write_raw(
            &review
                .iter()
                .flat_map(|r| r.iter().copied())
                .collect::<Vec<_>>(),
        )?;
    println!("COMPLETENESS frames={} exposure_s={:.3} baseline_records={} components_by_decision={decisions:?} accepted_nonbaseline_components={accepted_new_components} moving_rejections={}",paths.len(),exposure_us as f64/1e6,baseline_observed,review.len());
    println!("Component counts include overlapping replay fragments; physical encounter identity and truth require review.");
    for row in review.iter().take(20) {
        println!("REVIEW frame={} proposal={} time_us={:.0} points={} duration_s={:.3} decision={} range_km={:.2}->{:.2} radial_km_s={:.2} peak_db={:.2} range_cv={:.3}/{:.3} phase_cv={:.3}/{:.3}",row[0],row[1],row[2],row[4],row[16],row[5],row[6],row[7],row[8],row[9],row[10],row[11],row[12],row[13]);
    }
    Ok(())
}
