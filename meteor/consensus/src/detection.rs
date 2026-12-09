//! Experimental shadow detector: joint kinematic proposals, alternative-peak
//! consolidation, and held-out within-beam phase evidence. No production I/O.
use crate::{beam_motion, phase, Config, Point, Track};
use anyhow::{ensure, Result};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(i32)]
pub enum Decision {
    Unresolved = 0,
    StationaryCompatible = 1,
    PhaseInconsistent = 2,
    RadialHead = 3,
    AngularHead = 4,
}
impl Decision {
    pub fn accepted(self) -> bool {
        matches!(self, Self::RadialHead | Self::AngularHead)
    }
}
#[derive(Debug)]
pub struct Candidate {
    pub track: Track,
    pub decision: Decision,
    pub evidence: beam_motion::Evidence,
    pub speed_km_s: f64,
    pub moving_range_error_km: f64,
    pub stationary_range_error_km: f64,
}
fn coherence(a: &[f32; 14], b: &[f32; 14]) -> f64 {
    let (mut re, mut im) = (0., 0.);
    for ch in 0..7 {
        let (ar, ai, br, bi) = (
            a[ch * 2] as f64,
            a[ch * 2 + 1] as f64,
            b[ch * 2] as f64,
            b[ch * 2 + 1] as f64,
        );
        let norm = ar.hypot(ai) * br.hypot(bi);
        re += (ar * br + ai * bi) / norm;
        im += (ai * br - ar * bi) / norm;
    }
    (re * re + im * im) / 49.
}
fn same_echo(p: &[Point], s: &[[f32; 14]], a: &Track, b: &Track) -> bool {
    let mut pairs = 0;
    let mut good = 0;
    let ma: BTreeMap<_, _> = a.members.iter().map(|&i| (p[i].sample_idx, i)).collect();
    for &j in &b.members {
        if let Some(&i) = ma.get(&p[j].sample_idx) {
            pairs += 1;
            // The Doppler peak is oversampled relative to the 132-us pulse.
            // Broader competition is allowed only with matching range AND phase.
            if (p[i].range_km - p[j].range_km).abs() <= 0.75
                && (p[i].radial_velocity_km_s - p[j].radial_velocity_km_s).abs() <= 8.
                && coherence(&s[i], &s[j]) >= 0.65
            {
                good += 1;
            }
        }
    }
    if pairs >= 6 && good as f64 >= 0.6 * pairs as f64 {
        return true;
    }
    false
}
fn merge(p: &[Point], a: Track, b: Track) -> Track {
    let c = Config::default();
    let epoch = a.epoch_sample;
    let model = (
        a.range_at_epoch_km,
        a.radial_velocity_km_s,
        a.radial_acceleration_km_s2,
    );
    let mut by_pulse: BTreeMap<u64, (usize, f64)> = BTreeMap::new();
    for i in a.members.into_iter().chain(b.members) {
        let (r, v) = crate::residual(&p[i], epoch, model, &c);
        let score = r * r + 0.25 * v * v;
        let entry = by_pulse.entry(p[i].sample_idx).or_insert((i, score));
        if score < entry.1 {
            *entry = (i, score);
        }
    }
    let ids: Vec<_> = by_pulse.values().map(|v| v.0).collect();
    let t0 = p[ids[0]].sample_idx;
    let shift = (t0 as i128 - epoch as i128) as f64 / c.sample_rate_hz;
    let fallback = (
        model.0 + model.1 * shift + 0.5 * model.2 * shift * shift,
        model.1 + model.2 * shift,
        model.2,
    );
    let model = crate::fit(p, &ids, t0, &c).unwrap_or(fallback);
    Track {
        members: ids,
        epoch_sample: t0,
        range_at_epoch_km: model.0,
        radial_velocity_km_s: model.1,
        radial_acceleration_km_s2: model.2,
    }
}
pub fn consolidate(p: &[Point], s: &[[f32; 14]], mut tracks: Vec<Track>) -> Vec<Track> {
    tracks.sort_by_key(|t| std::cmp::Reverse(t.members.len()));
    let mut result: Vec<Track> = vec![];
    for t in tracks {
        if let Some(i) = result.iter().position(|old| same_echo(p, s, old, &t)) {
            let a = result.remove(i);
            result.insert(i, merge(p, a, t));
        } else {
            result.push(t);
        }
    }
    // A union can supply enough shared samples to identify another alternative.
    let mut changed = true;
    while changed {
        changed = false;
        'scan: for i in 0..result.len() {
            for j in i + 1..result.len() {
                if same_echo(p, s, &result[i], &result[j]) {
                    let b = result.remove(j);
                    let a = result.remove(i);
                    result.insert(i, merge(p, a, b));
                    changed = true;
                    break 'scan;
                }
            }
        }
    }
    result.sort_by_key(|t| t.epoch_sample);
    result
}
/// Independent range prediction on the final third, with the kinematic fit
/// trained only on the first two thirds. This avoids unstable weak-pulse
/// Doppler endpoint medians while explicitly comparing a stationary-range null.
pub fn range_prediction(p: &[Point], ids: &[usize]) -> (f64, f64) {
    let n = ids.len() * 2 / 3;
    if n < 4 || n >= ids.len() {
        return (f64::INFINITY, f64::INFINITY);
    }
    let epoch = p[ids[0]].sample_idx;
    let c = Config::default();
    let Some(model) = crate::fit(p, &ids[..n], epoch, &c) else {
        return (f64::INFINITY, f64::INFINITY);
    };
    let median = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        (v[(v.len() - 1) / 2] + v[v.len() / 2]) * 0.5
    };
    let r0 = median(ids[..n].iter().map(|&i| p[i].range_km).collect());
    let moving = median(
        ids[n..]
            .iter()
            .map(|&i| {
                let (r, _) = crate::residual(&p[i], epoch, model, &c);
                r.abs() * c.range_tolerance_km
            })
            .collect(),
    );
    let stationary = median(
        ids[n..]
            .iter()
            .map(|&i| (p[i].range_km - r0).abs())
            .collect(),
    );
    (moving, stationary)
}

pub fn select(
    p: &[Point],
    s: &[[f32; 14]],
    beams: &[u8],
    positions: &[[f64; 3]; 7],
) -> Result<Vec<Candidate>> {
    ensure!(
        p.len() == beams.len() && beams.iter().all(|b| *b < 5),
        "beam/candidate shape"
    );
    select_with_short_arcs(p, s, beams, positions, false)
}

/// Isolated short-arc comparison. The established profile remains the default.
pub fn select_with_short_arcs(
    p: &[Point],
    s: &[[f32; 14]],
    beams: &[u8],
    positions: &[[f64; 3]; 7],
    allow_short_radial: bool,
) -> Result<Vec<Candidate>> {
    ensure!(
        p.len() == beams.len() && beams.iter().all(|b| *b < 5),
        "beam/candidate shape"
    );
    let proposals = phase::split_phase_proposals(p, s, 0.65, 0.05)?;
    let tracks = consolidate(p, s, proposals);
    let mut result = vec![];
    for t in tracks {
        let times: Vec<_> = t.members.iter().map(|&i| p[i].sample_idx).collect();
        let amp: Vec<_> = t.members.iter().map(|&i| s[i]).collect();
        let beam: Vec<_> = t.members.iter().map(|&i| beams[i]).collect();
        let e = beam_motion::fit(&times, &amp, &beam, positions)?;
        let r = t.members.iter().map(|&i| p[i].range_km).sum::<f64>() / t.members.len() as f64;
        let radial = t.radial_velocity_km_s
            + 0.5 * t.radial_acceleration_km_s2 * (times[times.len() - 1] - times[0]) as f64 / 1e6;
        let speed = radial.hypot(r * e.du_s.hypot(e.dv_s));
        let enough = t.members.len() >= 12
            && times[times.len() - 1] - times[0] >= 120_000
            && e.tested_points >= 3;
        let (moving_range, stationary_range) = range_prediction(p, &t.members);
        let radial_evidence = moving_range <= 0.75 && moving_range + 0.15 < stationary_range;
        let strong_seeds = t.members.iter().filter(|&&i| p[i].snr_linear >= 7.).count();
        let short_radial = allow_short_radial
            && t.members.len() >= 6
            && times[times.len() - 1] - times[0] >= 60_000
            && e.tested_points >= 2
            && strong_seeds >= 4
            && (10. ..=100.).contains(&radial.abs())
            && moving_range <= 0.3
            && moving_range + 0.3 < stationary_range
            && e.stationary_prediction.max(e.moving_prediction) >= 0.70;
        let decision = if !enough && short_radial {
            Decision::RadialHead
        } else if !enough {
            Decision::Unresolved
        } else if radial.abs() >= 10.
            && radial_evidence
            && e.stationary_prediction.max(e.moving_prediction) >= 0.5
        {
            Decision::RadialHead
        } else if e.coherent_baselines >= 4
            && e.rate_rms <= 3.
            && e.moving_prediction >= 0.6
            && e.moving_prediction - e.stationary_prediction >= 0.1
            && (10. ..=100.).contains(&speed)
        {
            Decision::AngularHead
        } else if e.stationary_prediction >= 0.6
            && e.moving_prediction - e.stationary_prediction < 0.1
        {
            Decision::StationaryCompatible
        } else {
            Decision::PhaseInconsistent
        };
        result.push(Candidate {
            track: t,
            decision,
            evidence: e,
            speed_km_s: speed,
            moving_range_error_km: moving_range,
            stationary_range_error_km: stationary_range,
        });
    }
    Ok(result)
}
