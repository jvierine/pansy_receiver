//! Compatibility and duplicate checks for the existing detection metadata stream.
use crate::{Point, Track};
pub fn legacy_model(track: &Track, points: &[Point]) -> Vec<f64> {
    let dt = track
        .members
        .iter()
        .map(|&i| (points[i].sample_idx as i128 - track.epoch_sample as i128) as f64 / 1e6)
        .sum::<f64>()
        / track.members.len() as f64;
    let a = track.radial_acceleration_km_s2;
    let mut model = vec![
        track.range_at_epoch_km + track.radial_velocity_km_s * dt + 0.5 * a * dt * dt,
        track.radial_velocity_km_s + a * dt,
        0.5 * a,
    ];
    let duration =
        points[*track.members.last().unwrap()].sample_idx - points[track.members[0]].sample_idx;
    if duration >= 250_000 {
        model.push(0.);
    }
    model
}
pub fn matches_existing(
    sample: u64,
    range_km: f64,
    velocity_m_s: f64,
    existing: &[(u64, f64, f64)],
) -> bool {
    existing.iter().any(|&(t, r, v)| {
        if t.abs_diff(sample) > 250_000 {
            return false;
        }
        let dt = (sample as i128 - t as i128) as f64 / 1e6;
        (r + v / 1000. * dt - range_km).abs() < 0.75 && (v - velocity_m_s).abs() < 8000.
    })
}

/// The existing publication guard, shared with the CLI so encounter-counting
/// regressions exercise the actual decision rather than an imitation of it.
pub fn duplicates_existing_track(
    proposal: &[(u64, f64, f64)],
    existing: &[(u64, f64, f64)],
) -> bool {
    let hits = proposal
        .iter()
        .filter(|&&(t, r, v)| matches_existing(t, r, v, existing))
        .count();
    hits >= 4 && hits * 3 >= proposal.len()
}
