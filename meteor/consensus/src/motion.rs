//! Replay-only range-motion evidence independent of the joint range/Doppler fit.
//! Tolerances are engineering gates, not calibrated confidence intervals.
use crate::{Config, Point};

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    (values[(n - 1) / 2] + values[n / 2]) * 0.5
}

/// Compare separated thirds of a candidate. A stationary layer with a Doppler
/// sidelobe must not pass solely because Doppler constrains the joint fit.
/// Unresolved radial motion is deliberately not accepted by this offline profile;
/// transverse head echoes need independent angular-motion evidence in future.
pub fn resolved_motion(points: &[Point], ids: &[usize], config: &Config) -> bool {
    if ids.len() < 6 {
        return false;
    }
    let n = ids.len() / 3;
    let epoch = points[ids[0]].sample_idx;
    let summary = |group: &[usize]| {
        let t = median(
            group
                .iter()
                .map(|&i| {
                    (points[i].sample_idx as i128 - epoch as i128) as f64 / config.sample_rate_hz
                })
                .collect(),
        );
        let r = median(group.iter().map(|&i| points[i].range_km).collect());
        let v = median(
            group
                .iter()
                .map(|&i| points[i].radial_velocity_km_s)
                .collect(),
        );
        // Detrend within each third before estimating range scatter. Do not
        // count the expected movement itself as measurement uncertainty.
        let residual: Vec<_> = group
            .iter()
            .map(|&i| {
                let ti =
                    (points[i].sample_idx as i128 - epoch as i128) as f64 / config.sample_rate_hz;
                points[i].range_km - v * (ti - t)
            })
            .collect();
        let center = median(residual.clone());
        let mad = median(residual.iter().map(|x| (x - center).abs()).collect());
        (t, r, v, mad)
    };
    let left = summary(&ids[..n]);
    let right = summary(&ids[ids.len() - n..]);
    let dt = right.0 - left.0;
    let observed = right.1 - left.1;
    let predicted = 0.5 * (left.2 + right.2) * dt;
    // Approximately one 1-us range sample plus a modest velocity allowance.
    // These constants must be validated on labelled raw replays before use live.
    let range_allowance = 0.15 + 2.0 * (left.3 + right.3);
    dt > 0.
        && observed.abs() > range_allowance
        && (observed - predicted).abs() <= range_allowance + 0.75 * dt
}
