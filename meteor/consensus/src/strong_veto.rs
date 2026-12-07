//! Conservative stationary-layer veto for established strong candidates.
//! Short or ambiguous tracks remain unchanged.
use crate::{beam_motion, detection, Point};
use anyhow::Result;
pub fn stationary_layer(
    p: &[Point],
    s: &[[f32; 14]],
    beams: &[u8],
    ids: &[usize],
    positions: &[[f64; 3]; 7],
) -> Result<bool> {
    if ids.len() < 20 || p[*ids.last().unwrap()].sample_idx - p[ids[0]].sample_idx < 250_000 {
        return Ok(false);
    }
    let mut r: Vec<_> = ids.iter().map(|&i| p[i].range_km).collect();
    r.sort_by(f64::total_cmp);
    if r[r.len() * 9 / 10] - r[r.len() / 10] > 0.301 {
        return Ok(false);
    }
    let (moving, stationary) = detection::range_prediction(p, ids);
    if stationary + 0.15 >= moving {
        return Ok(false);
    }
    let t: Vec<_> = ids.iter().map(|&i| p[i].sample_idx).collect();
    let a: Vec<_> = ids.iter().map(|&i| s[i]).collect();
    let b: Vec<_> = ids.iter().map(|&i| beams[i]).collect();
    let evidence = beam_motion::fit(&t, &a, &b, positions)?;
    Ok(evidence.tested_points >= 6
        && evidence.stationary_prediction >= 0.8
        && evidence.moving_prediction - evidence.stationary_prediction <= 0.02)
}
