//! Provisional phase-rate audit; phase aliases constant in time cancel out.
//! This is not an absolute direction inversion or a calibrated speed posterior.
use anyhow::{ensure, Result};
use std::collections::BTreeMap;

pub fn module_positions(connections: &str, antennas: &str) -> Result<[[f64; 3]; 7]> {
    let mut sum: BTreeMap<&str, ([f64; 3], usize)> = BTreeMap::new();
    for row in antennas.lines().skip(1) {
        let c: Vec<_> = row.split(',').collect();
        if c.len() < 7 {
            continue;
        }
        let e = sum.entry(c[1]).or_insert(([0.; 3], 0));
        for k in 0..3 {
            e.0[k] += c[k + 4].trim().parse::<f64>()?;
        }
        e.1 += 1;
    }
    let names: Vec<_> = connections
        .lines()
        .take(7)
        .map(|s| s.split(',').next().unwrap())
        .collect();
    ensure!(names.len() == 7, "seven receiver modules required");
    let mut pos = [[0.; 3]; 7];
    for ch in 0..7 {
        let (s, n) = sum
            .get(names[ch])
            .ok_or_else(|| anyhow::anyhow!("missing module {}", names[ch]))?;
        for k in 0..3 {
            pos[ch][k] = s[k] / *n as f64;
        }
    }
    ensure!(
        pos.iter().flatten().all(|x| x.is_finite()),
        "non-finite module positions"
    );
    Ok(pos)
}
#[derive(Debug, Clone)]
pub struct AngularAudit {
    pub du_s: f64,
    pub dv_s: f64,
    pub transverse_lower_bound_km_s: f64,
    pub speed_lower_bound_km_s: f64,
    pub phase_rate_rms_rad_s: f64,
    pub coherent_baselines: usize,
    pub head_like: bool,
}

pub fn audit(
    samples: &[u64],
    phase: &[[f32; 14]],
    range_km: f64,
    radial_km_s: f64,
    pos: &[[f64; 3]; 7],
) -> Result<AngularAudit> {
    ensure!(
        samples.len() == phase.len() && !samples.is_empty(),
        "audit shape"
    );
    ensure!(
        samples.windows(2).all(|p| p[1] > p[0]),
        "audit samples must increase"
    );
    let times: Vec<_> = samples
        .iter()
        .map(|s| (*s - samples[0]) as f64 / 1e6)
        .collect();
    let score = |values: &[(f64, f64)], rate: f64| {
        let (mut re, mut im) = (0., 0.);
        for (i, &(x, y)) in values.iter().enumerate() {
            let (s, c) = (rate * times[i]).sin_cos();
            re += x * c + y * s;
            im += y * c - x * s;
        }
        (re * re + im * im) / (values.len() * values.len()) as f64
    };
    let k = std::f64::consts::TAU * 47e6 / 299792458.;
    let mut rates = vec![];
    for ch in 1..7 {
        let mut values = Vec::new();
        for p in phase {
            let (a, b, c, d) = (
                p[ch * 2] as f64,
                p[ch * 2 + 1] as f64,
                p[0] as f64,
                p[1] as f64,
            );
            let norm = a.hypot(b) * c.hypot(d);
            ensure!(norm.is_finite() && norm > 0., "invalid receiver amplitude");
            values.push(((a * c + b * d) / norm, (b * c - a * d) / norm));
        }
        let mut best = (0., 0.);
        for j in -150..=150 {
            let w = j as f64 * 2.;
            let q = score(&values, w);
            if q > best.1 {
                best = (w, q);
            }
        }
        let center = best.0;
        for j in -20..=20 {
            let w = center + j as f64 * 0.1;
            let q = score(&values, w);
            if q > best.1 {
                best = (w, q);
            }
        }
        rates.push((
            k * (pos[ch][0] - pos[0][0]),
            k * (pos[ch][1] - pos[0][1]),
            best.0,
            best.1,
        ));
    }
    let (mut xx, mut xy, mut yy, mut bx, mut by) = (0., 0., 0., 0., 0.);
    let mut coherent = 0;
    for &(x, y, w, q) in &rates {
        if q < 0.5 || w.abs() >= 300. {
            continue;
        }
        coherent += 1;
        xx += q * x * x;
        xy += q * x * y;
        yy += q * y * y;
        bx += q * x * w;
        by += q * y * w;
    }
    let det = xx * yy - xy * xy;
    let (du, dv) = if det > 1e-6 {
        ((bx * yy - by * xy) / det, (by * xx - bx * xy) / det)
    } else {
        (0., 0.)
    };
    let (mut error, mut weight) = (0., 0.);
    for &(x, y, w, q) in &rates {
        if q >= 0.5 && w.abs() < 300. {
            error += q * (w - x * du - y * dv).powi(2);
            weight += q;
        }
    }
    let rms = if weight > 0. {
        (error / weight).sqrt()
    } else {
        f64::INFINITY
    };
    let tangential = range_km * du.hypot(dv);
    let speed = radial_km_s.hypot(tangential);
    // Horizontal direction-cosine rates give a transverse lower bound. The
    // small vertical module separations are ignored for this near-zenith audit.
    // No calibrated uncertainty is assigned to these engineering gates.
    let head_like = samples.len() >= 12
        && *times.last().unwrap() >= 0.12
        && coherent >= 4
        && rms <= 5.
        && speed >= 10.;
    Ok(AngularAudit {
        du_s: du,
        dv_s: dv,
        transverse_lower_bound_km_s: tangential,
        speed_lower_bound_km_s: speed,
        phase_rate_rms_rad_s: rms,
        coherent_baselines: coherent,
        head_like,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn trial(du: f64, dv: f64, radial: f64) -> AngularAudit {
        let pos = [
            [0., 0., 0.],
            [30., 0., 0.],
            [0., 40., 0.],
            [-25., 10., 0.],
            [20., -30., 0.],
            [-40., -20., 0.],
            [50., 30., 0.],
        ];
        let times: Vec<_> = (0..50).map(|i| 1_746_000_000_000_000 + i * 8000).collect();
        let phase: Vec<_> = (0..50)
            .map(|i| {
                let mut a = [0.; 14];
                for ch in 0..7 {
                    let p = 0.985028 * (pos[ch][0] * du + pos[ch][1] * dv) * i as f64 * 0.008
                        + i as f64 * 2.1;
                    a[ch * 2] = p.cos() as f32;
                    a[ch * 2 + 1] = p.sin() as f32;
                }
                a
            })
            .collect();
        audit(&times, &phase, 90., radial, &pos).unwrap()
    }
    #[test]
    fn near_transverse_head_echo_is_not_rejected_for_low_radial_speed() {
        let a = trial(0.2, -0.1, 0.2);
        assert!(a.head_like, "{a:?}");
        assert!((a.transverse_lower_bound_km_s - 90. * 0.2f64.hypot(0.1)).abs() < 0.2);
    }
    #[test]
    fn slowly_advecting_layer_does_not_pass_head_echo_audit() {
        assert!(!trial(0.002, -0.003, 0.1).head_like);
    }
    #[test]
    fn fast_radial_echo_with_stable_direction_passes() {
        assert!(trial(0., 0., -20.).head_like);
    }
}
