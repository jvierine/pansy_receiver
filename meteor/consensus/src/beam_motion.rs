//! Held-out temporal phase prediction with independent intercepts per beam.
//! Beam-dependent scatter phases must not masquerade as angular motion.
use anyhow::{ensure, Result};
#[derive(Clone, Debug)]
pub struct Evidence {
    pub du_s: f64,
    pub dv_s: f64,
    pub rate_rms: f64,
    pub coherent_baselines: usize,
    pub stationary_prediction: f64,
    pub moving_prediction: f64,
    pub tested_points: usize,
}
pub fn fit(
    samples: &[u64],
    amplitudes: &[[f32; 14]],
    beams: &[u8],
    positions: &[[f64; 3]; 7],
) -> Result<Evidence> {
    ensure!(
        samples.len() == amplitudes.len() && beams.len() == samples.len() && !samples.is_empty(),
        "beam-motion shape"
    );
    ensure!(
        samples.windows(2).all(|p| p[1] > p[0]) && beams.iter().all(|b| *b < 5),
        "invalid ordered beam samples"
    );
    let times: Vec<_> = samples
        .iter()
        .map(|s| (*s - samples[0]) as f64 / 1e6)
        .collect();
    let mut train = vec![false; samples.len()];
    let mut test = vec![false; samples.len()];
    for b in 0..5 {
        let ids: Vec<_> = (0..beams.len()).filter(|&i| beams[i] == b).collect();
        if ids.len() < 3 {
            continue;
        }
        let n = (ids.len() * 2 / 3).max(2).min(ids.len() - 1);
        for &i in &ids[..n] {
            train[i] = true;
        }
        for &i in &ids[n..] {
            test[i] = true;
        }
    }
    let mut z = vec![vec![(0., 0.); samples.len()]; 6];
    for (i, p) in amplitudes.iter().enumerate() {
        for ch in 1..7 {
            let (a, b, c, d) = (
                p[ch * 2] as f64,
                p[ch * 2 + 1] as f64,
                p[0] as f64,
                p[1] as f64,
            );
            let norm = a.hypot(b) * c.hypot(d);
            ensure!(norm.is_finite() && norm > 0., "invalid phase amplitude");
            z[ch - 1][i] = ((a * c + b * d) / norm, (b * c - a * d) / norm);
        }
    }
    let sums = |ch: usize, w: f64| {
        let mut sum = [(0., 0., 0usize); 5];
        for i in 0..samples.len() {
            if !train[i] {
                continue;
            }
            let (s, c) = (w * times[i]).sin_cos();
            let (x, y) = z[ch][i];
            let e = &mut sum[beams[i] as usize];
            e.0 += x * c + y * s;
            e.1 += y * c - x * s;
            e.2 += 1;
        }
        sum
    };
    let score = |ch: usize, w: f64| {
        let sum = sums(ch, w);
        let n = sum.iter().map(|e| e.2 * e.2).sum::<usize>();
        if n == 0 {
            return 0.;
        }
        sum.iter().map(|e| e.0 * e.0 + e.1 * e.1).sum::<f64>() / n as f64
    };
    let k = std::f64::consts::TAU * 47e6 / 299792458.;
    let baselines: Vec<_> = (1..7)
        .map(|ch| {
            (
                k * (positions[ch][0] - positions[0][0]),
                k * (positions[ch][1] - positions[0][1]),
            )
        })
        .collect();
    // A single beam's cadence aliases its phase rate. Retain spectral maxima
    // and resolve them jointly through the known array geometry, rather than
    // independently picking one alias on each baseline.
    let curves: Vec<Vec<f64>> = (0..6)
        .map(|ch| (-300..=300).map(|w| score(ch, w as f64)).collect())
        .collect();
    let peaks: Vec<Vec<f64>> = curves
        .iter()
        .map(|curve| {
            let mut ids: Vec<_> = (1..600)
                .filter(|&i| {
                    curve[i] >= 0.5 && curve[i] >= curve[i - 1] && curve[i] >= curve[i + 1]
                })
                .collect();
            ids.sort_by(|&a, &b| curve[b].total_cmp(&curve[a]));
            ids.truncate(8);
            ids.into_iter().map(|i| i as f64 - 300.).collect()
        })
        .collect();
    let approximate = |du: f64, dv: f64| {
        baselines
            .iter()
            .enumerate()
            .map(|(ch, &(x, y))| {
                let w = x * du + y * dv + 300.;
                if !(0. ..600.).contains(&w) {
                    return 0.;
                }
                let i = w.floor() as usize;
                let t = w - i as f64;
                curves[ch][i] * (1. - t) + curves[ch][i + 1] * t
            })
            .sum::<f64>()
            / 6.
    };
    let mut best: (f64, f64, f64) = (0., 0., approximate(0., 0.));
    for a in 0..6 {
        for b in a + 1..6 {
            let (xa, ya) = baselines[a];
            let (xb, yb) = baselines[b];
            let det = xa * yb - xb * ya;
            if det.abs() < 1e-6 {
                continue;
            }
            for &wa in &peaks[a] {
                for &wb in &peaks[b] {
                    let du = (wa * yb - wb * ya) / det;
                    let dv = (wb * xa - wa * xb) / det;
                    if du.hypot(dv) > 1.5 {
                        continue;
                    }
                    let q = approximate(du, dv);
                    if q > best.2 + 1e-8
                        || ((q - best.2).abs() < 1e-8 && du.hypot(dv) < best.0.hypot(best.1))
                    {
                        best = (du, dv, q);
                    }
                }
            }
        }
    }
    let joint = |du: f64, dv: f64| {
        baselines
            .iter()
            .enumerate()
            .map(|(ch, &(x, y))| score(ch, x * du + y * dv))
            .sum::<f64>()
            / 6.
    };
    best.2 = joint(best.0, best.1);
    for step in [0.02, 0.005, 0.001] {
        let center = (best.0, best.1);
        for a in -2..=2 {
            for b in -2..=2 {
                let du = center.0 + a as f64 * step;
                let dv = center.1 + b as f64 * step;
                if du.hypot(dv) > 1.5 {
                    continue;
                }
                let q = joint(du, dv);
                if q > best.2 + 1e-10 {
                    best = (du, dv, q);
                }
            }
        }
    }
    let (du, dv) = (best.0, best.1);
    let mut rate = vec![];
    let (mut coherent, mut err, mut weight) = (0, 0., 0.);
    for (ch, &(x, y)) in baselines.iter().enumerate() {
        let predicted = x * du + y * dv;
        let mut local = if let Some(&w) = peaks[ch]
            .iter()
            .min_by(|a, b| (**a - predicted).abs().total_cmp(&(**b - predicted).abs()))
        {
            (w, score(ch, w))
        } else {
            (predicted, 0.)
        };
        if local.1 > 0. {
            let center = local.0;
            for j in -10..=10 {
                let w = center + j as f64 * 0.1;
                let q = score(ch, w);
                if q > local.1 {
                    local = (w, q);
                }
            }
        }
        if local.1 >= 0.5 {
            coherent += 1;
            err += local.1 * (local.0 - predicted).powi(2);
            weight += local.1;
        }
        rate.push((x, y, local.0, local.1));
    }
    let rms = if weight > 0. {
        (err / weight).sqrt()
    } else {
        f64::INFINITY
    };
    let predict = |moving: bool| {
        let (mut total, mut n) = (0., 0usize);
        for (ch, &(x, y, _, _)) in rate.iter().enumerate() {
            let w = if moving { x * du + y * dv } else { 0. };
            let intercept = sums(ch, w);
            for i in 0..samples.len() {
                if !test[i] {
                    continue;
                }
                let e = intercept[beams[i] as usize];
                let norm = e.0.hypot(e.1);
                if norm <= 1e-12 {
                    continue;
                }
                let (s, c) = (w * times[i]).sin_cos();
                let (a, b) = z[ch][i];
                let re = a * c + b * s;
                let im = b * c - a * s;
                total += (re * e.0 + im * e.1) / norm;
                n += 1;
            }
        }
        (if n > 0 { total / n as f64 } else { -1. }, n / 6)
    };
    let (stationary, nt) = predict(false);
    let (moving, _) = predict(true);
    Ok(Evidence {
        du_s: du,
        dv_s: dv,
        rate_rms: rms,
        coherent_baselines: coherent,
        stationary_prediction: stationary,
        moving_prediction: moving,
        tested_points: nt,
    })
}
