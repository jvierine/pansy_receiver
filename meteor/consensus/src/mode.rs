//! Native complementary-code mode indexing, retaining every nonwrapped peak.
use anyhow::{ensure, Result};
use rustfft::{num_complex::Complex32, FftPlanner};

pub fn starts(z: &[Complex32], a: &[Complex32], b: &[Complex32]) -> Result<Vec<usize>> {
    const N: usize = 35200;
    const HOP: usize = 32000;
    ensure!(a.len() == 1600 && b.len() == 1600, "mode code shape");
    let mut planner = FftPlanner::<f32>::new();
    let fft = planner.plan_fft_forward(N);
    let inverse = planner.plan_fft_inverse(N);
    let template = |code: &[Complex32]| {
        let mut v = vec![Complex32::new(0., 0.); N];
        v[..1600].copy_from_slice(code);
        v[1600..3200].copy_from_slice(code);
        fft.process(&mut v);
        v
    };
    let aa = template(a);
    let bb = template(b);
    let active: Vec<_> = a
        .iter()
        .enumerate()
        .filter(|(_, v)| v.norm_sqr() > 0.01)
        .map(|(i, _)| i)
        .collect();
    let mut found = vec![];
    for base in (0..z.len().saturating_sub(3200)).step_by(HOP) {
        let count = (z.len() - base).min(N);
        let mut v = vec![Complex32::new(0., 0.); N];
        v[..count].copy_from_slice(&z[base..base + count]);
        fft.process(&mut v);
        let mut ca: Vec<_> = v.iter().zip(&aa).map(|(x, c)| x * c.conj()).collect();
        let mut cb: Vec<_> = v.iter().zip(&bb).map(|(x, c)| x * c.conj()).collect();
        inverse.process(&mut ca);
        inverse.process(&mut cb);
        let valid = HOP.min(count - 3200);
        let mut scored = vec![0.; valid];
        for i in 0..valid {
            // Prefix-window powers avoid another FFT. Both code pairs use
            // the same on-pulse support; off-pulse power never normalizes TX.
            let power: f64 = active
                .iter()
                .map(|&k| (z[base + i + k].norm_sqr() + z[base + i + 1600 + k].norm_sqr()) as f64)
                .sum();
            scored[i] =
                ((ca[i].norm_sqr() - cb[i].norm_sqr()) as f64 / (N as f64).powi(2)) / (power + 1.);
        }
        let mut peaks: Vec<_> = (0..valid)
            .filter(|&i| {
                scored[i] > 150.
                    && (i == 0 || scored[i] >= scored[i - 1])
                    && (i + 1 == valid || scored[i] > scored[i + 1])
            })
            .collect();
        peaks.sort_by(|&i, &j| scored[j].total_cmp(&scored[i]));
        let mut chosen = vec![];
        for i in peaks {
            if !chosen.iter().any(|&j| usize::abs_diff(i, j) < 128) {
                chosen.push(i);
            }
        }
        for i in chosen {
            if base + i >= 30400 {
                found.push(base + i - 30400);
            }
        }
    }
    found.sort_unstable();
    found.dedup();
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_boundaries_including_overlapping_scan_windows_survive() {
        let a: Vec<_> = (0..1600)
            .map(|i| Complex32::new(if i < 128 { 1. } else { 0. }, 0.))
            .collect();
        let b: Vec<_> = (0..1600)
            .map(|i| {
                Complex32::new(
                    if i < 128 {
                        if i % 2 == 0 {
                            1.
                        } else {
                            -1.
                        }
                    } else {
                        0.
                    },
                    0.,
                )
            })
            .collect();
        let mut z = vec![Complex32::new(0., 0.); 140000];
        let expected = [1000, 33000, 65000];
        for &start in &expected {
            for k in 0..128 {
                z[start + 30400 + k] = a[k] * 100.;
                z[start + 32000 + k] = a[k] * 100.;
            }
        }
        assert_eq!(starts(&z, &a, &b).unwrap(), expected);
    }
}
