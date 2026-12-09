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
    ensure!(!active.is_empty(), "empty TX code support");
    let mut runs = vec![];
    let (mut begin, mut last) = (active[0], active[0]);
    for &k in &active[1..] {
        if k != last + 1 {
            runs.push((begin, last + 1));
            begin = k;
        }
        last = k;
    }
    runs.push((begin, last + 1));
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
        let mut prefix = vec![0f64; count + 1];
        for i in 0..count {
            prefix[i + 1] = prefix[i] + z[base + i].norm_sqr() as f64;
        }
        for i in 0..valid {
            // Both code pairs use the same on-pulse support; off-pulse power
            // never normalizes TX.
            let power: f64 = runs
                .iter()
                .map(|&(lo, hi)| {
                    prefix[i + hi] - prefix[i + lo] + prefix[i + 1600 + hi] - prefix[i + 1600 + lo]
                })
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

/// Verify the complete twenty-pulse code pattern, not only its AA boundary.
pub fn verified_starts(z: &[Complex32], codes: &[Complex32]) -> Result<Vec<usize>> {
    ensure!(codes.len() == 32000, "twenty-pulse TX code shape");
    Ok(starts(z, &codes[..1600], &codes[1600..3200])?
        .into_iter()
        .filter(|&t| {
            if t + 32000 > z.len() {
                return false;
            }
            (0..20).all(|pulse| {
                let (mut re, mut im, mut power, mut energy) = (0f64, 0f64, 0f64, 0f64);
                for k in 0..1600 {
                    let c = codes[pulse * 1600 + k];
                    if c.norm_sqr() < 0.01 {
                        continue;
                    }
                    let v = z[t + pulse * 1600 + k];
                    let p = v * c.conj();
                    re += p.re as f64;
                    im += p.im as f64;
                    power += v.norm_sqr() as f64;
                    energy += c.norm_sqr() as f64;
                }
                power > 1e9 && (re * re + im * im) / (power * energy).max(1.) >= 0.7
            })
        })
        .collect())
}

#[no_mangle]
pub unsafe extern "C" fn pansy_m_mode_starts_v2(
    z: *const Complex32,
    n: usize,
    codes: *const Complex32,
    out: *mut u64,
    capacity: usize,
) -> isize {
    if z.is_null() || codes.is_null() || out.is_null() || n > 10_100_000 || capacity > 100_000 {
        return -1;
    }
    match std::panic::catch_unwind(|| {
        let found = verified_starts(
            std::slice::from_raw_parts(z, n),
            std::slice::from_raw_parts(codes, 32000),
        )?;
        anyhow::ensure!(found.len() <= capacity, "mode output capacity");
        for (i, t) in found.iter().enumerate() {
            *out.add(i) = *t as u64;
        }
        Ok::<_, anyhow::Error>(found.len() as isize)
    }) {
        Ok(Ok(n)) => n,
        _ => -2,
    }
}

/// Bounded ABI for the existing I/O-only Python mode scanner.
#[no_mangle]
pub unsafe extern "C" fn pansy_m_mode_starts_v1(
    z: *const Complex32,
    n: usize,
    a: *const Complex32,
    b: *const Complex32,
    out: *mut u64,
    capacity: usize,
) -> isize {
    if z.is_null()
        || a.is_null()
        || b.is_null()
        || out.is_null()
        || n > 10_100_000
        || capacity > 100_000
    {
        return -1;
    }
    match std::panic::catch_unwind(|| {
        let found = starts(
            std::slice::from_raw_parts(z, n),
            std::slice::from_raw_parts(a, 1600),
            std::slice::from_raw_parts(b, 1600),
        )?;
        anyhow::ensure!(found.len() <= capacity, "mode output capacity");
        for (i, t) in found.iter().enumerate() {
            *out.add(i) = *t as u64;
        }
        Ok::<_, anyhow::Error>(found.len() as isize)
    }) {
        Ok(Ok(n)) => n,
        _ => -2,
    }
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
    #[test]
    fn complete_code_verification_rejects_corrupt_cycles_and_quiet_data() {
        let classes = [0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0];
        let mut codes = vec![Complex32::new(0., 0.); 32000];
        for pulse in 0..20 {
            for k in 0..128 {
                codes[pulse * 1600 + k] = Complex32::new(
                    if classes[pulse] == 0 || k % 2 == 0 {
                        1.
                    } else {
                        -1.
                    },
                    0.,
                );
            }
        }
        let mut z = vec![Complex32::new(0., 0.); 140000];
        assert!(verified_starts(&z, &codes).unwrap().is_empty());
        for cycle in 0..4 {
            for k in 0..32000 {
                z[1000 + cycle * 32000 + k] = codes[k] * 10000.;
            }
        }
        assert_eq!(verified_starts(&z, &codes).unwrap(), [1000, 33000, 65000]);
        z[33000 + 8 * 1600..33000 + 8 * 1600 + 128].fill(Complex32::new(0., 0.));
        assert_eq!(verified_starts(&z, &codes).unwrap(), [1000, 65000]);
    }
}
