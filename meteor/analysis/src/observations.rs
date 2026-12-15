//! Direct cut measurements using the shared matched filter and Tibet array model.
use anyhow::{ensure, Context, Result};
use hdf5::{File, Group, H5Type};
use nalgebra::{DMatrix, DVector};
use rustfft::num_complex::{Complex32, Complex64 as C};
use std::f64::consts::PI;
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};

const LIGHT: f64 = 299792458.;
fn read(g: &Group, k: &str) -> Result<Vec<f64>> {
    Ok(g.dataset(k)?.read_raw::<f64>()?)
}
fn number(g: &Group, k: &str) -> Result<f64> {
    Ok(read(g, k)?[0])
}
fn put<T: H5Type>(g: &Group, k: &str, shape: &[usize], v: &[T]) -> Result<()> {
    g.new_dataset::<T>().shape(shape).create(k)?.write_raw(v)?;
    Ok(())
}
fn text(g: &Group, k: &str, v: &str) -> Result<()> {
    put(g, k, &[v.len()], v.as_bytes())
}
fn inner(a: &DVector<C>, b: &DVector<C>) -> C {
    a.dotc(b)
}
fn median(a: &[f64]) -> f64 {
    let mut v = a.to_vec();
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}
fn cut_header(h: &File) -> Result<tibet_meteor::Header> {
    let source = String::from_utf8(h.dataset("source_path")?.read_raw::<u8>()?)?;
    let basename = source.rsplit(['\\', '/']).next().unwrap();
    tibet_meteor::Header::parse(
        Path::new(basename),
        h.dataset("raw_header")?.read_raw::<u8>()?,
        u64::MAX,
    )
}
fn receive_signature(h: &tibet_meteor::Header) -> Vec<u16> {
    h.alpha[5..15]
        .iter()
        .chain(&h.beta[5..15])
        .chain(&h.phase_index[5..15])
        .chain(&h.amplitude_index[5..15])
        .copied()
        .collect()
}

pub fn calibration(root: &Path, output: &Path, exclude: &[String]) -> Result<()> {
    fn walk(p: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
        for e in std::fs::read_dir(p)? {
            let p = e?.path();
            if p.is_dir() {
                walk(&p, out)?
            } else if p.extension().is_some_and(|x| x == "h5")
                && p.file_name()
                    .unwrap()
                    .to_string_lossy()
                    .starts_with("event_")
            {
                out.push(p)
            }
        }
        Ok(())
    }
    ensure!(!output.exists(), "calibration exists");
    let mut paths = Vec::new();
    walk(root, &mut paths)?;
    paths.sort();
    // One strongest eligible event per source recording, excluding held-out tests.
    let mut selected: BTreeMap<PathBuf, (f64, [C; 10], u64)> = BTreeMap::new();
    let mut failed = 0;
    let mut signature: Option<Vec<u16>> = None;
    for p in paths {
        if exclude.iter().any(|x| p.to_string_lossy().contains(x)) {
            continue;
        }
        let candidate = (|| -> Result<Option<(f64, [C; 10], u64)>> {
            let h = File::open(&p)?;
            let d = h.group("detections")?;
            let stat = read(&d, "detector_excess_over_median_db")?;
            if stat.len() < 8 {
                return Ok(None);
            }
            let peak = (0..stat.len())
                .max_by(|&a, &b| stat[a].total_cmp(&stat[b]))
                .unwrap();
            if stat[peak] < 18. {
                return Ok(None);
            }
            if read(&h, "tx_alpha_per_pulse")?
                .iter()
                .chain(read(&h, "tx_beta_per_pulse")?.iter())
                .any(|x| *x != 0.)
            {
                return Ok(None);
            }
            let header = cut_header(&h)?;
            let a = read(&d, "full_array_matched_amplitude_re_im")?;
            let noise = read(&d, "full_array_noise_power")?;
            let power = |ch: usize| {
                (a[peak * 10 + 2 * ch].powi(2) + a[peak * 10 + 2 * ch + 1].powi(2))
                    / noise[peak * 5 + ch]
            };
            if power(2) <= 2. * (0..5).filter(|x| *x != 2).map(power).fold(0., f64::max) {
                return Ok(None);
            }
            let fd = read(&d, "doppler_hz")?;
            let times = d.dataset("tx_time_us")?.read_raw::<u64>()?;
            let range = read(&d, "delay_samples")?;
            let fs = number(&h, "sample_rate_hz")?;
            let lambda = LIGHT / number(&h, "frequency_hz")?;
            let v = -median(&fd) * lambda / 2.;
            let dt = (times[times.len() - 1] - times[0]) as f64 / 1e6;
            let rate = (range[range.len() - 1] - range[0]) * LIGHT / (2. * fs * dt);
            if v.abs() < 10000. || (rate - v).abs() > 10000. {
                return Ok(None);
            }
            let sig = receive_signature(&header);
            if signature.as_ref().is_some_and(|s| s != &sig) {
                return Ok(None);
            }
            signature = Some(sig);
            let a = read(&d, "matched_amplitude_re_im")?;
            Ok(Some((
                stat[peak],
                std::array::from_fn(|j| C::new(a[peak * 20 + 2 * j], a[peak * 20 + 2 * j + 1])),
                times[peak],
            )))
        })();
        match candidate {
            Ok(Some(v)) => {
                let key = p.parent().unwrap().to_path_buf();
                if selected.get(&key).is_none_or(|old| v.0 > old.0) {
                    selected.insert(key, v);
                }
            }
            Err(e) => {
                failed += 1;
                eprintln!("CAL_SKIP {}: {e}", p.display())
            }
            _ => {}
        }
    }
    ensure!(
        selected.len() >= 3,
        "only {} calibration recordings",
        selected.len()
    );
    let mut phase = Vec::new();
    let mut concentration = Vec::new();
    for j in 0..10 {
        let sum: C = selected
            .values()
            .map(|(_, a, _)| {
                let z = a[j] * a[3].conj();
                z / z.norm().max(1e-30)
            })
            .sum();
        phase.push(sum.arg());
        concentration.push(sum.norm() / selected.len() as f64);
    }
    let h = File::create(output)?;
    put(&h, "receive_signature", &[40], signature.as_ref().unwrap())?;
    put(&h, "phasecal_rad", &[10], &phase)?;
    put(&h, "circular_concentration", &[10], &concentration)?;
    put(&h, "selected_recordings", &[1], &[selected.len() as u64])?;
    put(
        &h,
        "selected_peak_time_us",
        &[selected.len()],
        &selected.values().map(|x| x.2).collect::<Vec<_>>(),
    )?;
    text(
        &h,
        "source_recordings",
        &selected
            .keys()
            .map(|x| x.to_string_lossy().into_owned())
            .collect::<Vec<_>>()
            .join("\n"),
    )?;
    text(&h,"status","PROVISIONAL boresight ensemble gauge; array orientation, receive sign and active mask unconfirmed; one event per recording; held-out sources excluded")?;
    println!(
        "CALIBRATION recordings={} skipped_errors={} concentration={:?}",
        selected.len(),
        failed,
        concentration
    );
    Ok(())
}

pub struct Measurements {
    pub t: Vec<f64>,
    pub range: Vec<f64>,
    pub coarse: Vec<f64>,
    pub velocity: Vec<f64>,
    pub xy: Vec<[f64; 2]>,
    pub snr: Vec<f64>,
    pub pair_t: Vec<f64>,
    pub pair_v: Vec<f64>,
    pub pair_sigma: Vec<f64>,
    pub pair_keep: Vec<u8>,
    pub reference: Vec<f64>,
}

/// Bounded pattern search; the final level is checked again at half the spacing.
fn refine<F: Fn(f64, f64) -> f64>(delay: f64, fd: f64, score: F) -> (f64, f64, Vec<[f64; 4]>) {
    let mut x = delay;
    let mut y = fd;
    let mut best = score(x, y);
    let mut history = Vec::new();
    let mut dx = 0.5;
    let mut dy = 2000.;
    for level in 0..16 {
        for _ in 0..16 {
            let mut next = (x, y, best);
            for a in -1..=1 {
                for b in -1..=1 {
                    let u = x + a as f64 * dx;
                    let v = y + b as f64 * dy;
                    if (u - delay).abs() > 1.5 || (v - fd).abs() > 8000. {
                        continue;
                    }
                    let s = score(u, v);
                    if s > next.2 {
                        next = (u, v, s)
                    }
                }
            }
            if next.0 == x && next.1 == y {
                break;
            }
            x = next.0;
            y = next.1;
            best = next.2;
        }
        history.push([level as f64, x, y, best]);
        dx *= 0.5;
        dy *= 0.5;
    }
    (x, y, history)
}

fn covariance(rx: &[i32], nr: usize, ng: usize) -> DMatrix<C> {
    let margin = 24.min(ng / 4);
    let mut samples: Vec<DVector<C>> = Vec::new();
    for i in 0..nr {
        for g in (0..margin).chain(ng - margin..ng) {
            samples.push(DVector::from_iterator(
                10,
                (0..10).map(|j| {
                    let k = 2 * ((i * 10 + j) * ng + g);
                    C::new(rx[k] as f64, rx[k + 1] as f64)
                }),
            ));
        }
    }
    let energies: Vec<_> = samples.iter().map(|s| s.norm_squared()).collect();
    let mut sorted = energies.clone();
    sorted.sort_by(f64::total_cmp);
    let cutoff = sorted[sorted.len() * 95 / 100];
    let samples: Vec<_> = samples
        .iter()
        .zip(energies)
        .filter(|(_, e)| *e <= cutoff)
        .map(|(s, _)| s)
        .collect();
    let mean = samples
        .iter()
        .fold(DVector::<C>::zeros(10), |sum, s| sum + *s)
        / C::new(samples.len() as f64, 0.);
    let mut c = DMatrix::<C>::zeros(10, 10);
    for s in &samples {
        let v = *s - &mean;
        c += &v * v.adjoint();
    }
    c /= C::new(samples.len() as f64, 0.);
    // Fixed diagonal loading prevents nearly singular overlapping-channel noise.
    let jitter = (0..10).map(|j| c[(j, j)].re).fold(0., f64::max) * 1e-4;
    for j in 0..10 {
        c[(j, j)] += C::new(jitter.max(1e-12), 0.);
    }
    c
}

fn poly_reference(t: &[f64], v: &[f64], sigma: &[f64], target: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let centre = t.iter().sum::<f64>() / t.len() as f64;
    let span = (t[t.len() - 1] - t[0]).max(1e-6);
    let degree = 3.min((t.len() / 6).saturating_sub(1));
    let x = DMatrix::from_fn(t.len(), degree + 1, |i, j| {
        ((t[i] - centre) / span).powi(j as i32)
    });
    let mut robust = vec![1.; t.len()];
    let mut coef = DVector::zeros(degree + 1);
    let mut inv = DMatrix::identity(degree + 1, degree + 1);
    let mut scale: f64 = 1.;
    for _ in 0..5 {
        let w = DMatrix::from_diagonal(&DVector::from_iterator(
            t.len(),
            (0..t.len()).map(|i| robust[i] / sigma[i].powi(2).max(1.)),
        ));
        inv = (x.transpose() * &w * &x).try_inverse().unwrap();
        coef = &inv * x.transpose() * w * DVector::from_column_slice(v);
        let residual: Vec<_> = (0..t.len())
            .map(|i| (v[i] - x.row(i).transpose().dot(&coef)) / sigma[i].max(1.))
            .collect();
        let med = median(&residual);
        scale = (1.4826 * median(&residual.iter().map(|r| (r - med).abs()).collect::<Vec<_>>()))
            .max(1.);
        robust = residual
            .iter()
            .map(|r| (2.5 * scale / r.abs().max(1e-12)).min(1.))
            .collect();
    }
    let mut values = Vec::new();
    let mut errors = Vec::new();
    for &time in target {
        let row = DVector::from_iterator(
            degree + 1,
            (0..=degree).map(|j| ((time - centre) / span).powi(j as i32)),
        );
        values.push(row.dot(&coef));
        errors.push((row.dot(&(&inv * &row)).max(0.)).sqrt() * scale);
    }
    (values, errors)
}

/// Global ambiguity path anchored to independent within-pulse Doppler, not a trajectory.
fn branches(
    t: &[f64],
    wrapped: &[f64],
    spacing: &[f64],
    sigma: &[f64],
    reference: &[f64],
    ref_sigma: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let n = t.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let v: Vec<[f64; 5]> = (0..n)
        .map(|i| {
            let centre = ((reference[i] - wrapped[i]) / spacing[i]).round();
            std::array::from_fn(|k| wrapped[i] + (centre + k as f64 - 2.) * spacing[i])
        })
        .collect();
    let local: Vec<[f64; 5]> = (0..n)
        .map(|i| {
            std::array::from_fn(|k| {
                (v[i][k] - reference[i]).powi(2) / (sigma[i].powi(2) + ref_sigma[i].powi(2)).max(1.)
            })
        })
        .collect();
    let gap = if n > 1 {
        (5. * median(&t.windows(2).map(|x| x[1] - x[0]).collect::<Vec<_>>())).max(0.02)
    } else {
        0.02
    };
    let transition = |i: usize, a: usize, b: usize| {
        if t[i] - t[i - 1] > gap {
            0.
        } else {
            let change = (v[i][b] - v[i - 1][a]) - (reference[i] - reference[i - 1]);
            2. * ((1. + change.powi(2) / (sigma[i].powi(2) + sigma[i - 1].powi(2) + 2500.)).sqrt()
                - 1.)
        }
    };
    let mut forward = local.clone();
    let mut parent = vec![[0usize; 5]; n];
    for i in 1..n {
        for b in 0..5 {
            let a = (0..5)
                .min_by(|&a, &c| {
                    (forward[i - 1][a] + transition(i, a, b))
                        .total_cmp(&(forward[i - 1][c] + transition(i, c, b)))
                })
                .unwrap();
            parent[i][b] = a;
            forward[i][b] += forward[i - 1][a] + transition(i, a, b);
        }
    }
    let mut selected = vec![0; n];
    selected[n - 1] = (0..5)
        .min_by(|&a, &b| forward[n - 1][a].total_cmp(&forward[n - 1][b]))
        .unwrap();
    for i in (1..n).rev() {
        selected[i - 1] = parent[i][selected[i]]
    }
    let mut back = vec![[0.; 5]; n];
    for i in (0..n - 1).rev() {
        for a in 0..5 {
            back[i][a] = (0..5)
                .map(|b| transition(i + 1, a, b) + local[i + 1][b] + back[i + 1][b])
                .fold(f64::INFINITY, f64::min)
        }
    }
    let values = (0..n).map(|i| v[i][selected[i]]).collect();
    let margin = (0..n)
        .map(|i| {
            (0..5)
                .filter(|k| *k != selected[i])
                .map(|k| forward[i][k] + back[i][k])
                .fold(f64::INFINITY, f64::min)
                - forward[i][selected[i]]
                - back[i][selected[i]]
        })
        .collect();
    (values, margin)
}

pub fn process(path: &Path, calibration: &Path, output: &Path) -> Result<Measurements> {
    std::fs::create_dir_all(output)?;
    let result = output.join("observations.h5");
    ensure!(!result.exists(), "observations already exist");
    let h = File::open(path)?;
    let d = h.group("detections")?;
    let pulse = d.dataset("pulse_index")?.read_raw::<u64>()?;
    let coarse = read(&d, "delay_samples")?;
    let coarse_fd = read(&d, "doppler_hz")?;
    let stat = read(&d, "detector_excess_over_median_db")?;
    let rawpulse = h.dataset("pulse_index")?.read_raw::<u64>()?;
    let rawtime = h.dataset("ipp_start_time_us")?.read_raw::<u64>()?;
    let alpha = read(&h, "tx_alpha_per_pulse")?;
    let beta = read(&h, "tx_beta_per_pulse")?;
    ensure!(
        alpha.iter().chain(&beta).all(|x| *x == 0.),
        "this imaging adapter currently requires zenith TX; do not mix pointings"
    );
    let fs = number(&h, "sample_rate_hz")?;
    let lambda = LIGHT / number(&h, "frequency_hz")?;
    ensure!(
        (lambda - 5.99584916).abs() < 0.001,
        "array model is currently 50 MHz"
    );
    let gate0 = number(&h, "range_start_gate")?;
    let txgate = number(&h, "tx_start_gate")?;
    let len = number(&h, "txlen")? as usize;
    let shape = h.dataset("zrx_echoes_iq_i16")?.shape();
    ensure!(
        shape.len() == 4 && shape[1] == 10 && shape[3] == 2,
        "cut dimensions"
    );
    let nr = shape[0];
    let ng = shape[2];
    let rx = tibet_meteor::voltage::read(&h, "zrx_echoes")?;
    let tx = tibet_meteor::voltage::read(&h, "ztx_history")?;
    let c = covariance(&rx, nr, ng);
    let c7 = c.view((3, 3), (7, 7)).into_owned();
    let inverse = c7.try_inverse().context("noise inverse")?;
    let mut t = Vec::new();
    let mut delays = Vec::new();
    let mut fd = Vec::new();
    let mut amplitudes = Vec::new();
    let mut histories = Vec::new();
    let mut snr = Vec::new();
    let mut sigma_v = Vec::new();
    let epoch = rawtime[0];
    for i in 0..pulse.len() {
        let row = rawpulse
            .binary_search(&pulse[i])
            .map_err(|_| anyhow::anyhow!("detection pulse absent"))?;
        let wave: Vec<_> = tx[row * 3 * len * 2..(row * 3 + 1) * len * 2]
            .chunks_exact(2)
            .map(|z| C::new(z[0] as f64, z[1] as f64))
            .collect();
        let energy = wave.iter().map(|z| z.norm_sqr()).sum::<f64>();
        ensure!(energy > 0., "empty TX");
        let centre = wave
            .iter()
            .enumerate()
            .map(|(j, z)| j as f64 * z.norm_sqr())
            .sum::<f64>()
            / energy;
        let echoes: Vec<Vec<C>> = (0..10)
            .map(|ch| {
                rx[2 * (row * 10 + ch) * ng..2 * (row * 10 + ch + 1) * ng]
                    .chunks_exact(2)
                    .map(|z| C::new(z[0] as f64, z[1] as f64))
                    .collect()
            })
            .collect();
        let objective = |delay: f64, freq: f64| {
            let a = DVector::from_iterator(
                7,
                (3..10)
                    .map(|j| crate::matched(&echoes[j], &wave, delay + txgate - gate0, freq, fs)),
            );
            inner(&a, &(&inverse * &a)).re
        };
        let (delay, freq, history) = refine(coarse[i], coarse_fd[i], objective);
        let a: [C; 10] = std::array::from_fn(|j| {
            crate::matched(&echoes[j], &wave, delay + txgate - gate0, freq, fs)
        });
        let peak = objective(delay, freq);
        let hdd =
            -(objective(delay + 0.01, freq) - 2. * peak + objective(delay - 0.01, freq)) / 0.0001;
        let hff = -(objective(delay, freq + 25.) - 2. * peak + objective(delay, freq - 25.)) / 625.;
        let hdf = -(objective(delay + 0.01, freq + 25.)
            - objective(delay + 0.01, freq - 25.)
            - objective(delay - 0.01, freq + 25.)
            + objective(delay - 0.01, freq - 25.));
        let determinant = hdd * hff - hdf * hdf;
        sigma_v.push(if hdd > 0. && determinant > 0. {
            lambda / 2. * (hdd / determinant).sqrt()
        } else {
            2000.
        });
        let scattering = (rawtime[row] as i128 - epoch as i128) as f64 / 1e6
            + (txgate + centre + delay / 2.) / fs;
        t.push(scattering);
        delays.push(delay);
        fd.push(freq);
        amplitudes.push(a);
        histories.extend(history);
        snr.push(10. * (objective(delay, freq) / 7.).max(1e-20).log10());
    }
    let t0 = t[0];
    for x in &mut t {
        *x -= t0
    }
    let cal = File::open(calibration)?;
    let phases = read(&cal, "phasecal_rad")?;
    let header = cut_header(&h)?;
    ensure!(
        cal.dataset("receive_signature")?.read_raw::<u16>()? == receive_signature(&header),
        "receive configuration differs from phase calibration"
    );
    let rxuv = header.inferred_rx_uv();
    let steering: [[f64; 2]; 10] =
        std::array::from_fn(|j| [rxuv[2 * (j + 5)], rxuv[2 * (j + 5) + 1]]);
    let geo = h.group("geometry")?;
    let active = geo.dataset("provisional_active_mask")?.read_raw::<u8>()?;
    let nant = active.len();
    let rawxy = read(&geo, "xy_m")?;
    let rawmask = geo.dataset("membership")?.read_raw::<i64>()?;
    ensure!(
        geo.dataset("xy_m")?.shape() == vec![2, nant]
            && geo.dataset("membership")?.shape() == vec![10, nant],
        "uploaded geometry layout"
    );
    let xy: Vec<_> = (0..nant)
        .flat_map(|i| [rawxy[i], rawxy[nant + i]])
        .collect();
    let mask: Vec<_> = (0..nant)
        .flat_map(|i| (0..10).map(move |j| (i, j)))
        .map(|(i, j)| rawmask[j * nant + i])
        .collect();
    let noise: Vec<_> = (0..100).map(|k| c[(k / 10, k % 10)].re).collect();
    let a32: Vec<_> = amplitudes
        .iter()
        .map(|a| a.map(|z| Complex32::new(z.re as f32, z.im as f32)))
        .collect();
    let (uv, coherence, patterns) = tibet_meteor::interferometry::image_ten(
        &xy, &mask, &active, &a32, &noise, &phases, &steering,
    )?;
    let range: Vec<_> = delays.iter().map(|x| x * LIGHT / (2. * fs)).collect();
    let positions: Vec<_> = uv
        .iter()
        .zip(&range)
        .map(|(uv, r)| [uv[0] * r, uv[1] * r])
        .collect();
    let velocity: Vec<_> = fd.iter().map(|x| -lambda * x / 2.).collect();
    let mut common = Vec::new();
    let mut variance = Vec::new();
    for (i, a) in amplitudes.iter().enumerate() {
        let steering = DVector::from_iterator(
            7,
            (3..10).map(|j| C::from_polar(a[j].norm(), patterns[i][j].arg() as f64 + phases[j])),
        );
        let w = &inverse * &steering;
        let gain = inner(&steering, &w).re;
        let voltage = DVector::from_column_slice(&a[3..]);
        common.push(inner(&w, &voltage) / gain);
        variance.push(1. / gain);
    }
    let mut pt = Vec::new();
    let mut wrapped = Vec::new();
    let mut spacing = Vec::new();
    let mut formal = Vec::new();
    let mut pair_indices = Vec::new();
    let mut i = 0;
    while i + 1 < pulse.len() {
        let j = i + 1;
        if pulse[j] != pulse[i] + 1 {
            i += 1;
            continue;
        }
        let ri = rawpulse
            .binary_search(&pulse[i])
            .map_err(|_| anyhow::anyhow!("pair pulse absent"))?;
        let rj = rawpulse
            .binary_search(&pulse[j])
            .map_err(|_| anyhow::anyhow!("pair pulse absent"))?;
        if alpha[ri] != alpha[rj] || beta[ri] != beta[rj] {
            i += 1;
            continue;
        }
        let dt = t[j] - t[i];
        ensure!(dt > 0., "nonpositive pulse interval");
        let phase = (common[j] * common[i].conj()).arg();
        wrapped.push(-lambda * phase / (4. * PI * dt));
        spacing.push(lambda / (2. * dt));
        formal.push(
            lambda / (4. * PI * dt)
                * (variance[i] / (2. * common[i].norm_sqr())
                    + variance[j] / (2. * common[j].norm_sqr()))
                .sqrt(),
        );
        pt.push((t[i] + t[j]) / 2.);
        pair_indices.extend([i as u64, j as u64]);
        i += 2;
    }
    let (reference, ref_sigma) = poly_reference(&t, &velocity, &sigma_v, &pt);
    let (pv, margin) = branches(&pt, &wrapped, &spacing, &formal, &reference, &ref_sigma);
    let residual: Vec<_> = pv.iter().zip(&reference).map(|(a, b)| a - b).collect();
    let differences: Vec<_> = residual.windows(2).map(|x| x[1] - x[0]).collect();
    let scatter = if differences.is_empty() {
        0.
    } else {
        let med = median(&differences);
        1.4826
            * median(
                &differences
                    .iter()
                    .map(|x| (x - med).abs())
                    .collect::<Vec<_>>(),
            )
            / 2f64.sqrt()
    };
    let sigma: Vec<_> = formal
        .iter()
        .map(|x| (x * x + scatter * scatter).sqrt())
        .collect();
    let keep: Vec<_> = (0..pv.len())
        .map(|i| {
            u8::from(
                margin[i] > 9.
                    && residual[i].abs()
                        < 200f64.max(4. * (sigma[i].powi(2) + ref_sigma[i].powi(2)).sqrt()),
            )
        })
        .collect();
    let temp = output.join("observations.partial.h5");
    let out = File::create(&temp)?;
    text(&out, "source_path", &path.to_string_lossy())?;
    text(&out, "calibration_path", &calibration.to_string_lossy())?;
    text(&out,"status","PROVISIONAL array x/y, not confirmed east/north; boresight ensemble phase gauge; 4-degree alias search; zero-order range alias retained; fractional-delay numerical convergence is not physical range uncertainty")?;
    let n = t.len();
    put(&out, "time_s", &[n], &t)?;
    put(&out, "range_m", &[n], &range)?;
    put(
        &out,
        "coarse_range_m",
        &[n],
        &coarse
            .iter()
            .map(|x| x * LIGHT / (2. * fs))
            .collect::<Vec<_>>(),
    )?;
    put(&out, "radial_velocity_mps", &[n], &velocity)?;
    put(&out, "radial_velocity_sigma_mps", &[n], &sigma_v)?;
    put(&out, "matched_filter_snr_db", &[n], &snr)?;
    put(&out, "detector_statistic_db", &[n], &stat)?;
    put(
        &out,
        "xy_m",
        &[n, 2],
        &positions.iter().flatten().copied().collect::<Vec<_>>(),
    )?;
    put(&out, "phase_score", &[n], &coherence)?;
    put(
        &out,
        "direction_cosines",
        &[n, 2],
        &uv.iter().flatten().copied().collect::<Vec<_>>(),
    )?;
    put(
        &out,
        "refinement_history_level_delay_fd_power",
        &[n, 16, 4],
        &histories.iter().flatten().copied().collect::<Vec<_>>(),
    )?;
    put(
        &out,
        "amplitude_re_im",
        &[n, 10, 2],
        &amplitudes
            .iter()
            .flatten()
            .flat_map(|z| [z.re, z.im])
            .collect::<Vec<_>>(),
    )?;
    put(
        &out,
        "noise_covariance_re_im",
        &[10, 10, 2],
        &(0..100)
            .flat_map(|k| {
                let z = c[(k / 10, k % 10)];
                [z.re, z.im]
            })
            .collect::<Vec<_>>(),
    )?;
    let pg = out.create_group("pulse_phase")?;
    let np = pt.len();
    for (key, v) in [
        ("time_s", &pt),
        ("velocity_mps", &pv),
        ("sigma_mps", &sigma),
        ("formal_sigma_mps", &formal),
        ("wrapped_velocity_mps", &wrapped),
        ("branch_spacing_mps", &spacing),
        ("doppler_reference_mps", &reference),
        ("doppler_reference_sigma_mps", &ref_sigma),
        ("alternative_cost_gap", &margin),
    ] {
        put(&pg, key, &[np], v)?;
    }
    put(&pg, "keep", &[np], &keep)?;
    put(&pg, "indices", &[np, 2], &pair_indices)?;
    out.flush()?;
    drop(pg);
    drop(out);
    std::fs::rename(temp, result)?;
    let max_last = histories
        .chunks_exact(16)
        .map(|x| (x[15][1] - x[14][1]).abs() * LIGHT / (2. * fs))
        .fold(0., f64::max);
    println!("REFINED points={n} pairs={np} accepted={} final_level_max_range_change_m={max_last:.6} phase_score_median={:.3}",keep.iter().filter(|x|**x!=0).count(),median(&coherence));
    Ok(Measurements {
        t,
        range,
        coarse: coarse.iter().map(|x| x * LIGHT / (2. * fs)).collect(),
        velocity,
        xy: positions,
        snr,
        pair_t: pt,
        pair_v: pv,
        pair_sigma: sigma,
        pair_keep: keep,
        reference,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn refinement_converges_without_trajectory_prior() {
        let (r, f, h) = refine(100., 2000., |r, f| {
            -((r - 100.27319).powi(2) + (f - 2345.67).powi(2) / 1e6)
        });
        assert!((r - 100.27319).abs() < 3e-5);
        assert!((f - 2345.67).abs() < 0.1);
        assert_eq!(h.len(), 16);
        assert!(h.windows(2).all(|x| x[1][3] >= x[0][3]));
    }
    #[test]
    fn pulse_pair_sign_and_alias_spacing() {
        let lambda = 5.99584916;
        let dt = 0.00128;
        let truth = -47321.;
        let beat = C::from_polar(1., -4. * PI * truth * dt / lambda);
        let wrapped = -lambda * beat.arg() / (4. * PI * dt);
        let spacing = lambda / (2. * dt);
        let recovered = wrapped + ((truth - wrapped) / spacing).round() * spacing;
        assert!((truth - recovered).abs() < 1e-8);
    }
    #[test]
    fn branches_follow_curved_independent_doppler_not_alias_jump() {
        let t: Vec<_> = (0..40).map(|i| i as f64 * 0.00256).collect();
        let reference: Vec<_> = t
            .iter()
            .map(|t| -48000. + 40000. * t + 100000. * t * t)
            .collect();
        let spacing = vec![2342.1286; 40];
        let wrapped: Vec<_> = reference
            .iter()
            .zip(&spacing)
            .map(|(v, s)| v - (v / s).round() * s)
            .collect();
        let (v, m) = branches(
            &t,
            &wrapped,
            &spacing,
            &vec![50.; 40],
            &reference,
            &vec![100.; 40],
        );
        assert!(v.iter().zip(&reference).all(|(a, b)| (a - b).abs() < 1e-6));
        assert!(m.iter().all(|x| *x > 9.));
    }
}
