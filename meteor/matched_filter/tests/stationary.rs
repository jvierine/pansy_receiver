use pansy_meteor_matched_filter::Filter;
use rustfft::num_complex::Complex32;
#[test]
fn stationary_projection_matches_independent_f64_dft() {
    for decimation in [1, 8] {
        let tx: Vec<_> = (0..132)
            .map(|i| Complex32::new(if i % 3 == 0 { -1. } else { 1. }, 0.))
            .collect();
        let mut rx = vec![Complex32::default(); 1600];
        for i in 0..132 {
            rx[600 + i] =
                tx[i] * (Complex32::new(20., -3.) + Complex32::from_polar(1., 0.05 * i as f32));
        }
        let mut f = Filter::new(vec![600], 132, decimation, 256).unwrap();
        let raw = f.process(&rx, 1, 1600, &tx).unwrap();
        let projected = f.process_reject_stationary(&rx, 1, 1600, &tx).unwrap();
        assert!(projected.power[128] < 1e-5 * raw.power[128]);
        let used = 132 / decimation * decimation;
        let products: Vec<_> = (0..used)
            .map(|i| {
                let z = rx[600 + i] * tx[i].conj();
                (z.re as f64, z.im as f64)
            })
            .collect();
        let mean = (
            products.iter().map(|z| z.0).sum::<f64>() / used as f64,
            products.iter().map(|z| z.1).sum::<f64>() / used as f64,
        );
        for k in 0..256 {
            let freq = (k as i32 - 128) as f64 / 256.;
            let (mut re, mut im) = (0., 0.);
            for j in 0..used / decimation {
                let r = products[j * decimation..(j + 1) * decimation]
                    .iter()
                    .map(|z| z.0 - mean.0)
                    .sum::<f64>();
                let q = products[j * decimation..(j + 1) * decimation]
                    .iter()
                    .map(|z| z.1 - mean.1)
                    .sum::<f64>();
                let a = -std::f64::consts::TAU * freq * j as f64;
                re += r * a.cos() - q * a.sin();
                im += r * a.sin() + q * a.cos();
            }
            let expected = re * re + im * im;
            assert!((projected.power[k] as f64 - expected).abs() < 0.005 + 0.0001 * expected);
        }
        // Calling the added branch must not change the original kernel state.
        assert_eq!(f.process(&rx, 1, 1600, &tx).unwrap().power, raw.power);
    }
}

#[test]
fn stationary_code_subtraction_is_orthogonal_and_does_not_touch_other_samples() {
    let code: Vec<_> = (0..132)
        .map(|i| Complex32::new(if i % 3 == 0 { -1. } else { 1. }, 0.))
        .collect();
    let mut rx = vec![Complex32::new(0.01, -0.02); 3200];
    for ch in 0..2 {
        for t in 0..132 {
            rx[ch * 1600 + 601 + t] += Complex32::new(20. + ch as f32, 3.) * code[t];
            rx[ch * 1600 + 1000 + t] += Complex32::new(0.5, -0.3) * code[t];
        }
    }
    let before = rx.clone();
    let f = Filter::new(vec![600, 1000], 132, 8, 256).unwrap();
    assert_eq!(
        f.subtract_stationary_at(&mut rx, 2, 1600, &code, 600)
            .unwrap(),
        601
    );
    for ch in 0..2 {
        let dot = (0..132)
            .map(|i| rx[ch * 1600 + 601 + i] * code[i].conj())
            .sum::<Complex32>();
        assert!(dot.norm() < 0.002);
        assert_eq!(
            &rx[ch * 1600 + 1000..ch * 1600 + 1132],
            &before[ch * 1600 + 1000..ch * 1600 + 1132]
        );
    }
}
