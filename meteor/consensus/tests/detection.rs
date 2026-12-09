use pansy_meteor_consensus::{
    beam_motion,
    detection::{self, Decision},
    Point, Track,
};
fn geometry() -> [[f64; 3]; 7] {
    [
        [0., 0., 0.],
        [30., 0., 0.],
        [0., 40., 0.],
        [-25., 10., 0.],
        [20., -30., 0.],
        [-40., -20., 0.],
        [50., 30., 0.],
    ]
}
fn data(v: f64, du: f64, beam_offsets: bool) -> (Vec<Point>, Vec<[f32; 14]>, Vec<u8>) {
    let pos = geometry();
    let mut p = vec![];
    let mut s = vec![];
    let mut beams = vec![];
    for i in 0..100 {
        let t = i as f64 * 0.008;
        let b = (i % 5) as u8;
        p.push(Point {
            sample_idx: 1_746_000_000_000_000 + i * 8000,
            range_km: 100. + v * t,
            radial_velocity_km_s: v,
            snr_linear: 3.5,
        });
        beams.push(b);
        let mut row = [0.; 14];
        for ch in 0..7 {
            let a = 0.985028 * pos[ch][0] * du * t
                + i as f64 * 1.7
                + if beam_offsets {
                    ch as f64 * b as f64 * 0.7
                } else {
                    0.
                };
            row[ch * 2] = a.cos() as f32;
            row[ch * 2 + 1] = a.sin() as f32;
        }
        s.push(row);
    }
    (p, s, beams)
}
#[test]
fn stationary_beam_phase_offsets_are_not_angular_motion() {
    let (p, s, b) = data(0., 0., true);
    let e = beam_motion::fit(
        &p.iter().map(|p| p.sample_idx).collect::<Vec<_>>(),
        &s,
        &b,
        &geometry(),
    )
    .unwrap();
    assert!(e.stationary_prediction > 0.99);
    assert!((e.moving_prediction - e.stationary_prediction).abs() < 0.01);
    assert!(e.du_s.abs() < 0.002);
}
#[test]
fn weak_radial_head_is_retained() {
    let (p, s, b) = data(-20., 0., false);
    let c = detection::select(&p, &s, &b, &geometry()).unwrap();
    assert_eq!(c.len(), 1);
    assert_eq!(c[0].decision, Decision::RadialHead);
}
#[test]
fn transverse_head_is_retained_without_radial_motion() {
    let (p, s, b) = data(0.1, 0.2, false);
    let c = detection::select(&p, &s, &b, &geometry()).unwrap();
    assert!(
        c.iter().any(|c| c.decision == Decision::AngularHead),
        "{c:?}"
    );
}
#[test]
fn stationary_layer_is_not_accepted() {
    let (p, s, b) = data(0., 0., true);
    let c = detection::select(&p, &s, &b, &geometry()).unwrap();
    assert!(!c.is_empty());
    assert!(c.iter().all(|c| !c.decision.accepted()));
}
fn track(ids: Vec<usize>, p: &[Point]) -> Track {
    Track {
        epoch_sample: p[ids[0]].sample_idx,
        range_at_epoch_km: p[ids[0]].range_km,
        radial_velocity_km_s: -20.,
        radial_acceleration_km_s2: 0.,
        members: ids,
    }
}
#[test]
fn competing_doppler_peaks_are_one_echo_but_distinct_directions_survive() {
    let (mut p, mut s, _) = data(-20., 0., false);
    let n = p.len();
    let copies = p.clone();
    let signatures = s.clone();
    p.extend(copies);
    s.extend(signatures);
    for x in &mut p[n..] {
        x.radial_velocity_km_s -= 5.;
    }
    let c = detection::consolidate(
        &p,
        &s,
        vec![track((0..n).collect(), &p), track((n..2 * n).collect(), &p)],
    );
    assert_eq!(c.len(), 1);
    assert_eq!(c[0].members.len(), n);
    for row in &mut s[n..] {
        for ch in 0..7 {
            let angle = ch as f32 * 1.8;
            row[ch * 2] = angle.cos();
            row[ch * 2 + 1] = angle.sin();
        }
    }
    let c = detection::consolidate(
        &p,
        &s,
        vec![track((0..n).collect(), &p), track((n..2 * n).collect(), &p)],
    );
    assert_eq!(c.len(), 2);
}

#[test]
fn strong_veto_requires_both_stationary_range_and_phase_evidence() {
    let (mut p, s, b) = data(-4., 0., true);
    for x in &mut p {
        x.range_km = 100.;
    }
    let ids: Vec<_> = (0..p.len()).collect();
    assert!(
        pansy_meteor_consensus::strong_veto::stationary_layer(&p, &s, &b, &ids, &geometry())
            .unwrap()
    );
    let (p, s, b) = data(-4., 0., false);
    assert!(
        !pansy_meteor_consensus::strong_veto::stationary_layer(&p, &s, &b, &ids, &geometry())
            .unwrap()
    );
    let (p, s, b) = data(0.1, 0.2, false);
    assert!(
        !pansy_meteor_consensus::strong_veto::stationary_layer(&p, &s, &b, &ids, &geometry())
            .unwrap()
    );
}

#[test]
fn short_radial_trial_keeps_strong_coherent_short_heads_but_rejects_stationary_range() {
    let epoch = 1_796_603_000_000_000;
    let mut p: Vec<_> = (0..7)
        .map(|i| Point {
            sample_idx: epoch + i * 16000,
            range_km: 100. - 25. * i as f64 * 0.016,
            radial_velocity_km_s: -25.,
            snr_linear: 12.,
        })
        .collect();
    let s: Vec<[f32; 14]> = (0..7)
        .map(|i| {
            let mut row = [0.; 14];
            for ch in 0..7 {
                let angle = ch as f64 * 0.1 + i as f64 * 1.7;
                row[ch * 2] = angle.cos() as f32;
                row[ch * 2 + 1] = angle.sin() as f32;
            }
            row
        })
        .collect();
    let b = vec![0; 7];
    let established = detection::select(&p, &s, &b, &geometry()).unwrap();
    assert!(established.iter().all(|c| !c.decision.accepted()));
    let trial = detection::select_with_short_arcs(&p, &s, &b, &geometry(), true).unwrap();
    assert!(trial.iter().any(|c| c.decision == Decision::RadialHead));
    for point in &mut p {
        point.range_km = 100.;
    }
    let stationary = detection::select_with_short_arcs(&p, &s, &b, &geometry(), true).unwrap();
    assert!(stationary.iter().all(|c| !c.decision.accepted()));
}
