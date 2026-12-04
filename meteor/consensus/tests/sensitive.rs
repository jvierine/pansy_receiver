use pansy_meteor_consensus::{
    phase::{sensitive_config, split_phase, split_phase_sensitive},
    Config, Point,
};
fn make_track(v: f64, stationary: bool, snr: f64) -> (Vec<Point>, Vec<[f32; 14]>) {
    let mut points = Vec::new();
    let mut phase = Vec::new();
    for i in 0..40 {
        let t = i as f64 * 0.008;
        points.push(Point {
            sample_idx: 1_746_000_000_000_000 + i * 8000,
            range_km: 85. + if stationary { 0. } else { v * t } + 0.01 * (i as f64).sin(),
            radial_velocity_km_s: v,
            snr_linear: snr,
        });
        let mut row = [0.; 14];
        for ch in 0..7 {
            let a = ch as f64 * 0.1 + i as f64 * 1.7;
            row[ch * 2] = a.cos() as f32;
            row[ch * 2 + 1] = a.sin() as f32;
        }
        phase.push(row);
    }
    (points, phase)
}
#[test]
fn weak_track_below_old_seed_threshold_is_recovered() {
    let (p, s) = make_track(-20., false, 3.5);
    assert!(split_phase(&p, &s, 0.65, 0.05, &Config::default())
        .unwrap()
        .is_empty());
    let tracks = split_phase(&p, &s, 0.65, 0.05, &sensitive_config()).unwrap();
    assert_eq!(tracks.len(), 1);
    assert_eq!(tracks[0].members.len(), 40);
}
#[test]
fn stationary_layer_with_doppler_sidelobe_is_rejected() {
    // Short fragments of a stationary layer can satisfy the old joint fit:
    // Doppler enforces an apparent slope within the loose range tolerance.
    let (p, s) = make_track(-4., true, 30.);
    assert!(!split_phase(&p, &s, 0.65, 0.05, &Config::default())
        .unwrap()
        .is_empty());
    assert!(split_phase(&p, &s, 0.65, 0.05, &sensitive_config())
        .unwrap()
        .is_empty());
}
#[test]
fn true_motion_at_pmse_altitude_is_not_blanket_masked() {
    let (p, s) = make_track(-4., false, 3.5);
    assert_eq!(
        split_phase(&p, &s, 0.65, 0.05, &sensitive_config())
            .unwrap()
            .len(),
        1
    );
}
#[test]
fn isolated_spikes_and_unresolved_motion_do_not_become_weak_tracks() {
    let (mut p, s) = make_track(-20., false, 2.5);
    p[0].snr_linear = 1000.;
    assert!(split_phase(&p, &s, 0.65, 0.05, &sensitive_config())
        .unwrap()
        .is_empty());
    let (p, s) = make_track(0., true, 30.);
    assert!(split_phase(&p, &s, 0.65, 0.05, &sensitive_config())
        .unwrap()
        .is_empty());
    // Production still permits low radial speed: experimental rejection must
    // not alter the existing detector through a changed default.
    assert!(!split_phase(&p, &s, 0.65, 0.05, &Config::default())
        .unwrap()
        .is_empty());
}
#[test]
fn acceleration_is_supported_by_motion_check() {
    let (mut p, s) = make_track(-25., false, 3.5);
    for (i, x) in p.iter_mut().enumerate() {
        let t = i as f64 * 0.008;
        x.range_km += 0.5 * 25. * t * t;
        x.radial_velocity_km_s += 25. * t;
    }
    assert_eq!(
        split_phase(&p, &s, 0.65, 0.05, &sensitive_config())
            .unwrap()
            .len(),
        1
    );
}

#[test]
fn experimental_abi_profile_preserves_strong_tracks_and_adds_weak_tracks() {
    let (mut p, mut s) = make_track(-20., false, 30.);
    let (mut weak, signatures) = make_track(-10., false, 3.5);
    for point in &mut weak {
        point.sample_idx += 1_000_000;
    }
    p.extend(weak);
    s.extend(signatures);
    let tracks = split_phase_sensitive(&p, &s, 0.65, 0.05).unwrap();
    assert_eq!(tracks.len(), 2);
    assert_eq!(tracks.iter().map(|t| t.members.len()).sum::<usize>(), 80);
}

#[test]
fn weak_meteor_is_recovered_alongside_strong_stationary_layer() {
    let (mut p, mut s) = make_track(-20., false, 3.5);
    let (layer, mut phase) = make_track(-4., true, 100.);
    for row in &mut phase {
        for ch in 0..7 {
            let a = ch as f64 * 1.8;
            row[ch * 2] = a.cos() as f32;
            row[ch * 2 + 1] = a.sin() as f32;
        }
    }
    p.extend(layer);
    s.extend(phase);
    let tracks = split_phase_sensitive(&p, &s, 0.65, 0.05).unwrap();
    assert_eq!(tracks.len(), 1);
    assert_eq!(tracks[0].members.len(), 40);
    assert!(tracks[0].members.iter().all(|&i| i < 40));
}

#[test]
fn seeded_random_phase_clutter_does_not_make_a_track() {
    let mut state = 0x504d5345u64;
    let mut uniform = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as f64 / (u32::MAX as f64)
    };
    let mut points = Vec::new();
    let mut phases = Vec::new();
    for i in 0..240 {
        points.push(Point {
            sample_idx: 1_746_000_000_000_000 + i * 1600,
            range_km: 80. + uniform() * 30.,
            radial_velocity_km_s: -40. + uniform() * 80.,
            snr_linear: 3.5,
        });
        let mut row = [0.; 14];
        for ch in 0..7 {
            let a = uniform() * std::f64::consts::TAU;
            row[ch * 2] = a.cos() as f32;
            row[ch * 2 + 1] = a.sin() as f32;
        }
        phases.push(row);
    }
    assert!(split_phase_sensitive(&points, &phases, 0.65, 0.05)
        .unwrap()
        .is_empty());
}

#[test]
fn weak_pass_does_not_count_a_second_peak_of_a_strong_meteor_twice() {
    let (mut p, mut s) = make_track(-20., false, 30.);
    let (copies, signatures) = make_track(-20., false, 3.5);
    p.extend(copies);
    s.extend(signatures);
    let tracks = split_phase_sensitive(&p, &s, 0.65, 0.05).unwrap();
    assert_eq!(tracks.len(), 1);
    assert_eq!(tracks[0].members.len(), 40);
}
