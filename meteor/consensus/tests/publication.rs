use pansy_meteor_consensus::{
    publication::{legacy_model, matches_existing},
    Point, Track,
};
#[test]
fn legacy_polynomial_is_centered_at_the_mean_pulse_time() {
    let epoch = 1_796_603_000_000_000;
    let p: Vec<_> = (0..4)
        .map(|i| Point {
            sample_idx: epoch + i * 100_000,
            range_km: 100.,
            radial_velocity_km_s: -20.,
            snr_linear: 3.5,
        })
        .collect();
    let track = Track {
        members: vec![0, 1, 2, 3],
        epoch_sample: epoch,
        range_at_epoch_km: 100.,
        radial_velocity_km_s: -20.,
        radial_acceleration_km_s2: 10.,
    };
    let m = legacy_model(&track, &p);
    assert_eq!(m.len(), 4);
    assert!((m[0] - 97.1125).abs() < 1e-10);
    assert!((m[1] + 18.5).abs() < 1e-10);
    assert_eq!(m[2], 5.);
    assert_eq!(m[3], 0.);
    let short = Track {
        members: vec![0, 1],
        ..track
    };
    assert_eq!(legacy_model(&short, &p).len(), 3);
}
#[test]
fn adjacent_weak_segment_is_not_counted_as_a_new_encounter() {
    let t = 1_796_603_000_000_000;
    let old = vec![(t, 100., -20_000.)];
    assert!(matches_existing(t + 100_000, 98., -20_000., &old));
    assert!(!matches_existing(t + 100_000, 105., -20_000., &old));
    assert!(!matches_existing(t + 100_000, 98., 20_000., &old));
    assert!(!matches_existing(t + 1_000_000, 80., -20_000., &old));
}
