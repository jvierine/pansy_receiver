use pansy_meteor_consensus::{
    publication::{duplicates_existing_track, legacy_model, matches_existing},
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

fn encounter(start: u64, count: u64, range: f64, velocity: f64) -> Vec<(u64, f64, f64)> {
    (0..count)
        .map(|i| {
            (
                start + i * 8000,
                range + velocity / 1000. * i as f64 * 0.008,
                velocity,
            )
        })
        .collect()
}

#[test]
fn same_arc_across_ten_second_boundary_is_not_a_second_meteor() {
    let boundary = 1_796_603_000_000_000;
    let strong = encounter(boundary - 160_000, 20, 100., -20_000.);
    let weak_tail = encounter(boundary, 16, 96.8, -20_000.);
    assert!(duplicates_existing_track(&weak_tail, &strong));
}

#[test]
fn overlapping_strong_and_weak_windows_are_one_encounter() {
    let t = 1_796_603_000_000_000;
    let strong = encounter(t, 50, 100., -20_000.);
    let weak = encounter(t + 80_000, 16, 98.4, -20_000.);
    assert!(duplicates_existing_track(&weak, &strong));
}

#[test]
fn separate_short_weak_arc_is_not_discarded_for_short_duration() {
    let t = 1_796_603_000_000_000;
    let existing = encounter(t, 50, 100., -20_000.);
    let separate = encounter(t + 80_000, 16, 110., -20_000.);
    assert!(!duplicates_existing_track(&separate, &existing));
}

#[test]
fn distinct_crossing_velocities_are_not_merged() {
    let t = 1_796_603_000_000_000;
    let existing = encounter(t, 50, 100., -20_000.);
    let crossing = encounter(t + 80_000, 16, 98.4, 20_000.);
    assert!(!duplicates_existing_track(&crossing, &existing));
}
