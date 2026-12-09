use pansy_meteor_consensus::{trigger::replay_windows, Point};
fn points(stationary: bool) -> Vec<Point> {
    (0..40)
        .map(|i| {
            let t = i as f64 * 0.008;
            Point {
                sample_idx: 1_796_603_529_977_598 + i * 8000,
                range_km: 100. - if stationary { 0. } else { 30. * t },
                radial_velocity_km_s: -30.,
                snr_linear: 3.5,
            }
        })
        .collect()
}
#[test]
fn weak_moving_track_triggers_one_raw_window() {
    let p = points(false);
    let windows = replay_windows(&p).unwrap();
    assert_eq!(windows.len(), 1);
    assert!(windows[0] <= p[0].sample_idx);
    assert!(windows[0] + 1_000_000 > p.last().unwrap().sample_idx);
}
#[test]
fn stationary_range_with_large_doppler_does_not_trigger() {
    assert!(replay_windows(&points(true)).unwrap().is_empty());
}
#[test]
fn strong_tracks_are_left_to_existing_pipeline() {
    let mut p = points(false);
    for x in &mut p {
        x.snr_linear = 20.;
    }
    assert!(replay_windows(&p).unwrap().is_empty());
}

#[test]
fn completeness_audit_does_not_inherit_live_trigger_blind_spots() {
    let mut p = points(true);
    for point in &mut p {
        point.radial_velocity_km_s = 0.;
        point.snr_linear = 30.;
    }
    assert!(replay_windows(&p).unwrap().is_empty());
    let windows = pansy_meteor_consensus::trigger::exhaustive_windows(&p);
    assert!(!windows.is_empty());
    assert!(p.iter().all(|point| windows
        .iter()
        .any(|&start| (start..start + 1_000_000).contains(&point.sample_idx))));
}

#[test]
fn bright_moving_track_can_be_missed_by_the_established_selection() {
    let mut p = points(false);
    for point in &mut p {
        point.snr_linear = 20.;
    }
    assert!(replay_windows(&p).unwrap().is_empty());
    assert_eq!(
        pansy_meteor_consensus::trigger::unseen_replay_windows(&p, &[])
            .unwrap()
            .len(),
        1
    );
    let old: Vec<_> = p
        .iter()
        .map(|p| (p.sample_idx, p.range_km, p.radial_velocity_km_s * 1000.))
        .collect();
    assert!(
        pansy_meteor_consensus::trigger::unseen_replay_windows(&p, &old)
            .unwrap()
            .is_empty()
    );
}

#[test]
fn slower_radial_motion_is_not_the_same_as_a_slow_meteor() {
    let mut p = points(false);
    let epoch = p[0].sample_idx;
    for point in &mut p {
        let dt = (point.sample_idx - epoch) as f64 / 1e6;
        point.range_km = 100. - 8. * dt;
        point.radial_velocity_km_s = -8.;
    }
    assert!(replay_windows(&p).unwrap().is_empty());
    assert_eq!(
        pansy_meteor_consensus::trigger::unseen_replay_windows(&p, &[])
            .unwrap()
            .len(),
        1
    );
    for point in &mut p {
        point.range_km = 100.;
    }
    assert!(
        pansy_meteor_consensus::trigger::unseen_replay_windows(&p, &[])
            .unwrap()
            .is_empty()
    );
}

#[test]
fn production_radial_trigger_skips_low_doppler_and_keeps_fast_heads() {
    use pansy_meteor_consensus::trigger::radial_head_replay_windows;
    assert_eq!(radial_head_replay_windows(&points(false), &[]).unwrap().len(), 1);
    let mut low = points(false);
    let epoch=low[0].sample_idx;
    for p in &mut low {
        p.radial_velocity_km_s=-8.;
        p.range_km=100.-8.*(p.sample_idx-epoch) as f64/1e6;
    }
    assert!(radial_head_replay_windows(&low, &[]).unwrap().is_empty());
    assert!(radial_head_replay_windows(&points(true), &[]).unwrap().is_empty());
}
