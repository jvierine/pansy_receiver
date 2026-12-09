//! Low-cost range/Doppler trigger; every trigger still needs raw phase validation.
use crate::{split, Config, Point};
use anyhow::Result;
use std::collections::BTreeSet;
pub fn replay_windows(points: &[Point]) -> Result<Vec<u64>> {
    replay_windows_inner(points, 10., true, &[])
}

/// Isolated comparison profile: decide whether the established stream actually
/// covers a moving proposal instead of assuming that bright proposals are safe.
/// A lower radial gate still requires resolved range motion; angular-only heads
/// need a separate trigger and are not claimed covered by this profile.
pub fn unseen_replay_windows(points: &[Point], existing: &[(u64, f64, f64)]) -> Result<Vec<u64>> {
    replay_windows_inner(points, 3., false, existing)
}

/// Production radial-only selection accepts fitted radial speeds >=10 km/s.
/// Avoid replaying the dense low-Doppler PMSE population for this profile.
pub fn radial_head_replay_windows(points: &[Point], existing: &[(u64, f64, f64)]) -> Result<Vec<u64>> {
    replay_windows_inner(points, 10., false, existing)
}

fn replay_windows_inner(
    points: &[Point],
    min_radial: f64,
    weak_only: bool,
    existing: &[(u64, f64, f64)],
) -> Result<Vec<u64>> {
    if points.is_empty() {
        return Ok(vec![]);
    }
    let mut result: BTreeSet<u64> = BTreeSet::new();
    let c = Config {
        seed_snr_linear: 2.5,
        grow_snr_linear: 2.,
        min_seed_points: 4,
        min_points: 6,
        min_duration_s: 0.06,
        max_points: 2048,
        max_tracks: 32,
        require_resolved_motion: true,
        ..Config::default()
    };
    let first = points.iter().map(|p| p.sample_idx).min().unwrap() / 800_000 * 800_000;
    let end = points.iter().map(|p| p.sample_idx).max().unwrap();
    for begin in (first..=end).step_by(800_000) {
        let p: Vec<_> = points
            .iter()
            .copied()
            .filter(|p| {
                (begin..begin + 1_200_000).contains(&p.sample_idx)
                    && p.radial_velocity_km_s.abs() >= min_radial
                    && p.radial_velocity_km_s.abs() <= 100.
                    && (60.0..140.0).contains(&p.range_km)
            })
            .collect();
        for track in split(&p, &c)? {
            let weak = track
                .members
                .iter()
                .filter(|&&i| p[i].snr_linear < 7.)
                .count();
            if weak_only && weak * 2 < track.members.len() {
                continue;
            }
            let proposal: Vec<_> = track
                .members
                .iter()
                .map(|&i| {
                    (
                        p[i].sample_idx,
                        p[i].range_km,
                        p[i].radial_velocity_km_s * 1000.,
                    )
                })
                .collect();
            if crate::publication::duplicates_existing_track(&proposal, existing) {
                continue;
            }
            // A raw replay is one second; center it on the trigger's measured support.
            let left = p[track.members[0]].sample_idx;
            let right = p[*track.members.last().unwrap()].sample_idx;
            let center = left + (right - left) / 2;
            let window = center.saturating_sub(500_000);
            if !result.iter().any(|&old| old.abs_diff(window) < 400_000) {
                result.insert(window);
            }
        }
    }
    Ok(result.into_iter().collect())
}

/// Offline completeness audit: replay every acquired interval independently of
/// brightness, radial velocity or a successful range/Doppler proposal.
pub fn exhaustive_windows(points: &[Point]) -> Vec<u64> {
    let Some(first) = points.iter().map(|p| p.sample_idx).min() else {
        return vec![];
    };
    let end = points.iter().map(|p| p.sample_idx).max().unwrap();
    (first / 800_000 * 800_000..=end)
        .step_by(800_000)
        .filter(|&start| {
            points
                .iter()
                .filter(|p| (start..start.saturating_add(1_000_000)).contains(&p.sample_idx))
                .take(6)
                .count()
                == 6
        })
        .collect()
}
