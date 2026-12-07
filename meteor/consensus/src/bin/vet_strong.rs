//! Native PMSE null check on strong candidates, preserving every ambiguous track.
use anyhow::{ensure, Result};
use pansy_meteor_consensus::{angular, strong_veto, Point};
use std::collections::BTreeSet;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(a.len() == 2, "usage: vet_strong OBSERVATIONS.h5 OUTPUT.h5");
    let f = hdf5::File::open(&a[0])?;
    let g = if f.link_exists("baseline") {
        f.group("baseline")?
    } else {
        f.group("/")?
    };
    let t = g.dataset("sample_idx")?.read_raw::<u64>()?;
    let r = g.dataset("range_km")?.read_raw::<f32>()?;
    let v = g.dataset("doppler_m_s")?.read_raw::<f32>()?;
    let phase = g.dataset("receiver_phase_iq")?.read_raw::<f32>()?;
    let mut labels = g.dataset("track_id")?.read_raw::<i32>()?;
    let beam: Vec<u8> = if g.link_exists("beam_id") {
        g.dataset("beam_id")?.read_raw()?
    } else {
        g.dataset("beam_position")?
            .read_raw::<i32>()?
            .into_iter()
            .map(|b| (b % 5) as u8)
            .collect()
    };
    ensure!(
        r.len() == t.len()
            && v.len() == t.len()
            && labels.len() == t.len()
            && beam.len() == t.len()
            && phase.len() == t.len() * 14,
        "shape"
    );
    let p: Vec<_> = (0..t.len())
        .map(|i| Point {
            sample_idx: t[i],
            range_km: r[i] as f64,
            radial_velocity_km_s: v[i] as f64 / 1000.,
            snr_linear: 10.,
        })
        .collect();
    let s: Vec<[f32; 14]> = phase
        .chunks_exact(14)
        .map(|x| x.try_into().unwrap())
        .collect();
    let pos = angular::module_positions(
        include_str!("../../../../cfg/connections.txt"),
        include_str!("../../../../cfg/antpos.csv"),
    )?;
    let groups: BTreeSet<_> = labels.iter().copied().filter(|l| *l >= 0).collect();
    let mut rejected = vec![];
    for label in groups {
        let ids: Vec<_> = (0..t.len()).filter(|&i| labels[i] == label).collect();
        if strong_veto::stationary_layer(&p, &s, &beam, &ids, &pos)? {
            for &i in &ids {
                labels[i] = -1;
            }
            rejected.push(label);
            println!(
                "PMSE_VETO label={label} points={} start={}",
                ids.len(),
                t[ids[0]]
            );
        }
    }
    let out = hdf5::File::create(&a[1])?;
    out.new_dataset_builder()
        .with_data(&labels)
        .create("track_id")?;
    out.new_dataset_builder()
        .with_data(&rejected)
        .create("rejected_track_ids")?;
    Ok(())
}
