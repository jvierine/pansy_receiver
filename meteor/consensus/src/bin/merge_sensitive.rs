//! Compare accepted native tracks against the production stream before publishing.
use anyhow::{bail, ensure, Result};
use pansy_meteor_consensus::encounter::{Book, EchoPoint};
use rdigital_rf::metadata::{Numeric, Reader};
use std::path::Path;
fn floats(v: &Numeric) -> Result<Vec<f64>> {
    match v {
        Numeric::F32(x) => Ok(x.iter().map(|&x| x as f64).collect()),
        Numeric::F64(x) => Ok(x.clone()),
        _ => bail!("float field"),
    }
}
fn indices(v: &Numeric) -> Result<Vec<u64>> {
    match v {
        Numeric::U64(x) => Ok(x.clone()),
        Numeric::I64(x) => x.iter().map(|&x| Ok(u64::try_from(x)?)).collect(),
        Numeric::F64(x) => x
            .iter()
            .map(|&x| {
                ensure!(
                    x >= 0. && x < 9_007_199_254_740_992. && x.fract() == 0.,
                    "inexact timestamp"
                );
                Ok(x as u64)
            })
            .collect(),
        _ => bail!("index field"),
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 5 || (a.len() == 9 && a[5] == "--encounters" && a[7] == "--next-state"),
        "usage: merge_sensitive SELECTION.h5 DETECTION_ROOT START_US END_US OUTPUT.h5"
    );
    let start = a[2].parse::<u64>()?;
    let end = a[3].parse::<u64>()?;
    let persistent = a.len() == 9;
    let mut book = if persistent {
        Book::load(Path::new(&a[6]))?
    } else {
        Book::default()
    };
    let old = Reader::open(&a[1])?.read(
        start.saturating_sub(2_000_000)..end + 2_000_000,
        &["tx_idx", "range", "doppler"],
    )?;
    let mut seen = vec![];
    for (&key, record) in &old {
        // Supplemental encounters have measured phase support in the book.
        // Comparing only their scalar range/velocity would merge two directions.
        if persistent && book.tracks.iter().any(|e| e.published && e.id == key) {
            continue;
        }
        let t = indices(&record["tx_idx"].values)?;
        let r = floats(&record["range"].values)?;
        let v = floats(&record["doppler"].values)?;
        ensure!(
            t.len() == r.len() && r.len() == v.len(),
            "production shapes"
        );
        seen.extend(t.into_iter().zip(r).zip(v).map(|((t, r), v)| (t, r, v)));
    }
    let f = hdf5::File::open(&a[0])?;
    let out = hdf5::File::create(&a[4])?;
    let (mut kept, mut duplicate) = (0, 0);
    for name in f
        .member_names()?
        .into_iter()
        .filter(|n| n.starts_with("retained_"))
    {
        let g = f.group(&name)?;
        let t = g.dataset("tx_idx")?.read_raw::<u64>()?;
        let r = g.dataset("range")?.read_raw::<f32>()?;
        let v = g.dataset("doppler")?.read_raw::<f32>()?;
        if t.is_empty() || t[0] < start.saturating_sub(1_000_000) || t[0] >= end {
            continue;
        }
        ensure!(t.len() == r.len() && t.len() == v.len(), "proposal shapes");
        let proposal: Vec<_> = t
            .iter()
            .zip(&r)
            .zip(&v)
            .map(|((&t, &r), &v)| (t, r as f64, v as f64))
            .collect();
        let primary_duplicate =
            pansy_meteor_consensus::publication::duplicates_existing_track(&proposal, &seen);
        let (new_encounter, mut record_key) = if persistent {
            let phase = g.dataset("receiver_phase_iq")?.read_raw::<f32>()?;
            let beam = g.dataset("beam")?.read_raw::<i32>()?;
            ensure!(
                phase.len() == t.len() * 14 && beam.len() == t.len(),
                "encounter phase shape"
            );
            let support: Vec<_> = (0..t.len())
                .map(|i| EchoPoint {
                    t: t[i],
                    r: r[i] as f64,
                    v: v[i] as f64,
                    beam: beam[i] as u8,
                    phase: phase[i * 14..(i + 1) * 14].try_into().unwrap(),
                })
                .collect();
            book.observe(&support)
        } else {
            (true, t[0])
        };
        if primary_duplicate || !new_encounter {
            duplicate += 1;
            continue;
        }
        if persistent {
            let prior_key = record_key;
            while old.contains_key(&record_key)
                || book
                    .tracks
                    .iter()
                    .any(|e| e.id != prior_key && e.id == record_key)
            {
                record_key += 1;
            }
            book.tracks
                .iter_mut()
                .find(|e| e.id == prior_key)
                .unwrap()
                .id = record_key;
        }
        let dst = out.create_group(&format!("retained_{kept}"))?;
        dst.new_attr::<u64>()
            .create("record_key")?
            .write_scalar(&record_key)?;
        if persistent {
            book.tracks
                .iter_mut()
                .find(|e| e.id == record_key)
                .unwrap()
                .published = true;
        }
        dst.new_dataset_builder().with_data(&t).create("tx_idx")?;
        for name in ["range", "doppler", "snr"] {
            dst.new_dataset_builder()
                .with_data(&g.dataset(name)?.read_raw::<f32>()?)
                .create(name)?;
        }
        dst.new_dataset_builder()
            .with_data(&g.dataset("beam")?.read_raw::<i32>()?)
            .create("beam")?;
        dst.new_dataset_builder()
            .with_data(&g.dataset("xhat")?.read_raw::<f64>()?)
            .create("xhat")?;
        if !persistent {
            seen.extend(
                t.into_iter()
                    .zip(r)
                    .zip(v)
                    .map(|((t, r), v)| (t, r as f64, v as f64)),
            );
        }
        kept += 1;
    }
    if persistent {
        book.save(Path::new(&a[8]))?;
    }
    println!("MERGE retained={kept} duplicate_tracks={duplicate}");
    Ok(())
}
