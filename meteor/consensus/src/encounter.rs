//! Persistent encounter support: suppressed fragments extend identity too.
use crate::publication::matches_existing;
#[derive(Clone, Debug)]
pub struct EchoPoint {
    pub t: u64,
    pub r: f64,
    pub v: f64,
    pub beam: u8,
    pub phase: [f32; 14],
}
#[derive(Clone, Debug)]
pub struct Encounter {
    pub id: u64,
    pub points: Vec<EchoPoint>,
    pub published: bool,
}
#[derive(Default)]
pub struct Book {
    pub tracks: Vec<Encounter>,
}
fn coherent(a: &[f32; 14], b: &[f32; 14]) -> bool {
    let (mut re, mut im, mut n) = (0., 0., 0usize);
    for ch in 0..7 {
        let (ar, ai, br, bi) = (
            a[2 * ch] as f64,
            a[2 * ch + 1] as f64,
            b[2 * ch] as f64,
            b[2 * ch + 1] as f64,
        );
        let norm = ar.hypot(ai) * br.hypot(bi);
        if norm > 0. && norm.is_finite() {
            re += (ar * br + ai * bi) / norm;
            im += (ai * br - ar * bi) / norm;
            n += 1;
        }
    }
    n >= 4 && (re * re + im * im) / (n * n) as f64 >= 0.6
}
impl Book {
    pub fn load(path: &std::path::Path) -> anyhow::Result<Self> {
        if !path.exists() {
            return Ok(Self::default());
        }
        let file = hdf5::File::open(path)?;
        let mut tracks = vec![];
        for name in file.member_names()? {
            let g = file.group(&name)?;
            let t = g.dataset("t")?.read_raw::<u64>()?;
            let r = g.dataset("r")?.read_raw::<f64>()?;
            let v = g.dataset("v")?.read_raw::<f64>()?;
            let b = g.dataset("beam")?.read_raw::<u8>()?;
            let s = g.dataset("phase")?.read_raw::<f32>()?;
            anyhow::ensure!(
                t.len() == r.len()
                    && t.len() == v.len()
                    && t.len() == b.len()
                    && s.len() == t.len() * 14,
                "encounter state shape"
            );
            let points = (0..t.len())
                .map(|i| EchoPoint {
                    t: t[i],
                    r: r[i],
                    v: v[i],
                    beam: b[i],
                    phase: s[i * 14..(i + 1) * 14].try_into().unwrap(),
                })
                .collect();
            tracks.push(Encounter {
                id: g.attr("id")?.read_scalar::<u64>()?,
                points,
                published: g.attr("published")?.read_scalar::<u8>()? != 0,
            });
        }
        Ok(Self { tracks })
    }
    pub fn save(&self, path: &std::path::Path) -> anyhow::Result<()> {
        anyhow::ensure!(
            self.tracks.len() <= 1024
                && self.tracks.iter().map(|e| e.points.len()).sum::<usize>() <= 100_000,
            "encounter state overload"
        );
        let file = hdf5::File::create(path)?;
        for e in &self.tracks {
            let g = file.create_group(&format!("encounter_{}", e.id))?;
            g.new_attr::<u64>().create("id")?.write_scalar(&e.id)?;
            g.new_attr::<u8>()
                .create("published")?
                .write_scalar(&u8::from(e.published))?;
            g.new_dataset_builder()
                .with_data(&e.points.iter().map(|p| p.t).collect::<Vec<_>>())
                .create("t")?;
            g.new_dataset_builder()
                .with_data(&e.points.iter().map(|p| p.r).collect::<Vec<_>>())
                .create("r")?;
            g.new_dataset_builder()
                .with_data(&e.points.iter().map(|p| p.v).collect::<Vec<_>>())
                .create("v")?;
            g.new_dataset_builder()
                .with_data(&e.points.iter().map(|p| p.beam).collect::<Vec<_>>())
                .create("beam")?;
            g.new_dataset::<f32>()
                .shape([e.points.len(), 14])
                .create("phase")?
                .write_raw(&e.points.iter().flat_map(|p| p.phase).collect::<Vec<_>>())?;
        }
        file.flush()?;
        Ok(())
    }
    pub fn observe(&mut self, proposal: &[EchoPoint]) -> (bool, u64) {
        assert!(!proposal.is_empty());
        let newest = proposal.iter().map(|p| p.t).max().unwrap();
        self.tracks
            .retain(|e| e.points.last().is_some_and(|p| p.t + 10_000_000 >= newest));
        let match_id = self.tracks.iter().position(|e| {
            let shared = proposal
                .iter()
                .filter(|p| e.points.iter().any(|q| p.t == q.t))
                .count();
            let shared_hits = proposal
                .iter()
                .filter(|p| {
                    e.points.iter().any(|q| {
                        p.t == q.t
                            && p.beam == q.beam
                            && matches_existing(p.t, p.r, p.v, &[(q.t, q.r, q.v)])
                            && coherent(&p.phase, &q.phase)
                    })
                })
                .count();
            // Window overlap can be a small fraction of a long arc. Four
            // agreeing exact TX pulses identify shared physical measurements;
            // normalize to shared support, not the entire subsequent window.
            if shared_hits >= 4 && shared_hits * 3 >= shared * 2 {
                return true;
            }
            let hits = proposal
                .iter()
                .filter(|p| {
                    e.points.iter().any(|q| {
                        p.beam == q.beam
                            && p.t.abs_diff(q.t) <= 100_000
                            && matches_existing(p.t, p.r, p.v, &[(q.t, q.r, q.v)])
                            && coherent(&p.phase, &q.phase)
                    })
                })
                .count();
            hits >= 4 && hits * 3 >= proposal.len()
        });
        if let Some(i) = match_id {
            let encounter = &mut self.tracks[i];
            encounter.points.extend_from_slice(proposal);
            encounter.points.sort_by_key(|p| p.t);
            encounter.points.dedup_by_key(|p| p.t);
            encounter.points.retain(|p| p.t + 2_000_000 >= newest);
            (false, encounter.id)
        } else {
            let mut id = proposal[0].t;
            while self.tracks.iter().any(|e| e.id == id) {
                id += 1;
            }
            self.tracks.push(Encounter {
                id,
                points: proposal.to_vec(),
                published: false,
            });
            (true, id)
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn arc(start: u64, offset: f64, direction: f64) -> Vec<EchoPoint> {
        (0..50)
            .map(|i| {
                let t = start + i * 8000;
                let mut phase = [0.; 14];
                for ch in 0..7 {
                    let a = direction * ch as f64;
                    phase[2 * ch] = a.cos() as f32;
                    phase[2 * ch + 1] = a.sin() as f32;
                }
                EchoPoint {
                    t,
                    r: 160. - 20. * t as f64 / 1e6 + offset,
                    v: -20000.,
                    beam: 0,
                    phase,
                }
            })
            .collect()
    }
    #[test]
    fn suppressed_support_preserves_one_identity_across_many_windows() {
        let mut book = Book::default();
        let mut added = 0;
        for window in 0..15 {
            let (new, id) = book.observe(&arc(window * 300000, 0., 0.));
            added += usize::from(new);
            assert_eq!(id, 0);
        }
        assert_eq!(added, 1);
    }
    #[test]
    fn separate_phase_directions_at_the_same_range_and_velocity_survive() {
        let mut book = Book::default();
        assert!(book.observe(&arc(0, 0., 0.)).0);
        assert!(book.observe(&arc(80000, 0., 0.9)).0);
        assert!(!book.observe(&arc(160000, 0., 0.)).0);
        assert_eq!(book.tracks.len(), 2);
    }
    #[test]
    fn simultaneous_distinct_directions_get_distinct_record_keys() {
        let mut book = Book::default();
        assert_eq!(book.observe(&arc(0, 0., 0.)), (true, 0));
        assert_eq!(book.observe(&arc(0, 0., 0.9)), (true, 1));
    }
    #[test]
    fn restart_preserves_extended_support_and_publication_identity() {
        let path =
            std::env::temp_dir().join(format!("pansy-encounter-test-{}.h5", std::process::id()));
        let mut book = Book::default();
        assert!(book.observe(&arc(0, 0., 0.)).0);
        book.tracks[0].published = true;
        for i in 1..10 {
            book.save(&path).unwrap();
            book = Book::load(&path).unwrap();
            assert_eq!(book.observe(&arc(i * 300000, 0., 0.)), (false, 0));
            assert!(book.tracks[0].published);
        }
        std::fs::remove_file(path).unwrap();
    }
    #[test]
    fn moving_wrapped_phases_and_interleaved_beams_keep_one_encounter() {
        let mut book = Book::default();
        for window in 0..15 {
            let mut points = arc(window * 320000, 0., 0.);
            for p in &mut points {
                p.beam = ((p.t / 8000) % 5) as u8;
                for ch in 0..7 {
                    let phase = ch as f64 * 10. * p.t as f64 / 1e6;
                    p.phase[ch * 2] = phase.cos() as f32;
                    p.phase[ch * 2 + 1] = phase.sin() as f32;
                }
            }
            assert_eq!(book.observe(&points), (window == 0, 0));
        }
    }
    #[test]
    fn separate_short_events_and_real_gaps_are_not_stitched() {
        let mut book = Book::default();
        assert!(book.observe(&arc(0, 0., 0.)).0);
        assert!(book.observe(&arc(80000, 5., 0.)).0);
        assert!(book.observe(&arc(2_000_000, 0., 0.)).0);
    }
}
