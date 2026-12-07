//! Native summary of real shadow samples and paired injection controls.
//! All calculations are Rust; no raw-voltage copies or production writes.
use anyhow::{ensure, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};
fn u(g: &hdf5::Group, k: &str) -> Result<u64> {
    Ok(g.attr(k)?.read_scalar()?)
}
fn x(g: &hdf5::Group, k: &str) -> Result<f64> {
    Ok(g.attr(k)?.read_scalar()?)
}
fn quantile(v: &[f64], q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let mut a = v.to_vec();
    a.sort_by(f64::total_cmp);
    a[((a.len() - 1) as f64 * q).round() as usize]
}
#[derive(Default)]
struct Level {
    n: u64,
    base: Vec<f64>,
    new: Vec<f64>,
    heads: Vec<f64>,
    zero: u64,
    duplicate: u64,
    fragmented: u64,
}
fn paths(root: &Path) -> Result<Vec<PathBuf>> {
    let mut out = vec![];
    for day in std::fs::read_dir(root)? {
        let day = day?;
        let name = day.file_name().to_string_lossy().into_owned();
        if name.len() != 8
            || !name.bytes().all(|b| b.is_ascii_digit())
            || !day.file_type()?.is_dir()
        {
            continue;
        }
        for entry in std::fs::read_dir(day.path())? {
            let entry = entry?;
            let name = entry.file_name().to_string_lossy().into_owned();
            if name.starts_with("sensitive-")
                && name.ends_with("-selection.h5")
                && entry.file_type()?.is_file()
            {
                out.push(entry.path());
            }
        }
    }
    out.sort();
    Ok(out)
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(a.len() == 2, "usage: review_shadow ROOT OUTPUT.h5");
    ensure!(!Path::new(&a[1]).exists(), "refusing to overwrite report");
    let files = paths(Path::new(&a[0]))?;
    let mut levels: BTreeMap<i32, Level> = BTreeMap::new();
    let (mut runs, mut heads, mut old_heads, mut new_only, mut old_only, mut corrupt) =
        (0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let (mut windows, mut controls, mut rows) = (vec![], vec![], vec![]);
    let mut review = vec![];
    for path in files {
        let control = path
            .file_name()
            .unwrap()
            .to_string_lossy()
            .contains("-control-");
        let process=||->Result<(u64,u64,u64,f64,u64,u64,u64,bool,bool,Option<(u64,f64)>,Vec<u64>)>{
   let f=hdf5::File::open(&path)?;let candidate=PathBuf::from(path.to_string_lossy().replace("-selection.h5","-candidates.h5"));let raw=hdf5::File::open(candidate)?;
   let base=raw.group("baseline")?;let b=u(&base,"tracks")?;let n=u(&f,"head_candidates")?;
   let sample=base.dataset("sample_idx")?.read_raw::<u64>()?;ensure!(!sample.is_empty(),"empty pulse samples");
   let key:u64=path.file_name().unwrap().to_string_lossy().split('-').nth(1).unwrap().parse()?;
   let amplitude=x(&raw,"injected_amplitude_over_tail_rms")?;
   let baseline=u(&raw,"baseline_injection_hits")?;let recovered=u(&f,"head_unique_injection_pulses")?;let input=u(&raw,"input_pulses")?;
   let(mut duplicate,mut fragmented)=(false,false);
   if control {
    let g=raw.group("experimental")?;let t=g.dataset("sample_idx")?.read_raw::<u64>()?;let r=g.dataset("range_km")?.read_raw::<f32>()?;let v=g.dataset("doppler_m_s")?.read_raw::<f32>()?;
    let labels=f.dataset("head_track_id")?.read_raw::<i32>()?;ensure!(t.len()==labels.len()&&r.len()==t.len()&&v.len()==t.len(),"control shapes");
    let epoch=t[0];let mut matched:BTreeMap<i32,Vec<u64>>=BTreeMap::new();let mut members:BTreeMap<i32,usize>=BTreeMap::new();
    for i in 0..t.len(){if labels[i]<0{continue;}*members.entry(labels[i]).or_default()+=1;
     if (r[i] as f64-(105.-20.*(t[i]-epoch) as f64/1e6)).abs()<0.6&&(v[i] as f64/1000.+20.).abs()<3.{matched.entry(labels[i]).or_default().push(t[i]);}
    }
    let tracks:Vec<_>=matched.iter().filter(|(label,ids)|ids.len()>=6&&ids.len()*2>=members[label]).collect();
    if tracks.len()>1 {let mut union=BTreeSet::new();let mut count=0;
     for (_,ids) in tracks{for &t in ids{count+=1;union.insert(t);}}duplicate=count>union.len();fragmented=!duplicate;
    }
   }
   let mut weak=None;
   if !control&&b==0&&n>0 {let g=raw.group("experimental")?;let db=g.dataset("excess_over_median_db")?.read_raw::<f32>()?;let labels=f.dataset("head_track_id")?.read_raw::<i32>()?;
    let peak=db.iter().zip(labels).filter(|(_,l)|*l>=0).map(|(v,_)|*v as f64).fold(f64::NEG_INFINITY,f64::max);weak=Some((key,peak));
   }
   Ok((key,b,n,amplitude,baseline,recovered,input,duplicate,fragmented,weak,sample))
  };
        match process() {
            Ok((key, b, n, amp, base, new, input, dupe, frag, weak, span)) => {
                rows.push([
                    key as f64,
                    control as u8 as f64,
                    b as f64,
                    n as f64,
                    20. * amp.log10(),
                    base as f64,
                    new as f64,
                    input as f64,
                    dupe as u8 as f64,
                    frag as u8 as f64,
                ]);
                if control {
                    let level = levels.entry((amp * 1000.).round() as i32).or_default();
                    level.n += 1;
                    level.base.push(base as f64 / input as f64);
                    level.new.push(new as f64 / input as f64);
                    level.heads.push(n as f64);
                    level.zero += (new == 0) as u64;
                    level.duplicate += dupe as u64;
                    level.fragmented += frag as u64;
                    controls.push(key);
                } else {
                    runs += 1;
                    heads += n;
                    old_heads += b;
                    new_only += (n > 0 && b == 0) as u64;
                    old_only += (b > 0 && n == 0) as u64;
                    windows.extend(span.into_iter().map(|t| (t, t + 1600)));
                    if let Some(case) = weak {
                        review.push(case);
                    }
                }
            }
            Err(e) => {
                corrupt += 1;
                eprintln!("unavailable {}: {e}", path.display());
            }
        }
    }
    windows.sort();
    let (mut exposure, mut last) = (0u64, 0u64);
    for (a, b) in windows {
        if b > last {
            exposure += b - a.max(last);
            last = b;
        }
    }
    let out = hdf5::File::create(&a[1])?;
    for (k, v) in [
        ("completed_samples", runs),
        ("controls", controls.len() as u64),
        ("accepted_candidates", heads),
        ("baseline_candidates", old_heads),
        ("new_only_windows", new_only),
        ("baseline_only_windows", old_only),
        ("unavailable_files", corrupt),
        ("unique_exposure_samples", exposure),
    ] {
        out.new_attr::<u64>().create(k)?.write_scalar(&v)?;
    }
    out.new_dataset::<f64>()
        .shape([rows.len(), 10])
        .create("runs")?
        .write_raw(
            &rows
                .iter()
                .flat_map(|r| r.iter().copied())
                .collect::<Vec<_>>(),
        )?;
    out.new_dataset_builder().with_data(b"key_us,control,baseline_candidates,new_candidates,injection_amplitude_db,baseline_truth_points,new_truth_points,input_pulses,overlapping_duplicate,fragmented").create("run_columns")?;
    println!("SUMMARY samples={runs} controls={} accepted_candidates={heads} baseline_candidates={old_heads} new_only_windows={new_only} baseline_only_windows={old_only} unique_exposure_s={:.3} unavailable={corrupt}",controls.len(),exposure as f64/1e6);
    for (amp, level) in levels {
        let g = out.create_group(&format!("amplitude_{amp}"))?;
        for (k, v) in [
            ("controls", level.n),
            ("zero_recovery", level.zero),
            ("duplicate_cases", level.duplicate),
            ("fragmented_cases", level.fragmented),
        ] {
            g.new_attr::<u64>().create(k)?.write_scalar(&v)?;
        }
        for (k, v) in [
            ("baseline_median", quantile(&level.base, 0.5)),
            ("new_p10", quantile(&level.new, 0.1)),
            ("new_median", quantile(&level.new, 0.5)),
            ("new_p90", quantile(&level.new, 0.9)),
        ] {
            g.new_attr::<f64>().create(k)?.write_scalar(&v)?;
        }
        println!("CONTROL amplitude_db={:.2} n={} baseline_median={:.3} new_p10_p50_p90={:.3}/{:.3}/{:.3} zero={} duplicates={} fragments={}",20.*(amp as f64/1000.).log10(),level.n,quantile(&level.base,0.5),quantile(&level.new,0.1),quantile(&level.new,0.5),quantile(&level.new,0.9),level.zero,level.duplicate,level.fragmented);
    }
    review.sort_by(|a, b| a.1.total_cmp(&b.1));
    out.new_dataset_builder()
        .with_data(&review.iter().map(|v| v.0).collect::<Vec<_>>())
        .create("new_only_keys_weak_first")?;
    out.new_dataset_builder()
        .with_data(&review.iter().map(|v| v.1).collect::<Vec<_>>())
        .create("new_only_peak_db")?;
    for (key, db) in review.iter().take(12) {
        println!("REVIEW key={key} peak_excess_db={db:.2}");
    }
    Ok(())
}
