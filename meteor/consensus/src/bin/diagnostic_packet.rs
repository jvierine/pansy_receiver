//! Bounded display reduction; science/evidence arrays remain in HDF5.
use anyhow::{ensure, Result};
use rdigital_rf::metadata::{Numeric, Reader};
use serde_json::{json, Value};
use std::{collections::BTreeMap, path::Path};
fn numeric(v: &Numeric) -> Vec<f64> {
    match v {
        Numeric::F64(v) => v.clone(),
        Numeric::F32(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I8(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I16(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I32(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::I64(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::U8(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::U16(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::U32(v) => v.iter().map(|&x| x as f64).collect(),
        Numeric::U64(v) => v.iter().map(|&x| x as f64).collect(),
    }
}
fn times(v: &Numeric) -> Result<Vec<u64>> {
    numeric(v)
        .into_iter()
        .map(|x| {
            ensure!(
                x >= 0. && x < 9007199254740992. && x.fract() == 0.,
                "inexact metadata timestamp"
            );
            Ok(x as u64)
        })
        .collect()
}
fn checkpoint(name: &str) -> Option<u64> {
    let path = std::path::PathBuf::from(std::env::var("HOME").ok()?)
        .join(".local/state/pansy_receiver")
        .join(name);
    hdf5::File::open(path)
        .ok()?
        .dataset("latest")
        .ok()?
        .read_scalar::<u64>()
        .ok()
}
type Trace = Vec<(u64, f64, u8)>;
fn traces(root: &Path, channel: &str, start: u64, end: u64) -> Result<Vec<Trace>> {
    let fields = match channel {
        "detections" => vec!["tx_idx", "range", "beam"],
        "cut" => vec!["c_tx_idx", "c_range_km", "c_beam_idx"],
        _ => vec!["txidx", "ew", "ns", "up"],
    };
    let rows = Reader::open(root.join(channel))?
        .read(start.saturating_sub(30_000_000)..end + 2_000_000, &fields)?;
    let mut output = vec![];
    for row in rows.values() {
        let t = times(&row[fields[0]].values)?;
        let r = if channel == "simple_meteor_fit" {
            let x = numeric(&row["ew"].values);
            let y = numeric(&row["ns"].values);
            let z = numeric(&row["up"].values);
            ensure!(
                x.len() == y.len() && x.len() == z.len(),
                "fit coordinate shape"
            );
            (0..x.len())
                .map(|i| (x[i] * x[i] + y[i] * y[i] + z[i] * z[i]).sqrt())
                .collect::<Vec<_>>()
        } else {
            numeric(&row[fields[1]].values)
        };
        let b = if channel == "simple_meteor_fit" {
            vec![0.; t.len()]
        } else {
            numeric(&row[fields[2]].values)
        };
        ensure!(
            t.len() == r.len() && t.len() == b.len(),
            "metadata trace shape"
        );
        output.push(
            t.into_iter()
                .zip(r)
                .zip(b)
                .map(|((t, r), b)| (t, r, (b as u8) % 5))
                .collect(),
        );
    }
    Ok(output)
}
fn matched(ids: &[usize], t: &[u64], r: &[f32], traces: &[Trace], minimum: usize) -> bool {
    traces.iter().any(|trace| {
        ids.iter()
            .filter(|&&i| {
                trace
                    .iter()
                    .any(|&(s, q, _)| s == t[i] && (q - r[i] as f64).abs() < 0.75)
            })
            .count()
            >= minimum
    })
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 3 || (a.len()==5&&a[3]=="--metadata"),
        "usage: diagnostic_packet CANDIDATES.h5 SELECTION.h5 OUTPUT.json [--metadata METADATA_ROOT]"
    );
    let raw = hdf5::File::open(&a[0])?;
    let selection = hdf5::File::open(&a[1])?;
    ensure!(
        raw.attr("synthetic_input")?.read_scalar::<u64>()? == 0
            && raw
                .attr("injected_amplitude_over_tail_rms")?
                .read_scalar::<f64>()?
                == 0.,
        "real-data diagnostics only"
    );
    let g = raw.group("preselection_rti")?;
    let t = g.dataset("sample_idx")?.read_raw::<u64>()?;
    let r = g.dataset("range_km")?.read_raw::<f64>()?;
    let b = raw.dataset("baseline/beam_id")?.read_raw::<u8>()?;
    ensure!(t.len() == b.len() && !t.is_empty(), "profile/beam shape");
    let epoch = t[0] / 1_000_000 * 1_000_000;
    let first_bin = t[0] - (t[0] - epoch) % 8000;
    let nx = ((t[t.len() - 1] + 1600 - first_bin + 7999) / 8000) as usize;
    let x: Vec<_> = (0..=nx)
        .map(|i| (first_bin - epoch) as f64 / 1e6 + i as f64 * 0.008)
        .collect();
    let dy = r[1] - r[0];
    let y: Vec<_> = (0..=r.len())
        .map(|i| r[0] + (i as f64 - 0.5) * dy)
        .collect();
    let original = g
        .dataset("original_peak_power_over_median_db")?
        .read_raw::<f32>()?;
    let residual = g
        .dataset("residual_peak_power_over_median_db")?
        .read_raw::<f32>()?;
    ensure!(
        original.len() == t.len() * r.len() && residual.len() == original.len(),
        "RTI shape"
    );
    let mut panels = vec![];
    for beam in 0..5u8 {
        let mut coverage = vec![0u32; nx];
        let mut image = BTreeMap::<(usize, usize), (f32, f32)>::new();
        for i in 0..t.len() {
            if b[i] != beam {
                continue;
            }
            let c = ((t[i] - first_bin) / 8000) as usize;
            coverage[c] += 1;
            for k in 0..r.len() {
                let (v, w) = (original[i * r.len() + k], residual[i * r.len() + k]);
                if v >= 5. || w >= 5. {
                    let cell = image.entry((k, c)).or_insert((5., 5.));
                    cell.0 = cell.0.max(v);
                    cell.1 = cell.1.max(w);
                }
            }
        }
        // Fixed-size display pixels prevent dense PMSE profiles from expanding
        // into unbounded coordinate tuples. Full precision remains in HDF5.
        let mut pixels = vec![50u8; nx*r.len()*2];
        for ((row,col),(v,w)) in image {
            let i=(row*nx+col)*2;
            pixels[i]=(v*10.).round().clamp(50.,255.) as u8;
            pixels[i+1]=(w*10.).round().clamp(50.,255.) as u8;
        }
        let hex: String=pixels.iter().flat_map(|&b| {
            let digits=b"0123456789abcdef";
            [digits[(b>>4) as usize] as char,digits[(b&15) as usize] as char]
        }).collect();
        panels.push(json!({"beam":beam,"coverage":coverage,"pixels_hex":hex,"pixel_unit_db":0.1}));
    }
    let st = raw.dataset("experimental/sample_idx")?.read_raw::<u64>()?;
    let sr = raw.dataset("experimental/range_km")?.read_raw::<f32>()?;
    let sb = raw.dataset("experimental/beam_id")?.read_raw::<u8>()?;
    let snr_db = raw
        .dataset("experimental/excess_over_median_db")?
        .read_raw::<f32>()?;
    let labels = selection.dataset("proposal_track_id")?.read_raw::<i32>()?;
    ensure!(
        st.len() == labels.len() && sr.len() == st.len() && sb.len() == st.len(),
        "proposal shape"
    );
    let (mut published, mut cuts, mut fits) = (vec![], vec![], vec![]);
    let mut metadata_errors = vec![];
    if a.len() == 5 {
        for (channel, destination) in [
            ("detections", &mut published),
            ("cut", &mut cuts),
            ("simple_meteor_fit", &mut fits),
        ] {
            match traces(Path::new(&a[4]), channel, t[0], t[t.len() - 1] + 1600) {
                Ok(v) => *destination = v,
                Err(error) => {
                    eprintln!("Diagnostic metadata {channel} unavailable: {error}");
                    metadata_errors.push(channel);
                }
            }
        }
    }
    let complete =
        |name: &str| a.len() == 5 && checkpoint(name).is_some_and(|v| v >= t[t.len() - 1] + 1600);
    let (grouped, cut_done, fit_done) = (
        complete("cluster_phase_v1.h5"),
        complete("cut_complete_v1.h5"),
        complete("fit_complete_v1.h5"),
    );
    let mut proposals = vec![];
    for name in selection
        .member_names()?
        .into_iter()
        .filter(|n| n.starts_with("track_"))
    {
        let id = name[6..].parse::<i32>()?;
        let g = selection.group(&name)?;
        let decision = g.attr("decision")?.read_scalar::<i32>()?;
        let scalar = |name: &str| -> Result<Value> {
            let v = g.attr(name)?.read_scalar::<f64>()?;
            Ok(if v.is_finite() { json!(v) } else { Value::Null })
        };
        let ids: Vec<_> = (0..st.len()).filter(|&i| labels[i] == id).collect();
        let points: Vec<_> = ids
            .iter()
            .copied()
            .map(|i| json!([(st[i] - epoch) as f64 / 1e6, sr[i], sb[i]]))
            .collect();
        let peak = ids
            .iter()
            .map(|&i| snr_db[i])
            .fold(f32::NEG_INFINITY, f32::max);
        proposals.push(json!({"id":id,"decision":decision,"points":points,"peak_excess_db":peak,
            "published_match":if a.len()==5&&!metadata_errors.contains(&"detections"){Some(matched(&ids,&st,&sr,&published,4))}else{None},
            "cut_match":if a.len()==5&&!metadata_errors.contains(&"cut"){Some(matched(&ids,&st,&sr,&cuts,4))}else{None},
            "fit_match":if a.len()==5&&!metadata_errors.contains(&"simple_meteor_fit"){Some(matched(&ids,&st,&sr,&fits,3))}else{None},
            "passes_fit_peak_gate":peak>=10.*20f32.log10(),
            "radial_km_s":scalar("radial_velocity_km_s")?,"range_error_km":scalar("moving_range_error_km")?,
            "stationary_range_error_km":scalar("stationary_range_error_km")?,"phase_prediction":scalar("moving_prediction")?}));
    }
    let gaps: Vec<_> = t
        .windows(2)
        .filter(|p| p[1] > p[0] + 1600)
        .map(|p| {
            json!([
                (p[0] + 1600 - epoch) as f64 / 1e6,
                (p[1] - epoch) as f64 / 1e6
            ])
        })
        .collect();
    let algorithm = String::from_utf8(selection.dataset("algorithm")?.read_raw::<u8>()?)?;
    let overlays: Vec<_> = published
        .iter()
        .map(|trace| {
            trace
                .iter()
                .filter(|&&(s, _, _)| t[0] <= s && s <= t[t.len() - 1])
                .map(|&(s, r, b)| json!([(s - epoch) as f64 / 1e6, r, b]))
                .collect::<Vec<_>>()
        })
        .filter(|p| !p.is_empty())
        .collect();
    let packet = json!({"schema":"pansy_detection_diagnostics_v1","epoch_unix_s":epoch/1_000_000,"x":x,"y":y,"beams":panels,"proposals":proposals,"published_tracks":overlays,"gaps":gaps,"represented_pulses":t.len(),"represented_seconds":t.len() as f64*0.0016,"span_seconds":(t[t.len()-1]+1600-t[0]) as f64/1e6,"algorithm":algorithm,"background_limits_db":[5,20],"display_floor_db":5,"controls_included":false,
        "display_encoding_version":3,"grouping_completed":grouped,"cutting_completed":cut_done,"fitting_completed":fit_done,"metadata_errors":metadata_errors,"pipeline_finalized":grouped&&cut_done&&fit_done&&metadata_errors.is_empty()});
    let temporary = Path::new(&a[2]).with_extension(format!("{}.partial", std::process::id()));
    std::fs::write(&temporary, serde_json::to_vec(&packet)?)?;
    std::fs::rename(temporary, &a[2])?;
    println!(
        "DIAGNOSTIC_PACKET pulses={} proposals={} bytes={}",
        t.len(),
        proposals.len(),
        std::fs::metadata(&a[2])?.len()
    );
    Ok(())
}
