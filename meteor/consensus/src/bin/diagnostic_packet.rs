//! Bounded display reduction; science/evidence arrays remain in HDF5.
use anyhow::{ensure, Result};
use serde_json::{json, Value};
use std::{collections::BTreeMap, path::Path};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 3,
        "usage: diagnostic_packet CANDIDATES.h5 SELECTION.h5 OUTPUT.json"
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
        let cells: Vec<_> = image
            .into_iter()
            .map(|((row, col), (v, w))| {
                json!([col, row, (v * 10.).round() / 10., (w * 10.).round() / 10.])
            })
            .collect();
        panels.push(json!({"beam":beam,"coverage":coverage,"cells":cells}));
    }
    let st = raw.dataset("experimental/sample_idx")?.read_raw::<u64>()?;
    let sr = raw.dataset("experimental/range_km")?.read_raw::<f32>()?;
    let sb = raw.dataset("experimental/beam_id")?.read_raw::<u8>()?;
    let labels = selection.dataset("proposal_track_id")?.read_raw::<i32>()?;
    ensure!(
        st.len() == labels.len() && sr.len() == st.len() && sb.len() == st.len(),
        "proposal shape"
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
        let points: Vec<_> = (0..st.len())
            .filter(|&i| labels[i] == id)
            .map(|i| json!([(st[i] - epoch) as f64 / 1e6, sr[i], sb[i]]))
            .collect();
        proposals.push(json!({"id":id,"decision":decision,"points":points,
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
    let packet = json!({"schema":"pansy_detection_diagnostics_v1","epoch_unix_s":epoch/1_000_000,"x":x,"y":y,"beams":panels,"proposals":proposals,"gaps":gaps,"represented_pulses":t.len(),"represented_seconds":t.len() as f64*0.0016,"span_seconds":(t[t.len()-1]+1600-t[0]) as f64/1e6,"algorithm":algorithm,"background_limits_db":[5,20],"controls_included":false});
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
