//! Native range-profile inspection. The original image precedes selection.
use anyhow::{ensure, Result};
use rustplotlib::*;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 3 || a.len() == 5,
        "usage: detection_profile_plot PROFILE.h5 SELECTION.h5 OUTPUT.png [RANGE_MIN_KM RANGE_MAX_KM]"
    );
    let h = hdf5::File::open(&a[0])?;
    let sel = hdf5::File::open(&a[1])?;
    let ylim = if a.len() == 5 {
        [a[3].parse::<f64>()?, a[4].parse::<f64>()?]
    } else {
        [80., 100.]
    };
    ensure!(
        ylim[0].is_finite() && ylim[1].is_finite() && ylim[1] > ylim[0],
        "invalid range limits"
    );
    let algorithm = sel.dataset("algorithm")?.read_raw::<u8>()?;
    let trial = String::from_utf8_lossy(&algorithm).contains("trial");
    let selected_title = if trial {
        "Short-arc trial: fine red trace beside selected echo"
    } else {
        "After stationary-echo subtraction; fine red trace beside retained head"
    };
    let g = h.group("preselection_rti")?;
    let t = g.dataset("sample_idx")?.read_raw::<u64>()?;
    let range = g.dataset("range_km")?.read_raw::<f64>()?;
    let st = h.dataset("experimental/sample_idx")?.read_raw::<u64>()?;
    let sr = h.dataset("experimental/range_km")?.read_raw::<f32>()?;
    let sl = sel.dataset("head_track_id")?.read_raw::<i32>()?;
    ensure!(sl.len() == st.len(), "selection shape");
    let epoch = t[0] / 1_000_000 * 1_000_000;
    let date = chrono::DateTime::from_timestamp((epoch / 1_000_000) as i64, 0).unwrap();
    let time_label = format!("Seconds from {} UTC", date.format("%H:%M:%S"));
    let mut f = ArticleLayout::new(200., 10.)?.figure(1., 125.)?;
    let scale = f.scale(Scale::new(
        [3., 15.],
        Normalization::Linear,
        ColorMap::new(vec![[1., 1., 1.], [0., 0., 0.]])?,
    )?);
    let gap_scale = f.scale(Scale::new(
        [0., 1.],
        Normalization::Linear,
        ColorMap::new(vec![[0.80, 0.88, 0.95], [0.80, 0.88, 0.95]])?,
    )?);
    // A profile belongs to one 1.6 ms IPP. Do not stretch its final row
    // across an absent batch, as an irregular-time pcolormesh otherwise does.
    let gaps: Vec<_> = t
        .windows(2)
        .filter(|p| p[1] > p[0] + 1600)
        .map(|p| {
            [
                ((p[0] + 1600 - epoch) as f64) / 1e6,
                ((p[1] - epoch) as f64) / 1e6,
            ]
        })
        .collect();
    let missing_us: u64 = t.windows(2).map(|p| p[1] - p[0] - 1600).sum();
    println!(
        "PULSE_COVERAGE pulses={} sampled_ms={:.3} span_ms={:.3} gaps={} unrepresented_ms={:.3}",
        t.len(),
        t.len() as f64 * 1.6,
        (t[t.len() - 1] + 1600 - t[0]) as f64 / 1000.,
        gaps.len(),
        missing_us as f64 / 1000.
    );
    let x: Vec<_> = t
        .iter()
        .map(|&v| (v - epoch) as f64 / 1e6)
        .chain(std::iter::once(
            (t[t.len() - 1] + 1600 - epoch) as f64 / 1e6,
        ))
        .collect();
    let dy = range[1] - range[0];
    let y: Vec<_> = (0..=range.len())
        .map(|i| range[0] + (i as f64 - 0.5) * dy)
        .collect();
    for (row, name, title) in [
        (
            0,
            "original_peak_power_over_median_db",
            "Available meteor-mode profiles: before selection",
        ),
        (1, "residual_peak_power_over_median_db", selected_title),
    ] {
        let raw = g.dataset(name)?.read_raw::<f32>()?;
        let mut values = vec![0.; raw.len()];
        for j in 0..t.len() {
            for k in 0..range.len() {
                values[k * t.len() + j] = raw[j * range.len() + k] as f64;
            }
        }
        let rect = Rect::new(24., 17. + row as f64 * 48., 150., 36.);
        let mut p = Panel::new(
            rect,
            Axes::new(
                [x[0], *x.last().unwrap()],
                ylim,
                if row == 1 { time_label.as_str() } else { "" },
                "Slant range (km)",
            ),
        );
        p.axes.as_mut().unwrap().yticks = (0..=4)
            .map(|i| ylim[0] + (ylim[1] - ylim[0]) * i as f64 / 4.)
            .collect();
        p.push(Layer::Pcolormesh(Field::new(
            x.clone(),
            y.clone(),
            values,
            scale,
        )?));
        if row == 1 {
            let mut tracks = std::collections::BTreeMap::<i32, Vec<[f64; 2]>>::new();
            for ((&t, &r), &id) in st.iter().zip(&sr).zip(&sl) {
                if id >= 0 {
                    tracks
                        .entry(id)
                        .or_default()
                        .push([(t - epoch) as f64 / 1e6, r as f64]);
                }
            }
            let axes = p.axes.as_ref().unwrap();
            let offset = (axes.xlim[1] - axes.xlim[0]) / p.rect.width * 0.6;
            for xy in tracks.into_values() {
                let mut line = Line::new(
                    xy.into_iter().map(|[t, r]| [t - offset, r]).collect(),
                    "#d92619",
                );
                line.width_pt = 0.25;
                line.opacity = 0.65;
                p.push(Layer::Line(line));
            }
        }
        // Mask after the tracks as well: no interpolated trace should imply
        // that a selected pulse was measured inside an unrepresented interval.
        if !gaps.is_empty() {
            p.push(Layer::PolygonMesh(PolygonMesh::new(
                gaps.iter()
                    .map(|&[lo, hi]| {
                        vec![[lo, ylim[0]], [hi, ylim[0]], [hi, ylim[1]], [lo, ylim[1]]]
                    })
                    .collect(),
                vec![0.; gaps.len()],
                gap_scale,
            )?));
        }
        f.labels
            .push(Label::new(title, 100., 12. + row as f64 * 48.));
        f.panels.push(p);
    }
    f.colorbars.push(Colorbar::new(
        Rect::new(178., 17., 2., 84.),
        scale,
        "Peak power / median background (dB)",
        vec![3., 6., 9., 12., 15.],
    ));
    f.labels.push(Label::new(
        format!(
            "{}; five beams interleaved; blue: no replayed pulse",
            date.format("%Y-%m-%d")
        ),
        100.,
        120.,
    ));
    f.save(&a[2])?;
    Ok(())
}
