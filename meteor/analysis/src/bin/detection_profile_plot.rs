//! Native range-profile inspection. The original image precedes selection.
use anyhow::{ensure, Result};
use rustplotlib::*;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 3,
        "usage: detection_profile_plot PROFILE.h5 SELECTION.h5 OUTPUT.png"
    );
    let h = hdf5::File::open(&a[0])?;
    let sel = hdf5::File::open(&a[1])?;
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
            "Original voltage: before selection",
        ),
        (
            1,
            "residual_peak_power_over_median_db",
            "After stationary-echo subtraction; fine red trace beside retained head",
        ),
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
                [80., 100.],
                if row == 1 { time_label.as_str() } else { "" },
                "Slant range (km)",
            ),
        );
        p.axes.as_mut().unwrap().yticks = vec![80., 85., 90., 95., 100.];
        p.push(Layer::Pcolormesh(Field::new(
            x.clone(),
            y.clone(),
            values,
            scale,
        )?));
        if row == 1 {
            let xy: Vec<_> = st
                .iter()
                .zip(&sr)
                .zip(&sl)
                .filter(|(_, l)| **l >= 0)
                .map(|((&t, &r), _)| [(t - epoch) as f64 / 1e6, r as f64])
                .collect();
            let axes = p.axes.as_ref().unwrap();
            let offset = (axes.xlim[1] - axes.xlim[0]) / p.rect.width * 0.6;
            let mut line = Line::new(
                xy.into_iter().map(|[t, r]| [t - offset, r]).collect(),
                "#d92619",
            );
            line.width_pt = 0.25;
            line.opacity = 0.65;
            p.push(Layer::Line(line));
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
            "{}; no injected signal; all seven receive modules",
            date.format("%Y-%m-%d")
        ),
        100.,
        120.,
    ));
    f.save(&a[2])?;
    Ok(())
}
