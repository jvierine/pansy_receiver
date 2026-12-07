//! Render native HDF5 search-peak RTI. Scientific provenance stays in source.
use anyhow::{ensure, Result};
use rustplotlib::*;
fn scatter(p: &mut Panel, points: &[[f64; 2]], color: [f64; 3], size: f64) -> Result<()> {
    p.marker_groups(&[MarkerGroup {
        label: "Detection",
        points,
        style: MarkerStyle {
            shape: MarkerShape::Circle,
            size_pt: size,
            color,
        },
    }])?;
    Ok(())
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 2,
        "usage: detection_rti_plot INPUT.h5 OUTPUT.png"
    );
    let h = hdf5::File::open(&a[0])?;
    let start = h.attr("start_unix_us")?.read_scalar::<u64>()?;
    let data = h.dataset("peak_power_over_median_db")?.read_raw::<f32>()?;
    let coverage = h.dataset("search_pulses_per_50ms")?.read_raw::<u32>()?;
    let pt = h.dataset("production_sample_idx")?.read_raw::<u64>()?;
    let pr = h.dataset("production_range_km")?.read_raw::<f64>()?;
    let st = h.dataset("shadow_sample_idx")?.read_raw::<u64>()?;
    let sr = h.dataset("shadow_range_km")?.read_raw::<f32>()?;
    let sl = h.dataset("shadow_head_track_id")?.read_raw::<i32>()?;
    let analyzed = h.dataset("shadow_analyzed_sample_idx")?.read_raw::<u64>()?;
    let full = h.attr_names()?.iter().any(|n| n == "raw_range_profile");
    let mut f = ArticleLayout::new(240., 10.)?.figure(1., 195.)?;
    let scale = f.scale(Scale::new(
        [5., 21.],
        Normalization::Linear,
        ColorMap::new(vec![[1., 1., 1.], [0., 0., 0.]])?,
    )?);
    let minute = (start / 60_000_000) % 1440;
    f.labels.push(Label::new(
        format!(
            "PANSY / Detection RTI / {}",
            chrono::DateTime::from_timestamp((start / 1_000_000) as i64, 0)
                .unwrap()
                .format("%Y-%m-%d")
        ),
        120.,
        8.,
    ));
    f.labels.push(Label::new(
        if full {
            "Blue: existing detections; red: additional retained moving tracks"
        } else {
            "Blue: production; red: new head candidate; orange: sampled by new detector"
        },
        120.,
        15.,
    ));
    f.labels.push(Label::new(
        if full {
            "Five beams every 32 ms; peak per 50 ms and 0.3 km, before track selection"
        } else {
            "Saved search maxima before clustering; peak per 50 ms and 0.3 km"
        },
        120.,
        22.,
    ));
    for row in 0..5 {
        let rect = Rect::new(24., 32. + row as f64 * 30., 192., 22.);
        let mut axes = Axes::new(
            [0., 60.],
            [60., 140.1],
            if row == 4 {
                "Seconds from UTC minute start"
            } else {
                ""
            },
            if row == 2 { "Slant range (km)" } else { "" },
        );
        axes.xticks = (0..=12).map(|i| i as f64 * 5.).collect();
        axes.yticks = vec![70., 90., 110., 130.];
        if row < 4 {
            axes.xticks.clear();
        }
        let mut p = Panel::new(rect, axes);
        let mut pixels = Vec::with_capacity(267 * 1200);
        for r in 0..267 {
            for j in 0..1200 {
                pixels.push(data[r * 6000 + row * 1200 + j] as f64);
            }
        }
        p.push(Layer::Pcolormesh(Field::new(
            (0..=1200).map(|i| i as f64 * 0.05).collect(),
            (0..=267).map(|i| 60. + i as f64 * 0.3).collect(),
            pixels,
            scale,
        )?));
        let offset = start + row as u64 * 60_000_000;
        for j in 0..1200 {
            if coverage[row * 1200 + j] == 0 {
                let x = j as f64 * 0.05;
                let mut l = Line::new(vec![[x, 60.], [x, 140.1]], "#dddde3");
                l.width_pt = 0.3;
                p.push(Layer::Line(l));
            }
        }
        let point = |t: u64, r: f64| {
            if (offset..offset + 60_000_000).contains(&t) {
                Some([(t - offset) as f64 / 1e6, r])
            } else {
                None
            }
        };
        let old: Vec<_> = pt
            .iter()
            .zip(&pr)
            .filter_map(|(&t, &r)| point(t, r))
            .collect();
        scatter(&mut p, &old, [0., 0.35, 0.8], 1.2)?;
        let new: Vec<_> = st
            .iter()
            .zip(&sr)
            .zip(&sl)
            .filter(|(_, l)| **l >= 0)
            .filter_map(|((&t, &r), _)| point(t, r as f64))
            .collect();
        scatter(&mut p, &new, [0.85, 0.15, 0.1], 1.5)?;
        if !full {
            let samples: Vec<_> = analyzed.iter().filter_map(|&t| point(t, 138.5)).collect();
            scatter(&mut p, &samples, [0.95, 0.55, 0.05], 1.2)?;
        }
        let m = minute + row as u64;
        f.labels.push(Label::new(
            format!("{:02}:{:02} UTC", m / 60, m % 60),
            43.,
            29. + row as f64 * 30.,
        ));
        f.panels.push(p);
    }
    f.colorbars.push(Colorbar::new(
        Rect::new(220., 32., 2.5, 142.),
        scale,
        "Peak power / median background (dB)",
        vec![5., 9., 13., 17., 21.],
    ));
    f.labels.push(Label::new(
        if full {
            "White: below 5 dB; gray: no valid raw sample; no injected signal"
        } else {
            "White: no saved peak in bin; gray: no valid search pulses; injections excluded"
        },
        120.,
        192.,
    ));
    f.save(&a[1])?;
    Ok(())
}
