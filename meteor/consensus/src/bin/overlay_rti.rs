//! Join preselection raw RTI, existing production detections and published gains.
use anyhow::{ensure, Result};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    ensure!(
        a.len() == 4,
        "usage: overlay_rti RAW_RTI.h5 BASELINE_RTI.h5 PUBLISHED_DIRECTORY OUTPUT.h5"
    );
    let raw = hdf5::File::open(&a[0])?;
    let baseline = hdf5::File::open(&a[1])?;
    let start = raw.attr("start_unix_us")?.read_scalar::<u64>()?;
    ensure!(
        start == baseline.attr("start_unix_us")?.read_scalar::<u64>()?,
        "RTI epochs differ"
    );
    let mut t = vec![];
    let mut r = vec![];
    for entry in std::fs::read_dir(&a[2])? {
        let path = entry?.path();
        if !path
            .file_name()
            .unwrap()
            .to_string_lossy()
            .ends_with("-published.h5")
        {
            continue;
        }
        let h = hdf5::File::open(path)?;
        for name in h.member_names()? {
            let g = h.group(&name)?;
            let tt = g.dataset("tx_idx")?.read_raw::<u64>()?;
            let rr = g.dataset("range")?.read_raw::<f32>()?;
            ensure!(tt.len() == rr.len(), "track shape");
            for (&tt, &rr) in tt.iter().zip(&rr) {
                if (start..start + 300_000_000).contains(&tt) {
                    t.push(tt);
                    r.push(rr);
                }
            }
        }
    }
    let out = hdf5::File::create(&a[3])?;
    out.new_attr::<u64>()
        .create("start_unix_us")?
        .write_scalar(&start)?;
    out.new_attr::<u64>()
        .create("full_trigger_scan")?
        .write_scalar(&1)?;
    out.new_attr::<u64>()
        .create("raw_range_profile")?
        .write_scalar(&1)?;
    let ds = raw.dataset("peak_power_over_median_db")?;
    out.new_dataset::<f32>()
        .shape(ds.shape())
        .shuffle()
        .deflate(4)
        .create("peak_power_over_median_db")?
        .write_raw(&ds.read_raw::<f32>()?)?;
    out.new_dataset_builder()
        .with_data(&raw.dataset("search_pulses_per_50ms")?.read_raw::<u32>()?)
        .create("search_pulses_per_50ms")?;
    out.new_dataset_builder()
        .with_data(
            &baseline
                .dataset("production_sample_idx")?
                .read_raw::<u64>()?,
        )
        .create("production_sample_idx")?;
    out.new_dataset_builder()
        .with_data(&baseline.dataset("production_range_km")?.read_raw::<f64>()?)
        .create("production_range_km")?;
    out.new_dataset_builder()
        .with_data(&t)
        .create("shadow_sample_idx")?;
    out.new_dataset_builder()
        .with_data(&r)
        .create("shadow_range_km")?;
    out.new_dataset_builder()
        .with_data(&vec![0i32; t.len()])
        .create("shadow_head_track_id")?;
    out.new_dataset_builder()
        .with_data(&Vec::<u64>::new())
        .create("shadow_analyzed_sample_idx")?;
    println!("OVERLAY new_points={}", t.len());
    Ok(())
}
