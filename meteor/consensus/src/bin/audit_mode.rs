use anyhow::{ensure, Result};
use rustfft::num_complex::Complex32;
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    ensure!(args.len() == 2, "usage: audit_mode INPUT.h5 OUTPUT.h5");
    let h = hdf5::File::open(&args[0])?;
    let read = |name: &str| -> Result<Vec<Complex32>> {
        Ok(h.dataset(name)?
            .read_raw::<f32>()?
            .chunks_exact(2)
            .map(|v| Complex32::new(v[0], v[1]))
            .collect())
    };
    let epoch = h.attr("start_sample")?.read_scalar::<u64>()?;
    let original = h.dataset("indexed_start_sample")?.read_raw::<u64>()?;
    let found: Vec<_> = (if h.link_exists("code_sequence_iq") {
        pansy_meteor_consensus::mode::verified_starts(&read("tx_iq")?, &read("code_sequence_iq")?)?
    } else {
        pansy_meteor_consensus::mode::starts(
            &read("tx_iq")?,
            &read("code_a_iq")?,
            &read("code_b_iq")?,
        )?
    })
    .into_iter()
    .map(|t| epoch + t as u64)
    .collect();
    let missed: Vec<_> = found
        .iter()
        .filter(|&&t| !original.iter().any(|&s| t.abs_diff(s) < 4))
        .copied()
        .collect();
    let out = hdf5::File::create(&args[1])?;
    out.new_attr::<u8>()
        .create("full_twenty_pulse_verification")?
        .write_scalar(&u8::from(h.link_exists("code_sequence_iq")))?;
    out.new_dataset_builder()
        .with_data(&found)
        .create("native_start_sample")?;
    out.new_dataset_builder()
        .with_data(&missed)
        .create("unindexed_start_sample")?;
    println!(
        "MODE_AUDIT existing={} native={} unindexed={} examples={:?}",
        original.len(),
        found.len(),
        missed.len(),
        &missed[..missed.len().min(12)]
    );
    Ok(())
}
