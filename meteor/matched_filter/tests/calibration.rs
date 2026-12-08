use pansy_meteor_matched_filter::receiver_voltage_scales;

#[test]
fn reproduces_live_float32_calibration_operation_order() {
    // Actual calibration for the 2026-12-07 production stall. sqrt(1/power)
    // changes three receivers by one ULP and flips an almost tied FFT maximum.
    let power = [
        1.0f32, 0.4200064, 0.7778069, 0.919566, 0.6736304, 0.36877248, 0.11352689,
    ];
    let scales = receiver_voltage_scales(&power, 7).unwrap();
    for (scale, p) in scales.iter().zip(power) {
        assert_eq!(scale.to_bits(), (1.0f32.sqrt() / p.sqrt()).to_bits());
    }
    assert_eq!(scales[2].to_bits(), 0x3f9122b9);
    assert_ne!(scales[2].to_bits(), (power[0] / power[2]).sqrt().to_bits());
}

#[test]
fn rejects_missing_nonfinite_or_nonpositive_calibration() {
    for power in [
        &[][..],
        &[1., 0.][..],
        &[1., -1.][..],
        &[1., f32::NAN][..],
        &[1., f32::INFINITY][..],
    ] {
        assert!(receiver_voltage_scales(power, 2).is_err());
    }
    assert!(receiver_voltage_scales(&[1.], 0).is_err());
}
