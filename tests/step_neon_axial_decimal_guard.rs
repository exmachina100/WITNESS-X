//! Authentic public OCCT/XDE opposite blind-pocket STEP controls.
//! The two exact serialized one-micron gaps must not pass strict >1e-6.
use witness_x::step::{ExternalAnalyticSolidKind, StepFile};
#[test]
fn original_decimal_threshold_is_strict_at_both_translations() {
    for (i, text) in [
        include_str!("../fixtures/neon_axial_decimal_source/genuine-0.step"),
        include_str!("../fixtures/neon_axial_decimal_source/genuine-1.step"),
        include_str!("../fixtures/neon_axial_decimal_source/genuine-2.step"),
        include_str!("../fixtures/neon_axial_decimal_source/genuine-3.step"),
        include_str!("../fixtures/neon_axial_decimal_source/genuine-4.step"),
        include_str!("../fixtures/neon_axial_decimal_source/genuine-5.step"),
    ]
    .into_iter()
    .enumerate()
    {
        let f = StepFile::parse(text).unwrap();
        let r = f.external_analytic_solid(f.solid_ids()[0]);
        if i % 3 == 2 {
            let q = r.unwrap_or_else(|e| panic!("genuine control {i}: {e:?}"));
            assert_eq!(
                q.report().kind,
                ExternalAnalyticSolidKind::PlanarSteppedPocketPrism
            );
        } else {
            assert!(r.is_err(), "genuine decimal at/below gate {i} admitted");
        }
    }
}
