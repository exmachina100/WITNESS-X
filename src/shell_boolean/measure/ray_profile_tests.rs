//! Independently constructed public synthetic containment regression. The
//! exact predecessor outcome is to be measured before enabling the retry.
use super::*;
use crate::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    solid_fillet::{CylinderRimSolid, OrthogonalBoxSolid},
};

fn perforated_stock() -> NativeHoledTrimShell {
    let a = OrthogonalBoxSolid::new([0.; 3], [100., 80., 25.]).unwrap();
    let b = CylinderRimSolid::new([50., 40.], -5., 10., 40., 0.).unwrap();
    let cut = boolean_shells_flush(a.shell(), b.shell(), Difference, ShellBooleanOptions::default()).unwrap();
    assert_eq!(cut.shells().len(), 1);
    assert_eq!(cut.shells()[0].genus(), 1);
    cut.shells()[0].clone()
}

#[test]
fn strict_point_containment_next_to_a_through_hole_at_true_scale() {
    let stock = perforated_stock();
    let before = stock.clone();
    let tolerance = ShellBooleanOptions::default().tolerance_mm;
    let delta = 1. / 1024.; // exact dyadic, strictly larger than existing tolerance
    let cases = [
        ([60. + delta, 40. + delta, 12.5], true),
        ([60. - delta, 40. + delta, 12.5], false),
        ([50., 40., 12.5], false),
        ([10., 10., 12.5], true),
    ];
    for (q, want) in cases {
        assert_eq!(contains(&stock, q, tolerance).unwrap(), Some(want), "{q:?}");
    }
    assert_eq!(stock, before);
}
