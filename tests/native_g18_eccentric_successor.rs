#[path = "../examples/support/g18_eccentric.rs"]
mod original;

use witness_x::cylinder_boolean::{
    build_native_cylinder, offset_cylinder_through_difference, MultiCylinderDifferenceError,
    NativeCylinderSpec,
};

#[test]
fn original_g18_eccentric_difference_uses_distinct_existing_native_route() {
    let (_, _, d) = original::original_case();
    assert_eq!(original::ID, "G18-offset-refused");
    assert_eq!(d.shell().genus(), 1);
}

#[test]
fn adjacent_unsupported_placements_remain_refused() {
    let target = build_native_cylinder(original::TARGET, original::TOL).unwrap();
    let tangent = build_native_cylinder(
        NativeCylinderSpec {
            center_mm: [1., 0.],
            ..original::TOOL
        },
        original::TOL,
    )
    .unwrap();
    assert_eq!(
        offset_cylinder_through_difference(&target, &[tangent], original::TOL),
        Err(MultiCylinderDifferenceError::ContainmentUnproved { tool: 0 })
    );
    let partial = build_native_cylinder(
        NativeCylinderSpec {
            z_mm: [1., 3.],
            ..original::TOOL
        },
        original::TOL,
    )
    .unwrap();
    assert_eq!(
        offset_cylinder_through_difference(&target, &[partial], original::TOL),
        Err(MultiCylinderDifferenceError::HeightMismatch)
    );
}
