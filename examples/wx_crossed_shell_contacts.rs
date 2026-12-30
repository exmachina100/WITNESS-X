//! Emit actual original native C37 contact operands and closed result,
//! independently reconstructed by the OCCT general-shell reference.
#[path = "../tests/fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
#[path = "../tests/fixtures/crossed_contacts.rs"]
mod crossed_contacts;
use crossed_contacts::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Union,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_regularized, ShellBooleanOptions},
};

fn operand(s: &NativeHoledTrimShell) -> String {
    let faces: Vec<_> = s
        .faces()
        .iter()
        .map(|f| {
            let q = f.region.surface();
            let (u, v) = q.axes();
            let outer: Vec<_> = f.region.loops()[0]
                .iter()
                .map(|c| {
                    format!(
                        "{{\"degree\":{},\"poles\":{:?},\"weights\":{:?}}}",
                        c.axis().degree(), c.poles(), c.weights(),
                    )
                })
                .collect();
            format!(
                "{{\"degrees\":[{},{}],\"u\":{:?},\"v\":{:?},\"poles\":{:?},\"weights\":{:?},\"outer\":[{}]}}",
                u.degree(), v.degree(), u.knots(), v.knots(), q.poles(), q.weights(), outer.join(","),
            )
        })
        .collect();
    format!("[{}]", faces.join(","))
}

fn main() {
    let a = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let flat = boxed(&UNIT, [2.5, 1.4, 0.], [5.5, 3.8, 2.]);
    let curved = shear_prism([2.5, 0.7], [5.5, 2.2], 2.2, 0.6);
    let mut cases = Vec::new();
    for (kind, b, expected_volume, expected_area) in [
        (
            "flat",
            flat,
            12. + 3. * 2.4 * 2.,
            38. + 2. * (3. * 2.4 + 3. * 2. + 2.4 * 2.) - 2. * 1.5 * 1.6,
        ),
        (
            "curved",
            curved,
            12. + 3. * 1.5 * 2.2,
            38. + shear_area(3., 1.5, 2.2, 0.6) - 2. * 1.5 * 1.5,
        ),
    ] {
        for reversed in [false, true] {
            let [first, second] = if reversed { [&b, &a] } else { [&a, &b] };
            let solid =
                boolean_shells_regularized(first, second, Union, ShellBooleanOptions::default())
                    .unwrap();
            let [s] = solid.shells() else {
                panic!("one native solid required");
            };
            let m = solid.measure();
            assert!((m.volume_mm3 - expected_volume).abs() < 1e-8);
            assert!((m.area_mm2 - expected_area).abs() < 1e-8);
            let gap = s
                .edges()
                .iter()
                .map(|e| e.evidence.lift_gap_bound_mm)
                .fold(0., f64::max);
            cases.push(format!(
                "{{\"kind\":\"{kind}\",\"reversed\":{reversed},\"a\":{},\"b\":{},\"native\":{{\"volume\":{:?},\"area\":{:?},\"centroid\":{:?},\"faces\":{},\"edges\":{},\"vertices\":{},\"euler\":{},\"genus\":{},\"whole_edge_bound_mm\":{gap:?}}}}}",
                operand(first),
                operand(second),
                m.volume_mm3,
                m.area_mm2,
                m.centroid_mm,
                s.faces().len(),
                s.edges().len(),
                s.vertex_count(),
                s.euler_characteristic(),
                s.genus(),
            ));
        }
    }
    println!("[{}]", cases.join(",\n"));
}
