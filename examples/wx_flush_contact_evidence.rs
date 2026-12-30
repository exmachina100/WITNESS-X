//! Emit the two original Claude contact operands in both orders.
//! Independent OCCT reads original support and trim geometry, not native output.
#[path = "../tests/fixtures/flush_contact_cases.rs"]
mod flush_contact_cases;
#[allow(dead_code)]
#[path = "../tests/fixtures/polygon_contacts.rs"]
mod polygon_contacts;
#[path = "../tests/fixtures/shell_solids.rs"]
mod shell_solids;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Union,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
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
                .map(|c| format!(
                    "{{\"degree\":{},\"poles\":{:?},\"weights\":{:?}}}",
                    c.axis().degree(), c.poles(), c.weights(),
                ))
                .collect();
            format!(
                "{{\"degrees\":[{},{}],\"u\":{:?},\"v\":{:?},\"poles\":{:?},\"weights\":{:?},\"outer\":[{}]}}",
                u.degree(),v.degree(),u.knots(),v.knots(),q.poles(),q.weights(),outer.join(","),
            )
        })
        .collect();
    format!("[{}]", faces.join(","))
}

fn main() {
    let mut rows = Vec::new();
    let opts = ShellBooleanOptions::default();
    for case in flush_contact_cases::cases() {
        for reversed in [false, true] {
            let [a, b] = if reversed {
                [&case.tool, &case.plate]
            } else {
                [&case.plate, &case.tool]
            };
            let out = boolean_shells_flush(a, b, Union, opts).unwrap();
            let [s] = out.shells() else {
                panic!("expected one native shell")
            };
            let m = out.measure();
            assert!((m.volume_mm3 - case.volume).abs() < case.volume_tol);
            assert!((m.area_mm2 - case.area).abs() < case.area_tol);
            let gap = s
                .edges()
                .iter()
                .map(|e| e.evidence.lift_gap_bound_mm)
                .fold(0., f64::max);
            rows.push(format!(
                "{{\"kind\":\"{}\",\"reversed\":{reversed},\"a\":{},\"b\":{},\"native\":{{\"volume\":{:?},\"area\":{:?},\"centroid\":{:?},\"faces\":{},\"edges\":{},\"vertices\":{},\"euler\":{},\"genus\":{},\"whole_edge_bound_mm\":{gap:?}}}}}",
                case.name,operand(a),operand(b),m.volume_mm3,m.area_mm2,m.centroid_mm,s.faces().len(),s.edges().len(),s.vertex_count(),s.euler_characteristic(),s.genus(),
            ));
        }
    }
    println!("[{}]", rows.join(",\n"));
}
