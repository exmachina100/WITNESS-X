//! Emit original operands and measured native oblique cap unions for
//! independent OCCT reconstruction and Fuse.
#[path = "../tests/fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
#[path = "../tests/fixtures/polygon_contacts.rs"]
mod polygon_contacts;
use polygon_contacts::*;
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
    let plate = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let diamond = polygon_prism(&DIAMOND, 2., 0.);
    let triangle = polygon_prism(&TRIANGLE, 2., 0.5);
    let mut rows = Vec::new();
    for (kind, b, poly, q, shared) in [
        ("diamond", diamond, DIAMOND.as_slice(), 0., 6.5),
        (
            "triangle",
            triangle,
            TRIANGLE.as_slice(),
            0.5,
            13. / 2. - 13. / 24. - 13. / 70.,
        ),
    ] {
        for reversed in [false, true] {
            let [a, b] = if reversed { [&b, &plate] } else { [&plate, &b] };
            let out =
                boolean_shells_regularized(a, b, Union, ShellBooleanOptions::default()).unwrap();
            let [s] = out.shells() else {
                panic!("one native shell required");
            };
            let m = out.measure();
            if kind == "triangle" {
                // These exact rational line intersections are not dyadic
                // and lie on original rectangle perimeter edges. Check
                // their actual lifted B-rep vertices, not just area.
                for target in [[4., 11. / 6., 0.], [13. / 5., 3., 0.], [13. / 7., 3., 0.]] {
                    assert!(
                        s.faces().iter().any(|f| {
                            f.region.loops().iter().flatten().any(|c| {
                                let uv = c.poles()[0];
                                let p =
                                    f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                                dist(p, target) < 1e-10
                            })
                        }),
                        "missing actual non-dyadic contact vertex {target:?}"
                    );
                }
            }

            assert!((m.volume_mm3 - (12. + polygon_area(poly) * 2.)).abs() < 1e-8);
            assert!(
                (m.area_mm2 - (38. + polygon_shear_area(poly, 2., q) - 2. * shared)).abs() < 1e-8
            );
            let gap = s
                .edges()
                .iter()
                .map(|e| e.evidence.lift_gap_bound_mm)
                .fold(0., f64::max);
            rows.push(format!(
                "{{\"kind\":\"{kind}\",\"reversed\":{reversed},\"a\":{},\"b\":{},\"native\":{{\"volume\":{:?},\"area\":{:?},\"centroid\":{:?},\"faces\":{},\"edges\":{},\"vertices\":{},\"euler\":{},\"genus\":{},\"whole_edge_bound_mm\":{gap:?}}}}}",
                operand(a),operand(b),m.volume_mm3,m.area_mm2,m.centroid_mm,s.faces().len(),s.edges().len(),s.vertex_count(),s.euler_characteristic(),s.genus(),
            ));
        }
    }
    println!("[{}]", rows.join(",\n"));
}
