//! Emit native operands and Boolean results for an independent comparison.
//! Usage: wx_general_shell_boolean_flush > cases.json
#[path = "../tests/fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use std::time::Instant;
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush as boolean_shells, ShellBooleanOptions},
};

/// Original supports, outlines and orientation, exactly as sewn.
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
                        c.axis().degree(),
                        c.poles(),
                        c.weights()
                    )
                })
                .collect();
            format!(
                "{{\"degrees\":[{},{}],\"u\":{:?},\"v\":{:?},\"poles\":{:?},\"weights\":{:?},\"outer\":[{}]}}",
                u.degree(),
                v.degree(),
                u.knots(),
                v.knots(),
                q.poles(),
                q.weights(),
                outer.join(",")
            )
        })
        .collect();
    format!("[{}]", faces.join(","))
}

fn main() {
    let mut out = vec![];
    for (frame, m) in [("unit", UNIT), ("skew", skew())] {
        let all = vec![Union, Intersection, Difference];
        let apart = vec![Union, Difference];
        let tools = [
            (
                "pocket",
                boxed(&m, [0.15, 0.22, 0.5], [0.7, 0.81, 2.5]),
                &all,
            ),
            (
                "through",
                boxed(&m, [0.15, 0.22, -0.6], [0.7, 0.81, 2.5]),
                &all,
            ),
            ("corner", boxed(&m, [0.6, 0.55, 0.7], [1.5, 1.7, 2.6]), &all),
            ("round", cylinder(&m, [K, K], 0.27, [0.5, 2.4], 0.3), &all),
            (
                "bore",
                cylinder(&m, [0.45, 0.55], 0.27, [-0.3, 2.4], 0.3),
                &all,
            ),
            // Flush with the base, with base and one wall, with three faces.
            (
                "flush-base",
                boxed(&m, [0.15, 0.22, 0.], [0.7, 0.81, 2.5]),
                &all,
            ),
            (
                "flush-wall",
                boxed(&m, [0., 0.22, 0.], [0.55, 0.81, 2.5]),
                &all,
            ),
            ("flush-corner", boxed(&m, [0.; 3], [0.55, 0.62, 0.7]), &all),
            (
                "flush-bore",
                cylinder(&m, [0.45, 0.55], 0.27, [0., 2.4], 0.3),
                &all,
            ),
            // Only a shared patch of the base plane; no common volume.
            (
                "boss",
                cylinder(&m, [0.45, 0.55], 0.27, [-0.6, 0.], 0.3),
                &apart,
            ),
            (
                "overhang",
                cylinder(&m, [0.9, 0.5], 0.27, [-0.6, 0.], 0.3),
                &apart,
            ),
            ("plinth", boxed(&m, [0., 0., -0.5], [1., 1., 0.]), &apart),
        ];
        let a = block(&m);
        for (name, b, operations) in tools {
            let results: Vec<_> = operations
                .iter()
                .map(|&op| {
                    let start = Instant::now();
                    let r = boolean_shells(&a, &b, op, ShellBooleanOptions::default())
                        .expect("fixture must be accepted");
                    let ms = start.elapsed().as_secs_f64() * 1e3;
                    let q = r.measure();
                    let genus: usize = r.shells().iter().map(|s| s.genus()).sum();
                    let faces: usize = r.shells().iter().map(|s| s.faces().len()).sum();
                    format!(
                        "{{\"op\":\"{op:?}\",\"volume\":{:?},\"area\":{:?},\"centroid\":{:?},\"faces\":{faces},\"genus\":{genus},\"shells\":{},\"ms\":{ms:.3}}}",
                        q.volume_mm3,
                        q.area_mm2,
                        q.centroid_mm,
                        r.shells().len()
                    )
                })
                .collect();
            out.push(format!(
                "{{\"case\":\"{frame}-{name}\",\"a\":{},\"b\":{},\"results\":[{}]}}",
                operand(&a),
                operand(&b),
                results.join(",")
            ));
        }
    }
    println!("[{}]", out.join(",\n"));
}
