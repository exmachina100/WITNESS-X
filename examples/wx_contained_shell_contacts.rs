//! Actual same-input native solids for independent OCCT contained-contact
//! comparison. Emit input dimensions and measured native results, never
//! precomputed expected mass properties.
#[path = "../tests/fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Union,
    shell_boolean::{boolean_shells_regularized, ShellBooleanOptions},
};

fn main() {
    let plate_lo = [0., 0., -1.];
    let plate_hi = [4., 3., 0.];
    let plate = boxed(&UNIT, plate_lo, plate_hi);
    let center = [1.35, 1.1];
    let radius = 0.6;
    let height = [0., 2.];
    let phase = 0.25;
    let round = cylinder(&UNIT, center, radius, height, phase);
    let rect_lo = [1., 0.5, 0.];
    let rect_hi = [2.5, 1.25, 2.];
    let rect = boxed(&UNIT, rect_lo, rect_hi);
    let mut rows = Vec::new();
    for (kind, boss, input) in [
        (
            "round",
            round,
            format!(
                "{{\"center\":{center:?},\"radius\":{radius:?},\"z\":{height:?},\"phase\":{phase:?}}}"
            ),
        ),
        (
            "rect",
            rect,
            format!("{{\"lo\":{rect_lo:?},\"hi\":{rect_hi:?}}}"),
        ),
    ] {
        for reversed_order in [false, true] {
            let [a, b] = if reversed_order {
                [&boss, &plate]
            } else {
                [&plate, &boss]
            };
            let options = ShellBooleanOptions::default();
            let solid = boolean_shells_regularized(a, b, Union, options).unwrap();
            let [s] = solid.shells() else {
                panic!("one closed solid required");
            };
            let measure = solid.measure();
            let lift = s
                .edges()
                .iter()
                .map(|e| e.evidence.lift_gap_bound_mm)
                .fold(0., f64::max);
            rows.push(format!(
                "{{\"kind\":\"{kind}\",\"reversed\":{reversed_order},\"plate_lo\":{plate_lo:?},\"plate_hi\":{plate_hi:?},\"boss\":{input},\"native\":{{\"volume\":{:?},\"area\":{:?},\"centroid\":{:?},\"faces\":{},\"edges\":{},\"vertices\":{},\"euler\":{},\"genus\":{},\"whole_edge_bound_mm\":{lift:?}}}}}",
                measure.volume_mm3,
                measure.area_mm2,
                measure.centroid_mm,
                s.faces().len(),
                s.edges().len(),
                s.vertex_count(),
                s.euler_characteristic(),
                s.genus(),
            ));
        }
    }
    println!("[{}]", rows.join(",\n"));
}
