//! Two additional Claude reconciliation geometries, evaluated independently
//! through the already admitted explicit flush lane.
use super::{polygon_contacts::polygon_prism, shell_solids::*};
use witness_x::sewing::NativeHoledTrimShell;

pub struct FlushCase {
    pub name: &'static str,
    pub plate: NativeHoledTrimShell,
    pub tool: NativeHoledTrimShell,
    pub volume: f64,
    pub area: f64,
    pub volume_tol: f64,
    pub area_tol: f64,
}
pub fn cases() -> [FlushCase; 2] {
    let plate = boxed(&UNIT, [0., 0., -1.], [4., 3., 0.]);
    let round = cylinder(&UNIT, [3.8, 1.1], 0.6, [0., 2.], 0.25);
    let (r, d) = (0.6_f64, 0.2_f64);
    let disc = std::f64::consts::PI * r * r;
    let shared = disc - (r * r * (d / r).acos() - d * (r * r - d * d).sqrt());
    let round_area = 38. + 2. * disc + 4. * std::f64::consts::PI * r - 2. * shared;
    let points = [[1., 0.1], [5., 1.], [2., 3.5]];
    let decimal = polygon_prism(&points, 2., 0.);
    let shared = 6.35 - (11. / 6. - 0.775) / 2. - (2.6 - 63. / 34.) / 4.;
    let around: f64 = (0..3)
        .map(|i| {
            let (p, q): ([f64; 2], [f64; 2]) = (points[i], points[(i + 1) % 3]);
            (p[0] - q[0]).hypot(p[1] - q[1])
        })
        .sum();
    let triangle_area = 38. + 2. * 6.35 + 2. * around - 2. * shared;
    [
        FlushCase {
            name: "overhanging-round",
            plate: plate.clone(),
            tool: round,
            volume: 12. + 2. * disc,
            area: round_area,
            volume_tol: 1e-8,
            area_tol: 1e-7,
        },
        FlushCase {
            name: "decimal-triangle",
            plate,
            tool: decimal,
            volume: 12. + 2. * 6.35,
            area: triangle_area,
            volume_tol: 1e-9,
            area_tol: 1e-9,
        },
    ]
}
