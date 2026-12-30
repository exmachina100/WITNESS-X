//! Exact convex polygon prism; optional quadratic X shear in Z.
//! Cap pcurves have physical native XY parameters, side L/U affine trace.
use witness_x::{nurbs::Surface, sewing::NativeHoledTrimShell};

use super::shell_solids::*;

pub const DIAMOND: [[f64; 2]; 4] = [[1., 1.5], [3., -0.5], [5., 1.5], [3., 3.5]];
pub const TRIANGLE: [[f64; 2]; 3] = [[1., 0.], [5., 1.], [2., 3.5]];

pub fn polygon_prism(poly: &[[f64; 2]], h: f64, q: f64) -> NativeHoledTrimShell {
    let bounds = [0, 1].map(|k| {
        poly.iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                [lo.min(p[k]), hi.max(p[k])]
            })
    });
    let [x, y] = bounds;
    let mut sides = Vec::new();
    for z in [0., h] {
        let points = [
            [x[0], y[0], z],
            [x[1], y[0], z],
            [x[0], y[1], z],
            [x[1], y[1], z],
        ];
        let s = Surface::new(
            axis(1, x[0], &[], x[1]),
            axis(1, y[0], &[], y[1]),
            points.to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let outline = (0..poly.len())
            .map(|i| line(poly[i], poly[(i + 1) % poly.len()]))
            .collect();
        sides.push((s, outline));
    }
    for i in 0..poly.len() {
        let [p, r] = [poly[i], poly[(i + 1) % poly.len()]];
        let mut poles = Vec::new();
        for (z, shift) in [(0., 0.), (h * 0.5, q * 0.5), (h, 0.)] {
            poles.extend([[p[0] + shift, p[1], z], [r[0] + shift, r[1], z]]);
        }
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(2, 0., &[], 1.),
            poles,
            vec![1.; 6],
        )
        .unwrap();
        let outline = outline(&s, &[], &[]);
        sides.push((s, outline));
    }
    let n = poly.len() as f64;
    sew(
        sides,
        [
            poly.iter().map(|p| p[0]).sum::<f64>() / n + q * 0.25,
            poly.iter().map(|p| p[1]).sum::<f64>() / n,
            h * 0.5,
        ],
    )
}

pub fn polygon_area(poly: &[[f64; 2]]) -> f64 {
    (0..poly.len())
        .map(|i| {
            let [p, q] = [poly[i], poly[(i + 1) % poly.len()]];
            p[0] * q[1] - p[1] * q[0]
        })
        .sum::<f64>()
        .abs()
        * 0.5
}

pub fn polygon_shear_area(poly: &[[f64; 2]], h: f64, q: f64) -> f64 {
    let lateral: f64 = (0..poly.len())
        .map(|i| {
            let [p, r] = [poly[i], poly[(i + 1) % poly.len()]];
            let dx = r[0] - p[0];
            let dy = r[1] - p[1];
            let a = h * dx.hypot(dy);
            let b = (dy * q).abs();
            if b == 0. {
                a
            } else {
                0.5 * a.hypot(b) + 0.5 * a * a / b * (b / a).asinh()
            }
        })
        .sum();
    2. * polygon_area(poly) + lateral
}
