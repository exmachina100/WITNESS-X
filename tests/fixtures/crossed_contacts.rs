//! Exact quadratic sheared prism with straight affine cap-edge traces.
use witness_x::{nurbs::Surface, sewing::NativeHoledTrimShell};

use super::shell_solids::*;

/// z from 0 to h, cross-section [lo, hi] translated by x += q*t*(1-t).
/// Opposite x sides are genuinely curved quadratic surfaces. Horizontal
/// cap traces and the other side parameter remain exactly affine.
pub fn shear_prism(lo: [f64; 2], hi: [f64; 2], h: f64, q: f64) -> NativeHoledTrimShell {
    let corners = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    let mut faces = Vec::new();
    for z in [0., h] {
        let s = quad(
            &UNIT,
            [
                [lo[0], lo[1], z],
                [hi[0], lo[1], z],
                [lo[0], hi[1], z],
                [hi[0], hi[1], z],
            ],
        );
        let ring = outline(&s, &[], &[]);
        faces.push((s, ring));
    }
    for i in 0..4 {
        let p = corners[i];
        let r = corners[(i + 1) % 4];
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
        let ring = outline(&s, &[], &[]);
        faces.push((s, ring));
    }
    sew(
        faces,
        [
            (lo[0] + hi[0]) * 0.5 + q * 0.25,
            (lo[1] + hi[1]) * 0.5,
            h * 0.5,
        ],
    )
}

pub fn shear_area(w: f64, d: f64, h: f64, q: f64) -> f64 {
    let q = q.abs();
    let arc = if q == 0. {
        h
    } else {
        0.5 * h.hypot(q) + 0.5 * h * h / q * (q / h).asinh()
    };
    2. * (w * d + w * h + d * arc)
}
