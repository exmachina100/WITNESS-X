use crate::shell_solids::*;
use witness_x::{nurbs::Surface, sewing::NativeHoledTrimShell, trim::UvCurve};
// Public app regression profile: independently generated quarter-ring
// controls in the original physical frame, cap square ±1.25 radius.
pub fn app_bar(origin: P, radius: f64, length: f64, reverse: bool) -> NativeHoledTrimShell {
    const RING: [[f64; 2]; 8] = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
    ];
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let sign = if reverse { -1. } else { 1. };
    let point = |q: [f64; 2], h: f64| {
        [
            origin[0] + q[0],
            origin[1] + sign * q[1],
            origin[2] + sign * h,
        ]
    };
    let mut faces = vec![];
    for i in 0..4 {
        let poles = [0., length]
            .into_iter()
            .flat_map(|h| (0..3).map(move |k| point(RING[(2 * i + k) % 8].map(|x| x * radius), h)))
            .collect();
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            poles,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        faces.push((s.clone(), outline(&s, &[], &[])));
    }
    let r = 1.25 * radius;
    for h in [0., length] {
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-r, -r], [r, -r], [-r, r], [r, r]]
                .map(|p| point(p, h))
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let ring = (0..4)
            .map(|q| {
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    (0..3)
                        .map(|k| RING[(2 * q + k) % 8].map(|x| 0.5 + 0.4 * x))
                        .collect(),
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        faces.push((s, ring));
    }
    sew(faces, point([0.; 2], length * 0.5))
}
