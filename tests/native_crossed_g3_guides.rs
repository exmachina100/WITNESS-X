use witness_x::{
    g3_transition::{bridge_trimmed_g3, TrimG3Side},
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
fn multicell_face(right: bool, repeated: bool) -> FreeTrimRegion {
    let knot = if right { 0.65 } else { 0.35 };
    let mut knots = vec![0.; 5];
    knots.push(knot);
    if repeated {
        knots.push(knot);
    }
    knots.extend(vec![1.; 5]);
    let u = Axis::new(4, knots).unwrap();
    let n = u.pole_count();
    let mut points = vec![];
    let mut weights = vec![];
    for j in 0..2 {
        for i in 0..n {
            let x = u.knots()[i + 1..=i + 4].iter().sum::<f64>();
            let y = 3. * j as f64 + if right { 2. } else { -3. };
            points.push([
                x,
                y,
                0.025 * x * x + 0.01 * x * y + 0.01 * (i as f64 * 0.7).sin(),
            ]);
            weights.push(1. + 0.002 * x + 0.003 * y + 0.0005 * x * y);
        }
    }
    let surface = Surface::new(u, axis(1), points, weights).unwrap();
    let corners = if right {
        [[0.1, 0.2], [0.9, 0.28], [0.9, 0.9], [0.1, 0.9]]
    } else {
        [[0.1, 0.1], [0.9, 0.1], [0.9, 0.8], [0.1, 0.72]]
    };
    let outer = (0..4)
        .map(|i| {
            UvCurve::new(axis(1), vec![corners[i], corners[(i + 1) % 4]], vec![1.; 2]).unwrap()
        })
        .collect();
    FreeTrimRegion::new(surface, outer, vec![]).unwrap()
}

use witness_x::{
    g3_transition::{
        crossed::{guide_trimmed_g3_crossed, CrossGuideError},
        guide_trimmed_g3_multi, G3GuideSection,
    },
    nurbs::IsoCurve,
    refine::{elevate_degree, Direction},
};
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}
#[test]
fn crossing_rational_native_guides_preserve_original_trimmed_g3() {
    let a = multicell_face(false, false);
    let b = multicell_face(true, false);
    let snapshot = (a.clone(), b.clone());
    let left = TrimG3Side {
        face: &a,
        ring: 0,
        arc: 2,
        span: [0., 1.],
        reverse: true,
        inward: [0., -0.15],
    };
    let right = TrimG3Side {
        face: &b,
        ring: 0,
        arc: 0,
        span: [0., 1.],
        reverse: false,
        inward: [0., 0.15],
    };
    let base = bridge_trimmed_g3(left, right, [0., 0., 1.]).unwrap();
    let ts = [0.34, 0.66];
    let guides: Vec<_> = ts
        .iter()
        .enumerate()
        .map(|(k, &t)| {
            let g = base.bridge.surface.iso_curve(Direction::U, t).unwrap();
            let p = g
                .poles()
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    [
                        p[0],
                        p[1],
                        p[2] + if k == 0 { 0.02 } else { -0.025 } + 0.002 * (i as f64).sin(),
                    ]
                })
                .collect();
            let w = g
                .weights()
                .iter()
                .enumerate()
                .map(|(i, w)| w * (1. + 0.0001 * (i as f64 + k as f64).cos()))
                .collect();
            IsoCurve::new(g.axis().clone(), p, w).unwrap()
        })
        .collect();
    let sections = [
        G3GuideSection {
            curve: &guides[0],
            parameter: ts[0],
        },
        G3GuideSection {
            curve: &guides[1],
            parameter: ts[1],
        },
    ];
    let prior = guide_trimmed_g3_multi(left, right, &sections, [0., 0., 1.]).unwrap();
    let elevated = elevate_degree(&prior.surface, Direction::V).unwrap();
    let u = 0.43;
    let original = elevated.iso_curve(Direction::V, u).unwrap();
    // Analytic homogeneous mode V^4(1-V)^4(V-a)(V-b), degree 10.
    // Its only nonzero Bernstein coefficients are rows 4,5,6.
    let mode = [
        ts[0] * ts[1] / 210.,
        (2. * ts[0] * ts[1] - ts[0] - ts[1]) / 252.,
        (1. - ts[0]) * (1. - ts[1]) / 210.,
    ];
    let mut p = original.poles().to_vec();
    let mut w = original.weights().to_vec();
    for (j, coefficient) in mode.into_iter().enumerate() {
        let i = 4 + j;
        let old = w[i];
        w[i] += 0.003 * coefficient;
        p[i][2] = (old * p[i][2] + 5. * coefficient) / w[i];
        p[i][0] *= old / w[i];
        p[i][1] *= old / w[i];
    }
    let cross = IsoCurve::new(
        Axis::new(10, [vec![2.; 11], vec![5.; 11]].concat()).unwrap(),
        p,
        w,
    )
    .unwrap();
    let out = guide_trimmed_g3_crossed(left, right, &sections, &cross, u, [0., 0., 1.]).unwrap();
    assert!(out.matches_faces(&a, &b) && out.matches_guides(&sections, &cross, u));
    assert!(out.normal_lower_bound > 0. && out.max_boundary_jet_gap < 1e-7);
    let mut cross_gap = 0f64;
    let mut along_gap = 0f64;
    let mut derivative_gap = 0f64;
    let mut seam = [0f64; 4];
    for i in 0..=120 {
        let t = i as f64 / 120.;
        cross_gap = cross_gap.max(gap(
            cross.jet(2. + 3. * t).unwrap()[0],
            out.surface.jet_ordered(u, t, 0).unwrap()[0][0],
        ));
        let actual = out.surface.jet_ordered(u, t, 3).unwrap();
        let target = cross.jet(2. + 3. * t).unwrap();
        for d in 1..=3 {
            derivative_gap = derivative_gap.max(gap(
                target[d].map(|x| x * 3f64.powi(d as i32)),
                actual[0][d],
            ));
        }
        for (side, edge) in [(left, 0.), (right, 1.)] {
            let uv = side.face.loops()[side.ring][side.arc]
                .jet(if side.reverse { 1. - t } else { t })
                .unwrap()[0];
            let original = side.face.surface().jet_ordered(uv[0], uv[1], 3).unwrap();
            let result = out.surface.jet_ordered(t, edge, 3).unwrap();
            let q = witness_x::differential::compare_ordered(
                &original,
                &result,
                witness_x::differential::NormalAlignment::Same,
                3,
            )
            .unwrap();
            for (a, b) in seam.iter_mut().zip([
                q.position_gap_mm,
                q.normal_angle_deg.unwrap(),
                q.shape_operator_gap.unwrap(),
                q.curvature_gradient_gap.unwrap(),
            ]) {
                *a = a.max(b);
            }
        }
        for g in sections {
            along_gap = along_gap.max(gap(
                g.curve.jet(t).unwrap()[0],
                out.surface.jet_ordered(t, g.parameter, 0).unwrap()[0][0],
            ));
        }
    }
    assert!(cross_gap < 1e-8 && along_gap < 1e-8 && derivative_gap < 1e-7);
    assert!(seam[0] < 1e-8 && seam[1] < 0.1 && seam[2] < 1e-7 && seam[3] < 1e-8);
    assert_eq!((a.clone(), b.clone()), snapshot);
    assert!(
        gap(
            out.surface.jet_ordered(u, 0.5, 0).unwrap()[0][0],
            prior.surface.jet_ordered(u, 0.5, 0).unwrap()[0][0]
        ) > 1e-4
    );
    println!("crossed native rational guides: independent cross {cross_gap:e} along {along_gap:e}, normal {}, seam {:?}",out.normal_lower_bound,out.max_original_residuals);
    println!("independent transverse native derivative {derivative_gap:e}; original seam {seam:?}; sampled bending proxy {:?}",out.sampled_bending_proxy);
    let mut bad = cross.poles().to_vec();
    bad[5][2] += 0.1;
    let incompatible = IsoCurve::new(cross.axis().clone(), bad, cross.weights().to_vec()).unwrap();
    assert!(matches!(
        guide_trimmed_g3_crossed(left, right, &sections, &incompatible, u, [0., 0., 1.]),
        Err(CrossGuideError::IncompatibleGuide)
    ));
}
