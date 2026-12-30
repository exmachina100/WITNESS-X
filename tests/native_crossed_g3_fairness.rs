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
        crossed::{
            fair::{fair_crossed_g3, FairGuideError},
            guide_trimmed_g3_crossed,
        },
        guide_trimmed_g3_multi, G3GuideSection,
    },
    nurbs::IsoCurve,
    refine::{elevate_degree, Direction},
};
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}
#[test]
fn fairness_nullspace_reduces_actual_rational_second_derivative_energy() {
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
    // Independent dense midpoint quadrature, different stations from solver.
    let energy = |s: &Surface| {
        let mut q = 0.;
        for span in s.axes().0.knots().windows(2).filter(|w| w[0] < w[1]) {
            let width = span[1] - span[0];
            for i in 0..64 {
                for j in 0..64 {
                    let p = s
                        .jet_ordered(
                            span[0] + width * (f64::from(i) + 0.5) / 64.,
                            (f64::from(j) + 0.5) / 64.,
                            2,
                        )
                        .unwrap();
                    q += (p[2][0].iter().map(|x| x * x).sum::<f64>()
                        + 2. * p[1][1].iter().map(|x| x * x).sum::<f64>()
                        + p[0][2].iter().map(|x| x * x).sum::<f64>())
                        * width
                        / 4096.;
                }
            }
        }
        q
    };
    let fair = fair_crossed_g3(left, right, &out, [0., 0., 1.], 0.08).unwrap();
    assert_eq!(fair.surface.weights(), out.surface.weights());
    assert!(fair.normal_lower_bound > 0.);
    assert!(fair.objective_after < fair.objective_before);
    let before = energy(&out.surface);
    let after = energy(&fair.surface);
    assert!(after < before, "independent energy {before} -> {after}");
    assert!(fair.max_pole_movement_mm <= 0.08 + 1e-12 && fair.max_pole_movement_mm > 1e-6);
    let mut max_guide = 0f64;
    let mut max_border = 0f64;
    for k in 0..=120 {
        let t = f64::from(k) / 120.;
        for g in sections {
            max_guide = max_guide.max(gap(
                g.curve.jet(t).unwrap()[0],
                fair.surface.jet_ordered(t, g.parameter, 0).unwrap()[0][0],
            ));
        }
        max_guide = max_guide.max(gap(
            cross.jet(2. + 3. * t).unwrap()[0],
            fair.surface.jet_ordered(u, t, 0).unwrap()[0][0],
        ));
        for e in [0., 1.] {
            max_border = max_border.max(gap(
                out.surface.jet_ordered(e, t, 0).unwrap()[0][0],
                fair.surface.jet_ordered(e, t, 0).unwrap()[0][0],
            ));
            let a = out.surface.jet_ordered(t, e, 3).unwrap();
            let b = fair.surface.jet_ordered(t, e, 3).unwrap();
            for i in 0..=3 {
                for j in 0..=3 - i {
                    max_border = max_border.max(gap(a[i][j], b[i][j]));
                }
            }
        }
    }
    assert!(max_guide < 1e-8 && max_border < 1e-7);
    assert_eq!((a.clone(), b.clone()), snapshot);
    println!("independent dense energy {before:.12} -> {after:.12}; fixed quadrature {} -> {}, movement {}, guides {max_guide:e}, boundary {max_border:e}, rank {}",fair.objective_before,fair.objective_after,fair.max_pole_movement_mm,fair.normal_lower_bound);
    assert!(matches!(
        fair_crossed_g3(left, right, &out, [0., 0., 1.], 0.),
        Err(FairGuideError::InvalidInput)
    ));
    // A second initial feasible shaped network deliberately contains a
    // smooth rational interior ripple independent of every hard guide.
    // Construct its coefficients independently from two along basis
    // evaluations and the known analytical transverse null polynomial.
    let mut shaped = out.clone();
    let (ua, va) = out.surface.axes();
    let n = ua.pole_count();
    let ub = ua.basis_derivatives(u, 0).unwrap();
    let mut active: Vec<_> = (1..n - 1).collect();
    active.sort_by(|&i, &j| ub[j][0].abs().total_cmp(&ub[i][0].abs()));
    let mut edit = vec![0.; out.surface.poles().len()];
    for (r, f) in mode.into_iter().enumerate() {
        for (i, c) in [
            (active[0], ub[active[1]][0]),
            (active[1], -ub[active[0]][0]),
        ] {
            let index = (r + 4) * n + i;
            edit[index] = c * f / out.surface.weights()[index];
        }
    }
    let largest = edit.iter().map(|x| x.abs()).fold(0., f64::max);
    let p = out
        .surface
        .poles()
        .iter()
        .zip(edit)
        .map(|(p, e)| [p[0], p[1], p[2] + 0.3 * e / largest])
        .collect();
    shaped.surface =
        Surface::new(ua.clone(), va.clone(), p, out.surface.weights().to_vec()).unwrap();
    let shaped_before = energy(&shaped.surface);
    let corrected = fair_crossed_g3(left, right, &shaped, [0., 0., 1.], 0.08).unwrap();
    let shaped_after = energy(&corrected.surface);
    assert!(shaped_after < shaped_before && shaped_before - shaped_after > 1e-3);
    assert_eq!(shaped.surface.weights(), corrected.surface.weights());
    assert!(corrected.max_guide_gap_mm < 1e-8 && corrected.max_boundary_jet_gap < 1e-7);
    println!("independent feasible rational ripple energy {shaped_before:.12} -> {shaped_after:.12}; quadrature {} -> {}, movement {}, modes {}, unchanged-W normal {} -> {}",corrected.objective_before,corrected.objective_after,corrected.max_pole_movement_mm,corrected.nullspace_dimension,corrected.normal_lower_bound_before,corrected.normal_lower_bound);
}
