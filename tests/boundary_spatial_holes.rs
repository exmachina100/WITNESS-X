use witness_x::{
    boundary::{fill_spatial_holes, PlaneFrame, SpatialHolesError},
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
};
fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
fn z(x: f64, y: f64) -> f64 {
    0.3 + 0.02 * x * y
}
fn point(x: f64, y: f64, rotate: bool) -> [f64; 3] {
    if rotate {
        [z(x, y) + 2., x - 3., y + 4.]
    } else {
        [x, y, z(x, y)]
    }
}
fn frame(rotate: bool) -> PlaneFrame {
    if rotate {
        PlaneFrame {
            origin_mm: [2., -3., 4.],
            u_direction: [0., 1., 0.],
            v_direction: [0., 0., 1.],
        }
    } else {
        PlaneFrame {
            origin_mm: [0.; 3],
            u_direction: [1., 0., 0.],
            v_direction: [0., 1., 0.],
        }
    }
}
fn outer(rotate: bool) -> [IsoCurve; 4] {
    let p = |x, y| point(x, y, rotate);
    [
        [p(0., 0.), p(10., 0.)],
        [p(0., 8.), p(10., 8.)],
        [p(0., 0.), p(0., 8.)],
        [p(10., 0.), p(10., 8.)],
    ]
    .into_iter()
    .enumerate()
    .map(|(i, p)| {
        IsoCurve::new(
            axis(1, if i < 2 { [-2., 4.] } else { [10., 20.] }),
            p.to_vec(),
            vec![1.; 2],
        )
        .unwrap()
    })
    .collect::<Vec<_>>()
    .try_into()
    .unwrap()
}
fn circle(cx: f64, cy: f64, r: f64, rotate: bool) -> Vec<IsoCurve> {
    let p = [
        [[cx + r, cy], [cx + r, cy - r], [cx, cy - r]],
        [[cx, cy - r], [cx - r, cy - r], [cx - r, cy]],
        [[cx - r, cy], [cx - r, cy + r], [cx, cy + r]],
        [[cx, cy + r], [cx + r, cy + r], [cx + r, cy]],
    ];
    let w = [1., std::f64::consts::FRAC_1_SQRT_2, 1.];
    let bin = [1., 2., 1.];
    let den = [1., 4., 6., 4., 1.];
    let mut curves = Vec::new();
    for (i, q) in p.into_iter().enumerate() {
        let mut h = [[0.; 4]; 5];
        for a in 0..3 {
            for b in 0..3 {
                let k = a + b;
                let c = bin[a] * bin[b] / den[k] * w[a] * w[b];
                h[k][0] += q[a][0] * c;
                h[k][1] += q[a][1] * c;
                h[k][2] += z(q[a][0], q[b][1]) * c;
                h[k][3] += c;
            }
        }
        let poles = h
            .iter()
            .map(|h| {
                if rotate {
                    [2. + h[2] / h[3], h[0] / h[3] - 3., h[1] / h[3] + 4.]
                } else {
                    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
                }
            })
            .collect();
        curves.push(
            IsoCurve::new(
                axis(4, [2. + 2. * i as f64, 4. + 2. * i as f64]),
                poles,
                h.iter().map(|h| h[3]).collect(),
            )
            .unwrap(),
        );
    }
    curves
}
fn closed(curves: &[IsoCurve]) -> IsoCurve {
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    let mut knots = vec![curves[0].axis().domain()[0]; 5];
    for (i, c) in curves.iter().enumerate() {
        let last = i + 1 == curves.len();
        let n = if last { 5 } else { 4 };
        poles.extend(&c.poles()[..n]);
        weights.extend(&c.weights()[..n]);
        knots.extend(vec![c.axis().domain()[1]; n]);
    }
    IsoCurve::new(Axis::new(4, knots).unwrap(), poles, weights).unwrap()
}
fn param([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
#[test]
fn native_spatial_graph_two_rational_holes_and_exact_original_spans() {
    for rotate in [false, true] {
        let o = outer(rotate);
        let h = vec![
            vec![closed(&circle(2.5, 4., 1.2, rotate))],
            circle(7.5, 4., 1., rotate),
        ];
        let immutable = (o.clone(), h.clone());
        let result = fill_spatial_holes([&o[0], &o[1], &o[2], &o[3]], &h, frame(rotate)).unwrap();
        assert_eq!((o.clone(), h.clone()), immutable);
        assert_eq!(result.region.loops().len(), 3);
        assert_eq!(result.source_arcs.len(), 12);
        assert!(result.projected_normal_lower_bound > 0.);
        assert!(result.max_lift_gap_bound_mm <= 1e-8 && result.max_sample_gap_mm < 1e-8);
        assert!(result.max_support_projection_gap_mm < 1e-10);
        for (x, y, expected) in [
            (2.5, 4., TrimLocation::Outside),
            (7.5, 4., TrimLocation::Outside),
            (5., 4., TrimLocation::Inside),
            (0., 0., TrimLocation::Boundary),
        ] {
            assert_eq!(
                result
                    .region
                    .classify(result.projection.project(point(x, y, rotate)))
                    .unwrap(),
                expected
            );
        }
        for r in &result.source_arcs {
            let c = if r.ring == 0 {
                &o[r.source_curve]
            } else {
                &h[r.ring - 1][r.source_curve]
            };
            let uv = &result.region.loops()[r.ring][r.arc];
            assert_eq!(uv.axis().domain(), r.source_span);
            assert!(
                r.lift_gap_bound_mm >= r.max_sample_gap_mm
                    && r.lift_gap_bound_mm <= 1e-8
                    && r.denominator_lower_bound > 0.
                    && r.stations == 33
            );
            if r.ring == 2 {
                assert_eq!(uv.weights(), c.weights());
            }
            if r.ring == 1 {
                assert_eq!(uv.weights(), circle(2.5, 4., 1.2, rotate)[r.arc].weights());
            }
            for f in [0., 0.127, 0.493, 0.817, 1.] {
                let t = param(r.source_span, f);
                let x = c
                    .jet_ordered(param(r.source_span, if r.reverse { 1. - f } else { f }), 0)
                    .unwrap()[0];
                let p = uv.jet(t).unwrap()[0];
                let y = result.region.surface().jet_ordered(p[0], p[1], 0).unwrap()[0][0];
                assert!(x.into_iter().zip(y).all(|(x, y)| (x - y).abs() < 1e-8));
            }
        }
        println!("SPATIAL-HOLES rotated={rotate} arcs={} bound={:.12e} observed={:.12e} projection={:.12e}",result.source_arcs.len(),result.max_lift_gap_bound_mm,result.max_sample_gap_mm,result.max_support_projection_gap_mm);
    }
}
#[test]
fn refuses_off_support_and_overlapping_holes() {
    let o = outer(false);
    let mut h = vec![circle(2.5, 4., 1.2, false), circle(7.5, 4., 1., false)];
    let old = &h[0][0];
    let mut p = old.poles().to_vec();
    p[2][2] += 0.05;
    h[0][0] = IsoCurve::new(old.axis().clone(), p, old.weights().to_vec()).unwrap();
    let e = fill_spatial_holes([&o[0], &o[1], &o[2], &o[3]], &h, frame(false)).unwrap_err();
    assert!(
        matches!(e,SpatialHolesError::BoundaryMismatch{ring:1,lift_gap_bound_mm,..}if lift_gap_bound_mm>1e-8),
        "{e:?}"
    );
    let overlapping = vec![circle(2.5, 4., 1.2, false), circle(3.5, 4., 1., false)];
    let e =
        fill_spatial_holes([&o[0], &o[1], &o[2], &o[3]], &overlapping, frame(false)).unwrap_err();
    assert!(
        matches!(e, SpatialHolesError::InvalidTopology { .. }),
        "{e:?}"
    );
}
fn curved_edge(a: [f64; 2], b: [f64; 2], range: [f64; 2], degree: usize) -> IsoCurve {
    let p = |[x, y]: [f64; 2]| [x, y, z(x, y) + 0.01 * x * x];
    let x = p(a);
    let y = p(b);
    let mid = p([(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5]);
    let poles = if degree == 1 {
        vec![x, y]
    } else {
        vec![
            x,
            std::array::from_fn(|k| 2. * mid[k] - 0.5 * (x[k] + y[k])),
            y,
        ]
    };
    IsoCurve::new(axis(degree, range), poles, vec![1.; degree + 1]).unwrap()
}
#[test]
fn affine_projected_quadratic_coons_support_not_bilinear() {
    let o = [
        curved_edge([0., 0.], [10., 0.], [-2., 4.], 2),
        curved_edge([0., 8.], [10., 8.], [-2., 4.], 2),
        curved_edge([0., 0.], [0., 8.], [10., 20.], 1),
        curved_edge([10., 0.], [10., 8.], [10., 20.], 1),
    ];
    let hole = |x0: f64, x1: f64| {
        let p = [[x0, 3.], [x1, 3.], [x1, 5.], [x0, 5.]];
        (0..4)
            .map(|i| curved_edge(p[i], p[(i + 1) % 4], [0., 1.], 2))
            .collect::<Vec<_>>()
    };
    let h = vec![hole(1., 3.), hole(6., 8.)];
    let solved = fill_spatial_holes([&o[0], &o[1], &o[2], &o[3]], &h, frame(false)).unwrap();
    assert_eq!(solved.region.surface().axes().0.degree(), 2);
    assert_eq!(solved.region.surface().axes().1.degree(), 1);
    assert_eq!(solved.region.loops().len(), 3);
    assert!(solved.max_lift_gap_bound_mm < 1e-8);
    let uv = solved.projection.project([5., 4., 0.]);
    let j = solved.region.jet(uv).unwrap();
    assert!(j[2][0][2].abs() > 1e-3 && j[1][1][2].abs() > 1e-3);
    let mut distorted = o[0].poles().to_vec();
    distorted[1][0] += 0.3;
    let distorted = IsoCurve::new(o[0].axis().clone(), distorted, o[0].weights().to_vec()).unwrap();
    let e = fill_spatial_holes([&distorted, &o[1], &o[2], &o[3]], &h, frame(false)).unwrap_err();
    assert!(matches!(e, SpatialHolesError::Projection { .. }), "{e:?}");
    println!(
        "SPATIAL-HOLES quadratic graph bound={:.12e} observed={:.12e}",
        solved.max_lift_gap_bound_mm, solved.max_sample_gap_mm
    );
}
