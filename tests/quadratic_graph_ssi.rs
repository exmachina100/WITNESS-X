use witness_x::{
    intersection::quadratic_graph::{
        certify_quadratic_graph_ssi, QuadraticGraphProof, QuadraticUnresolved,
    },
    nurbs::{Axis, Surface},
};
fn axis([lo, hi]: [f64; 2]) -> Axis {
    Axis::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap()
}
/// Independent tensor degree-two Bernstein conversion of monomial graph height
/// A*u²+B*u*v+C*v²+D*u+E*v+F, with an exact sheared common XY projection.
fn graph(c: [f64; 6], s: f64, dom: [[f64; 2]; 2], swapped_reversed: bool, weight: f64) -> Surface {
    let mut p = vec![];
    for j in 0..3 {
        for i in 0..3 {
            let ij = if swapped_reversed { [2 - j, i] } else { [i, j] };
            let u = ij[0] as f64 / 2.;
            let v = ij[1] as f64 / 2.;
            let q = c[0] * f64::from(ij[0] == 2)
                + c[1] * u * v
                + c[2] * f64::from(ij[1] == 2)
                + c[3] * u
                + c[4] * v
                + c[5];
            p.push([
                s * (1. + 2. * u + 0.5 * v),
                s * (-2. - 0.25 * u + 3. * v),
                s * (0.125 * u - 0.25 * v + q),
            ]);
        }
    }
    Surface::new(axis(dom[0]), axis(dom[1]), p, vec![weight; 9]).unwrap()
}
fn pair(c: [f64; 6], s: f64, swap: bool) -> (Surface, Surface) {
    (
        graph(c, s, [[-2., 3.], [4., 8.]], false, 1.),
        graph([0.; 6], s, [[10., 12.], [-5., -2.]], swap, 0.5),
    )
}
fn encloses(r: [f64; 2], x: f64) {
    assert!(r[0] <= x && x <= r[1], "{r:?} excludes {x:.17}");
}
#[test]
fn exact_tiny_ellipse_tangency_and_near_miss_are_distinct() {
    let eps = 2_f64.powi(-40);
    for (d, kind) in [(-eps, -1), (0., 0), (eps, 1)] {
        let (a, b) = pair([1., 0., 1., -1., -1., 0.5 + d], 1., true);
        let result = certify_quadratic_graph_ssi(&a, &b);
        let reversed = certify_quadratic_graph_ssi(&b, &a);
        match (kind, reversed) {
            (-1, QuadraticGraphProof::ClosedEllipse { conic, .. }) => {
                assert_eq!(conic.orientation(), -1);
                assert_eq!(conic.roots_at_normalized_u(0.5).unwrap().len(), 2);
            }
            (0, QuadraticGraphProof::IsolatedTangency { conic, .. }) => {
                assert_eq!(conic.orientation(), -1);
                assert_eq!(conic.roots_at_normalized_u(0.5).unwrap().len(), 1);
            }
            (
                1,
                QuadraticGraphProof::Disjoint {
                    minimum_oriented_height_mm,
                },
            ) => {
                encloses(minimum_oriented_height_mm.enclosure().unwrap(), eps);
            }
            (_, other) => panic!("reversed delta {d:e}: {other:?}"),
        }
        match (kind, result) {
            (-1, QuadraticGraphProof::ClosedEllipse { conic, center, .. }) => {
                for r in center.normalized_uv {
                    encloses(r, 0.5);
                }
                let r = conic.roots_at_normalized_u(0.5).unwrap();
                assert_eq!(r.len(), 2);
                let radius = eps.sqrt();
                for (root, v) in r.iter().zip([0.5 - radius, 0.5 + radius]) {
                    encloses(root.normalized_uv[0], 0.5);
                    encloses(root.normalized_uv[1], v);
                    encloses(root.a_uv[0], 0.5);
                    encloses(root.a_uv[1], 4. + 4. * v);
                    // B stored u corresponds common v; B stored v corresponds 1-common u.
                    encloses(root.b_uv[0], 10. + 2. * v);
                    encloses(root.b_uv[1], -3.5);
                    encloses(root.world_xyz_mm[0], 2. + 0.5 * v);
                    encloses(root.world_xyz_mm[1], -2.125 + 3. * v);
                    encloses(root.world_xyz_mm[2], 0.0625 - 0.25 * v);
                }
                assert!(conic
                    .roots_at_normalized_u(0.5 + 2. * radius)
                    .unwrap()
                    .is_empty());
            }
            (0, QuadraticGraphProof::IsolatedTangency { conic, center, .. }) => {
                for r in center.normalized_uv {
                    encloses(r, 0.5);
                }
                assert_eq!(conic.roots_at_normalized_u(0.5).unwrap().len(), 1);
                let ua = center.a_uv.map(|r| r[0] + 0.5 * (r[1] - r[0]));
                let ub = center.b_uv.map(|r| r[0] + 0.5 * (r[1] - r[0]));
                let ja = a.jet_ordered(ua[0], ua[1], 1).unwrap();
                let jb = b.jet_ordered(ub[0], ub[1], 1).unwrap();
                let cross = |x: [f64; 3], y: [f64; 3]| {
                    [
                        x[1] * y[2] - x[2] * y[1],
                        x[2] * y[0] - x[0] * y[2],
                        x[0] * y[1] - x[1] * y[0],
                    ]
                };
                let norm = |x: [f64; 3]| x.into_iter().fold(0_f64, |r, v| r.hypot(v));
                let na = cross(ja[1][0], ja[0][1]);
                let nb = cross(jb[1][0], jb[0][1]);
                let sine = norm(cross(na, nb)) / (norm(na) * norm(nb));
                let gap = norm(std::array::from_fn(|k| ja[0][0][k] - jb[0][0][k]));
                println!("actual isolated contact gap={gap:e} normal sine={sine:e}");
                assert!(sine <= 1e-12 && gap <= 1e-12);
                assert!(conic.roots_at_normalized_u(0.5 + eps).unwrap().is_empty());
            }
            (
                1,
                QuadraticGraphProof::Disjoint {
                    minimum_oriented_height_mm,
                },
            ) => {
                let r = minimum_oriented_height_mm.enclosure().unwrap();
                encloses(r, eps);
                assert!(r[0] > 0.);
            }
            (_, r) => panic!("delta {d:e}: {r:?}"),
        }
    }
}
#[test]
fn tilted_ellipse_exact_roots_scaling_operand_and_chart_swap() {
    // 2(u-3/8)^2+(u-3/8)(v-5/8)+1.5(v-5/8)^2-1/64.
    let c = [
        2.,
        1.,
        1.5,
        -2.125,
        -2.25,
        0.28125 + 0.234375 + 0.5859375 - 0.015625,
    ];
    let (a, b) = pair(c, 16., true);
    for (x, y, reverse) in [(&a, &b, false), (&b, &a, true)] {
        let result = certify_quadratic_graph_ssi(x, y);
        let QuadraticGraphProof::ClosedEllipse { conic, center, .. } = result else {
            panic!("{result:?}")
        };
        // Common chart changes when the input operands swap.
        assert_eq!(conic.orientation(), if reverse { -1 } else { 1 });
        let u = if reverse { 0.625 } else { 0.375 };
        let v = 0.625;
        encloses(center.normalized_uv[0], u);
        encloses(center.normalized_uv[1], v);
        let roots = conic.roots_at_normalized_u(u).unwrap();
        assert_eq!(roots.len(), 2);
        let radius = if reverse {
            (0.015625_f64 / 2.).sqrt()
        } else {
            (0.015625_f64 / 1.5).sqrt()
        };
        for (root, w) in roots.iter().zip([v - radius, v + radius]) {
            encloses(root.normalized_uv[1], w);
            let ua = root.a_uv.map(|r| r[0] + 0.5 * (r[1] - r[0]));
            let ub = root.b_uv.map(|r| r[0] + 0.5 * (r[1] - r[0]));
            let px = x.jet_ordered(ua[0], ua[1], 0).unwrap()[0][0];
            let py = y.jet_ordered(ub[0], ub[1], 0).unwrap()[0][0];
            let gap = px
                .into_iter()
                .zip(py)
                .fold(0_f64, |m, (x, y)| m.hypot(x - y));
            assert!(gap < 1e-10);
            println!(
                "conic swapped={reverse} root={:?} lift={gap:e}",
                root.normalized_uv
            );
        }
    }
}
#[test]
fn clipped_nonelliptic_nonquadratic_and_nonmatching_are_unresolved() {
    let (a, b) = pair([1., 0., 1., -1., -1., 0.125], 1., false);
    assert!(matches!(
        certify_quadratic_graph_ssi(&a, &b),
        QuadraticGraphProof::Unresolved {
            reason: QuadraticUnresolved::BoundaryOrClipped
        }
    ));
    let (a, b) = pair([1., 0., -1., -1., 1., 0.], 1., false);
    assert!(matches!(
        certify_quadratic_graph_ssi(&a, &b),
        QuadraticGraphProof::Unresolved {
            reason: QuadraticUnresolved::NonElliptic
        }
    ));
    let (a, b) = pair([1., 0., 1., -1., -1., 0.5], 1., false);
    let mut poles = a.poles().to_vec();
    poles[4][2] += 0.125;
    let curved = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        poles,
        a.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        certify_quadratic_graph_ssi(&curved, &b),
        QuadraticGraphProof::Unresolved {
            reason: QuadraticUnresolved::NotQuadratic
        }
    ));
    let mut poles = b.poles().to_vec();
    poles[4][0] += 0.125;
    let warped = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        poles,
        b.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        certify_quadratic_graph_ssi(&a, &warped),
        QuadraticGraphProof::Unresolved {
            reason: QuadraticUnresolved::UnsupportedProjection
        }
    ));
}

#[test]
fn rational_stationary_tangency_and_exact_domain_minimum() {
    // 9(u−1/3)^2+(v−1/2)^2 has an exact rational non-dyadic stationary root.
    let (a, b) = pair([9., 0., 1., -6., -1., 1.25], 1., false);
    let r = certify_quadratic_graph_ssi(&a, &b);
    let QuadraticGraphProof::IsolatedTangency { conic, center } = r else {
        panic!("{r:?}")
    };
    encloses(center.normalized_uv[0], 1. / 3.);
    encloses(center.normalized_uv[1], 0.5);
    let x = conic.exact_center()[0];
    assert_eq!(x.numerator().significand(), 3);
    assert_eq!(x.denominator().significand(), 9);
    // Stored floating 1/3 differs from the exact algebraic 1/3, so
    // evaluating that gauge cannot invent a zero within a tolerance.
    assert!(conic.roots_at_normalized_u(1. / 3.).unwrap().is_empty());
    let (a, b) = pair([1., 0., 1., -3., -1., 2.5 - 0.015625], 1., false);
    let QuadraticGraphProof::Disjoint {
        minimum_oriented_height_mm,
    } = certify_quadratic_graph_ssi(&a, &b)
    else {
        panic!("outside center")
    };
    encloses(minimum_oriented_height_mm.enclosure().unwrap(), 0.234375);
    let (a, b) = pair([1., 0., 1., -1., -1., 0.25], 1., false);
    assert!(matches!(
        certify_quadratic_graph_ssi(&a, &b),
        QuadraticGraphProof::Unresolved {
            reason: QuadraticUnresolved::BoundaryOrClipped
        }
    ));
}

#[test]
fn exact_root_count_at_gauge_extrema_and_128_independent_lifts() {
    let mut samples = 0;
    let mut max_gap = 0_f64;
    let mut max_width = 0_f64;
    for radius in [0.125, 2_f64.powi(-20)] {
        let (a, b) = pair([1., 0., 1., -1., -1., 0.5 - radius * radius], 1., true);
        let QuadraticGraphProof::ClosedEllipse { conic, .. } = certify_quadratic_graph_ssi(&a, &b)
        else {
            panic!("ellipse")
        };
        for k in -17_i32..=17 {
            let offset = k as f64 * radius / 16.;
            let u = 0.5 + offset;
            let roots = conic.roots_at_normalized_u(u).unwrap();
            let expected = if k.abs() > 16 {
                vec![]
            } else if k.abs() == 16 {
                vec![0.5]
            } else {
                let r = (radius * radius - offset * offset).sqrt();
                vec![0.5 - r, 0.5 + r]
            };
            assert_eq!(roots.len(), expected.len(), "radius {radius:e} gauge {k}");
            for (root, v) in roots.iter().zip(expected) {
                encloses(root.normalized_uv[1], v);
                max_width = max_width.max(root.normalized_uv[1][1] - root.normalized_uv[1][0]);
                let ua = root.a_uv.map(|x| x[0] + 0.5 * (x[1] - x[0]));
                let ub = root.b_uv.map(|x| x[0] + 0.5 * (x[1] - x[0]));
                let pa = a.jet_ordered(ua[0], ua[1], 0).unwrap()[0][0];
                let pb = b.jet_ordered(ub[0], ub[1], 0).unwrap()[0][0];
                max_gap = max_gap.max(
                    pa.into_iter()
                        .zip(pb)
                        .fold(0_f64, |r, (x, y)| r.hypot(x - y)),
                );
                samples += 1;
            }
        }
    }
    println!("128 conic roots samples={samples} max paired lift={max_gap:e} max normalized root width={max_width:e}");
    assert_eq!(samples, 128);
    assert!(max_gap < 1e-11 && max_width < 1e-12);
}
#[test]
fn coordinate_permuted_affine_projection_preserves_exact_ellipse() {
    let (a, b) = pair([1., 0., 1., -1., -1., 0.5 - 0.015625], 1., true);
    let rotate = |s: &Surface| {
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|p| [p[2], p[0], p[1]]).collect(),
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let a = rotate(&a);
    let b = rotate(&b);
    let r = certify_quadratic_graph_ssi(&a, &b);
    let QuadraticGraphProof::ClosedEllipse { conic, .. } = r else {
        panic!("{r:?}")
    };
    assert_eq!(conic.projection_axes(), [1, 2]);
    assert_eq!(conic.height_axis(), 0);
    for (root, v) in conic
        .roots_at_normalized_u(0.5)
        .unwrap()
        .iter()
        .zip([0.375, 0.625])
    {
        encloses(root.world_xyz_mm[0], 0.0625 - 0.25 * v);
        encloses(root.world_xyz_mm[1], 2. + 0.5 * v);
        encloses(root.world_xyz_mm[2], -2.125 + 3. * v);
    }
}

#[test]
fn bounded_integer_exhaustion_and_varying_weights_refuse_without_rounding() {
    let (a, b) = pair([1., 0., 1., -1., -1., 0.5 - 0.015625], 1., false);
    let constant = |s: &Surface, z: f64| {
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|p| [p[0], p[1], z]).collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let huge = constant(&a, 2_f64.powi(500));
    let small = constant(&b, 2_f64.powi(-500));
    assert!(matches!(
        certify_quadratic_graph_ssi(&huge, &small),
        QuadraticGraphProof::Unresolved {
            reason: QuadraticUnresolved::ArithmeticLimit
        }
    ));
    let mut weights = b.weights().to_vec();
    weights[4] = 0.75;
    let rational = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        b.poles().to_vec(),
        weights,
    )
    .unwrap();
    assert!(matches!(
        certify_quadratic_graph_ssi(&a, &rational),
        QuadraticGraphProof::Unresolved {
            reason: QuadraticUnresolved::UnsupportedProfile
        }
    ));
    let QuadraticGraphProof::ClosedEllipse { conic, .. } = certify_quadratic_graph_ssi(&a, &b)
    else {
        panic!("ellipse")
    };
    assert_eq!(
        conic.roots_at_normalized_u(f64::NAN),
        Err(QuadraticUnresolved::InvalidSample)
    );
}
