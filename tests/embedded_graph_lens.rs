use witness_x::{
    graph_lens::{certify_graph_lens, GraphLensError},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace, NativeTrimShell},
    trim::{FreeTrimRegion, UvCurve},
};
fn fixture(case: usize, alteration: usize) -> (NativeTrimShell, [usize; 3]) {
    let p = 2 + case % 3;
    let q = 2 + (case / 3) % 3;
    let axes = match case % 3 {
        0 => [0, 1, 2],
        1 => [2, 0, 1],
        _ => [1, 0, 2],
    };
    let permutation_positive = case % 3 != 2;
    let x_forward = case % 4 != 0;
    let y_forward = case % 5 != 0;
    let upper_reversed = !(permutation_positive == (x_forward == y_forward));
    let build = |upper: bool| {
        let (ud, vd) = if upper {
            ([2., 7.], [-4., 3.])
        } else {
            ([-2., 3.], [1., 5.])
        };
        let axis = |degree, domain: [f64; 2]| {
            Axis::new(
                degree,
                [vec![domain[0]; degree + 1], vec![domain[1]; degree + 1]].concat(),
            )
            .unwrap()
        };
        let mut poles = vec![];
        let x = |i: usize| {
            let i = if x_forward { i } else { p - i };
            (i * i + i) as f64 + 0.5 * case as f64
        };
        let y = |j: usize| {
            let j = if y_forward { j } else { q - j };
            (j * j + 2 * j) as f64 - 0.25 * case as f64
        };
        for j in 0..=q {
            for i in 0..=p {
                let mut h =
                    (i * j) as f64 * 0.125 + (i * i) as f64 * 0.0625 - (j * j) as f64 * 0.03125;
                if upper && i > 0 && i < p && j > 0 && j < q {
                    h += (1. + (i + j + case) as f64 * 0.125)
                        * if alteration == 1 && i == 1 && j == 1 {
                            -1.
                        } else {
                            1.
                        };
                }
                if upper && alteration == 2 && i == 1 && j == 0 {
                    h += 1e-8;
                }
                let mut point = [0.; 3];
                point[axes[0]] = x(i);
                point[axes[1]] = y(j);
                point[axes[2]] = h;
                if upper && alteration == 3 && i == 1 && j == 1 {
                    point[axes[0]] += 0.01;
                }
                poles.push(point);
            }
        }
        let mut weights = vec![1.; (p + 1) * (q + 1)];
        if upper && alteration == 4 {
            weights[p + 2] = 1.01;
        }
        let surf = Surface::new(axis(p, ud), axis(q, vd), poles, weights).unwrap();
        let corners = [
            [ud[0], vd[0]],
            [ud[1], vd[0]],
            [ud[1], vd[1]],
            [ud[0], vd[1]],
        ];
        let mut curves = vec![];
        let mut arcs = vec![];
        for k in 0..4 {
            let i = (k + if upper { 1 } else { 0 }) % 4;
            let j = (i + 1) % 4;
            curves.push(
                UvCurve::new(
                    axis(1, [0., 1.]),
                    vec![corners[i], corners[j]],
                    vec![1., 1.],
                )
                .unwrap(),
            );
            arcs.push(NativeSewArc {
                edge_id: 10 + i as u64,
                vertices: [100 + i as u64, 100 + j as u64],
            });
        }
        NativeSewFace {
            id: if upper { 1 } else { 2 },
            region: FreeTrimRegion::new(surf, curves, vec![]).unwrap(),
            reversed: (if upper {
                upper_reversed
            } else {
                !upper_reversed
            }) ^ (alteration == 5),
            arcs,
        }
    };
    (
        sew_closed_native_trim_shell(&[build(false), build(true)], 0.01).unwrap(),
        axes,
    )
}
// Five-point Gauss quadrature integrates the degree <=7 polynomial
// projected volume integrand; evaluate independently via native jets.
fn reference(shell: &NativeTrimShell, axes: [usize; 3]) -> f64 {
    let nodes = [
        -0.906179845938664,
        -0.5384693101056831,
        0.,
        0.5384693101056831,
        0.906179845938664,
    ];
    let weights = [
        0.2369268850561891,
        0.4786286704993665,
        0.5688888888888889,
        0.4786286704993665,
        0.2369268850561891,
    ];
    let mut v = 0.;
    let a = shell.faces()[0].region.surface();
    let b = shell.faces()[1].region.surface();
    let map = |s: &Surface, u: f64, v: f64| {
        let [x, y] = s.axes().0.domain();
        let [z, w] = s.axes().1.domain();
        [x + (y - x) * u, z + (w - z) * v]
    };
    for (i, x) in nodes.into_iter().enumerate() {
        for (j, y) in nodes.into_iter().enumerate() {
            let u = (x + 1.) / 2.;
            let v0 = (y + 1.) / 2.;
            let pa = map(a, u, v0);
            let pb = map(b, u, v0);
            let ja = a.jet_ordered(pa[0], pa[1], 1).unwrap();
            let jb = b.jet_ordered(pb[0], pb[1], 0).unwrap();
            let [lo, hi] = a.axes().0.domain();
            let [l, h] = a.axes().1.domain();
            let jac = (ja[1][0][axes[0]] * ja[0][1][axes[1]] * (hi - lo) * (h - l)).abs();
            v += weights[i] * weights[j] * 0.25 * jac * (ja[0][0][axes[2]] - jb[0][0][axes[2]]);
        }
    }
    v
}
#[test]
fn forty_curved_graph_lenses_are_certified_with_positive_volume_bounds() {
    for i in 0..40 {
        let (shell, axes) = fixture(i, 0);
        assert!(!shell.enclosure_verified());
        let solid = certify_graph_lens(&shell, axes).unwrap();
        assert!(solid.enclosure_verified());
        assert_eq!(solid.shell(), &shell);
        assert_eq!(solid.upper_face_id(), 1);
        assert_eq!(solid.lower_face_id(), 2);
        assert_eq!(solid.projection_axes(), axes);
        let [lo, hi] = solid.volume_bounds_mm3();
        let expected = reference(&shell, axes);
        assert!(lo > 0. && lo <= hi);
        assert!((hi - lo) / lo < 1e-11);
        assert!(
            expected >= lo - lo * 1e-12 && expected <= hi + hi * 1e-12,
            "case {i}: {expected}, [{lo},{hi}]"
        );
    }
}
#[test]
fn crossing_and_inexact_boundary_refuse_despite_valid_abstract_shell() {
    let (shell, axes) = fixture(4, 1);
    assert!(matches!(
        certify_graph_lens(&shell, axes),
        Err(GraphLensError::InteriorSeparation)
    ));
    let (shell, axes) = fixture(4, 2);
    assert!(matches!(
        certify_graph_lens(&shell, axes),
        Err(GraphLensError::BoundaryMismatch)
    ));
}
#[test]
fn non_graph_variable_weights_inward_orientation_and_invalid_axes_refuse() {
    let (shell, axes) = fixture(3, 3);
    assert!(matches!(
        certify_graph_lens(&shell, axes),
        Err(GraphLensError::Projection)
    ));
    let (shell, axes) = fixture(3, 4);
    assert!(matches!(
        certify_graph_lens(&shell, axes),
        Err(GraphLensError::UnsupportedSupport)
    ));
    let (shell, axes) = fixture(3, 5);
    assert!(matches!(
        certify_graph_lens(&shell, axes),
        Err(GraphLensError::Orientation)
    ));
    assert!(certify_graph_lens(&shell, [0, 0, 2]).is_err());
}

#[test]
fn constant_rational_pcurve_coordinates_are_exact_not_rounded_outside_domain() {
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    for d in [0, 1] {
        let mut poles = vec![[7., 7.]; 3];
        for (i, p) in poles.iter_mut().enumerate() {
            p[1 - d] = i as f64 - 4.;
        }
        let c = UvCurve::new(axis.clone(), poles, vec![1., 0.73, 0.91]).unwrap();
        for i in 0..=100 {
            let t = i as f64 / 100.;
            let jet = c.jet(t).unwrap();
            assert_eq!(jet[0][d], 7.);
            for row in &jet[1..] {
                assert_eq!(row[d], 0.);
            }
            assert_eq!(c.bezier_point(t).unwrap()[d], 7.);
        }
    }
}
