use witness_x::{
    boundary::{fill_planar_closed_curve, PlaneFrame},
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
};
fn ellipse(rx: f64, ry: f64, frame: PlaneFrame) -> IsoCurve {
    let q = [
        [rx, 0.],
        [rx, ry],
        [0., ry],
        [-rx, ry],
        [-rx, 0.],
        [-rx, -ry],
        [0., -ry],
        [rx, -ry],
        [rx, 0.],
    ];
    let p = q
        .iter()
        .map(|[u, v]| {
            std::array::from_fn(|i| {
                frame.origin_mm[i] + u * frame.u_direction[i] + v * frame.v_direction[i]
            })
        })
        .collect();
    let w = 1. / 2.0_f64.sqrt();
    IsoCurve::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.]).unwrap(),
        p,
        vec![1., w, 1., w, 1., w, 1., w, 1.],
    )
    .unwrap()
}
fn near(x: [f64; 3], y: [f64; 3]) {
    assert!(
        x.iter().zip(y).all(|(a, b)| (a - b).abs() <= 1e-8),
        "{x:?} {y:?}"
    );
}
#[test]
fn forty_closed_rational_ellipses_preserve_native_boundary() {
    for i in 0..40 {
        let rx = 2. + i as f64 * 0.2;
        let ry = 1. + i as f64 * 0.13;
        let f = if i % 2 == 0 {
            PlaneFrame {
                origin_mm: [3., 5., 8.],
                u_direction: [1., 0., 0.],
                v_direction: [0., 1., 0.],
            }
        } else {
            PlaneFrame {
                origin_mm: [3., 5., 8.],
                u_direction: [0., 1., 0.],
                v_direction: [0., 0., 1.],
            }
        };
        let c = ellipse(rx, ry, f);
        let original = c.clone();
        let patch = fill_planar_closed_curve(&c, f).unwrap();
        assert_eq!(c, original);
        assert!(patch.max_planarity_gap_mm <= 1e-8);
        assert_eq!(patch.classify([0., 0.]).unwrap(), TrimLocation::Inside);
        assert_eq!(patch.classify([rx, 0.]).unwrap(), TrimLocation::Boundary);
        assert_eq!(
            patch.classify([rx * 1.2, 0.]).unwrap(),
            TrimLocation::Outside
        );
        for arc in 0..4 {
            for j in 0..=20 {
                let t = arc as f64 + j as f64 / 20.;
                let p = patch.boundary_jet(arc, t).unwrap()[0];
                near(p, c.jet_ordered(t, 0).unwrap()[0]);
            }
        }
    }
}
#[test]
fn rejects_open_self_crossing_and_off_plane() {
    let f = PlaneFrame {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    };
    let a = Axis::new(1, vec![0., 0., 1., 2., 3., 4., 4.]).unwrap();
    let open = IsoCurve::new(
        a.clone(),
        vec![
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 2., 0.],
            [0., 2., 0.],
            [0., 1., 0.],
        ],
        vec![1.; 5],
    )
    .unwrap();
    let bow = IsoCurve::new(
        a.clone(),
        vec![
            [0., 0., 0.],
            [2., 2., 0.],
            [0., 2., 0.],
            [2., 0., 0.],
            [0., 0., 0.],
        ],
        vec![1.; 5],
    )
    .unwrap();
    let off = IsoCurve::new(
        a,
        vec![
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 2., 1.],
            [0., 2., 0.],
            [0., 0., 0.],
        ],
        vec![1.; 5],
    )
    .unwrap();
    for c in [open, bow, off] {
        assert!(fill_planar_closed_curve(&c, f).is_err());
    }
}
#[test]
fn concave_closed_curve_preserves_projected_hole_shape() {
    let f = PlaneFrame {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    };
    let a = Axis::new(1, vec![0., 0., 1., 2., 3., 4., 5., 6., 6.]).unwrap();
    let c = IsoCurve::new(
        a,
        vec![
            [0., 0., 0.],
            [6., 0., 0.],
            [6., 2., 0.],
            [2., 2., 0.],
            [2., 6., 0.],
            [0., 6., 0.],
            [0., 0., 0.],
        ],
        vec![1.; 7],
    )
    .unwrap();
    let p = fill_planar_closed_curve(&c, f).unwrap();
    assert_eq!(p.classify([1., 4.]).unwrap(), TrimLocation::Inside);
    assert_eq!(p.classify([4., 4.]).unwrap(), TrimLocation::Outside);
}

#[test]
fn rotated_closed_curved_loop_can_use_radial_admission() {
    use witness_x::boundary::PlanarTrimKind;
    let f = PlaneFrame {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    };
    let c = ellipse(4., 2., f);
    let theta = 0.4_f64;
    let p = c
        .poles()
        .iter()
        .map(|p| {
            [
                theta.cos() * p[0] - theta.sin() * p[1],
                theta.sin() * p[0] + theta.cos() * p[1],
                0.,
            ]
        })
        .collect();
    let rotated = IsoCurve::new(c.axis().clone(), p, c.weights().to_vec()).unwrap();
    let fill = fill_planar_closed_curve(&rotated, f).unwrap();
    assert_eq!(fill.trim_kind(), PlanarTrimKind::Radial);
    assert_eq!(fill.classify([0., 0.]).unwrap(), TrimLocation::Inside);
    for i in 0..4 {
        for j in 0..=10 {
            let t = i as f64 + j as f64 / 10.;
            near(
                fill.boundary_jet(i, t).unwrap()[0],
                rotated.jet_ordered(t, 0).unwrap()[0],
            );
        }
    }
}

#[test]
fn separate_curved_edges_and_a_single_closed_curve_give_same_trim() {
    use witness_x::boundary::fill_planar_boundary_curves;
    let f = PlaneFrame {
        origin_mm: [1., 2., 3.],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    };
    let c = ellipse(4., 3., f);
    let edges: Vec<_> = (0..4)
        .map(|i| {
            let axis = Axis::new(
                2,
                vec![i as f64; 3]
                    .into_iter()
                    .chain(vec![i as f64 + 1.; 3])
                    .collect(),
            )
            .unwrap();
            IsoCurve::new(
                axis,
                c.poles()[i * 2..i * 2 + 3].to_vec(),
                c.weights()[i * 2..i * 2 + 3].to_vec(),
            )
            .unwrap()
        })
        .collect();
    let p = fill_planar_boundary_curves(&edges, f).unwrap();
    assert_eq!(p.source_curve_indices, vec![0, 1, 2, 3]);
    for i in 0..4 {
        for j in 0..=10 {
            let t = i as f64 + j as f64 / 10.;
            near(
                p.boundary_jet(i, t).unwrap()[0],
                c.jet_ordered(t, 0).unwrap()[0],
            );
        }
    }
}
