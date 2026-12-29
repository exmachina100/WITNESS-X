use witness_x::{
    boundary::{
        fill_concave_spatial_boundary_curves, fill_smooth_concave_spatial_boundary_curves,
        fill_smooth_concave_spatial_closed_curve, ConcaveSmoothError, PlaneFrame,
        SpatialRegionEdge,
    },
    nurbs::{Axis, IsoCurve},
};
fn source(reverse: bool, turn: bool) -> (Vec<IsoCurve>, PlaneFrame) {
    let f = if turn {
        PlaneFrame {
            origin_mm: [-3., 2., 5.],
            u_direction: [0., 1., 0.],
            v_direction: [0., 0., 1.],
        }
    } else {
        PlaneFrame {
            origin_mm: [2., -3., 4.],
            u_direction: [1., 0., 0.],
            v_direction: [0., 1., 0.],
        }
    };
    let normal = if turn { [1., 0., 0.] } else { [0., 0., 1.] };
    let mut points: Vec<[f64; 2]> = vec![
        [0., 0.],
        [8., 0.],
        [8., 7.],
        [5., 7.],
        [5., 3.],
        [3., 3.],
        [3., 7.],
        [0., 7.],
    ];
    if reverse {
        points.reverse();
    }
    let world = |p: [f64; 2], h: f64| {
        std::array::from_fn(|k| {
            f.origin_mm[k] + f.u_direction[k] * p[0] + f.v_direction[k] * p[1] + h * normal[k]
        })
    };
    let vertices: Vec<_> = points
        .iter()
        .enumerate()
        .map(|(i, &p)| world(p, 0.2 + 0.07 * (i as f64).cos()))
        .collect();
    let sign = if reverse { -1. } else { 1. };
    let curves = (0..points.len())
        .map(|i| {
            let j = (i + 1) % points.len();
            let a = points[i];
            let b = points[j];
            let d = [b[0] - a[0], b[1] - a[1]];
            let l = d[0].hypot(d[1]);
            let bow = if i % 2 == 0 { 0.03 } else { -0.02 };
            let mid = [
                (a[0] + b[0]) * 0.5 - sign * d[1] / l * bow,
                (a[1] + b[1]) * 0.5 + sign * d[0] / l * bow,
            ];
            let p = vec![vertices[i], world(mid, 0.35 + 0.03 * i as f64), vertices[j]];
            let a = -2. + i as f64;
            let b = a + 1.5 + 0.1 * i as f64;
            IsoCurve::new(
                Axis::new(2, vec![a, a, a, b, b, b]).unwrap(),
                p,
                vec![1.; 3],
            )
            .unwrap()
        })
        .collect();
    (curves, f)
}

#[test]
fn joint_diagonal_g1_preserves_all_source_boundaries_projection_and_caps() {
    let mut max_input = 0.0_f64;
    let mut max_output = 0.0_f64;
    let mut max_source = 0.0_f64;
    let mut max_projection = 0.0_f64;
    let mut max_cap_shape = 0.0_f64;
    let mut samples = 0;
    for (reverse, turn) in [(false, false), (true, true)] {
        let (mut curves, f) = source(reverse, turn);
        if reverse {
            // The same spatial geometry represented by one ordered
            // native quadratic closed spline, without refitting.
            let mut poles = Vec::new();
            for c in &curves {
                poles.extend(&c.poles()[..2]);
            }
            poles.push(curves[0].poles()[0]);
            let mut knots = vec![0.; 3];
            for i in 1..curves.len() {
                knots.extend([i as f64; 2]);
            }
            knots.extend([curves.len() as f64; 3]);
            let count = poles.len();
            curves =
                vec![IsoCurve::new(Axis::new(2, knots).unwrap(), poles, vec![1.; count]).unwrap()];
        }
        let immutable = curves.clone();
        let baseline = fill_concave_spatial_boundary_curves(&curves, f, 0.4).unwrap();
        let solved = if reverse {
            fill_smooth_concave_spatial_closed_curve(&curves[0], f, 0.4)
        } else {
            fill_smooth_concave_spatial_boundary_curves(&curves, f, 0.4)
        }
        .unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(curves, immutable);
        let closure = &solved.closure;
        assert_eq!(baseline.regions.len(), closure.regions.len());
        assert_eq!(baseline.diagonals.len(), solved.diagonals.len());
        assert!(solved.max_original_boundary_gap_mm <= 1e-8);
        assert!(solved.max_projected_gap_mm <= 1e-8);
        assert!(
            solved.max_cap_normal_angle_deg <= 0.1 && solved.max_cap_shape_operator_gap <= 1e-7
        );
        assert!(solved
            .diagonals
            .iter()
            .any(|d| d.max_input_angle_deg > 0.01));
        max_source = max_source.max(solved.max_original_boundary_gap_mm);
        max_projection = max_projection.max(solved.max_projected_gap_mm);
        max_cap_shape = max_cap_shape.max(solved.max_cap_shape_operator_gap);
        for d in &solved.diagonals {
            max_input = max_input.max(d.max_input_angle_deg);
            max_output = max_output.max(d.max_output_angle_deg);
            let [[r, e], [s, f]] = d.sides;
            let a = &closure.regions[r].closure.ring[e].patch.surface;
            let b = &closure.regions[s].closure.ring[f].patch.surface;
            for i in 0..11 {
                let t = (i as f64 + 0.37) / 11.;
                let x = a.jet_ordered(t, 0., 1).unwrap();
                let y = b.jet_ordered(1. - t, 0., 1).unwrap();
                let rep = witness_x::differential::compare_ordered(
                    &x,
                    &y,
                    witness_x::differential::NormalAlignment::Same,
                    1,
                )
                .unwrap();
                assert!(rep.position_gap_mm <= 1e-8 && rep.normal_angle_deg.unwrap() <= 0.1);
                max_output = max_output.max(rep.normal_angle_deg.unwrap());
                samples += 1;
            }
            assert!(d.max_output_angle_deg <= 0.1 && d.max_gap_mm <= 1e-8);
            if d.max_input_angle_deg > 0.01 {
                assert!(d.max_output_angle_deg < d.max_input_angle_deg * 0.01);
            }
        }
        let along_axes = if turn { [1, 2] } else { [0, 1] };
        for (a, b) in baseline.regions.iter().zip(&closure.regions) {
            assert_eq!(a.closure.center, b.closure.center);
            assert_eq!(a.edges, b.edges);
            for (old, new) in a.closure.ring.iter().zip(&b.closure.ring) {
                let [u0, u1] = old.source_range;
                for i in 0..=8 {
                    let u = if i == 8 {
                        u1
                    } else {
                        u0 + (u1 - u0) * i as f64 / 8.
                    };
                    for j in 0..=8 {
                        let v = j as f64 / 8.;
                        let a = old.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0];
                        let b = new.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0];
                        for k in along_axes {
                            assert!((a[k] - b[k]).abs() <= 1e-8);
                        }
                    }
                    if let SpatialRegionEdge::Boundary { source_curve, .. } =
                        b.edges[new.source_curve_index]
                    {
                        let p = new.patch.surface.jet_ordered(u, 0., 0).unwrap()[0][0];
                        let q = curves[source_curve].jet_ordered(u, 0).unwrap()[0];
                        assert!(p.into_iter().zip(q).all(|(x, y)| (x - y).abs() <= 1e-8));
                    }
                }
            }
        }
    }
    println!("DIAGONAL-G1 loops=2 offgrid_stations={samples} worst_before_deg={max_input:.12e} worst_after_deg={max_output:.12e} max_original_boundary_gap_mm={max_source:.12e} max_projected_gap_mm={max_projection:.12e} cap_shape_gap={max_cap_shape:.12e}");
}

#[test]
fn refuses_rational_or_non_coordinate_aligned_profile() {
    let (mut c, f) = source(false, false);
    let old = c[0].clone();
    c[0] = IsoCurve::new(old.axis().clone(), old.poles().to_vec(), vec![1., 0.9, 1.]).unwrap();
    assert!(matches!(
        fill_smooth_concave_spatial_boundary_curves(&c, f, 0.4),
        Err(ConcaveSmoothError::Unsupported { .. })
    ));
    let (c, mut f) = source(false, false);
    let x = 1. / 2.0_f64.sqrt();
    f.u_direction = [x, x, 0.];
    f.v_direction = [-x, x, 0.];
    assert!(matches!(
        fill_smooth_concave_spatial_boundary_curves(&c, f, 0.4),
        Err(ConcaveSmoothError::Unsupported { .. })
    ));
}

#[test]
fn exact_projected_chart_g2_diagonals_preserve_caps_and_boundary() {
    use witness_x::boundary::{
        fill_g2_concave_spatial_boundary_curves, fill_g2_concave_spatial_closed_curve,
    };
    use witness_x::differential::{compare_ordered, NormalAlignment};
    for (reverse, turn) in [(false, false), (true, true)] {
        let (mut curves, frame) = source(reverse, turn);
        if reverse {
            let mut poles = Vec::new();
            for c in &curves {
                poles.extend(&c.poles()[..2]);
            }
            poles.push(curves[0].poles()[0]);
            let mut knots = vec![0.; 3];
            for i in 1..curves.len() {
                knots.extend([i as f64; 2]);
            }
            knots.extend([curves.len() as f64; 3]);
            let count = poles.len();
            curves =
                vec![IsoCurve::new(Axis::new(2, knots).unwrap(), poles, vec![1.; count]).unwrap()];
        }
        let immutable = curves.clone();
        let baseline = fill_concave_spatial_boundary_curves(&curves, frame, 0.4).unwrap();
        let solved = if reverse {
            fill_g2_concave_spatial_closed_curve(&curves[0], frame, 0.4)
        } else {
            fill_g2_concave_spatial_boundary_curves(&curves, frame, 0.4)
        }
        .unwrap();
        assert_eq!(curves, immutable);
        assert!(solved.max_original_boundary_gap_mm < 1e-8);
        assert!(solved.max_projected_gap_mm < 1e-8);
        assert!(solved.max_cap_shape_operator_gap < 1e-7);
        assert!(solved
            .diagonals
            .iter()
            .any(|d| d.max_input_shape_operator_gap.unwrap() > 1e-4));
        for (old, new) in baseline.regions.iter().zip(&solved.closure.regions) {
            assert_eq!(old.closure.center, new.closure.center);
        }
        for d in &solved.diagonals {
            assert_eq!(d.order, 2);
            assert!(d.max_output_shape_operator_gap.unwrap() < 1e-7);
            let [[r, e], [s, f]] = d.sides;
            let a = &solved.closure.regions[r].closure.ring[e].patch.surface;
            let b = &solved.closure.regions[s].closure.ring[f].patch.surface;
            for t in [0., 0.137, 0.493, 0.817, 1.] {
                let p = a.jet_ordered(t, 0., 2).unwrap();
                let q = b.jet_ordered(1. - t, 0., 2).unwrap();
                let rep = compare_ordered(&p, &q, NormalAlignment::Same, 2).unwrap();
                assert!(
                    rep.position_gap_mm < 1e-8
                        && rep.normal_angle_deg.unwrap() < 0.1
                        && rep.shape_operator_gap.unwrap() < 1e-7,
                    "{rep:?}"
                );
            }
        }
        println!(
            "G2 diagonal shapes: {:?}, projected gap {}, cap shape {}",
            solved
                .diagonals
                .iter()
                .map(|d| (
                    d.max_input_shape_operator_gap,
                    d.max_output_shape_operator_gap
                ))
                .collect::<Vec<_>>(),
            solved.max_projected_gap_mm,
            solved.max_cap_shape_operator_gap
        );
    }
}
