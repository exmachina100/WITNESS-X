use witness_x::{
    graph_lens::{intersect_multicell_graph_ellipse, GraphEllipseSpec, MultiCellEllipseError},
    nurbs::{Axis, Surface},
};
fn pair(multiplicity: usize, replacement: Option<f64>, perturb: f64) -> (Surface, Surface) {
    let mut x = vec![-24.; 4];
    x.extend([-9., 0., replacement.unwrap_or(9.)]);
    for _ in 1..multiplicity {
        x.push(9.);
    }
    x.extend([24.; 4]);
    let y = [vec![-24.; 4], vec![-12., 0., 12.], vec![24.; 4]].concat();
    let nu = x.len() - 4;
    let nv = y.len() - 4;
    let greville = |k: &[f64], i: usize| (k[i + 1] + k[i + 2] + k[i + 3]) / 3.;
    let square = |k: &[f64], i: usize| {
        (k[i + 1] * k[i + 2] + k[i + 1] * k[i + 3] + k[i + 2] * k[i + 3]) / 64.
    };
    let make = |second: bool| {
        let mut p = Vec::new();
        for j in 0..nv {
            for i in 0..nu {
                // Genuine common non-polynomial spline height, including
                // a third-derivative change across original simple knots.
                let base = 0.125 * ((i * 7 + j * 3) % 5) as f64 + 0.0625 * (i * j) as f64;
                let diff = square(&x, i) + square(&y, j) - 10.546875;
                let z = if second {
                    base - diff + if i == 1 && j == 1 { perturb } else { 0. }
                } else {
                    base
                };
                p.push([greville(&x, i), greville(&y, j), z]);
            }
        }
        let u = if second {
            x.iter().map(|t| 100. + 0.5 * t).collect()
        } else {
            x.clone()
        };
        let v = if second {
            y.iter().map(|t| -10. + 0.25 * t).collect()
        } else {
            y.clone()
        };
        Surface::new(
            Axis::new(3, u).unwrap(),
            Axis::new(3, v).unwrap(),
            p,
            vec![1.; nu * nv],
        )
        .unwrap()
    };
    (make(false), make(true))
}
fn ellipse() -> GraphEllipseSpec {
    GraphEllipseSpec {
        center: [0., 0.],
        radii: [15., 15.],
        height_scale_mm: 10.546875,
    }
}
#[test]
fn native_closed_ellipse_crosses_original_multispan_cells_with_exact_rational_paths() {
    let (a, b) = pair(1, None, 0.);
    let immutable = (a.clone(), b.clone());
    let l = a.jet_ordered((-9.0_f64).next_down(), -5., 3).unwrap();
    let r = a.jet_ordered((-9.0_f64).next_up(), -5., 3).unwrap();
    assert!((l[3][0][2] - r[3][0][2]).abs() > 1e-6);
    let out = intersect_multicell_graph_ellipse(&a, &b, ellipse(), 1e-6).unwrap();
    assert_eq!(out.paired.segments.len(), 8);
    assert_eq!(out.segment_cells.len(), 8);
    assert_eq!(out.events.len(), 8);
    assert_eq!(out.independent_stations, 520);
    assert!(out.events.iter().any(|e| e.periodic_closure));
    assert!(out
        .events
        .iter()
        .all(|e| e.evidence.crossed_axes.iter().any(|&x| x)
            && e.evidence.max_relative_first_jet_gap < 1e-7
            && e.evidence.max_relative_second_jet_gap.unwrap() < 1e-7));
    assert!(out
        .events
        .iter()
        .any(|e| e.evidence.crossed_axes == [true; 4]));
    assert!(out.paired.max_join_derivative_gap < 1e-10);
    assert!(out.transverse_gradient_lower_bound > 1.4);
    assert!(
        out.max_independent_original_gap_mm < 1e-8 && out.max_independent_conic_residual < 1e-10
    );
    assert!(out.paired.max_lift_gap_bound_mm < 1e-6);
    for (p, cells) in out.paired.segments.iter().zip(&out.segment_cells) {
        assert_eq!(p.a.axis().degree(), 2);
        assert_ne!(p.a.poles(), p.b.poles());
        assert!(p.a.weights().iter().any(|&w| w < 1.));
        for k in 0..=128 {
            let [l, h] = p.a.axis().domain();
            let t = l + (h - l) * k as f64 / 128.;
            let x = p.a.jet(t).unwrap()[0];
            let y = p.b.jet(t).unwrap()[0];
            assert!(x
                .into_iter()
                .chain(y)
                .zip(cells)
                .all(|(x, c)| c[0] - 1e-10 <= x && x <= c[1] + 1e-10));
            let p0 = a.jet_ordered(x[0], x[1], 0).unwrap()[0][0];
            let p1 = b.jet_ordered(y[0], y[1], 0).unwrap()[0][0];
            let gap = p0
                .into_iter()
                .zip(p1)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(gap <= p.evidence.lift_gap_bound_mm);
        }
    }
    assert_eq!((a, b), immutable);
    println!("MULTICELL-ELLIPSE segments={} events={} lift_bound_mm={:.12e} original_gap_mm={:.12e} conic_residual={:.12e} periodic_join={:.12e}",out.paired.segments.len(),out.events.len(),out.paired.max_lift_gap_bound_mm,out.max_independent_original_gap_mm,out.max_independent_conic_residual,out.paired.max_join_derivative_gap);
}

#[test]
fn refuses_c1_actual_knot_unadmitted_event_and_wrong_conic_coefficients() {
    let (a, b) = pair(2, None, 0.);
    assert!(matches!(
        intersect_multicell_graph_ellipse(&a, &b, ellipse(), 1e-6),
        Err(MultiCellEllipseError::KnotContinuity {
            required: 2,
            available: 1,
            ..
        })
    ));
    let (a, b) = pair(1, Some(6.), 0.);
    assert!(matches!(
        intersect_multicell_graph_ellipse(&a, &b, ellipse(), 1e-6),
        Err(MultiCellEllipseError::UnsupportedKnotEvent { world_knot: 6., .. })
    ));
    let (a, b) = pair(1, Some(15.), 0.);
    assert!(matches!(
        intersect_multicell_graph_ellipse(&a, &b, ellipse(), 1e-6),
        Err(MultiCellEllipseError::UnsupportedKnotEvent {
            world_knot: 15.,
            ..
        })
    ));
    let (a, b) = pair(1, None, 0.125);
    assert!(
        matches!(intersect_multicell_graph_ellipse(&a,&b,ellipse(),1e-6),Err(MultiCellEllipseError::CoefficientMismatch{actual,expected,..})if (actual-expected).abs()==0.125)
    );
}

#[test]
fn legal_c1_closed_branch_reports_actual_second_derivative_jump_not_c2() {
    use witness_x::graph_lens::intersect_multicell_graph_ellipse_c1;
    let (a, b) = pair(2, None, 0.);
    let immutable = (a.clone(), b.clone());
    // Strict existing API must still reject the actual C1 knot.
    assert!(matches!(
        intersect_multicell_graph_ellipse(&a, &b, ellipse(), 1e-6),
        Err(MultiCellEllipseError::KnotContinuity {
            required: 2,
            available: 1,
            ..
        })
    ));
    let out = intersect_multicell_graph_ellipse_c1(&a, &b, ellipse(), 1e-6).unwrap();
    assert_eq!(out.required_support_order, 1);
    assert_eq!(out.paired.segments.len(), 8);
    assert_eq!(out.events.len(), 8);
    assert_eq!(out.independent_stations, 520);
    assert!(out
        .events
        .iter()
        .all(|e| e.evidence.max_relative_second_jet_gap.is_none()
            && e.max_relative_branch_tangent_gap < 1e-7
            && e.max_one_sided_position_gap_mm < 1e-8));
    let jumps: Vec<_> = out
        .events
        .iter()
        .filter(|e| e.evidence.crossed_axes[0] && e.evidence.native[0] == 9.)
        .collect();
    assert_eq!(jumps.len(), 2);
    let max_second = jumps
        .iter()
        .map(|e| e.observed_relative_second_jet_jump)
        .fold(0., f64::max);
    let max_curvature = jumps
        .iter()
        .map(|e| e.observed_branch_curvature_jump_per_mm)
        .fold(0., f64::max);
    assert!(max_second > 1e-6 && max_curvature > 1e-7);
    for event in jumps {
        let uv = event.evidence.native;
        let l = a.jet_ordered(uv[0].next_down(), uv[1], 2).unwrap();
        let r = a.jet_ordered(uv[0].next_up(), uv[1], 2).unwrap();
        // Independent original source derivatives, not auxiliary arcs.
        assert!((l[2][0][2] - r[2][0][2]).abs() > 1e-6);
        for p in [l[1][0], l[0][1]].into_iter().zip([r[1][0], r[0][1]]) {
            assert!(
                p.0.into_iter()
                    .zip(p.1)
                    .map(|(x, y)| (x - y).abs())
                    .fold(0., f64::max)
                    < 1e-7
            );
        }
    }
    assert!(
        out.paired.max_lift_gap_bound_mm < 1e-6
            && out.max_independent_original_gap_mm < 1e-8
            && out.paired.max_join_derivative_gap < 1e-10
    );
    // Additional independent stations using both original native UV paths.
    for seg in &out.paired.segments {
        for k in 0..=64 {
            let [x, y] = seg.a.axis().domain();
            let t = x + (y - x) * k as f64 / 64.;
            let u = seg.a.jet(t).unwrap()[0];
            let v = seg.b.jet(t).unwrap()[0];
            let p = a.jet_ordered(u[0], u[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(v[0], v[1], 0).unwrap()[0][0];
            let gap = p
                .into_iter()
                .zip(q)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(gap <= seg.evidence.lift_gap_bound_mm);
        }
    }
    assert_eq!((a, b), immutable);
    println!("C1-ELLIPSE observed_second_jet_jump={max_second:.12e} observed_curvature_jump_per_mm={max_curvature:.12e} original_gap_mm={:.12e}",out.max_independent_original_gap_mm);
}

#[test]
fn explicit_c1_still_refuses_c0_native_knot_and_tangential_knot_contact() {
    use witness_x::graph_lens::intersect_multicell_graph_ellipse_c1;
    let (a, b) = pair(3, None, 0.);
    assert!(matches!(
        intersect_multicell_graph_ellipse_c1(&a, &b, ellipse(), 1e-6),
        Err(MultiCellEllipseError::KnotContinuity {
            required: 1,
            available: 0,
            ..
        })
    ));
    let (a, b) = pair(1, Some(15.), 0.);
    assert!(matches!(
        intersect_multicell_graph_ellipse_c1(&a, &b, ellipse(), 1e-6),
        Err(MultiCellEllipseError::UnsupportedKnotEvent {
            world_knot: 15.,
            ..
        })
    ));
}
