use std::f64::consts::FRAC_1_SQRT_2;
use witness_x::{
    nurbs::{Axis, Surface},
    rolling_ball::{trace_variable_rolling_ball_contacts, VariableContactRequest},
    rolling_surface::{
        build_variable_rolling_surface,
        trimmed::{sew_variable_rolling_sheet, RetainedRail, RollingSheetError},
        SweepOptions,
    },
    trim::TrimLocation,
    variable_blend::VariableRadiusLaw,
};

fn cylinder(r: f64, other: bool, theta: f64) -> Surface {
    let u = Axis::new(2, vec![2., 2., 2., 5., 5., 5.]).unwrap();
    let v = Axis::new(2, vec![-10., -10., -10., 0., 10., 10., 10.]).unwrap();
    let (s, c) = theta.sin_cos();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for z in [-10., -5., 5., 10.] {
        for (x, y, weight) in [(r, 0., 1.), (r, r, FRAC_1_SQRT_2), (0., r, 1.)] {
            p.push(if other {
                [x, c * z - s * y, s * z + c * y]
            } else {
                [x, y, z]
            });
            w.push(weight);
        }
    }
    Surface::new(u, v, p, w).unwrap()
}
fn norm(x: [f64; 3]) -> f64 {
    x[0].hypot(x[1]).hypot(x[2])
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[test]
fn skew_original_variable_rolling_envelope_is_actual_trimmed_open_disk() {
    let a = cylinder(5., false, 0.);
    let b = cylinder(4., true, 0.35);
    let old = (a.clone(), b.clone());
    let law = VariableRadiusLaw::new(
        Axis::new(2, vec![3.5, 3.5, 3.5, 4., 4.5, 4.5, 4.5]).unwrap(),
        vec![0.25, 0.35, 0.42, 0.65],
    )
    .unwrap();
    let trace = trace_variable_rolling_ball_contacts(
        &a,
        &b,
        VariableContactRequest {
            law: &law,
            normal_signs: [1., -1.],
            gauge: 0,
            seed: [3.5, 3.5, 3., 5.],
            stations: &[3.5, 3.7, 3.9, 4.1, 4.3, 4.5],
            max_chart_step: 0.45,
        },
    )
    .unwrap();
    let grid = (0..=64)
        .map(|i| 3.5 + f64::from(i) / 64.)
        .collect::<Vec<_>>();
    let sweep =
        build_variable_rolling_surface(&a, &b, &trace, &grid, SweepOptions::default()).unwrap();
    let options = SweepOptions {
        tolerance_mm: 0.001,
        angle_deg: 0.1,
    };
    // Determine the retained side from oriented differential geometry, not
    // a UI winding convention: one of the two native rails per side is
    // compatible with the oriented blend.
    let t = grid[0];
    let rails = std::array::from_fn(|i| {
        let source = [&a, &b][i];
        let p = sweep.spans()[0].source_uv[i].jet(t).unwrap()[0];
        let ss = source.jet_ordered(p[0], p[1], 1).unwrap();
        let bs = sweep.surface().jet_ordered(t, i as f64, 1).unwrap();
        let align = dot(cross(ss[1][0], ss[0][1]), cross(bs[1][0], bs[0][1])).signum();
        let first = sweep.spans()[0].source_uv[i].poles()[0][0];
        let last = sweep.spans().last().unwrap().source_uv[i].poles()[3][0];
        let direction = (last - first).signum();
        // On face A the boundary traverses decreasing t, on B increasing t.
        let rail_sign = align * direction * if i == 0 { -1. } else { 1. };
        RetainedRail {
            monotone_axis: 0,
            coordinate: if rail_sign > 0. { 10. } else { -10. },
        }
    });
    eprintln!("retained rail proposals {rails:?}");
    let sheet = sew_variable_rolling_sheet(&a, &b, &sweep, rails, options).unwrap();
    assert_eq!((a.clone(), b.clone()), old);
    assert_eq!(sheet.faces().len(), 3);
    assert_eq!(sheet.faces()[0].region.surface(), &a);
    assert_eq!(sheet.faces()[1].region.surface(), &b);
    assert_eq!(sheet.faces()[2].region.surface(), sweep.surface());
    assert_eq!(sheet.seams().len(), 128);
    assert_eq!(sheet.boundary().len(), 8);
    assert_eq!(sheet.vertex_count(), 134);
    assert_eq!(sheet.edge_count(), 136);
    assert_eq!(sheet.euler_characteristic(), 1);
    assert!(!sheet.enclosure_verified());
    let mut independent_gap = 0.0_f64;
    let mut independent_angle = 0.0_f64;
    let mut independent_radius = 0.0_f64;
    for seam in sheet.seams() {
        let x = seam.uses[0];
        let y = seam.uses[1];
        assert_eq!(x.vertices, [y.vertices[1], y.vertices[0]]);
        let f = sheet.faces().iter().find(|f| f.id == x.face_id).unwrap();
        let g = sheet.faces().iter().find(|f| f.id == y.face_id).unwrap();
        let c = &f.region.loops()[0][x.arc_index];
        let e = &g.region.loops()[0][y.arc_index];
        // The shared original source pcurve is exactly the solver's stored
        // cubic, or its exact Bezier reversal for CCW ring storage.
        let (source_face, source_curve) = if f.id == 3 { (g, e) } else { (f, c) };
        let side = (source_face.id - 1) as usize;
        let span = (seam.id - 1) as usize - side * 64;
        let original = &sweep.spans()[span].source_uv[side];
        assert!(source_curve == original || source_curve.reversed_bezier().unwrap() == *original);
        let [lo, hi] = c.axis().domain();
        assert_eq!(e.axis().domain(), [lo, hi]);
        // Walk both physically paired stored ring arcs in their own
        // original direction, not a newly fitted proxy.
        let same = f.arcs[x.arc_index].vertices == g.arcs[y.arc_index].vertices;
        for k in 0..=8 {
            let tau = if k == 8 {
                hi
            } else {
                lo + (hi - lo) * f64::from(k) / 8.
            };
            let rev = if same {
                tau
            } else if k == 0 {
                hi
            } else if k == 8 {
                lo
            } else {
                hi - (tau - lo)
            };
            let p = c.jet(tau).unwrap()[0];
            let q = e.jet(rev).unwrap()[0];
            let j = f.region.surface().jet_ordered(p[0], p[1], 1).unwrap();
            let l = g.region.surface().jet_ordered(q[0], q[1], 1).unwrap();
            let gap = norm(sub(j[0][0], l[0][0]));
            independent_gap = independent_gap.max(gap);
            assert!(gap <= seam.evidence.lift_gap_bound_mm + 1e-11);
            let m = cross(j[1][0], j[0][1]).map(|v| if f.reversed { -v } else { v });
            let n = cross(l[1][0], l[0][1]).map(|v| if g.reversed { -v } else { v });
            independent_angle =
                independent_angle.max(norm(cross(m, n)).atan2(dot(m, n)).to_degrees());
            let (u, point) = if f.id == 3 {
                (p[0], j[0][0])
            } else {
                (q[0], l[0][0])
            };
            let st = trace.evaluate_at(u).unwrap();
            independent_radius =
                independent_radius.max((norm(sub(point, st.contact.center)) - st.radius).abs());
        }
    }
    assert!(
        independent_gap < options.tolerance_mm
            && independent_angle < options.angle_deg
            && independent_radius < options.tolerance_mm
    );
    // Actual retained source region has both an interior and an excluded
    // point adjacent to each original contact path.
    for (i, retained) in rails.iter().enumerate() {
        let c = &sweep.spans()[31].source_uv[i];
        let q = c.jet((grid[31] + grid[32]) * 0.5).unwrap()[0];
        let rail = retained.coordinate;
        let mut inside = q;
        inside[1] = (q[1] + rail) * 0.5;
        let mut outside = q;
        outside[1] = q[1] + 0.1 * (q[1] - rail).signum();
        assert_eq!(
            sheet.faces()[i].region.classify(inside).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(
            sheet.faces()[i].region.classify(outside).unwrap(),
            TrimLocation::Outside
        );
    }
    let report = sheet.report();
    assert!(report.normal_lower_bounds.iter().all(|x| *x > 0.));
    eprintln!("actual sewn rolling sheet {report:?}: 1152 independent stored-ring stations gap {independent_gap:.9e} mm, signed angle {independent_angle:.9e} deg, variable sphere radius {independent_radius:.9e} mm");
    let mut wrong = rails;
    wrong[0].coordinate = -wrong[0].coordinate;
    assert!(matches!(
        sew_variable_rolling_sheet(&a, &b, &sweep, wrong, options),
        Err(RollingSheetError::SeamOrientation { .. })
    ));
    assert!(matches!(
        sew_variable_rolling_sheet(&b, &a, &sweep, rails, options),
        Err(RollingSheetError::SourceMismatch)
    ));
    let mut bad = rails;
    bad[0].monotone_axis = 2;
    assert!(sew_variable_rolling_sheet(&a, &b, &sweep, bad, options).is_err());
    assert!(sew_variable_rolling_sheet(
        &a,
        &b,
        &sweep,
        rails,
        SweepOptions {
            tolerance_mm: 1e-11,
            ..options
        }
    )
    .is_err());
}

fn transpose(s: &Surface) -> Surface {
    let (u, v) = s.axes();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..u.pole_count() {
        for i in 0..v.pole_count() {
            let k = i * u.pole_count() + j;
            p.push(s.poles()[k]);
            w.push(s.weights()[k]);
        }
    }
    Surface::new(v.clone(), u.clone(), p, w).unwrap()
}

#[test]
fn decreasing_radius_on_transposed_original_chart_keeps_actual_pcurve_domains() {
    let a = cylinder(5., false, 0.);
    let b = transpose(&cylinder(4., true, 0.35));
    let original = b.clone();
    let law = VariableRadiusLaw::new(
        Axis::new(2, vec![3.5, 3.5, 3.5, 4., 4.5, 4.5, 4.5]).unwrap(),
        vec![0.65, 0.42, 0.35, 0.25],
    )
    .unwrap();
    // Transposition reverses the native normal and swaps the B gauge
    // coordinates; the physical signed contact remains the same.
    let trace = trace_variable_rolling_ball_contacts(
        &a,
        &b,
        VariableContactRequest {
            law: &law,
            normal_signs: [1., 1.],
            gauge: 0,
            seed: [3.5, 3.5, 5., 3.],
            stations: &[3.5, 3.7, 3.9, 4.1, 4.3, 4.5],
            max_chart_step: 0.45,
        },
    )
    .unwrap();
    let grid = (0..=64)
        .map(|i| 3.5 + f64::from(i) / 64.)
        .collect::<Vec<_>>();
    let sweep =
        build_variable_rolling_surface(&a, &b, &trace, &grid, SweepOptions::default()).unwrap();
    let options = SweepOptions {
        tolerance_mm: 0.001,
        angle_deg: 0.1,
    };
    let rails = [
        RetainedRail {
            monotone_axis: 0,
            coordinate: 10.,
        },
        RetainedRail {
            monotone_axis: 1,
            coordinate: 10.,
        },
    ];
    let sheet = sew_variable_rolling_sheet(&a, &b, &sweep, rails, options).unwrap();
    assert_eq!(b, original);
    assert_eq!(sheet.faces()[1].region.surface(), &b);
    assert_eq!(sheet.seams().len(), 128);
    assert_eq!(sheet.boundary().len(), 8);
    assert_eq!(sheet.euler_characteristic(), 1);
    let mut max_analytic_radius = 0.0_f64;
    let mut max_envelope_radius = 0.0_f64;
    let mut max_lift = 0.0_f64;
    for seam in sheet.seams() {
        let f = sheet
            .faces()
            .iter()
            .find(|f| f.id == seam.uses[0].face_id)
            .unwrap();
        let g = sheet
            .faces()
            .iter()
            .find(|f| f.id == seam.uses[1].face_id)
            .unwrap();
        assert_ne!(f.id, 3);
        assert_eq!(g.id, 3);
        let c = &f.region.loops()[0][seam.uses[0].arc_index];
        let e = &g.region.loops()[0][seam.uses[1].arc_index];
        let side = (f.id - 1) as usize;
        let span = (seam.id - 1) as usize - side * 64;
        let original = &sweep.spans()[span].source_uv[side];
        assert!(c == original || c.reversed_bezier().unwrap() == *original);
        let same =
            f.arcs[seam.uses[0].arc_index].vertices == g.arcs[seam.uses[1].arc_index].vertices;
        let [lo, hi] = c.axis().domain();
        for k in 1..=7 {
            let t = lo + (hi - lo) * f64::from(k) / 8.;
            let v = if same { t } else { hi - (t - lo) };
            let uv = c.jet(t).unwrap()[0];
            let uv2 = e.jet(v).unwrap()[0];
            let q = f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
            let p = g.region.surface().jet_ordered(uv2[0], uv2[1], 0).unwrap()[0][0];
            max_lift = max_lift.max(norm(sub(p, q)));
            let expected = trace.evaluate_at(uv2[0]).unwrap();
            max_envelope_radius = max_envelope_radius
                .max((norm(sub(p, expected.contact.center)) - expected.radius).abs());
            // Independent analytic original cylinder radii, not evaluated
            // via source surface normals; invert the physical B rotation.
            let r = if side == 0 {
                q[0].hypot(q[1])
            } else {
                let (s, co) = 0.35_f64.sin_cos();
                q[0].hypot(-s * q[1] + co * q[2])
            };
            max_analytic_radius =
                max_analytic_radius.max((r - if side == 0 { 5. } else { 4. }).abs());
        }
    }
    assert!(max_analytic_radius < 1e-10);
    assert!(max_lift < options.tolerance_mm && max_envelope_radius < options.tolerance_mm);
    eprintln!("transposed original chart decreasing variable radius: {:?}, 896 independent original ring samples lift {max_lift:.9e} mm, analytic support radius {max_analytic_radius:.9e} mm, moving sphere radius {max_envelope_radius:.9e} mm",sheet.report());
}

#[test]
fn singular_original_support_outside_contact_is_not_silently_admitted() {
    let regular = cylinder(5., false, 0.);
    let mut poles = regular.poles().to_vec();
    // The first negative-axial knot cell has singular start rank.
    // Its first row does not contribute anywhere on the positive axial
    // cell used by the original local rolling contact.
    poles.copy_within(3..6, 0);
    let (u, v) = regular.axes();
    let a = Surface::new(u.clone(), v.clone(), poles, regular.weights().to_vec()).unwrap();
    let b = cylinder(4., true, 0.35);
    let law = VariableRadiusLaw::new(
        Axis::new(2, vec![3.5, 3.5, 3.5, 4., 4.5, 4.5, 4.5]).unwrap(),
        vec![0.25, 0.35, 0.42, 0.65],
    )
    .unwrap();
    let trace = trace_variable_rolling_ball_contacts(
        &a,
        &b,
        VariableContactRequest {
            law: &law,
            normal_signs: [1., -1.],
            gauge: 0,
            seed: [3.5, 3.5, 3., 5.],
            stations: &[3.5, 3.7, 3.9, 4.1, 4.3, 4.5],
            max_chart_step: 0.45,
        },
    )
    .unwrap();
    let grid = (0..=64)
        .map(|i| 3.5 + f64::from(i) / 64.)
        .collect::<Vec<_>>();
    let sweep =
        build_variable_rolling_surface(&a, &b, &trace, &grid, SweepOptions::default()).unwrap();
    let rails = [RetainedRail {
        monotone_axis: 0,
        coordinate: 10.,
    }; 2];
    assert!(matches!(
        sew_variable_rolling_sheet(
            &a,
            &b,
            &sweep,
            rails,
            SweepOptions {
                tolerance_mm: 0.001,
                angle_deg: 0.1
            }
        ),
        Err(RollingSheetError::UncertifiedFace { face_id: 1 })
    ));
}
