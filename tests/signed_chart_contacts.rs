//! Exact, independently constructed signed-axis round charts at physical scale.
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    nurbs::Surface,
    sewing::NativeHoledTrimShell,
    shell_boolean::{
        boolean_shells_flush, boolean_shells_regularized, measure_shell, NativeSolid,
        ShellBooleanOptions,
    },
    trim::UvCurve,
};

fn row(case: &str, operation: NativeBooleanOperation, solid: &NativeSolid) {
    let m = solid.measure();
    println!("SIGNED_CHART {{\"case\":\"{case}\",\"operation\":\"{operation:?}\",\"volume_mm3\":{},\"area_mm2\":{},\"centroid_mm\":{:?},\"shells\":{},\"euler\":{},\"genus\":{},\"max_edge_bound_mm\":{}}}",
        m.volume_mm3,m.area_mm2,m.centroid_mm,solid.shells().len(),
        solid.shells().iter().map(|s|s.euler_characteristic()).sum::<isize>(),
        solid.shells().iter().map(|s|s.genus()).sum::<usize>(),
        solid.shells().iter().flat_map(|s|s.edges()).map(|e|e.evidence.lift_gap_bound_mm).fold(0_f64,f64::max));
}

fn exact_round(reverse: bool, dx: f64) -> NativeHoledTrimShell {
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
    let point = |q: [f64; 2], h: f64| -> P {
        [
            2. + dx + q[0],
            2. + if reverse { -q[1] } else { q[1] },
            if reverse { 4. - h } else { h },
        ]
    };
    let mut faces = vec![];
    for q in 0..4 {
        let poles = [0., 4.]
            .into_iter()
            .flat_map(|h| (0..3).map(move |k| point(RING[(2 * q + k) % 8], h)))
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
    for h in [0., 4.] {
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-2., -2.], [2., -2.], [-2., 2.], [2., 2.]]
                .map(|q| point(q, h))
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let ring = (0..4)
            .map(|q| {
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    (0..3)
                        .map(|k| RING[(2 * q + k) % 8].map(|v| 0.5 + 0.25 * v))
                        .collect(),
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        faces.push((s, ring));
    }
    sew(faces, [2. + dx, 2., 2.])
}

#[test]
fn reversed_round_identity_regularized() {
    let a = exact_round(false, 0.);
    let b = exact_round(true, 0.);
    assert_ne!(a, b);
    let before = (a.clone(), b.clone());
    let o = ShellBooleanOptions::default();
    for (order, (l, r)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
        for (op, volume) in [(Union, 4. * PI), (Intersection, 4. * PI), (Difference, 0.)] {
            let out = boolean_shells_regularized(l, r, op, o)
                .unwrap_or_else(|e| panic!("reversed regularized {op:?}: {e:?}"));
            row(["identity-forward", "identity-reverse"][order], op, &out);
            assert!((out.measure().volume_mm3 - volume).abs() < 1e-8);
            assert_eq!(out.shells().len(), usize::from(volume > 0.));
            if volume > 0. {
                assert_eq!(out.shells()[0], *l);
                assert!((out.measure().area_mm2 - 10. * PI).abs() < 1e-8);
            }
        }
    }
    assert_eq!(before, (a, b));
}

#[test]
fn reversed_round_plug_restores_exact_box() {
    let box0 = boxed(&UNIT, [0.; 3], [4.; 3]);
    let plug = exact_round(true, 0.);
    let tool = exact_round(false, 0.);
    let o = ShellBooleanOptions::default();
    let cut = boolean_shells_flush(&box0, &tool, Difference, o).unwrap();
    let hole = &cut.shells()[0];
    assert_eq!(hole.genus(), 1);
    let before = (hole.clone(), plug.clone());
    for (order, (left, right)) in [(hole, &plug), (&plug, hole)].into_iter().enumerate() {
        let result = boolean_shells_flush(left, right, Union, o)
            .unwrap_or_else(|e| panic!("reversed plug Union: {e:?}"));
        row(
            ["box-plug-forward", "box-plug-reverse"][order],
            Union,
            &result,
        );
        assert_eq!(result.shells().len(), 1);
        let shell = &result.shells()[0];
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(shell.genus(), 0);
        assert!((result.measure().volume_mm3 - 64.).abs() < 1e-8);
        assert!((result.measure().area_mm2 - 96.).abs() < 1e-8);
        for f in shell.faces() {
            let src = result.face_source(0, f.id).unwrap();
            assert_eq!(
                f.region.surface(),
                [left, right][src.operand]
                    .faces()
                    .iter()
                    .find(|g| g.id == src.face_id)
                    .unwrap()
                    .region
                    .surface()
            );
        }
        assert!(shell
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= o.tolerance_mm));
        let common = boolean_shells_flush(left, right, Intersection, o).unwrap();
        row(
            ["box-plug-forward", "box-plug-reverse"][order],
            Intersection,
            &common,
        );
        assert!(common.shells().is_empty());
    }
    assert!((measure_shell(hole).unwrap().volume_mm3 - (64. - 4. * PI)).abs() < 1e-8);
    assert_eq!(before, (hole.clone(), plug));
}

#[test]
fn translated_reversed_plug_is_not_exact_identity() {
    let a = exact_round(false, 0.);
    let b = exact_round(true, 2_f64.powi(-48));
    assert_ne!(a, b);
    let o = ShellBooleanOptions::default();
    let d = boolean_shells_regularized(&a, &b, Difference, o);
    // Distinct true geometry cannot be certified by exact chart identity.
    // A typed refusal of the extremely thin crescent is legitimate.
    assert!(matches!(
        d,
        Err(witness_x::shell_boolean::ShellBooleanError::Unresolved { .. })
    ));
    let flush = boolean_shells_flush(&a, &b, Difference, o);
    assert!(flush.is_err() || flush.unwrap().measure().volume_mm3 > 0.);
}

// Public app regression profile: independently generated quarter-ring
// controls in the original physical frame, cap square ±1.25 radius.
fn app_bar(origin: P, radius: f64, length: f64, reverse: bool) -> NativeHoledTrimShell {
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

#[test]
fn reversed_full_bar_minus_bored_bar_recovers_actual_plug() {
    let a = app_bar([0., 0., 0.], 1., 1., false);
    let tool = app_bar([0., 0., -0.5], 0.4, 2., false);
    let b = app_bar([0., 0., 1.], 1., 1., true);
    let o = ShellBooleanOptions::default();
    let bore = boolean_shells_flush(&a, &tool, Difference, o).unwrap();
    let bored = &bore.shells()[0];
    assert_eq!(bored.genus(), 1);
    let before = (b.clone(), bored.clone());
    // Both the explicit flush path and bounded regularized retry must
    // use the original exact distinct trim topology, not whole-shell identity.
    for (kind, solve) in [boolean_shells_flush, boolean_shells_regularized]
        .into_iter()
        .enumerate()
    {
        let result = solve(&b, bored, Difference, o)
            .unwrap_or_else(|e| panic!("reversed full bar Difference bored: {e:?}"));
        row(
            ["app-bar-flush", "app-bar-regularized"][kind],
            Difference,
            &result,
        );
        assert_eq!(result.shells().len(), 1);
        let s = &result.shells()[0];
        assert_eq!(s.genus(), 0);
        assert_eq!(s.euler_characteristic(), 2);
        assert!((result.measure().volume_mm3 - PI * 0.16).abs() < 1e-8);
        assert!((result.measure().area_mm2 - 2. * PI * 0.4 * 1.4).abs() < 1e-8);
        assert!(dist(result.measure().centroid_mm, [0., 0., 0.5]) < 1e-8);
        for f in s.faces() {
            let src = result.face_source(0, f.id).unwrap();
            assert_eq!(
                f.region.surface(),
                [&b, bored][src.operand]
                    .faces()
                    .iter()
                    .find(|g| g.id == src.face_id)
                    .unwrap()
                    .region
                    .surface()
            );
        }
        assert!(s
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= o.tolerance_mm));
    }
    let union = boolean_shells_regularized(&b, bored, Union, o).unwrap();
    row("app-bar-regularized", Union, &union);
    assert_eq!(union.shells().len(), 1);
    assert_eq!(union.shells()[0].genus(), 0);
    assert!((union.measure().volume_mm3 - PI).abs() < 1e-8);
    let intersection = boolean_shells_regularized(&b, bored, Intersection, o).unwrap();
    row("app-bar-regularized", Intersection, &intersection);
    assert_eq!(intersection.shells().len(), 1);
    assert_eq!(intersection.shells()[0].genus(), 1);
    assert!((intersection.measure().volume_mm3 - PI * (1. - 0.16)).abs() < 1e-8);

    assert_eq!(before, (b, bored.clone()));
}

#[test]
fn actually_shifted_public_bar_retains_typed_refusal() {
    let a = app_bar([0., 0., 0.], 1., 1., false);
    let tool = app_bar([0., 0., -0.5], 0.4, 2., false);
    let shifted = app_bar([1e-15, 0., 1.], 1., 1., true);
    let o = ShellBooleanOptions::default();
    let bore = boolean_shells_flush(&a, &tool, Difference, o).unwrap();
    let bored = &bore.shells()[0];
    // The physical crescent is below the current admitted profile.
    // It may not be silently dropped as an exact rechart.
    assert!(boolean_shells_regularized(&shifted, bored, Difference, o).is_err());
    assert!(boolean_shells_flush(&shifted, bored, Difference, o).is_err());
}
