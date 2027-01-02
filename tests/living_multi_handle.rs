use witness_x::{
    living::{LivingDocument, LivingError, LivingHandle, PackagePoint},
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, Surface},
};

fn greville(a: &Axis, i: usize) -> f64 {
    a.knots()[i + 1..=i + a.degree()].iter().sum::<f64>() / a.degree() as f64
}
fn panel(right: bool) -> Surface {
    let u = if right {
        Axis::new(3, vec![0., 0., 0., 0., 0.4, 1., 1., 1., 1.]).unwrap()
    } else {
        Axis::new(2, vec![2., 2., 2., 3., 5., 5., 5.]).unwrap()
    };
    let v = if right {
        Axis::new(3, vec![2., 2., 2., 2., 3., 5., 6., 6., 6., 6.]).unwrap()
    } else {
        Axis::new(3, vec![0., 0., 0., 0., 0.25, 0.75, 1., 1., 1., 1.]).unwrap()
    };
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for j in 0..v.pole_count() {
        let y = (greville(&v, j) - v0) / (v1 - v0);
        let index = if right { v.pole_count() - 1 - j } else { j };
        for i in 0..u.pole_count() {
            points.push([
                if right { 100. } else { 0. }
                    + if right { 200. } else { 100. } * (greville(&u, i) - u0) / (u1 - u0),
                120. * if right { 1. - y } else { y },
                0.,
            ]);
            weights.push([1., 0.8, 0.6, 0.9, 0.85, 1.][index]);
        }
    }
    Surface::new(u, v, points, weights).unwrap()
}
fn seam() -> Seam {
    Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: true,
        order: 2,
        widths: [100., 200.],
    }
}
fn doc() -> LivingDocument {
    LivingDocument::new(
        vec![panel(false), panel(true)],
        vec![seam()],
        vec![
            LivingHandle {
                id: 77,
                patch: 0,
                uv: [5., 0.45],
            },
            LivingHandle {
                id: 78,
                patch: 1,
                uv: [0., 3.2],
            },
            LivingHandle {
                id: 88,
                patch: 0,
                uv: [2.8, 0.2],
            },
        ],
        vec![PackagePoint {
            patch: 0,
            uv: [2.8, 0.2],
        }],
        vec![[0., 0., 1.], [0., 0., -1.]],
        30.,
    )
    .unwrap()
}
fn max_gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max)
}
fn independently_check(original: &[Surface], actual: &[Surface], targets: [[f64; 3]; 2]) {
    let mut target_gap = 0.0_f64;
    let mut exterior = 0.0_f64;
    let mut coefficient = 0.0_f64;
    let mut motion = 0.0_f64;
    for (patch, uv, want) in [(0, [5., 0.45], targets[0]), (1, [0., 3.2], targets[1])] {
        let p = actual[patch].jet(uv[0], uv[1]).unwrap()[0][0];
        target_gap = target_gap.max(max_gap(p, want));
    }
    assert!(target_gap < 1e-8);
    let hardpoint = original[0].jet(2.8, 0.2).unwrap()[0][0];
    let package = max_gap(hardpoint, actual[0].jet(2.8, 0.2).unwrap()[0][0]);
    assert!(package < 1e-8);
    for (patch, (a, b)) in original.iter().zip(actual).enumerate() {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        let nu = a.axes().0.pole_count();
        let nv = a.axes().1.pole_count();
        for j in 0..nv {
            for i in 0..nu {
                let p = a.poles()[j * nu + i];
                let q = b.poles()[j * nu + i];
                let d = (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt();
                motion = motion.max(d);
                if j == 0 || j == nv - 1 || (patch == 0 && i == 0) || (patch == 1 && i == nu - 1) {
                    exterior = exterior.max(d);
                }
            }
        }
    }
    assert!(exterior < 1e-8);
    assert!(motion <= 30.);
    // Independent rational world derivatives in a physical transverse and
    // normalized along-seam coordinate. Reverse V on patch 1. Sample both
    // adjacent knot neighborhoods in addition to uniform stations.
    let station = (0..=64).map(|i| i as f64 / 64.).chain([
        0.25 - 1e-10,
        0.25,
        0.25 + 1e-10,
        0.75 - 1e-10,
        0.75,
        0.75 + 1e-10,
    ]);
    for t in station {
        let a = actual[0].jet(5., t).unwrap();
        let b = actual[1].jet(0., 6. - 4. * t).unwrap();
        for i in 0..=2 {
            for j in 0..=2 - i {
                let aa = a[i][j].map(|x| x * (3.0_f64 / 100.).powi(i as i32));
                let bb = b[i][j]
                    .map(|x| x * (1.0_f64 / 200.).powi(i as i32) * (-4.0_f64).powi(j as i32));
                coefficient = coefficient.max(max_gap(aa, bb));
            }
        }
    }
    assert!(
        coefficient < 1e-7,
        "world normalized seam gap {coefficient}"
    );
    println!("LIVING_MULTI target_gap={target_gap:.17e} package={package:.17e} exterior={exterior:.17e} seam_derivative={coefficient:.17e} max_pole_motion={motion:.17e}");
}
// Actual stored binary64 values, round-trip precise, for a separate
// standard-library exact homogeneous B-spline evaluator.
fn emit(stage: &str, surfaces: &[Surface]) {
    for (patch, s) in surfaces.iter().enumerate() {
        println!(
            "LIVING_AXES {stage} {patch} {} {} {:?} {:?}",
            s.axes().0.degree(),
            s.axes().1.degree(),
            s.axes().0.knots(),
            s.axes().1.knots()
        );
        for (i, (p, w)) in s.poles().iter().zip(s.weights()).enumerate() {
            println!(
                "LIVING_POLE {stage} {patch} {i} {:.17e} {:.17e} {:.17e} {:.17e}",
                p[0], p[1], p[2], w
            );
        }
    }
}
#[test]
fn simultaneous_opposite_targets_prepare_preview_and_commit_as_one_revision() {
    let mut d = doc();
    let baseline = d.surfaces().to_vec();
    emit("original", &baseline);
    let mut a = d.handle_position(77).unwrap();
    let mut b = d.handle_position(78).unwrap();
    a[2] += 2.;
    b[2] -= 1.;
    let mut a2 = a;
    let mut b2 = b;
    a2[2] += 0.5;
    b2[2] -= 0.25;
    let (first, last) = {
        let drag = d.begin_multi_drag(&[77, 78]).unwrap();
        let p = drag.preview(&[a, b]).unwrap();
        let q = drag.preview(&[a2, b2]).unwrap();
        independently_check(&baseline, p.surfaces(), [a, b]);
        emit("preview1", p.surfaces());
        independently_check(&baseline, q.surfaces(), [a2, b2]);
        emit("preview2", q.surfaces());
        assert!(q.diagnostics().max_handle_residual_mm < 1e-8);
        assert!(q.diagnostics().max_seam_angle_deg < 0.1);
        assert!(q.diagnostics().max_shape_gap_per_mm < 1e-7);
        assert!(q
            .diagnostics()
            .patch_pole_motion_bounds_mm
            .iter()
            .all(|v| *v > 0.1 && *v <= 30.));
        (p, q)
    };
    assert_eq!(d.surfaces(), baseline);
    assert_eq!(d.revision(), 0);
    assert!(d.begin_multi_drag(&[77, 78]).unwrap().reused_factors());
    d.commit(last).unwrap();
    assert_eq!(d.revision(), 1);
    independently_check(&baseline, d.surfaces(), [a2, b2]);
    emit("committed", d.surfaces());
    assert!(matches!(
        d.commit(first),
        Err(LivingError::Network(
            witness_x::network::NetworkError::StaleProposal
        ))
    ));
    d.undo().unwrap();
    assert_eq!(d.surfaces(), baseline);
    emit("undone", d.surfaces());
}
#[test]
fn invalid_conflicting_foreign_and_overbudget_multi_drag_refuse_atomically() {
    let mut d = doc();
    let f = doc();
    let baseline = d.surfaces().to_vec();
    let a = d.handle_position(77).unwrap();
    let b = d.handle_position(78).unwrap();
    assert!(matches!(
        d.begin_multi_drag(&[]),
        Err(LivingError::InvalidInput)
    ));
    assert!(matches!(
        d.begin_multi_drag(&[77, 77]),
        Err(LivingError::InvalidInput)
    ));
    assert!(matches!(
        d.begin_multi_drag(&[77, 999]),
        Err(LivingError::UnknownHandle)
    ));
    {
        let drag = d.begin_multi_drag(&[77, 78]).unwrap();
        assert!(matches!(drag.preview(&[a]), Err(LivingError::InvalidInput)));
        let mut c = b;
        c[2] = f64::NAN;
        assert!(matches!(
            drag.preview(&[a, c]),
            Err(LivingError::InvalidInput)
        ));
        c = b;
        c[2] += 31.;
        assert!(matches!(
            drag.preview(&[a, c]),
            Err(LivingError::MotionBudget)
        ));
    }
    let mut hard = d.handle_position(88).unwrap();
    hard[2] += 1.;
    let drag = d.begin_multi_drag(&[77, 88]).unwrap();
    assert!(matches!(
        drag.preview(&[a, hard]),
        Err(LivingError::Network(_) | LivingError::Protection)
    ));
    drop(drag);
    let foreign = f
        .begin_multi_drag(&[77, 78])
        .unwrap()
        .preview(&[a, b])
        .unwrap();
    assert!(d.commit(foreign).is_err());
    assert_eq!(d.revision(), 0);
    assert_eq!(d.surfaces(), baseline);
}
