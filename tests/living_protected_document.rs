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
#[test]
fn native_drag_moves_both_rational_panels_and_keeps_package_and_exterior() {
    let mut doc = doc();
    let baseline = doc.surfaces().to_vec();
    let mut target = doc.handle_position(77).unwrap();
    let original_target = target;
    let (first, second) = {
        let drag = doc.begin_drag(77).unwrap();
        target[2] += 3.;
        let first = drag.preview(target).unwrap();
        target[2] += 3.;
        let second = drag.preview(target).unwrap();
        assert!(second.diagnostics().max_seam_motion_mm > 5.9);
        assert!(second.diagnostics().max_seam_position_gap_mm < 1e-8);
        assert!(second.diagnostics().max_seam_angle_deg < 1e-6);
        assert!(second.diagnostics().max_shape_gap_per_mm < 1e-7);
        assert!(second.diagnostics().max_package_gap_mm < 1e-8);
        assert!(second.diagnostics().max_exterior_pole_gap_mm < 1e-8);
        assert!(second
            .diagnostics()
            .patch_pole_motion_bounds_mm
            .iter()
            .all(|v| *v > 0.1));
        assert!(second.surfaces()[1].jet(0.15, 4.2).unwrap()[0][0][2] > 0.1);
        let before = baseline[0].jet(2.8, 0.2).unwrap()[0][0];
        let after = second.surfaces()[0].jet(2.8, 0.2).unwrap()[0][0];
        assert!(before.iter().zip(after).all(|(&x, y)| (x - y).abs() < 1e-8));
        for (patch, (a, b)) in baseline.iter().zip(second.surfaces()).enumerate() {
            assert_eq!(a.axes(), b.axes());
            assert_eq!(a.weights(), b.weights());
            let nu = a.axes().0.pole_count();
            let nv = a.axes().1.pole_count();
            for v in 0..nv {
                for u in 0..nu {
                    if v == 0
                        || v == nv - 1
                        || (patch == 0 && u == 0)
                        || (patch == 1 && u == nu - 1)
                    {
                        assert!(a.poles()[v * nu + u]
                            .iter()
                            .zip(b.poles()[v * nu + u])
                            .all(|(&x, y)| (x - y).abs() < 1e-8));
                    }
                }
            }
        }
        println!("living metrics {:?}", second.diagnostics());
        (first, second)
    };
    assert_eq!(doc.surfaces(), baseline);
    assert_eq!(doc.revision(), 0);
    doc.commit(second).unwrap();
    assert_eq!(doc.revision(), 1);
    assert!((doc.handle_position(77).unwrap()[2] - target[2]).abs() < 1e-8);
    assert!(matches!(
        doc.commit(first),
        Err(LivingError::Network(
            witness_x::network::NetworkError::StaleProposal
        ))
    ));
    // Reuse fixed coefficient matrix after committing and recompute original protections, not current drift.
    let drag = doc.begin_drag(77).unwrap();
    assert!(drag.reused_factors());
    drop(drag);
    doc.undo().unwrap();
    assert_eq!(doc.surfaces(), baseline);
    assert_eq!(doc.handle_position(77).unwrap(), original_target);
}
#[test]
fn package_conflict_overshoot_and_foreign_preview_refuse_atomically() {
    let mut a = doc();
    let b = doc();
    let original = a.surfaces().to_vec();
    let mut position = a.handle_position(88).unwrap();
    position[2] += 1.;
    assert!(a.begin_drag(88).unwrap().preview(position).is_err());
    let mut position = a.handle_position(77).unwrap();
    position[2] += 100.;
    assert!(a.begin_drag(77).unwrap().preview(position).is_err());
    let drag = b.begin_drag(77).unwrap();
    position[2] = 2.;
    let foreign = drag.preview(position).unwrap();
    assert!(a.commit(foreign).is_err());
    assert_eq!(a.surfaces(), original);
    assert_eq!(a.revision(), 0);
}

#[test]
fn insufficient_along_knot_continuity_refused_for_global_g2_profile() {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
    let make = |offset: f64| {
        let mut points = Vec::new();
        for j in 0..v.pole_count() {
            for i in 0..u.pole_count() {
                points.push([offset + greville(&u, i) * 100., greville(&v, j) * 100., 0.]);
            }
        }
        Surface::new(
            u.clone(),
            v.clone(),
            points,
            vec![1.; u.pole_count() * v.pole_count()],
        )
        .unwrap()
    };
    let mut seam = seam();
    seam.reverse = false;
    seam.widths = [100., 100.];
    assert!(matches!(
        LivingDocument::new(
            vec![make(0.), make(100.)],
            vec![seam],
            vec![LivingHandle {
                id: 1,
                patch: 0,
                uv: [1., 0.3]
            }],
            vec![],
            vec![[0., 0., 1.]; 2],
            30.
        ),
        Err(LivingError::InvalidInput)
    ));
}
