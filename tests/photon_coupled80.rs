use witness_x::network::{Edge, EdgeRef, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{
    preview_coupled_panels, CoupledEdit, CoupledOptions, LightBar, LightBarTarget, OpticalTarget,
    PhotonNetworkDocument, PoleVariable, ProjectedTarget,
};

fn fixture(order: usize, reverse: bool, widths: [f64; 2], delta: f64) -> Vec<Surface> {
    let u = Axis::new(5, [vec![0.0; 6], vec![1.0; 6]].concat()).unwrap();
    let v = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    (0..2)
        .map(|p| {
            let poles = (0..18)
                .map(|k| {
                    let i = k % 6;
                    let j = k / 6;
                    let x = if p == 0 {
                        widths[0] * (i as f64 / 5.0 - 1.0)
                    } else {
                        widths[1] * i as f64 / 5.0
                    };
                    let y = if p == 1 && reverse {
                        2.0 - j as f64
                    } else {
                        j as f64
                    };
                    let inward = if p == 0 { 5 - i } else { i };
                    [
                        x,
                        y,
                        if j == 1 && inward <= order {
                            delta
                        } else {
                            0.0
                        },
                    ]
                })
                .collect();
            Surface::new(u.clone(), v.clone(), poles, vec![1.0; 18]).unwrap()
        })
        .collect()
}

fn seam(order: usize, reverse: bool, widths: [f64; 2]) -> Seam {
    Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse,
        order,
        widths,
    }
}

fn ray(s: &Surface, uv: [f64; 2], camera: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let j = s.jet_ordered(uv[0], uv[1], 1).unwrap();
    let p = j[0][0];
    let a = j[1][0];
    let b = j[0][1];
    let n = unit([
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]);
    let i = unit(std::array::from_fn(|k| p[k] - camera[k]));
    let d = i.into_iter().zip(n).map(|(x, y)| x * y).sum::<f64>();
    (p, std::array::from_fn(|k| i[k] - 2.0 * d * n[k]))
}

fn unit(p: [f64; 3]) -> [f64; 3] {
    let n = p[0].hypot(p[1]).hypot(p[2]);
    p.map(|x| x / n)
}

fn edits(order: usize, desired: &[Surface], bars: bool) -> Vec<CoupledEdit> {
    desired
        .iter()
        .enumerate()
        .map(|(p, s)| {
            let variables = (0..=order)
                .map(|i| PoleVariable {
                    pole_index: 6 + if p == 0 { 5 - i } else { i },
                    axis: 2,
                    max_displacement_mm: 0.5,
                })
                .collect();
            let camera = [0.3, 1.1, 8.0];
            let targets = [0.2, 0.4, 0.6, 0.8, 0.95]
                .into_iter()
                .flat_map(|u| [[u, 0.3], [u, 0.7]])
                .enumerate()
                .map(|(i, uv)| {
                    let (point, d) = ray(s, uv, camera);
                    let l: [f64; 3] = std::array::from_fn(|k| point[k] + 6.0 * d[k]);
                    if bars && i % 2 == 0 {
                        let mut a = l;
                        let mut b = l;
                        a[1] -= 2.0;
                        b[1] += 3.0;
                        ProjectedTarget::Bar(
                            LightBarTarget::new(
                                uv,
                                camera,
                                LightBar::new(a, b).unwrap(),
                                0.4,
                                2.0,
                                1.0,
                            )
                            .unwrap(),
                        )
                    } else {
                        ProjectedTarget::Point(OpticalTarget::new(uv, l, camera, 1.0).unwrap())
                    }
                })
                .collect();
            CoupledEdit {
                variables,
                targets,
                hardpoints: vec![[if p == 0 { 0.0 } else { 1.0 }, 0.5]],
            }
        })
        .collect()
}

fn options(fairness_weight: f64) -> CoupledOptions {
    CoupledOptions {
        exterior_order: 0,
        fairness_weight,
    }
}

fn recover(order: usize, reverse: bool, widths: [f64; 2], delta: f64, bars: bool) {
    let s = fixture(order, reverse, widths, 0.0);
    let d = fixture(order, reverse, widths, delta);
    let seams = [seam(order, reverse, widths)];
    let p = preview_coupled_panels(&s, &seams, &edits(order, &d, bars), options(0.0)).unwrap();
    assert!(p.after_rms <= 0.05 * p.before_rms, "{p:?}");
    assert!(p.seams_after.iter().flatten().all(|x| *x <= 1e-8));
    assert!(p.max_hardpoint_error_mm <= 1e-8);
    assert!((p.surfaces[0].poles()[11][2] - delta).abs() < 1e-5);
    assert!((p.surfaces[1].poles()[6][2] - delta).abs() < 1e-5);
    for (a, b) in s.iter().zip(&p.surfaces) {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        for i in [0, 1, 2, 3, 4, 5, 12, 13, 14, 15, 16, 17] {
            assert_eq!(a.poles()[i], b.poles()[i]);
        }
    }
    assert_eq!(s, fixture(order, reverse, widths, 0.0));
}

fn fair(order: usize, reverse: bool, delta: f64) {
    let w = [3.0, 4.0];
    let s = fixture(order, reverse, w, 0.0);
    let d = fixture(order, reverse, w, delta);
    let seams = [seam(order, reverse, w)];
    let e = edits(order, &d, false);
    let a = preview_coupled_panels(&s, &seams, &e, options(0.0)).unwrap();
    let b = preview_coupled_panels(&s, &seams, &e, options(0.1)).unwrap();
    assert!(b.after_rms < b.before_rms);
    assert!(b.after_objective < b.before_rms * b.before_rms);
    assert!(b.edit_fairness_mm2 < a.edit_fairness_mm2);
    assert!(b.seams_after.iter().flatten().all(|x| *x <= 1e-8));
}

fn transaction(order: usize, reverse: bool, mode: usize) {
    let w = [3.0, 4.0];
    let s = fixture(order, reverse, w, 0.0);
    let seams = vec![seam(order, reverse, w)];
    let e = edits(order, &fixture(order, reverse, w, 0.1), false);
    let mut doc = PhotonNetworkDocument::new(s.clone(), seams.clone()).unwrap();
    let p = doc.preview(&e, options(0.0)).unwrap();
    let expected = p.preview().surfaces.clone();
    assert_eq!(doc.surfaces(), s);
    assert_eq!(doc.revision(), 0);
    match mode {
        0 => {
            doc.commit(p).unwrap();
            assert_eq!(doc.surfaces(), expected);
            assert_eq!(doc.revision(), 1);
        }
        1 => {
            doc.commit(p).unwrap();
            doc.undo().unwrap();
            assert_eq!(doc.surfaces(), s);
            doc.redo().unwrap();
            assert_eq!(doc.surfaces(), expected);
            assert_eq!(doc.revision(), 3);
        }
        2 => {
            let q = doc.preview(&e, options(0.0)).unwrap();
            doc.commit(p).unwrap();
            assert!(doc.commit(q).is_err());
            assert_eq!(doc.surfaces(), expected);
            assert_eq!(doc.revision(), 1);
        }
        3 => {
            let mut other = PhotonNetworkDocument::new(s.clone(), seams).unwrap();
            assert!(other.commit(p).is_err());
            assert_eq!(other.surfaces(), s);
            assert_eq!(other.revision(), 0);
        }
        4 => {
            doc.commit(p).unwrap();
            doc.undo().unwrap();
            let q = doc.preview(&e, options(0.0)).unwrap();
            doc.redo().unwrap();
            assert!(doc.commit(q).is_err());
            assert_eq!(doc.surfaces(), expected);
        }
        5 => {
            doc.commit(p).unwrap();
            doc.undo().unwrap();
            let q = doc
                .preview(
                    &edits(order, &fixture(order, reverse, w, -0.08), false),
                    options(0.0),
                )
                .unwrap();
            doc.commit(q).unwrap();
            assert!(doc.redo().is_err());
            assert_eq!(doc.revision(), 3);
        }
        6 => {
            assert!(doc.undo().is_err());
            assert!(doc.redo().is_err());
            assert_eq!(doc.revision(), 0);
            doc.commit(p).unwrap();
            let q = doc
                .preview(&edits(order, doc.surfaces(), false), options(0.0))
                .unwrap();
            assert!(doc.commit(q).is_err());
            assert_eq!(doc.revision(), 1);
        }
        _ => {
            let mut bad = e.clone();
            bad[0].variables[0].axis = 3;
            assert!(doc.preview(&bad, options(0.0)).is_err());
            assert_eq!(doc.surfaces(), s);
            assert_eq!(doc.revision(), 0);
        }
    }
}

#[test]
fn coupled_recovery_1() {
    recover(0, false, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_2() {
    recover(1, false, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_3() {
    recover(2, false, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_4() {
    recover(3, false, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_5() {
    recover(0, true, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_6() {
    recover(1, true, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_7() {
    recover(2, true, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_8() {
    recover(3, true, [3.0, 3.0], 0.15, false);
}

#[test]
fn coupled_recovery_9() {
    recover(0, false, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_10() {
    recover(1, false, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_11() {
    recover(2, false, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_12() {
    recover(3, false, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_13() {
    recover(0, true, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_14() {
    recover(1, true, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_15() {
    recover(2, true, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_16() {
    recover(3, true, [3.0, 3.0], 0.15, true);
}

#[test]
fn coupled_recovery_17() {
    recover(0, false, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_18() {
    recover(1, false, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_19() {
    recover(2, false, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_20() {
    recover(3, false, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_21() {
    recover(0, true, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_22() {
    recover(1, true, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_23() {
    recover(2, true, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_24() {
    recover(3, true, [2.5, 5.0], -0.12, false);
}

#[test]
fn coupled_recovery_25() {
    recover(0, false, [2.5, 5.0], -0.12, true);
}

#[test]
fn coupled_recovery_26() {
    recover(1, false, [2.5, 5.0], -0.12, true);
}

#[test]
fn coupled_recovery_27() {
    recover(2, false, [2.5, 5.0], -0.12, true);
}

#[test]
fn coupled_recovery_28() {
    recover(3, false, [2.5, 5.0], -0.12, true);
}

#[test]
fn coupled_recovery_29() {
    recover(0, true, [2.5, 5.0], -0.12, true);
}

#[test]
fn coupled_recovery_30() {
    recover(1, true, [2.5, 5.0], -0.12, true);
}

#[test]
fn coupled_recovery_31() {
    recover(2, true, [2.5, 5.0], -0.12, true);
}

#[test]
fn coupled_recovery_32() {
    recover(3, true, [2.5, 5.0], -0.12, true);
}

#[test]
fn fairness_1() {
    fair(0, false, 0.15);
}

#[test]
fn fairness_2() {
    fair(1, false, 0.15);
}

#[test]
fn fairness_3() {
    fair(2, false, 0.15);
}

#[test]
fn fairness_4() {
    fair(3, false, 0.15);
}

#[test]
fn fairness_5() {
    fair(0, true, -0.15);
}

#[test]
fn fairness_6() {
    fair(1, true, -0.15);
}

#[test]
fn fairness_7() {
    fair(2, true, -0.15);
}

#[test]
fn fairness_8() {
    fair(3, true, -0.15);
}

#[test]
fn network_transaction_1() {
    transaction(0, false, 0);
}

#[test]
fn network_transaction_2() {
    transaction(1, true, 0);
}

#[test]
fn network_transaction_3() {
    transaction(2, false, 0);
}

#[test]
fn network_transaction_4() {
    transaction(3, true, 0);
}

#[test]
fn network_transaction_5() {
    transaction(0, false, 1);
}

#[test]
fn network_transaction_6() {
    transaction(1, true, 1);
}

#[test]
fn network_transaction_7() {
    transaction(2, false, 1);
}

#[test]
fn network_transaction_8() {
    transaction(3, true, 1);
}

#[test]
fn network_transaction_9() {
    transaction(0, false, 2);
}

#[test]
fn network_transaction_10() {
    transaction(1, true, 2);
}

#[test]
fn network_transaction_11() {
    transaction(2, false, 2);
}

#[test]
fn network_transaction_12() {
    transaction(3, true, 2);
}

#[test]
fn network_transaction_13() {
    transaction(0, false, 3);
}

#[test]
fn network_transaction_14() {
    transaction(1, true, 3);
}

#[test]
fn network_transaction_15() {
    transaction(2, false, 3);
}

#[test]
fn network_transaction_16() {
    transaction(3, true, 3);
}

#[test]
fn network_transaction_17() {
    transaction(0, false, 4);
}

#[test]
fn network_transaction_18() {
    transaction(1, true, 4);
}

#[test]
fn network_transaction_19() {
    transaction(2, false, 4);
}

#[test]
fn network_transaction_20() {
    transaction(3, true, 4);
}

#[test]
fn network_transaction_21() {
    transaction(0, false, 5);
}

#[test]
fn network_transaction_22() {
    transaction(1, true, 5);
}

#[test]
fn network_transaction_23() {
    transaction(2, false, 5);
}

#[test]
fn network_transaction_24() {
    transaction(3, true, 5);
}

#[test]
fn network_transaction_25() {
    transaction(0, false, 6);
}

#[test]
fn network_transaction_26() {
    transaction(1, true, 6);
}

#[test]
fn network_transaction_27() {
    transaction(2, false, 6);
}

#[test]
fn network_transaction_28() {
    transaction(3, true, 6);
}

#[test]
fn network_transaction_29() {
    transaction(0, false, 7);
}

#[test]
fn network_transaction_30() {
    transaction(1, true, 7);
}

#[test]
fn network_transaction_31() {
    transaction(2, false, 7);
}

#[test]
fn network_transaction_32() {
    transaction(3, true, 7);
}

#[test]
fn reject_bad_width() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let mut seams = vec![seam(1, false, w)];
    let e = edits(1, &fixture(1, false, w, 0.1), false);
    seams[0].widths[0] = 0.0;
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}

#[test]
fn reject_duplicate_edge() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let mut seams = vec![seam(1, false, w)];
    let e = edits(1, &fixture(1, false, w, 0.1), false);
    seams.push(seams[0]);
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}

#[test]
fn reject_bad_order() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let mut seams = vec![seam(1, false, w)];
    let e = edits(1, &fixture(1, false, w, 0.1), false);
    seams[0].order = 4;
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}

#[test]
fn reject_wrong_orientation() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let mut seams = vec![seam(1, false, w)];
    let e = edits(1, &fixture(1, false, w, 0.1), false);
    seams[0].reverse = true;
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}

#[test]
fn reject_exterior_lock() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let seams = vec![seam(1, false, w)];
    let mut e = edits(1, &fixture(1, false, w, 0.1), false);
    e[0].variables[0].pole_index = 0;
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}

#[test]
fn reject_invalid_hardpoint() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let seams = vec![seam(1, false, w)];
    let mut e = edits(1, &fixture(1, false, w, 0.1), false);
    e[0].hardpoints.push([f64::NAN, 0.5]);
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}

#[test]
fn reject_invalid_bound() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let seams = vec![seam(1, false, w)];
    let mut e = edits(1, &fixture(1, false, w, 0.1), false);
    e[0].variables[0].max_displacement_mm = 0.0;
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}

#[test]
fn reject_duplicate_variable() {
    let w = [3.0, 4.0];
    let s = fixture(1, false, w, 0.0);
    let seams = vec![seam(1, false, w)];
    let mut e = edits(1, &fixture(1, false, w, 0.1), false);
    let v = e[0].variables[0];
    e[0].variables.push(v);
    assert!(preview_coupled_panels(&s, &seams, &e, options(0.0)).is_err());
}
