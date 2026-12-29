use witness_x::network::{Edge, EdgeRef, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{
    preview_coupled_panels, CoupledEdit, CoupledOptions, OpticalTarget, PhotonNetworkDocument,
    PoleVariable, ProjectedTarget,
};

fn greville(a: &Axis, i: usize) -> f64 {
    a.knots()[i + 1..=i + a.degree()].iter().sum::<f64>() / a.degree() as f64
}

fn fixture(order: usize, reversed: bool, rational: bool, multi: bool, delta: f64) -> Vec<Surface> {
    let mut uk = vec![0.0; 6];
    let mut vk = vec![0.0; 3];
    if multi {
        uk.push(0.5);
        vk.push(0.5);
    }
    uk.extend(vec![1.0; 6]);
    vk.extend(vec![1.0; 3]);
    let u = Axis::new(5, uk).unwrap();
    let v = Axis::new(2, vk).unwrap();
    let nu = u.pole_count();
    let nv = v.pole_count();
    (0..2)
        .map(|p| {
            let mut poles = Vec::new();
            let mut weights = Vec::new();
            for j in 0..nv {
                let along = if p == 1 && reversed { nv - 1 - j } else { j };
                let y = 2.0 * greville(&v, along);
                let w = if rational && along > 0 && along < nv - 1 {
                    0.65
                } else {
                    1.0
                };
                for i in 0..nu {
                    let x = if p == 0 {
                        3.0 * (greville(&u, i) - 1.0)
                    } else {
                        4.0 * greville(&u, i)
                    };
                    let inward = if p == 0 { nu - 1 - i } else { i };
                    poles.push([
                        x,
                        y,
                        if along == 1 && inward <= order {
                            delta
                        } else {
                            0.0
                        },
                    ]);
                    weights.push(w);
                }
            }
            Surface::new(u.clone(), v.clone(), poles, weights).unwrap()
        })
        .collect()
}

fn seam(order: usize, reversed: bool) -> Seam {
    Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: reversed,
        order,
        widths: [3.0, 4.0],
    }
}

fn unit(p: [f64; 3]) -> [f64; 3] {
    let n = p[0].hypot(p[1]).hypot(p[2]);
    p.map(|x| x / n)
}

fn target(s: &Surface, uv: [f64; 2]) -> ProjectedTarget {
    let camera = [0.4, 1.1, 7.0];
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
    let light = std::array::from_fn(|k| p[k] + 5.0 * (i[k] - 2.0 * d * n[k]));
    ProjectedTarget::Point(OpticalTarget::new(uv, light, camera, 1.0).unwrap())
}

fn edits(order: usize, reversed: bool, desired: &[Surface]) -> Vec<CoupledEdit> {
    desired
        .iter()
        .enumerate()
        .map(|(p, s)| {
            let (u, v) = s.axes();
            let nu = u.pole_count();
            let j = if p == 1 && reversed {
                v.pole_count() - 2
            } else {
                1
            };
            let variables = (0..=order)
                .map(|k| PoleVariable {
                    pole_index: j * nu + if p == 0 { nu - 1 - k } else { k },
                    axis: 2,
                    max_displacement_mm: 0.5,
                })
                .collect();
            let targets = [0.15, 0.3, 0.47, 0.64, 0.8, 0.94]
                .into_iter()
                .flat_map(|u| [[u, 0.22], [u, 0.53], [u, 0.78]])
                .map(|uv| target(s, uv))
                .collect();
            CoupledEdit {
                variables,
                targets,
                hardpoints: vec![[if p == 0 { 0.0 } else { 1.0 }, 0.5]],
            }
        })
        .collect()
}

fn options() -> CoupledOptions {
    CoupledOptions {
        exterior_order: 0,
        fairness_weight: 0.0,
    }
}

fn check_seam(s: &[Surface], order: usize, reversed: bool) {
    for i in 0..=40 {
        let t = i as f64 / 40.0;
        let a = s[0].jet_ordered(1.0, t, order).unwrap();
        let b = s[1]
            .jet_ordered(0.0, if reversed { 1.0 - t } else { t }, order)
            .unwrap();
        for k in 0..=order {
            let d: [f64; 3] = std::array::from_fn(|i| {
                a[k][0][i] / 3.0_f64.powi(k as i32) - b[k][0][i] / 4.0_f64.powi(k as i32)
            });
            assert!(d[0].hypot(d[1]).hypot(d[2]) <= if k == 0 { 1e-8 } else { 1e-7 });
        }
    }
}

fn recovery(order: usize, reversed: bool, rational: bool, multi: bool, delta: f64) {
    let s = fixture(order, reversed, rational, multi, 0.0);
    let d = fixture(order, reversed, rational, multi, delta);
    let seams = [seam(order, reversed)];
    let p = preview_coupled_panels(&s, &seams, &edits(order, reversed, &d), options()).unwrap();
    assert!(p.after_rms <= 0.05 * p.before_rms, "{p:?}");
    assert!(p.max_hardpoint_error_mm <= 1e-8);
    assert!(p.seams_after.iter().flatten().all(|x| *x <= 1e-8));
    check_seam(&p.surfaces, order, reversed);
    for ((before, after), e) in s.iter().zip(&p.surfaces).zip(edits(order, reversed, &d)) {
        assert_eq!(before.weights(), after.weights());
        assert_eq!(before.axes(), after.axes());
        for (i, (a, b)) in before.poles().iter().zip(after.poles()).enumerate() {
            if e.variables.iter().any(|v| v.pole_index == i) {
                assert!((b[2] - delta).abs() < 1e-5);
            } else {
                assert_eq!(a, b);
            }
        }
    }
}

fn altered(s: &Surface, weight_index: usize) -> Surface {
    let (u, v) = s.axes();
    let mut weights = s.weights().to_vec();
    weights[weight_index] *= 0.8;
    Surface::new(u.clone(), v.clone(), s.poles().to_vec(), weights).unwrap()
}

#[test]
fn compatible_recovery_1() {
    recovery(0, false, true, false, 0.12);
}

#[test]
fn compatible_recovery_2() {
    recovery(1, false, true, false, -0.08);
}

#[test]
fn compatible_recovery_3() {
    recovery(2, false, true, false, 0.12);
}

#[test]
fn compatible_recovery_4() {
    recovery(3, false, true, false, -0.08);
}

#[test]
fn compatible_recovery_5() {
    recovery(0, true, true, false, 0.12);
}

#[test]
fn compatible_recovery_6() {
    recovery(1, true, true, false, -0.08);
}

#[test]
fn compatible_recovery_7() {
    recovery(2, true, true, false, 0.12);
}

#[test]
fn compatible_recovery_8() {
    recovery(3, true, true, false, -0.08);
}

#[test]
fn compatible_recovery_9() {
    recovery(0, false, false, true, 0.12);
}

#[test]
fn compatible_recovery_10() {
    recovery(1, false, false, true, -0.08);
}

#[test]
fn compatible_recovery_11() {
    recovery(2, false, false, true, 0.12);
}

#[test]
fn compatible_recovery_12() {
    recovery(3, false, false, true, -0.08);
}

#[test]
fn compatible_recovery_13() {
    recovery(0, true, false, true, 0.12);
}

#[test]
fn compatible_recovery_14() {
    recovery(1, true, false, true, -0.08);
}

#[test]
fn compatible_recovery_15() {
    recovery(2, true, false, true, 0.12);
}

#[test]
fn compatible_recovery_16() {
    recovery(3, true, false, true, -0.08);
}

#[test]
fn compatible_recovery_17() {
    recovery(0, false, true, true, 0.12);
}

#[test]
fn compatible_recovery_18() {
    recovery(1, false, true, true, -0.08);
}

#[test]
fn compatible_recovery_19() {
    recovery(2, false, true, true, 0.12);
}

#[test]
fn compatible_recovery_20() {
    recovery(3, false, true, true, -0.08);
}

#[test]
fn compatible_recovery_21() {
    recovery(0, true, true, true, 0.12);
}

#[test]
fn compatible_recovery_22() {
    recovery(1, true, true, true, -0.08);
}

#[test]
fn compatible_recovery_23() {
    recovery(2, true, true, true, 0.12);
}

#[test]
fn compatible_recovery_24() {
    recovery(3, true, true, true, -0.08);
}

#[test]
fn rational_document_1() {
    let s = fixture(0, true, true, true, 0.0);
    let d = fixture(0, true, true, true, 0.1);
    let e = edits(0, true, &d);
    let mut doc = PhotonNetworkDocument::new(s.clone(), vec![seam(0, true)]).unwrap();
    let p = doc.preview(&e, options()).unwrap();
    let expected = p.preview().surfaces.clone();
    let stale = doc.preview(&e, options()).unwrap();
    doc.commit(p).unwrap();
    assert!(doc.commit(stale).is_err());
    assert_eq!(doc.surfaces(), expected);
    doc.undo().unwrap();
    assert_eq!(doc.surfaces(), s);
    doc.redo().unwrap();
    assert_eq!(doc.surfaces(), expected);
    assert_eq!(doc.revision(), 3);
}

#[test]
fn rational_document_2() {
    let s = fixture(1, true, true, true, 0.0);
    let d = fixture(1, true, true, true, 0.1);
    let e = edits(1, true, &d);
    let mut doc = PhotonNetworkDocument::new(s.clone(), vec![seam(1, true)]).unwrap();
    let p = doc.preview(&e, options()).unwrap();
    let expected = p.preview().surfaces.clone();
    let stale = doc.preview(&e, options()).unwrap();
    doc.commit(p).unwrap();
    assert!(doc.commit(stale).is_err());
    assert_eq!(doc.surfaces(), expected);
    doc.undo().unwrap();
    assert_eq!(doc.surfaces(), s);
    doc.redo().unwrap();
    assert_eq!(doc.surfaces(), expected);
    assert_eq!(doc.revision(), 3);
}

#[test]
fn rational_document_3() {
    let s = fixture(2, true, true, true, 0.0);
    let d = fixture(2, true, true, true, 0.1);
    let e = edits(2, true, &d);
    let mut doc = PhotonNetworkDocument::new(s.clone(), vec![seam(2, true)]).unwrap();
    let p = doc.preview(&e, options()).unwrap();
    let expected = p.preview().surfaces.clone();
    let stale = doc.preview(&e, options()).unwrap();
    doc.commit(p).unwrap();
    assert!(doc.commit(stale).is_err());
    assert_eq!(doc.surfaces(), expected);
    doc.undo().unwrap();
    assert_eq!(doc.surfaces(), s);
    doc.redo().unwrap();
    assert_eq!(doc.surfaces(), expected);
    assert_eq!(doc.revision(), 3);
}

#[test]
fn rational_document_4() {
    let s = fixture(3, true, true, true, 0.0);
    let d = fixture(3, true, true, true, 0.1);
    let e = edits(3, true, &d);
    let mut doc = PhotonNetworkDocument::new(s.clone(), vec![seam(3, true)]).unwrap();
    let p = doc.preview(&e, options()).unwrap();
    let expected = p.preview().surfaces.clone();
    let stale = doc.preview(&e, options()).unwrap();
    doc.commit(p).unwrap();
    assert!(doc.commit(stale).is_err());
    assert_eq!(doc.surfaces(), expected);
    doc.undo().unwrap();
    assert_eq!(doc.surfaces(), s);
    doc.redo().unwrap();
    assert_eq!(doc.surfaces(), expected);
    assert_eq!(doc.revision(), 3);
}

#[test]
fn rejects_mismatched_edge_weights() {
    let mut s = fixture(0, false, true, true, 0.0);
    let nu = s[1].axes().0.pole_count();
    s[1] = altered(&s[1], nu);
    assert!(PhotonNetworkDocument::new(s, vec![seam(0, false)]).is_err());
}
#[test]
fn rejects_nonconstant_transverse_weight_layer() {
    let mut s = fixture(3, false, true, true, 0.0);
    let nu = s[1].axes().0.pole_count();
    s[1] = altered(&s[1], nu + 1);
    assert!(PhotonNetworkDocument::new(s, vec![seam(3, false)]).is_err());
}
#[test]
fn rejects_along_knot_mismatch() {
    let mut s = fixture(1, false, false, true, 0.0);
    let (u, _) = s[1].axes();
    let v = Axis::new(2, vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]).unwrap();
    s[1] = Surface::new(u.clone(), v, s[1].poles().to_vec(), s[1].weights().to_vec()).unwrap();
    assert!(PhotonNetworkDocument::new(s, vec![seam(1, false)]).is_err());
}
#[test]
fn rejects_wrong_rational_orientation() {
    let s = fixture(2, true, true, true, 0.0);
    assert!(PhotonNetworkDocument::new(s, vec![seam(2, false)]).is_err());
}
