use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{
    evaluate_light_bar_targets, evaluate_reflection_sample, light_bar_jacobian, preview_multi_pole,
    LightBar, LightBarTarget, MultiPoleEdit, OpticalTarget, PhotonDocument, PoleVariable,
};
use witness_x::Error;

fn patch(changes: &[(usize, usize, f64)]) -> Surface {
    let a = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut poles: Vec<_> = (0..16)
        .map(|i| [(i % 4) as f64, (i / 4) as f64, 0.0])
        .collect();
    for &(i, k, d) in changes {
        poles[i][k] += d;
    }
    Surface::new(a.clone(), a, poles, vec![1.0; 16]).unwrap()
}

fn targets(s: &Surface) -> Vec<OpticalTarget> {
    [[0.25, 0.35], [0.7, 0.3], [0.35, 0.75], [0.75, 0.7]]
        .into_iter()
        .map(|uv| {
            let light = [1.0, 1.0, 5.0];
            let r = evaluate_reflection_sample(s, uv, light, [1.0, 1.0, 6.0]).unwrap();
            let camera = std::array::from_fn(|k| r.point_mm[k] + 5.0 * r.reflected[k]);
            OpticalTarget::new(uv, light, camera, 1.0).unwrap()
        })
        .collect()
}

fn desired() -> Vec<OpticalTarget> {
    targets(&patch(&[(5, 2, 0.25), (10, 2, -0.15)]))
}

fn edit() -> MultiPoleEdit {
    MultiPoleEdit {
        variables: vec![
            PoleVariable {
                pole_index: 5,
                axis: 2,
                max_displacement_mm: 0.5,
            },
            PoleVariable {
                pole_index: 10,
                axis: 2,
                max_displacement_mm: 0.5,
            },
        ],
        boundary_order: 0,
        hardpoints: vec![],
    }
}

fn plane() -> Surface {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [2.0, 2.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap()
}

fn bar_target(start: [f64; 3], end: [f64; 3], camera: [f64; 3]) -> LightBarTarget {
    LightBarTarget::new(
        [0.5, 0.5],
        camera,
        LightBar::new(start, end).unwrap(),
        0.4,
        2.0,
        1.0,
    )
    .unwrap()
}

fn ordinary_bar() -> LightBarTarget {
    bar_target([-1.0, -1.0, 2.0], [-1.0, 3.0, 2.0], [3.0, 1.0, 2.0])
}

fn residual(s: &Surface, t: LightBarTarget) -> [f64; 4] {
    let r = evaluate_light_bar_targets(s, &[t]).unwrap().samples[0];
    let a = r.correspondence.ray_point_mm;
    let b = r.correspondence.light_point_mm;
    [
        r.fraction_error,
        (a[0] - b[0]) / 2.0,
        (a[1] - b[1]) / 2.0,
        (a[2] - b[2]) / 2.0,
    ]
}

fn check_bar_fd(s: &Surface, t: LightBarTarget, index: usize, axis: usize) {
    let j = light_bar_jacobian(s, &t).unwrap();
    let p = j.iter().find(|p| p.index == index).unwrap();
    let (u, v) = s.axes();
    let mut a = s.poles().to_vec();
    let mut b = a.clone();
    let h = 1e-5;
    a[index][axis] += h;
    b[index][axis] -= h;
    let sp = Surface::new(u.clone(), v.clone(), a, s.weights().to_vec()).unwrap();
    let sm = Surface::new(u.clone(), v.clone(), b, s.weights().to_vec()).unwrap();
    let rp = residual(&sp, t);
    let rm = residual(&sm, t);
    for (k, (a, b)) in rp.into_iter().zip(rm).enumerate() {
        assert!((p.columns[axis][k] - (a - b) / (2.0 * h)).abs() < 2e-7);
    }
}

fn document() -> PhotonDocument {
    PhotonDocument::new(patch(&[])).unwrap()
}

#[test]
fn multi_recovers_two_coordinates() {
    let p = preview_multi_pole(&patch(&[]), &desired(), &edit()).unwrap();
    assert!(p.after.rms_chord < p.before.rms_chord * 0.05);
    assert!((p.displacements_mm[0] - 0.25).abs() < 1e-5);
    assert!((p.displacements_mm[1] + 0.15).abs() < 1e-5);
}

#[test]
fn multi_preserves_other_poles() {
    let s = patch(&[]);
    let p = preview_multi_pole(&s, &desired(), &edit()).unwrap();
    for i in 0..16 {
        if i != 5 && i != 10 {
            assert_eq!(p.surface.poles()[i], s.poles()[i]);
        }
    }
    assert_eq!(p.surface.axes(), s.axes());
    assert_eq!(p.surface.weights(), s.weights());
}

#[test]
fn multi_deterministic() {
    let s = patch(&[]);
    assert_eq!(
        preview_multi_pole(&s, &desired(), &edit()).unwrap(),
        preview_multi_pole(&s, &desired(), &edit()).unwrap()
    );
}

#[test]
fn multi_hard_bounds() {
    let mut e = edit();
    for v in &mut e.variables {
        v.max_displacement_mm = 0.05;
    }
    let p = preview_multi_pole(&patch(&[]), &desired(), &e).unwrap();
    assert!(p.displacements_mm.iter().all(|d| d.abs() <= 0.05));
    assert!(p.after.rms_chord < p.before.rms_chord);
}

#[test]
fn multi_duplicate_rejected() {
    let mut e = edit();
    e.variables.push(e.variables[0]);
    assert_eq!(
        preview_multi_pole(&patch(&[]), &desired(), &e),
        Err(Error::InvalidInput)
    );
}

#[test]
fn multi_empty_rejected() {
    let mut e = edit();
    e.variables.clear();
    assert!(preview_multi_pole(&patch(&[]), &desired(), &e).is_err());
}

#[test]
fn multi_bad_axis() {
    let mut e = edit();
    e.variables[0].axis = 3;
    assert!(preview_multi_pole(&patch(&[]), &desired(), &e).is_err());
}

#[test]
fn multi_bad_index() {
    let mut e = edit();
    e.variables[0].pole_index = 16;
    assert!(preview_multi_pole(&patch(&[]), &desired(), &e).is_err());
}

#[test]
fn multi_boundary_locked() {
    let mut e = edit();
    e.variables[0].pole_index = 0;
    assert_eq!(
        preview_multi_pole(&patch(&[]), &desired(), &e),
        Err(Error::ConstraintViolation)
    );
}

#[test]
fn multi_boundary_order_locked() {
    let mut e = edit();
    e.boundary_order = 1;
    assert_eq!(
        preview_multi_pole(&patch(&[]), &desired(), &e),
        Err(Error::ConstraintViolation)
    );
}

#[test]
fn multi_hardpoint_conflict() {
    let mut e = edit();
    e.hardpoints = vec![[0.5, 0.5]];
    assert_eq!(
        preview_multi_pole(&patch(&[]), &desired(), &e),
        Err(Error::ConstraintViolation)
    );
}

#[test]
fn multi_boundary_hardpoint_allowed() {
    let mut e = edit();
    e.hardpoints = vec![[0.0, 0.5]];
    let s = patch(&[]);
    let p = preview_multi_pole(&s, &desired(), &e).unwrap();
    assert_eq!(
        s.jet(0.0, 0.5).unwrap()[0][0],
        p.surface.jet(0.0, 0.5).unwrap()[0][0]
    );
}

#[test]
fn multi_invalid_limit() {
    let mut e = edit();
    for x in [0.0, -1.0, f64::NAN, f64::INFINITY, 1001.0] {
        e.variables[0].max_displacement_mm = x;
        assert!(preview_multi_pole(&patch(&[]), &desired(), &e).is_err());
    }
}

#[test]
fn multi_already_satisfied() {
    let s = patch(&[]);
    let p = preview_multi_pole(&s, &targets(&s), &edit()).unwrap();
    assert_eq!(p.surface, s);
    assert_eq!(p.accepted_steps, 0);
}

#[test]
fn bar_fd_pole_0_axis_0() {
    check_bar_fd(&plane(), ordinary_bar(), 0, 0);
}

#[test]
fn bar_fd_pole_0_axis_1() {
    check_bar_fd(&plane(), ordinary_bar(), 0, 1);
}

#[test]
fn bar_fd_pole_0_axis_2() {
    check_bar_fd(&plane(), ordinary_bar(), 0, 2);
}

#[test]
fn bar_fd_pole_1_axis_0() {
    check_bar_fd(&plane(), ordinary_bar(), 1, 0);
}

#[test]
fn bar_fd_pole_1_axis_1() {
    check_bar_fd(&plane(), ordinary_bar(), 1, 1);
}

#[test]
fn bar_fd_pole_1_axis_2() {
    check_bar_fd(&plane(), ordinary_bar(), 1, 2);
}

#[test]
fn bar_fd_pole_2_axis_0() {
    check_bar_fd(&plane(), ordinary_bar(), 2, 0);
}

#[test]
fn bar_fd_pole_2_axis_1() {
    check_bar_fd(&plane(), ordinary_bar(), 2, 1);
}

#[test]
fn bar_fd_pole_2_axis_2() {
    check_bar_fd(&plane(), ordinary_bar(), 2, 2);
}

#[test]
fn bar_endpoint_rejected() {
    let t = bar_target([-1.0, 2.0, 2.0], [-1.0, 3.0, 2.0], [3.0, 1.0, 2.0]);
    assert_eq!(light_bar_jacobian(&plane(), &t), Err(Error::Singular));
}

#[test]
fn bar_origin_rejected() {
    let t = bar_target([3.0, 0.0, -2.0], [3.0, 2.0, -2.0], [3.0, 1.0, 2.0]);
    assert_eq!(light_bar_jacobian(&plane(), &t), Err(Error::Singular));
}

#[test]
fn bar_parallel_rejected() {
    let t = bar_target([-1.0, 1.0, 2.0], [-2.0, 1.0, 3.0], [3.0, 1.0, 2.0]);
    assert_eq!(light_bar_jacobian(&plane(), &t), Err(Error::Singular));
}

#[test]
fn doc_initial_revision() {
    let d = document();
    assert_eq!(d.revision(), 0);
    assert_eq!(d.surface(), &patch(&[]));
}

#[test]
fn doc_preview_immutable() {
    let d = document();
    let _p = d.preview(&desired(), &edit()).unwrap();
    assert_eq!(d.surface(), &patch(&[]));
    assert_eq!(d.revision(), 0);
}

#[test]
fn doc_commit_matches_preview() {
    let mut d = document();
    let p = d.preview(&desired(), &edit()).unwrap();
    let expected = p.preview().surface.clone();
    d.commit(p).unwrap();
    assert_eq!(d.surface(), &expected);
    assert_eq!(d.revision(), 1);
}

#[test]
fn doc_stale_rejected() {
    let mut d = document();
    let a = d.preview(&desired(), &edit()).unwrap();
    let b = d.preview(&desired(), &edit()).unwrap();
    d.commit(a).unwrap();
    let old = d.surface().clone();
    assert_eq!(d.commit(b), Err(Error::StaleProposal));
    assert_eq!(d.surface(), &old);
    assert_eq!(d.revision(), 1);
}

#[test]
fn doc_cross_identity_rejected() {
    let a = document();
    let mut b = document();
    let p = a.preview(&desired(), &edit()).unwrap();
    assert_eq!(b.commit(p), Err(Error::StaleProposal));
    assert_eq!(b.revision(), 0);
}

#[test]
fn doc_undo_exact() {
    let mut d = document();
    let p = d.preview(&desired(), &edit()).unwrap();
    d.commit(p).unwrap();
    d.undo().unwrap();
    assert_eq!(d.surface(), &patch(&[]));
    assert_eq!(d.revision(), 2);
}

#[test]
fn doc_redo_exact() {
    let mut d = document();
    let p = d.preview(&desired(), &edit()).unwrap();
    d.commit(p).unwrap();
    let old = d.surface().clone();
    d.undo().unwrap();
    d.redo().unwrap();
    assert_eq!(d.surface(), &old);
    assert_eq!(d.revision(), 3);
}

#[test]
fn doc_empty_undo_rejected() {
    let mut d = document();
    assert!(d.undo().is_err());
    assert_eq!(d.revision(), 0);
}

#[test]
fn doc_empty_redo_rejected() {
    let mut d = document();
    assert!(d.redo().is_err());
    assert_eq!(d.revision(), 0);
}

#[test]
fn doc_noop_commit_rejected() {
    let mut d = document();
    let p = d.preview(&targets(d.surface()), &edit()).unwrap();
    assert!(d.commit(p).is_err());
    assert_eq!(d.revision(), 0);
}

#[test]
fn doc_invalid_preview_no_mutation() {
    let d = document();
    let mut e = edit();
    e.variables.clear();
    assert!(d.preview(&desired(), &e).is_err());
    assert_eq!(d.surface(), &patch(&[]));
}

#[test]
fn doc_undo_invalidates_pending() {
    let mut d = document();
    let p = d.preview(&desired(), &edit()).unwrap();
    d.commit(p).unwrap();
    let q = d.preview(&targets(&patch(&[])), &edit()).unwrap();
    d.undo().unwrap();
    assert_eq!(d.commit(q), Err(Error::StaleProposal));
}

#[test]
fn doc_redo_invalidated_by_new_commit() {
    let mut d = document();
    let p = d.preview(&desired(), &edit()).unwrap();
    d.commit(p).unwrap();
    d.undo().unwrap();
    let q = d
        .preview(&targets(&patch(&[(5, 2, 0.1)])), &edit())
        .unwrap();
    d.commit(q).unwrap();
    assert!(d.redo().is_err());
}

#[test]
fn doc_redo_invalidates_pending() {
    let mut d = document();
    let p = d.preview(&desired(), &edit()).unwrap();
    d.commit(p).unwrap();
    d.undo().unwrap();
    let q = d.preview(&desired(), &edit()).unwrap();
    d.redo().unwrap();
    assert_eq!(d.commit(q), Err(Error::StaleProposal));
}
