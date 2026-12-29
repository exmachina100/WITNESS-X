use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{
    preview_projected_optics, LightBar, LightBarTarget, MultiPoleEdit, OpticalTarget, PoleVariable,
    ProjectedTarget,
};

fn fixture(rational: bool, delta: f64) -> Surface {
    let a = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut weights = vec![1.0; 16];
    if rational {
        weights[5] = 0.8;
        weights[10] = 0.6;
    }
    let mut poles: Vec<_> = (0..16)
        .map(|i| [(i % 4) as f64, (i / 4) as f64, 0.0])
        .collect();
    poles[5][2] = delta;
    poles[10][2] = -delta * weights[5] / weights[10];
    Surface::new(a.clone(), a, poles, weights).unwrap()
}

fn unit(p: [f64; 3]) -> [f64; 3] {
    let n = p[0].hypot(p[1]).hypot(p[2]);
    p.map(|x| x / n)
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

fn targets(s: &Surface, bars: bool, mixed: bool, shift: f64) -> Vec<ProjectedTarget> {
    let camera = [1.2, 1.1, 6.0];
    [
        [0.25 + shift, 0.35],
        [0.7, 0.3],
        [0.35, 0.75 - shift],
        [0.75, 0.7],
    ]
    .into_iter()
    .enumerate()
    .map(|(i, uv)| {
        let (p, d) = ray(s, uv, camera);
        let light: [f64; 3] = std::array::from_fn(|k| p[k] + 5.0 * d[k]);
        if bars && (!mixed || i % 2 == 0) {
            let mut start = light;
            let mut end = light;
            start[1] -= 2.0;
            end[1] += 3.0;
            ProjectedTarget::Bar(
                LightBarTarget::new(
                    uv,
                    camera,
                    LightBar::new(start, end).unwrap(),
                    0.4,
                    2.0,
                    1.0 + i as f64,
                )
                .unwrap(),
            )
        } else {
            ProjectedTarget::Point(OpticalTarget::new(uv, light, camera, 1.0 + i as f64).unwrap())
        }
    })
    .collect()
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
        hardpoints: vec![[0.5, 0.5]],
    }
}

fn recovery(rational: bool, delta: f64, bars: bool, mixed: bool, shift: f64) {
    let original = fixture(rational, 0.0);
    let desired = fixture(rational, delta);
    let t = targets(&desired, bars, mixed, shift);
    let e = edit();
    let p = preview_projected_optics(&original, &t, &e).unwrap();
    assert!(p.after_rms <= p.before_rms * 0.05, "{p:?}");
    assert!((p.displacements_mm[0] - delta).abs() < 1e-5);
    assert!(p.max_hardpoint_error_mm <= 1e-8);
    assert_eq!(p.surface.axes(), original.axes());
    assert_eq!(p.surface.weights(), original.weights());
    for i in 0..16 {
        if i != 5 && i != 10 {
            assert_eq!(p.surface.poles()[i], original.poles()[i]);
        }
    }
    let a = original.jet(0.5, 0.5).unwrap()[0][0];
    let b = p.surface.jet(0.5, 0.5).unwrap()[0][0];
    assert!((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]) <= 1e-8);
    assert_eq!(original, fixture(rational, 0.0));
}

#[test]
fn hardpoint_recovery_1() {
    recovery(false, 0.015, false, false, 0.00);
}

#[test]
fn hardpoint_recovery_2() {
    recovery(false, -0.030, false, false, 0.01);
}

#[test]
fn hardpoint_recovery_3() {
    recovery(false, 0.045, false, false, 0.02);
}

#[test]
fn hardpoint_recovery_4() {
    recovery(false, -0.060, false, false, 0.03);
}

#[test]
fn hardpoint_recovery_5() {
    recovery(false, 0.075, false, false, 0.04);
}

#[test]
fn hardpoint_recovery_6() {
    recovery(false, -0.090, false, false, 0.00);
}

#[test]
fn hardpoint_recovery_7() {
    recovery(false, 0.105, false, false, 0.01);
}

#[test]
fn hardpoint_recovery_8() {
    recovery(false, -0.120, false, false, 0.02);
}

#[test]
fn hardpoint_recovery_9() {
    recovery(false, 0.135, false, false, 0.03);
}

#[test]
fn hardpoint_recovery_10() {
    recovery(false, -0.150, false, false, 0.04);
}

#[test]
fn hardpoint_recovery_11() {
    recovery(true, 0.015, false, false, 0.00);
}

#[test]
fn hardpoint_recovery_12() {
    recovery(true, -0.030, false, false, 0.01);
}

#[test]
fn hardpoint_recovery_13() {
    recovery(true, 0.045, false, false, 0.02);
}

#[test]
fn hardpoint_recovery_14() {
    recovery(true, -0.060, false, false, 0.03);
}

#[test]
fn hardpoint_recovery_15() {
    recovery(true, 0.075, false, false, 0.04);
}

#[test]
fn hardpoint_recovery_16() {
    recovery(true, -0.090, false, false, 0.00);
}

#[test]
fn hardpoint_recovery_17() {
    recovery(true, 0.105, false, false, 0.01);
}

#[test]
fn hardpoint_recovery_18() {
    recovery(true, -0.120, false, false, 0.02);
}

#[test]
fn hardpoint_recovery_19() {
    recovery(true, 0.135, false, false, 0.03);
}

#[test]
fn hardpoint_recovery_20() {
    recovery(true, -0.150, false, false, 0.04);
}

#[test]
fn bar_recovery_1() {
    recovery(false, 0.025, true, true, 0.00);
}

#[test]
fn bar_recovery_2() {
    recovery(false, -0.050, true, false, 0.01);
}

#[test]
fn bar_recovery_3() {
    recovery(false, 0.075, true, false, 0.02);
}

#[test]
fn bar_recovery_4() {
    recovery(false, -0.100, true, true, 0.03);
}

#[test]
fn bar_recovery_5() {
    recovery(false, 0.125, true, false, 0.00);
}

#[test]
fn bar_recovery_6() {
    recovery(false, -0.150, true, false, 0.01);
}

#[test]
fn bar_recovery_7() {
    recovery(true, 0.025, true, true, 0.02);
}

#[test]
fn bar_recovery_8() {
    recovery(true, -0.050, true, false, 0.03);
}

#[test]
fn bar_recovery_9() {
    recovery(true, 0.075, true, false, 0.00);
}

#[test]
fn bar_recovery_10() {
    recovery(true, -0.100, true, true, 0.01);
}

#[test]
fn bar_recovery_11() {
    recovery(true, 0.125, true, false, 0.02);
}

#[test]
fn bar_recovery_12() {
    recovery(true, -0.150, true, false, 0.03);
}

#[test]
fn projected_empty_targets() {
    let s = fixture(false, 0.0);
    assert!(preview_projected_optics(&s, &[], &edit()).is_err());
}

#[test]
fn projected_duplicate_variable() {
    let s = fixture(false, 0.0);
    let mut e = edit();
    e.variables.push(e.variables[0]);
    assert!(
        preview_projected_optics(&s, &targets(&fixture(false, 0.1), false, false, 0.0), &e)
            .is_err()
    );
}

#[test]
fn projected_fully_locked() {
    let s = fixture(false, 0.0);
    let mut e = edit();
    e.variables.pop();
    assert!(
        preview_projected_optics(&s, &targets(&fixture(false, 0.1), false, false, 0.0), &e)
            .is_err()
    );
}

#[test]
fn projected_invalid_hardpoint() {
    let s = fixture(false, 0.0);
    let mut e = edit();
    e.hardpoints.push([f64::NAN, 0.5]);
    assert!(
        preview_projected_optics(&s, &targets(&fixture(false, 0.1), false, false, 0.0), &e)
            .is_err()
    );
}

#[test]
fn projected_boundary_lock() {
    let s = fixture(false, 0.0);
    let mut e = edit();
    e.boundary_order = 1;
    assert!(
        preview_projected_optics(&s, &targets(&fixture(false, 0.1), false, false, 0.0), &e)
            .is_err()
    );
}

#[test]
fn projected_bad_bound() {
    let s = fixture(false, 0.0);
    let mut e = edit();
    e.variables[0].max_displacement_mm = 0.0;
    assert!(
        preview_projected_optics(&s, &targets(&fixture(false, 0.1), false, false, 0.0), &e)
            .is_err()
    );
}

#[test]
fn projected_bar_endpoint() {
    let s = fixture(false, 0.0);
    let b = LightBar::new([1.5, 100.0, 5.0], [1.5, 101.0, 5.0]).unwrap();
    let t = ProjectedTarget::Bar(
        LightBarTarget::new([0.5, 0.5], [1.5, 1.5, 5.0], b, 0.5, 1.0, 1.0).unwrap(),
    );
    assert!(preview_projected_optics(&s, &[t], &edit()).is_err());
}

#[test]
fn projected_bound_is_hard() {
    let s = fixture(true, 0.0);
    let mut e = edit();
    for v in &mut e.variables {
        v.max_displacement_mm = 0.03;
    }
    let p =
        preview_projected_optics(&s, &targets(&fixture(true, 0.2), false, false, 0.0), &e).unwrap();
    assert!(p.displacements_mm.iter().all(|d| d.abs() <= 0.03));
    assert!(p.after_rms < p.before_rms);
    assert!(p.max_hardpoint_error_mm <= 1e-8);
}
