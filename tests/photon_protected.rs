use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{
    evaluate_reflection_sample, preview_protected_pole, OpticalTarget, ProtectedPoleEdit,
};
use witness_x::Error;

fn patch(axis: Axis, index: usize, crown: f64) -> Surface {
    let n = axis.pole_count();
    let poles = (0..n * n)
        .map(|i| {
            [
                (i % n) as f64,
                (i / n) as f64,
                if i == index { crown } else { 0.0 },
            ]
        })
        .collect();
    Surface::new(axis.clone(), axis, poles, vec![1.0; n * n]).unwrap()
}

fn bezier(degree: usize) -> Axis {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    Axis::new(degree, knots).unwrap()
}

fn target(surface: &Surface, uv: [f64; 2]) -> OpticalTarget {
    let light = [1.0, 1.0, 10.0];
    let r = evaluate_reflection_sample(surface, uv, light, [1.0, 1.0, 15.0]).unwrap();
    let camera = std::array::from_fn(|k| r.point_mm[k] + 10.0 * r.reflected[k]);
    OpticalTarget::new(uv, light, camera, 1.0).unwrap()
}

fn request(index: usize, order: usize) -> ProtectedPoleEdit {
    ProtectedPoleEdit {
        pole_index: index,
        axis: 2,
        max_displacement_mm: 0.5,
        boundary_order: order,
        hardpoints: vec![],
    }
}

#[test]
fn deep_interior_pole_preserves_boundary_jets_through_order_three() {
    let a = bezier(8);
    let s = patch(a.clone(), 40, 0.0);
    let desired = patch(a, 40, 0.3);
    let t = target(&desired, [0.35, 0.5]);
    let p = preview_protected_pole(&s, &[t], &request(40, 3)).unwrap();
    assert!(p.after.rms_chord < 0.05 * p.before.rms_chord);
    for i in 0..=20 {
        let t = i as f64 / 20.0;
        for [u, v] in [[0.0, t], [1.0, t], [t, 0.0], [t, 1.0]] {
            let a = s.jet(u, v).unwrap();
            let b = p.surface.jet(u, v).unwrap();
            for (du, row) in a.iter().enumerate() {
                for (dv, point) in row.iter().enumerate().take(4 - du) {
                    for (x, y) in point.iter().zip(b[du][dv]) {
                        assert!((x - y).abs() <= 1e-7);
                    }
                }
            }
        }
    }
}

#[test]
fn insufficient_boundary_support_is_rejected() {
    let a = bezier(2);
    let s = patch(a.clone(), 4, 0.0);
    let t = target(&patch(a, 4, 0.3), [0.25, 0.5]);
    assert_eq!(
        preview_protected_pole(&s, &[t], &request(4, 1)),
        Err(Error::ConstraintViolation)
    );
}

#[test]
fn unsupported_boundary_order_is_rejected() {
    let s = patch(bezier(2), 4, 0.0);
    let t = target(&s, [0.25, 0.5]);
    assert_eq!(
        preview_protected_pole(&s, &[t], &request(4, 4)),
        Err(Error::InvalidInput)
    );
}

#[test]
fn hardpoint_outside_basis_support_is_preserved() {
    let a = Axis::new(2, vec![0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0]).unwrap();
    let s = patch(a.clone(), 24, 0.0);
    let t = target(&patch(a, 24, 0.3), [0.45, 0.5]);
    let mut edit = request(24, 1);
    edit.hardpoints = vec![[0.1, 0.5], [0.9, 0.5], [0.5, 0.1]];
    let p = preview_protected_pole(&s, &[t], &edit).unwrap();
    assert!(p.after.rms_chord < p.before.rms_chord);
    for uv in edit.hardpoints {
        assert_eq!(
            s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0],
            p.surface.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
        );
    }
}

#[test]
fn hardpoint_inside_pole_support_is_rejected() {
    let s = patch(bezier(2), 4, 0.0);
    let t = target(&s, [0.25, 0.5]);
    let mut edit = request(4, 0);
    edit.hardpoints = vec![[0.5, 0.5]];
    assert_eq!(
        preview_protected_pole(&s, &[t], &edit),
        Err(Error::ConstraintViolation)
    );
}

#[test]
fn boundary_hardpoint_is_allowed() {
    let a = bezier(2);
    let s = patch(a.clone(), 4, 0.0);
    let t = target(&patch(a, 4, 0.3), [0.25, 0.5]);
    let mut edit = request(4, 0);
    edit.hardpoints = vec![[0.0, 0.5], [1.0, 0.5]];
    assert!(preview_protected_pole(&s, &[t], &edit).is_ok());
}

#[test]
fn invalid_hardpoint_is_rejected() {
    let s = patch(bezier(2), 4, 0.0);
    let t = target(&s, [0.25, 0.5]);
    for uv in [[f64::NAN, 0.5], [-0.1, 0.5], [0.5, 1.1]] {
        let mut edit = request(4, 0);
        edit.hardpoints = vec![uv];
        assert_eq!(
            preview_protected_pole(&s, &[t], &edit),
            Err(Error::InvalidInput)
        );
    }
}
