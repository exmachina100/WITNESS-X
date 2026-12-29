use witness_x::nurbs::{Axis, Surface};
use witness_x::photon::{evaluate_reflection_sample, reflected_direction, sample_reflection_grid};

fn cylinder() -> Surface {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    Surface::new(
        u,
        v,
        vec![
            [100.0, 0.0, 0.0],
            [100.0, 100.0, 0.0],
            [0.0, 100.0, 0.0],
            [100.0, 0.0, 250.0],
            [100.0, 100.0, 250.0],
            [0.0, 100.0, 250.0],
        ],
        vec![1.0, w, 1.0, 1.0, w, 1.0],
    )
    .unwrap()
}

fn norm(p: [f64; 3]) -> f64 {
    p[0].hypot(p[1]).hypot(p[2])
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(std::array::from_fn(|k| a[k] - b[k]))
}

#[test]
fn exact_rational_cylinder_has_radial_normals() {
    let s = cylinder();
    let samples =
        sample_reflection_grid(&s, [350.0, 150.0, 500.0], [400.0, 400.0, 300.0], [33, 9]).unwrap();
    for p in samples {
        let [x, y, z] = p.point_mm;
        assert!((x.hypot(y) - 100.0).abs() <= 1e-10);
        assert!((z - 250.0 * p.uv[1]).abs() <= 1e-10);
        assert!(distance(p.normal, [x / 100.0, y / 100.0, 0.0]) <= 1e-12);
        for direction in [p.normal, p.incident, p.reflected, p.view] {
            assert!((norm(direction) - 1.0).abs() <= 1e-12);
        }
        // Independent reflection reference: tangential component unchanged;
        // radial component reversed and axial component unchanged.
        let radial = [x / 100.0, y / 100.0, 0.0];
        let projection = p.incident[0] * radial[0] + p.incident[1] * radial[1];
        let expected = [
            p.incident[0] - 2.0 * projection * radial[0],
            p.incident[1] - 2.0 * projection * radial[1],
            p.incident[2],
        ];
        assert!(distance(p.reflected, expected) <= 1e-12);
    }
}

#[test]
fn rational_cylinder_known_specular_match() {
    let s = cylinder();
    let n = std::f64::consts::FRAC_1_SQRT_2;
    let p = evaluate_reflection_sample(
        &s,
        [0.5, 0.5],
        [300.0 * n, 300.0 * n, 25.0],
        [300.0 * n, 300.0 * n, 225.0],
    )
    .unwrap();
    assert!(distance(p.point_mm, [100.0 * n, 100.0 * n, 125.0]) <= 1e-10);
    assert!(distance(p.normal, [n, n, 0.0]) <= 1e-12);
    assert!(p.residual <= 1e-12);
}

#[test]
fn extreme_finite_ray_scaling_is_invariant() {
    let ordinary = reflected_direction([1.0, 2.0, -3.0], [0.0, 0.0, 1.0]).unwrap();
    let huge = reflected_direction([1e300, 2e300, -3e300], [0.0, 0.0, 1e300]).unwrap();
    let tiny = reflected_direction([1e-300, 2e-300, -3e-300], [0.0, 0.0, 1e-300]).unwrap();
    assert!(distance(ordinary, huge) <= 1e-12);
    assert!(distance(ordinary, tiny) <= 1e-12);
}
