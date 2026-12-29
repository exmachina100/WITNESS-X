use witness_x::{
    boundary::{fill_n_sided, smooth_corner_fan},
    nurbs::{Axis, IsoCurve},
};
fn loop_edges(n: usize, scale: f64, bulge: f64) -> Vec<IsoCurve> {
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v: Vec<_> = (0..n)
        .map(|i| {
            let t = 2. * std::f64::consts::PI * i as f64 / n as f64;
            [10. * scale * t.cos(), 10. * scale * t.sin(), 0.]
        })
        .collect();
    (0..n)
        .map(|i| {
            let p = v[i];
            let q = v[(i + 1) % n];
            let m = [
                (p[0] + q[0]) * 0.5,
                (p[1] + q[1]) * 0.5,
                bulge * (1. + i as f64 * 0.1),
            ];
            IsoCurve::new(a.clone(), vec![p, m, q], vec![1.; 3]).unwrap()
        })
        .collect()
}
fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-8),
        "{a:?} {b:?}"
    );
}
#[test]
fn smooth_internal_g1_seams_preserve_original_outer_boundary() {
    for n in [4, 5, 6, 8] {
        let e = loop_edges(n, 1., 0.2);
        let base = fill_n_sided(&e, [0., 0., 1.]).unwrap();
        let snapshot = base.clone();
        let s = smooth_corner_fan(&base, 1, [0., 0., 1.]).unwrap();
        assert_eq!(base, snapshot);
        assert!(s.max_boundary_gap_mm <= 1e-8);
        assert!(s.max_normal_angle_deg <= 0.1);
        assert_eq!(s.patches.len(), n);
        for i in 0..n {
            let p = &s.patches[i].surface;
            let old = &base.patches[i].surface;
            let [a, b] = p.axes().0.domain();
            let [c, d] = p.axes().1.domain();
            for j in 0..=20 {
                let t = j as f64 / 20.;
                for uv in [[a + (b - a) * t, c], [a, c + (d - c) * t]] {
                    near(
                        p.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0],
                        old.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0],
                    );
                }
            }
            near(p.jet_ordered(b, d, 0).unwrap()[0][0], base.center_mm);
        }
    }
}
#[test]
fn planar_g2_fan_and_invalid_requests() {
    let e = loop_edges(5, 1., 0.);
    let base = fill_n_sided(&e, [0., 0., 1.]).unwrap();
    let s = smooth_corner_fan(&base, 2, [0., 0., 1.]).unwrap();
    assert!(s.max_shape_operator_gap.unwrap() <= 1e-7);
    assert!(s.max_normal_angle_deg <= 0.1);
    assert!(smooth_corner_fan(&base, 0, [0., 0., 1.]).is_err());
    assert!(smooth_corner_fan(&base, 1, [0., 0., -1.]).is_err());
}

#[test]
fn forty_nonplanar_g1_fans_remove_measured_crease() {
    for n in [3, 4, 5, 6, 8] {
        for k in 0..8 {
            let e = loop_edges(n, 1. + 0.1 * k as f64, 0.1 + 0.03 * k as f64);
            let base = fill_n_sided(&e, [0., 0., 1.]).unwrap();
            let s = smooth_corner_fan(&base, 1, [0., 0., 1.])
                .unwrap_or_else(|e| panic!("n={n},k={k} {e:?}"));
            assert!(s.worst_input_normal_angle_deg > 0.01);
            assert!(s.max_normal_angle_deg <= 0.1);
            assert!(s.max_normal_angle_deg < s.worst_input_normal_angle_deg * 0.01);
            assert!(s.max_boundary_gap_mm <= 1e-8 && s.max_seam_position_gap_mm <= 1e-8);
        }
    }
}

#[test]
fn nonplanar_g2_fan_when_constraints_are_feasible() {
    let e = loop_edges(4, 1., 0.12);
    let base = fill_n_sided(&e, [0., 0., 1.]).unwrap();
    let s = smooth_corner_fan(&base, 2, [0., 0., 1.]).unwrap();
    assert!(s.worst_input_normal_angle_deg > 0.01);
    assert!(s.max_shape_operator_gap.unwrap() <= 1e-7);
    assert!(s.max_normal_angle_deg <= 0.1);
    assert!(s.max_boundary_gap_mm <= 1e-8);
}

#[test]
fn forty_nonplanar_g2_fans_and_infeasible_three_way_rejection() {
    for n in [4, 5, 6, 8] {
        for k in 0..10 {
            let e = loop_edges(n, 1. + 0.08 * k as f64, 0.08 + 0.01 * k as f64);
            let base = fill_n_sided(&e, [0., 0., 1.]).unwrap();
            let s = smooth_corner_fan(&base, 2, [0., 0., 1.])
                .unwrap_or_else(|e| panic!("n={n},k={k} {e:?}"));
            assert!(s.max_normal_angle_deg <= 0.1);
            assert!(s.max_shape_operator_gap.unwrap() <= 1e-7);
            assert!(s.max_boundary_gap_mm <= 1e-8 && s.max_seam_position_gap_mm <= 1e-8);
        }
    }
    let e = loop_edges(3, 1., 0.12);
    let base = fill_n_sided(&e, [0., 0., 1.]).unwrap();
    let copy = base.clone();
    assert!(smooth_corner_fan(&base, 2, [0., 0., 1.]).is_err());
    assert_eq!(base, copy);
    assert!(smooth_corner_fan(&base, 1, [0., 0., 1.]).is_ok());
}
