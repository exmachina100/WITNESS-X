use witness_x::nurbs::{Axis, Surface};
use witness_x::{Error, Patch};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9, "{a} != {b}");
}

#[test]
fn nonuniform_quadratic_on_native_domains() {
    let k = vec![2.0, 2.0, 2.0, 2.4, 4.1, 5.0, 5.0, 5.0];
    let u = Axis::new(2, k.clone()).unwrap();
    let v = Axis::new(1, vec![-1.0, -1.0, 3.0, 3.0]).unwrap();
    let poles = [-1.0, 3.0]
        .into_iter()
        .flat_map(|y| {
            k.windows(4).map(move |w| {
                [(w[1] + w[2]) / 2.0, y, w[1] * w[2] + 2.0 * y]
            })
        })
        .collect::<Vec<_>>();
    let s = Surface::new(u, v, poles, vec![1.0; 10]).unwrap();
    for x in [2.0, 2.2, 2.4, 3.0, 4.1, 4.9, 5.0] {
        for y in [-1.0, 0.3, 3.0] {
            let j = s.jet(x, y).unwrap();
            close(j[0][0][0], x);
            close(j[0][0][1], y);
            close(j[0][0][2], x * x + 2.0 * y);
            close(j[1][0][2], 2.0 * x);
            close(j[2][0][2], 2.0);
            close(j[3][0][2], 0.0);
            close(j[0][1][2], 2.0);
            close(j[1][1][2], 0.0);
        }
    }
}

#[test]
fn rational_quarter_cylinder_is_exact() {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let poles = [0.0, 2.0]
        .into_iter()
        .flat_map(|z| [[1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z]])
        .collect();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let s = Surface::new(u, v, poles, vec![1.0, w, 1.0, 1.0, w, 1.0]).unwrap();
    for t in [0.0, 0.1, 0.5, 0.9, 1.0] {
        let j = s.jet(t, 0.25).unwrap();
        let [x, y, z] = j[0][0];
        let [dx, dy, _] = j[1][0];
        let [ddx, ddy, _] = j[2][0];
        let [dddx, dddy, _] = j[3][0];
        close(x * x + y * y, 1.0);
        close(z, 0.5);
        close(x * dx + y * dy, 0.0);
        close(dx * dx + dy * dy + x * ddx + y * ddy, 0.0);
        close(3.0 * (dx * ddx + dy * ddy) + x * dddx + y * dddy, 0.0);
        close(j[0][1][2], 2.0);
    }
}

#[test]
fn repeated_interior_knot_uses_explicit_right_hand_derivative() {
    let u = Axis::new(1, vec![0.0, 0.0, 0.3, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let poles = [0.0, 1.0]
        .into_iter()
        .flat_map(|y| [[0.0, y, 0.0], [1.0, y, 0.0], [1.0, y, 1.0]])
        .collect();
    let s = Surface::new(u, v, poles, vec![1.0; 6]).unwrap();
    let at = s.jet(0.3, 0.5).unwrap();
    close(at[0][0][0], 1.0);
    close(at[1][0][0], 0.0);
    close(at[1][0][2], 1.0 / 0.7);
    close(s.jet(0.29, 0.5).unwrap()[1][0][0], 1.0 / 0.3);
}

#[test]
fn general_evaluator_matches_legacy_bicubic() {
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| [u as f64, v as f64, (u * v) as f64])
    });
    let weights = std::array::from_fn(|v| {
        std::array::from_fn(|u| 1.0 + (u + v) as f64 / 4.0)
    });
    let p = Patch::new(poles, weights).unwrap();
    let axis = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        axis.clone(),
        axis,
        poles.into_iter().flatten().collect(),
        weights.into_iter().flatten().collect(),
    )
    .unwrap();
    for u in [0.0, 0.37, 1.0] {
        for v in [0.0, 0.62, 1.0] {
            let a = p.jet(u, v).unwrap();
            let b = s.jet(u, v).unwrap();
            for (ar, br) in a.iter().zip(b.iter()) {
                for (ap, bp) in ar.iter().zip(br.iter()) {
                    for (x, y) in ap.iter().zip(bp.iter()) {
                        close(*x, *y);
                    }
                }
            }
        }
    }
}

#[test]
fn malformed_input_and_outside_domain_are_rejected() {
    assert!(Axis::new(0, vec![0.0, 1.0]).is_err());
    assert!(Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0]).is_err());
    assert!(Axis::new(1, vec![0.0, 0.0, 0.8, 0.7, 1.0, 1.0]).is_err());
    assert!(Axis::new(1, vec![0.0, 0.0, f64::NAN, 1.0, 1.0]).is_err());
    assert!(Axis::new(1, vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0]).is_err());
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    assert!(Surface::new(a.clone(), a.clone(), vec![[0.0; 3]; 3], vec![1.0; 4]).is_err());
    assert!(Surface::new(a.clone(), a.clone(), vec![[0.0; 3]; 4], vec![0.0; 4]).is_err());
    let s = Surface::new(a.clone(), a, vec![[0.0; 3]; 4], vec![1.0; 4]).unwrap();
    assert_eq!(s.jet(-0.1, 0.5), Err(Error::InvalidInput));
    assert_eq!(s.jet(0.5, f64::NAN), Err(Error::InvalidInput));
}
