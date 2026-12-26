use witness_x::differential::certify_projected_normal;
use witness_x::nurbs::{Axis, Surface};

fn graph(folded: bool) -> Surface {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(2, vec![2.0, 2.0, 2.0, 4.0, 4.0, 4.0]).unwrap();
    let mut poles = Vec::new();
    let xs = [0.0, 15.0, 65.0, 100.0];
    for j in 0..3 {
        for (i, &x) in xs.iter().enumerate() {
            let x = if folded && i == 2 { -10.0 } else { x };
            poles.push([x, 40.0 * j as f64, 3.0 * (i as f64 - j as f64).powi(2)]);
        }
    }
    Surface::new(u, v, poles, vec![1.0; 12]).unwrap()
}

#[test]
fn projected_normal_lower_bound_holds_on_nonuniform_polynomial_support() {
    let s = graph(false);
    let c = certify_projected_normal(&s, [0.0, 0.0, 2.0]).unwrap();
    assert!(c.lower_bound > 3999.9);
    assert!(c.pairs > 0);
    for i in 0..=60 {
        for j in 0..=40 {
            let a = s.jet(i as f64 / 60.0, 2.0 + 2.0 * j as f64 / 40.0).unwrap();
            let u = a[1][0];
            let v = a[0][1];
            assert!(u[0] * v[1] - u[1] * v[0] >= c.lower_bound - 1e-8);
        }
    }
}

#[test]
fn uncertified_folded_wrong_orientation_and_rational_surfaces_fail() {
    let s = graph(false);
    assert!(certify_projected_normal(&graph(true), [0.0, 0.0, 1.0]).is_err());
    assert!(certify_projected_normal(&s, [0.0, 0.0, -1.0]).is_err());
    assert!(certify_projected_normal(&s, [0.0; 3]).is_err());
    let mut weights = vec![1.0; 12];
    weights[3] = 0.8;
    let s = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles().to_vec(),
        weights,
    )
    .unwrap();
    assert!(certify_projected_normal(&s, [0.0, 0.0, 1.0]).is_err());
}
