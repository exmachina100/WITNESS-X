use witness_x::nurbs::{Axis, Surface};

#[test]
fn polynomial_basis_has_exact_zero_above_axis_degree() {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0; 3],
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 10.0, 1.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    for i in 1..100 {
        let u = (i as f64 * 0.013).sin().abs();
        let v = (i as f64 * 0.017).cos().abs();
        let jet = s.jet(u, v).unwrap();
        let sensitivity = s.pole_sensitivities(u, v).unwrap();
        for (a, row) in jet.iter().enumerate() {
            for (b, value) in row.iter().enumerate().take(4 - a) {
                if a > 1 || b > 1 {
                    assert_eq!(*value, [0.0; 3]);
                    for p in &sensitivity {
                        assert_eq!(p.jet[a][b], 0.0);
                    }
                }
            }
        }
    }
}
