use witness_x::energy::{surface_energy, surface_energy_gradient};
use witness_x::nurbs::{Axis, Surface};

fn fixture() -> Surface {
    let u = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(2, vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..v.pole_count() {
        for i in 0..u.pole_count() {
            poles.push([
                25.0 * i as f64,
                40.0 * j as f64,
                8.0 * (i as f64 + j as f64).sin(),
            ]);
            weights.push(0.8 + 0.02 * (i + j) as f64);
        }
    }
    Surface::new(u, v, poles, weights).unwrap()
}

#[test]
fn local_jet_chain_rule_matches_independent_pole_difference() {
    let s = fixture();
    let length = 10.0;
    let g = surface_energy_gradient(&s, 1, length).unwrap();
    assert_eq!(g.len(), s.poles().len());
    let value = |poles| {
        let t = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            poles,
            s.weights().to_vec(),
        )
        .unwrap();
        let e = surface_energy(&t, 1).unwrap();
        e.bending + length * length * e.variation
    };
    for i in [0, 4, 7, 14] {
        for axis in 0..3 {
            let mut a = s.poles().to_vec();
            let mut b = a.clone();
            a[i][axis] += 0.001;
            b[i][axis] -= 0.001;
            let expected = (value(a) - value(b)) / 0.002;
            assert!(
                (g[i][axis] - expected).abs() <= 1e-6 * expected.abs().max(1.0),
                "{} != {expected}",
                g[i][axis]
            );
        }
    }
    for axis in 0..3 {
        let sum: f64 = g.iter().map(|p| p[axis]).sum();
        assert!(sum.abs() < 1e-7);
    }
}

#[test]
fn flat_surface_has_zero_energy_gradient_and_invalid_options_fail() {
    let s = fixture();
    let poles = s.poles().iter().map(|p| [p[0], p[1], 0.0]).collect();
    let p = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )
    .unwrap();
    assert!(surface_energy_gradient(&p, 1, 10.0)
        .unwrap()
        .iter()
        .flatten()
        .all(|x| x.abs() < 1e-8));
    assert!(surface_energy_gradient(&p, 0, 10.0).is_err());
    assert!(surface_energy_gradient(&p, 1, f64::NAN).is_err());
}
