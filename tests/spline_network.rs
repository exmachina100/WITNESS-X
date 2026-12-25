use witness_x::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::spline_network::SplineNetwork;
use witness_x::Error;

fn greville(axis: &Axis, i: usize) -> f64 {
    let p = axis.degree();
    axis.knots()[i + 1..=i + p].iter().sum::<f64>() / p as f64
}

fn surface(right: bool, mismatch: bool, rational: bool) -> Surface {
    let (u, v, start, width) = if right {
        (
            Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            Axis::new(
                2,
                vec![
                    2.0,
                    2.0,
                    2.0,
                    if mismatch { 3.2 } else { 3.0 },
                    5.0,
                    6.0,
                    6.0,
                    6.0,
                ],
            )
            .unwrap(),
            100.0,
            200.0,
        )
    } else {
        (
            Axis::new(2, vec![2.0, 2.0, 2.0, 3.0, 5.0, 5.0, 5.0]).unwrap(),
            Axis::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.75, 1.0, 1.0, 1.0]).unwrap(),
            0.0,
            100.0,
        )
    };
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..v.pole_count() {
        let t = (greville(&v, j) - v0) / (v1 - v0);
        let index = if right { v.pole_count() - 1 - j } else { j };
        for i in 0..u.pole_count() {
            poles.push([
                start + width * (greville(&u, i) - u0) / (u1 - u0),
                120.0 * if right { 1.0 - t } else { t },
                0.0,
            ]);
            weights.push(if rational {
                [1.0, 0.8, 0.6, 0.9, 1.0][index]
            } else {
                1.0
            });
        }
    }
    Surface::new(u, v, poles, weights).unwrap()
}

fn seam() -> Seam {
    Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: true,
        order: 2,
        widths: [100.0, 200.0],
    }
}

#[test]
fn multispan_rational_edit_preserves_native_bases_and_seam() {
    let originals = vec![surface(false, false, true), surface(true, false, true)];
    let n = SplineNetwork::new(originals.clone(), vec![seam()]).unwrap();
    let mut edits = Vec::new();
    for (patch, s) in originals.iter().enumerate() {
        let (u, v) = s.axes();
        for j in 0..v.pole_count() {
            for i in 0..u.pole_count() {
                if j == 0
                    || j == v.pole_count() - 1
                    || (patch == 0 && i == 0)
                    || (patch == 1 && i == u.pole_count() - 1)
                {
                    edits.push(Edit::Pole {
                        patch,
                        u: i,
                        v: j,
                        target: s.poles()[j * u.pole_count() + i],
                    });
                }
            }
        }
    }
    let mut target = originals[0].jet(5.0, 0.45).unwrap()[0][0];
    target[2] += 8.0;
    edits.push(Edit::Point {
        patch: 0,
        uv: [5.0, 0.45],
        target,
    });
    let candidate = n.propose(&edits).unwrap();
    assert_eq!(n.surfaces(), originals);
    assert!(candidate.max_edit_residual <= 1e-8);
    assert!(candidate.max_seam_residual <= 1e-8);
    assert!(candidate.surfaces[1].jet(0.15, 4.2).unwrap()[0][0][2] > 0.1);
    for (a, b) in originals.iter().zip(&candidate.surfaces) {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
    }
    for t in [0.0, 0.1, 0.25, 0.45, 0.75, 0.9, 1.0] {
        let a = candidate.surfaces[0].jet(5.0, t).unwrap();
        let b = candidate.surfaces[1].jet(0.0, 6.0 - 4.0 * t).unwrap();
        for k in 0..=2 {
            for xyz in 0..3 {
                let d = a[k][0][xyz] * (3.0_f64 / 100.0).powi(k as i32)
                    - b[k][0][xyz] * (1.0_f64 / 200.0).powi(k as i32);
                assert!(d.abs() < 1e-8, "seam mismatch {d}");
            }
        }
    }
}

#[test]
fn incompatible_along_edge_basis_or_denominator_is_rejected() {
    let a = surface(false, false, true);
    assert!(matches!(
        SplineNetwork::new(vec![a.clone(), surface(true, true, true)], vec![seam()]),
        Err(NetworkError::Unsupported)
    ));
    assert!(matches!(
        SplineNetwork::new(vec![a, surface(true, false, false)], vec![seam()]),
        Err(NetworkError::Unsupported)
    ));
}

#[test]
fn invalid_native_domain_and_singular_geometry_are_rejected() {
    let a = surface(false, false, false);
    let n = SplineNetwork::new(vec![a.clone()], vec![]).unwrap();
    assert!(matches!(
        n.propose(&[Edit::Point {
            patch: 0,
            uv: [0.5, 0.5],
            target: [0.0; 3]
        }]),
        Err(NetworkError::Geometry(Error::InvalidInput))
    ));
    let (u, v) = a.axes();
    let singular = Surface::new(
        u.clone(),
        v.clone(),
        vec![[0.0; 3]; a.poles().len()],
        a.weights().to_vec(),
    )
    .unwrap();
    let n = SplineNetwork::new(vec![singular], vec![]).unwrap();
    assert!(matches!(n.propose(&[]), Err(NetworkError::Validation)));
}
