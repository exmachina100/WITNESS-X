use witness_x::differential::{compare, NormalAlignment};
use witness_x::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::spline_network::{SplineDocument, SplineNetwork, TransverseMap};

fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |v, i| v * (n - i) as f64 / (i + 1) as f64)
}

fn bernstein(power: &[f64], degree: usize, i: usize) -> f64 {
    power
        .iter()
        .enumerate()
        .take(i + 1)
        .map(|(k, p)| p * choose(i, k) / choose(degree, k))
        .sum()
}

fn surface(left: bool) -> Surface {
    // x-100 = -125t+10t^2+2t^3 on A (t=1-u), 100u on B.
    // Both surfaces lie on z=0.002(x-100)^2.
    let x = if left {
        vec![0.0, -125.0, 10.0, 2.0]
    } else {
        vec![0.0, 100.0]
    };
    let degree = if left { 6 } else { 3 };
    let mut z = vec![0.0; 2 * x.len() - 1];
    for (i, a) in x.iter().enumerate() {
        for (j, b) in x.iter().enumerate() {
            z[i + j] += 0.002 * a * b;
        }
    }
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let u = Axis::new(degree, knots).unwrap();
    let v = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut poles = Vec::new();
    for j in 0..4 {
        for i in 0..=degree {
            let k = if left { degree - i } else { i };
            poles.push([
                100.0 + bernstein(&x, degree, k),
                40.0 * j as f64,
                bernstein(&z, degree, k),
            ]);
        }
    }
    Surface::new(u, v, poles, vec![1.0; 4 * (degree + 1)]).unwrap()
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
        reverse: false,
        order: 3,
        widths: [100.0; 2],
    }
}

fn mapping() -> TransverseMap {
    TransverseMap {
        scale: 1.25,
        acceleration: 0.002,
        jerk: 0.000012,
    }
}

fn check_geometric(s: &[Surface]) {
    for k in 0..=40 {
        let t = k as f64 / 40.0;
        let a = s[0].jet(1.0, t).unwrap();
        let b = s[1].jet(0.0, t).unwrap();
        let r = compare(&a, &b, NormalAlignment::Same).unwrap();
        assert!(r.position_gap_mm < 1e-8);
        assert!(r.normal_angle_deg < 1e-8);
        assert!(r.shape_operator_gap < 1e-8);
        assert!(r.curvature_gradient_gap < 1e-8);
        assert!((a[1][0][0] - b[1][0][0]).abs() > 10.0);
    }
}

#[test]
fn nonlinear_transverse_mapping_preserves_existing_geometric_g3() {
    let surfaces = vec![surface(true), surface(false)];
    check_geometric(&surfaces);
    let n = SplineNetwork::new_geometric(surfaces.clone(), vec![seam()], vec![mapping()], false)
        .unwrap();
    let candidate = n.propose(&[]).unwrap();
    for (a, b) in surfaces.iter().zip(&candidate.surfaces) {
        for (p, q) in a.poles().iter().zip(b.poles()) {
            for (x, y) in p.iter().zip(q) {
                assert!((x - y).abs() < 1e-8);
            }
        }
    }
    check_geometric(&candidate.surfaces);
}

#[test]
fn nonlinear_g3_edit_preserves_locks_and_document_mapping() {
    let surfaces = vec![surface(true), surface(false)];
    let mut edits = Vec::new();
    for (patch, s) in surfaces.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        for v in 0..4 {
            for u in 0..nu {
                if v == 0 || v == 3 || (patch == 0 && u == 0) || (patch == 1 && u == nu - 1) {
                    edits.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    edits.push(Edit::Point {
        patch: 0,
        uv: [1.0, 0.5],
        target: [100.0, 60.0, 4.0],
    });
    let n = SplineNetwork::new_geometric(surfaces.clone(), vec![seam()], vec![mapping()], true)
        .unwrap();
    let mut d = SplineDocument::new(n).unwrap();
    let p = d.preview(&edits).unwrap();
    assert!(p.candidate().max_edit_residual <= 1e-8);
    check_geometric(&p.candidate().surfaces);
    let stale = d.preview(&edits).unwrap();
    d.commit(p).unwrap();
    assert_eq!(d.commit(stale), Err(NetworkError::StaleProposal));
    check_geometric(&d.preview(&edits).unwrap().candidate().surfaces);
    d.undo().unwrap();
    assert_eq!(d.network().surfaces(), surfaces);
}

#[test]
fn invalid_map_and_incompatible_fixed_geometry_fail() {
    let s = vec![surface(true), surface(false)];
    let bad = TransverseMap {
        scale: 0.0,
        ..mapping()
    };
    assert!(matches!(
        SplineNetwork::new_geometric(s.clone(), vec![seam()], vec![bad], false),
        Err(NetworkError::InvalidInput)
    ));
    assert!(matches!(
        SplineNetwork::new_geometric(s.clone(), vec![seam()], vec![], false),
        Err(NetworkError::InvalidInput)
    ));
    let mut edits = Vec::new();
    for (patch, s) in s.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        for (i, p) in s.poles().iter().enumerate() {
            edits.push(Edit::Pole {
                patch,
                u: i % nu,
                v: i / nu,
                target: *p,
            });
        }
    }
    assert!(SplineNetwork::new(s, vec![seam()])
        .unwrap()
        .propose(&edits)
        .is_err());
}

#[test]
fn rational_rotated_edges_with_both_orientations_preserve_geometric_g3() {
    let a = surface(true);
    let b = surface(false);
    let weights = [1.0, 0.8, 0.9, 1.0];
    let wa = weights.into_iter().flat_map(|w| [w; 7]).collect();
    let a = Surface::new(
        a.axes().0.clone(),
        a.axes().1.clone(),
        a.poles().to_vec(),
        wa,
    )
    .unwrap();
    for reverse in [false, true] {
        let mut poles = Vec::new();
        let mut wb = Vec::new();
        for v in 0..4 {
            for u in 0..4 {
                let old_v = if reverse { 3 - u } else { u };
                poles.push(b.poles()[old_v * 4 + v]);
                wb.push(weights[old_v]);
            }
        }
        let rotated = Surface::new(b.axes().1.clone(), b.axes().0.clone(), poles, wb).unwrap();
        let mut pair = seam();
        pair.b.edge = Edge::VMin;
        pair.reverse = reverse;
        let original = vec![a.clone(), rotated];
        let n = SplineNetwork::new_geometric(original.clone(), vec![pair], vec![mapping()], false)
            .unwrap();
        let mut target = a.jet(1.0, 0.4).unwrap()[0][0];
        target[2] += 3.0;
        let c = n
            .propose(&[Edit::Point {
                patch: 0,
                uv: [1.0, 0.4],
                target,
            }])
            .unwrap();
        assert!(c.max_edit_residual <= 1e-8);
        for (x, y) in original.iter().zip(&c.surfaces) {
            assert_eq!(x.axes(), y.axes());
            assert_eq!(x.weights(), y.weights());
        }
        for i in 0..=40 {
            let t = i as f64 / 40.0;
            let other = if reverse { 1.0 - t } else { t };
            let align = if reverse {
                NormalAlignment::Same
            } else {
                NormalAlignment::Opposite
            };
            let r = compare(
                &c.surfaces[0].jet(1.0, t).unwrap(),
                &c.surfaces[1].jet(other, 0.0).unwrap(),
                align,
            )
            .unwrap();
            assert!(r.position_gap_mm < 1e-8);
            assert!(r.normal_angle_deg < 1e-8);
            assert!(r.shape_operator_gap < 1e-8);
            assert!(r.curvature_gradient_gap < 1e-8);
        }
    }
}

#[test]
fn infer_constant_nonlinear_map_without_changing_geometry() {
    let original = vec![surface(true), surface(false)];
    for order in 0..=3 {
        let mut pair = seam();
        pair.order = order;
        let n = SplineNetwork::infer_geometric(original.clone(), vec![pair], false).unwrap();
        let m = n.transverse_maps().unwrap()[0];
        if order >= 1 {
            assert!((m.scale - mapping().scale).abs() < 1e-10);
        }
        if order >= 2 {
            assert!((m.acceleration - mapping().acceleration).abs() < 1e-10);
        }
        if order == 3 {
            assert!((m.jerk - mapping().jerk).abs() < 1e-10);
            check_geometric(&n.propose(&[]).unwrap().surfaces);
        }
        assert_eq!(n.surfaces(), original);
    }
    let n = SplineNetwork::infer_geometric(original.clone(), vec![seam()], true).unwrap();
    let c = n
        .propose(&[Edit::Point {
            patch: 0,
            uv: [1.0, 0.5],
            target: [100.0, 60.0, 3.0],
        }])
        .unwrap();
    check_geometric(&c.surfaces);
}

#[test]
fn inference_rejects_incompatible_or_along_dependent_geometry() {
    let a = surface(true);
    let b = surface(false);
    let remake = |poles| {
        Surface::new(
            b.axes().0.clone(),
            b.axes().1.clone(),
            poles,
            b.weights().to_vec(),
        )
        .unwrap()
    };
    let shifted = remake(b.poles().iter().map(|p| [p[0], p[1], p[2] + 1.0]).collect());
    assert!(SplineNetwork::infer_geometric(vec![a.clone(), shifted], vec![seam()], false).is_err());
    let varying = remake(
        b.poles()
            .iter()
            .enumerate()
            .map(|(i, p)| {
                [
                    100.0 + (p[0] - 100.0) * (1.0 + 0.1 * (i / 4) as f64),
                    p[1],
                    p[2],
                ]
            })
            .collect(),
    );
    let mut pair = seam();
    pair.order = 1;
    assert!(SplineNetwork::infer_geometric(vec![a.clone(), varying], vec![pair], false).is_err());
    pair.a.patch = 9;
    assert!(matches!(
        SplineNetwork::infer_geometric(vec![a, b], vec![pair], false),
        Err(NetworkError::InvalidInput)
    ));
}

#[test]
fn full_edge_shear_matches_and_preserves_curved_geometry() {
    let left = surface(true);
    let mut poles = left.poles().to_vec();
    for (i, p) in poles.iter_mut().enumerate() {
        p[1] += 30.0 * (1.0 - (i % 7) as f64 / 6.0);
    }
    let left = Surface::new(
        left.axes().0.clone(),
        left.axes().1.clone(),
        poles,
        left.weights().to_vec(),
    )
    .unwrap();
    let original = vec![left, surface(false)];
    let network = SplineNetwork::new_sheared(
        original.clone(),
        vec![seam()],
        vec![mapping()],
        vec![0.0025],
        false,
    )
    .unwrap();
    let candidate = network.propose(&[]).unwrap();
    for (a, b) in original.iter().zip(&candidate.surfaces) {
        for (p, q) in a.poles().iter().zip(b.poles()) {
            for (x, y) in p.iter().zip(q) {
                assert!((x - y).abs() < 1e-8);
            }
        }
    }
    check_geometric(&candidate.surfaces);
    let mut doc = SplineDocument::new(network).unwrap();
    let edits = [
        Edit::Point {
            patch: 0,
            uv: [1.0, 0.5],
            target: [100.0, 60.0, 4.0],
        },
        Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: original[0].poles()[0],
        },
    ];
    let proposal = doc.preview(&edits).unwrap();
    check_geometric(&proposal.candidate().surfaces);
    assert!(proposal.candidate().max_edit_residual <= 1e-8);
    doc.commit(proposal).unwrap();
    assert_eq!(doc.network().tangential_shears(), Some(&[0.0025][..]));
    check_geometric(&doc.preview(&edits).unwrap().candidate().surfaces);
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), original);
}

#[test]
fn shear_reversal_and_invalid_input() {
    let left = surface(true);
    let right = surface(false);
    let mut poles = right.poles().to_vec();
    for j in 0..4 {
        for i in 0..4 {
            poles[j * 4 + i] = right.poles()[(3 - j) * 4 + i];
        }
    }
    let right = Surface::new(
        right.axes().0.clone(),
        right.axes().1.clone(),
        poles,
        right.weights().to_vec(),
    )
    .unwrap();
    let mut pair = seam();
    pair.reverse = true;
    let original = vec![left, right];
    assert!(matches!(
        SplineNetwork::new_sheared(
            original.clone(),
            vec![pair],
            vec![mapping()],
            vec![f64::NAN],
            false
        ),
        Err(NetworkError::InvalidInput)
    ));
    let n = SplineNetwork::new_sheared(original, vec![pair], vec![mapping()], vec![0.001], true)
        .unwrap();
    let c = n
        .propose(&[Edit::Point {
            patch: 0,
            uv: [1.0, 0.5],
            target: [100.0, 60.0, 3.0],
        }])
        .unwrap();
    for i in 0..=40 {
        let t = i as f64 / 40.0;
        let r = compare(
            &c.surfaces[0].jet(1.0, t).unwrap(),
            &c.surfaces[1].jet(0.0, 1.0 - t).unwrap(),
            NormalAlignment::Opposite,
        )
        .unwrap();
        assert!(
            r.position_gap_mm < 1e-8
                && r.normal_angle_deg < 1e-8
                && r.shape_operator_gap < 1e-8
                && r.curvature_gradient_gap < 1e-8
        );
    }
}

#[test]
fn multispan_shear_preserves_shape_and_geometric_g3() {
    use witness_x::refine::{elevate_degree, insert_knot, Direction};
    let left = surface(true);
    let mut poles = left.poles().to_vec();
    for (i, p) in poles.iter_mut().enumerate() {
        p[1] += 30.0 * (1.0 - (i % 7) as f64 / 6.0);
    }
    let left = Surface::new(
        left.axes().0.clone(),
        left.axes().1.clone(),
        poles,
        left.weights().to_vec(),
    )
    .unwrap();
    let original: Vec<_> = [left, surface(false)]
        .iter()
        .map(|s| {
            let elevated = elevate_degree(s, Direction::V).unwrap();
            insert_knot(&elevated, Direction::V, 0.37).unwrap()
        })
        .collect();
    let n = SplineNetwork::new_sheared(
        original.clone(),
        vec![seam()],
        vec![mapping()],
        vec![0.0025],
        false,
    )
    .unwrap();
    let c = n.propose(&[]).unwrap();
    for (a, b) in original.iter().zip(&c.surfaces) {
        for (p, q) in a.poles().iter().zip(b.poles()) {
            for (x, y) in p.iter().zip(q) {
                assert!((x - y).abs() < 1e-8);
            }
        }
    }
    let c = n
        .propose(&[Edit::Point {
            patch: 0,
            uv: [1.0, 0.5],
            target: [100.0, 60.0, 3.0],
        }])
        .unwrap();
    assert!(c.max_edit_residual <= 1e-8);
    check_geometric(&c.surfaces);
}

#[test]
fn insufficient_along_knot_continuity_is_rejected_for_shear() {
    use witness_x::refine::{insert_knot, Direction};
    let original: Vec<_> = [surface(true), surface(false)]
        .iter()
        .map(|s| insert_knot(s, Direction::V, 0.37).unwrap())
        .collect();
    assert!(matches!(
        SplineNetwork::new_sheared(original, vec![seam()], vec![mapping()], vec![0.0025], false),
        Err(NetworkError::Unsupported)
    ));
}

#[test]
fn affine_along_dependent_shear_preserves_nonlinear_shape() {
    use witness_x::refine::{elevate_degree, insert_knot, Direction};
    let left = surface(true);
    let mut poles = left.poles().to_vec();
    for (i, p) in poles.iter_mut().enumerate() {
        p[1] += (15.0 + 15.0 * (i / 7) as f64 / 3.0) * (1.0 - (i % 7) as f64 / 6.0);
    }
    let left = Surface::new(
        left.axes().0.clone(),
        left.axes().1.clone(),
        poles,
        left.weights().to_vec(),
    )
    .unwrap();
    for multispan in [false, true] {
        let original: Vec<_> = [left.clone(), surface(false)]
            .iter()
            .map(|s| {
                if multispan {
                    insert_knot(
                        &elevate_degree(s, Direction::V).unwrap(),
                        Direction::V,
                        0.37,
                    )
                    .unwrap()
                } else {
                    s.clone()
                }
            })
            .collect();
        let n = SplineNetwork::new_variable_shear(
            original.clone(),
            vec![seam()],
            vec![mapping()],
            vec![[0.00125, 0.0025]],
            false,
        )
        .unwrap();
        assert_eq!(
            n.variable_tangential_shears(),
            Some(&[[0.00125, 0.0025]][..])
        );
        let c = n.propose(&[]).unwrap();
        for (a, b) in original.iter().zip(&c.surfaces) {
            for (p, q) in a.poles().iter().zip(b.poles()) {
                for (x, y) in p.iter().zip(q) {
                    assert!((x - y).abs() < 1e-8);
                }
            }
        }
        let mut d = SplineDocument::new(n).unwrap();
        let p = d
            .preview(&[Edit::Point {
                patch: 0,
                uv: [1.0, 0.5],
                target: [100.0, 60.0, 3.0],
            }])
            .unwrap();
        check_geometric(&p.candidate().surfaces);
        d.commit(p).unwrap();
        assert_eq!(
            d.network().variable_tangential_shears(),
            Some(&[[0.00125, 0.0025]][..])
        );
        d.undo().unwrap();
        assert_eq!(d.network().surfaces(), original);
    }
}

#[test]
fn variable_shear_rejects_invalid_endpoint_data() {
    let original = vec![surface(true), surface(false)];
    assert!(matches!(
        SplineNetwork::new_variable_shear(
            original.clone(),
            vec![seam()],
            vec![mapping()],
            vec![[0.0, f64::NAN]],
            false
        ),
        Err(NetworkError::InvalidInput)
    ));
    assert!(matches!(
        SplineNetwork::new_variable_shear(original, vec![seam()], vec![mapping()], vec![], false),
        Err(NetworkError::InvalidInput)
    ));
}
