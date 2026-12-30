use witness_x::{
    healing::{repair_rectangular_native_shell, ShellHealError},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::FreeTrimRegion,
};
fn fixture(gap: f64, rational: bool) -> Vec<NativeSewFace> {
    let corners = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 0., 1.],
        [1., 1., 1.],
        [0., 1., 1.],
    ];
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    [
        [0usize, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ]
    .into_iter()
    .enumerate()
    .map(|(i, v)| {
        let mut p = [corners[v[0]], corners[v[1]], corners[v[3]], corners[v[2]]];
        if i > 0 {
            for x in &mut p {
                x[0] += gap * i as f64;
            }
        }
        let mut net = Vec::new();
        for j in 0..3 {
            for k in 0..3 {
                let u = k as f64 / 2.;
                let v = j as f64 / 2.;
                let mut point = std::array::from_fn(|d| {
                    (1. - u) * (1. - v) * p[0][d]
                        + u * (1. - v) * p[1][d]
                        + (1. - u) * v * p[2][d]
                        + u * v * p[3][d]
                });
                if j == 1 && k == 1 {
                    let d = [2, 2, 1, 0, 1, 0][i];
                    let bulge = if rational { 0.05 } else { 0.0625 };
                    point[d] += if [0, 2, 5].contains(&i) {
                        -bulge
                    } else {
                        bulge
                    };
                }
                net.push(point);
            }
        }
        let mut weights = vec![1.; 9];
        if rational {
            weights[4] = 0.8;
        }
        let s = Surface::new(a.clone(), a.clone(), net, weights).unwrap();
        NativeSewFace {
            id: i as u64 + 1,
            region: FreeTrimRegion::untrimmed(s).unwrap(),
            reversed: false,
            arcs: (0..4)
                .map(|j| {
                    let x = v[j] as u64;
                    let y = v[(j + 1) % 4] as u64;
                    NativeSewArc {
                        edge_id: 100 + 10 * x.min(y) + x.max(y),
                        vertices: [x + 1, y + 1],
                    }
                })
                .collect(),
        }
    })
    .collect()
}
#[test]
fn repairs_all_incident_corners_without_sequential_drift() {
    let a = fixture(0.000125, true);
    let old = a.clone();
    assert!(sew_closed_native_trim_shell(&a, 1e-7).is_err());
    let r = repair_rectangular_native_shell(&a, &[1], 0.001, 1e-7).unwrap();
    assert_eq!(a, old);
    assert!(r.matches_sources(&a));
    assert_eq!(r.shell.faces().len(), 6);
    assert_eq!(r.shell.edges().len(), 12);
    assert_eq!(r.shell.vertex_count(), 8);
    assert_eq!(r.shell.euler_characteristic(), 2);
    assert_eq!(r.shell.faces()[0], a[0]);
    for f in r.shell.faces() {
        let orig = a.iter().find(|q| q.id == f.id).unwrap();
        assert_eq!(
            f.region.surface().poles()[4],
            orig.region.surface().poles()[4]
        );
        assert_eq!(
            f.region.surface().weights(),
            orig.region.surface().weights()
        );
        assert_eq!(f.region.loops(), orig.region.loops());
    }
    println!(
        "changed poles {}, whole support bound {}",
        r.changed_poles, r.max_support_displacement_upper_mm
    );
    assert!(r.max_support_displacement_upper_mm <= 0.001);
    assert!(r.changed_poles > 0);
    assert!(r.min_projected_normal_lower_bound > 0.);
    assert!(r.min_projected_normal_lower_bound > 0.);
    let mut reverse = a.clone();
    reverse.reverse();
    let other = repair_rectangular_native_shell(&reverse, &[1], 0.001, 1e-7).unwrap();
    assert_eq!(other.shell, r.shell);
}
#[test]
fn protected_conflict_and_transitive_budget_refuse() {
    let a = fixture(0.000125, true);
    assert!(matches!(
        repair_rectangular_native_shell(&a, &[1, 3], 0.001, 1e-7),
        Err(ShellHealError::ProtectedConflict)
    ));
    assert!(repair_rectangular_native_shell(&a, &[1], 0.0002, 1e-7).is_err());
    let mut bad = a.clone();
    bad[0].arcs[0].vertices.swap(0, 1);
    assert!(repair_rectangular_native_shell(&bad, &[], 0.001, 1e-7).is_err());
}

#[test]
fn polynomial_multiknot_shell_reconciles_transitive_basis_without_moving_protected_geometry() {
    use witness_x::{
        healing::reconcile_and_repair_rectangular_native_shell,
        refine::{insert_knot, Direction},
    };
    let mut faces = fixture(0.0001220703125, false);
    let face = &mut faces[2];
    let surface = insert_knot(face.region.surface(), Direction::U, 0.5).unwrap();
    face.region = FreeTrimRegion::untrimmed(surface).unwrap();
    let original = faces.clone();
    assert!(repair_rectangular_native_shell(&faces, &[1], 0.001, 1e-7).is_err());
    let result = reconcile_and_repair_rectangular_native_shell(&faces, &[1], 0.001, 1e-7).unwrap();
    assert!(result.exact_insertions >= 3);
    assert!(result.matches_sources(&faces));
    assert_eq!(faces, original);
    assert_eq!(
        (
            result.repair.shell.faces().len(),
            result.repair.shell.edges().len(),
            result.repair.shell.vertex_count()
        ),
        (6, 12, 8)
    );
    assert!(result.repair.max_support_displacement_upper_mm <= 0.001);
    assert!(result
        .repair
        .shell
        .edges()
        .iter()
        .any(|e| e.evidence.stations > 17));
    assert!(result
        .repair
        .shell
        .edges()
        .iter()
        .all(|e| e.evidence.lift_gap_bound_mm <= 1e-7));

    let mut peak = 0.0_f64;
    for f in result.repair.shell.faces() {
        let old = faces.iter().find(|q| q.id == f.id).unwrap();
        assert_eq!(f.region.loops(), old.region.loops());
        for i in 0..=20 {
            for j in 0..=20 {
                let p = old
                    .region
                    .surface()
                    .jet_ordered(i as f64 / 20., j as f64 / 20., 0)
                    .unwrap()[0][0];
                let q = f
                    .region
                    .surface()
                    .jet_ordered(i as f64 / 20., j as f64 / 20., 0)
                    .unwrap()[0][0];
                let d = (p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]);
                assert!(d <= result.repair.max_support_displacement_upper_mm + 1e-14);
                if f.id == 1 {
                    assert!(d < 1e-14);
                }
                peak = peak.max(d);
            }
        }
    }
    println!(
        "exact knot insertions {}, peak measured displacement {}, bound {}",
        result.exact_insertions, peak, result.repair.max_support_displacement_upper_mm
    );
    assert!(reconcile_and_repair_rectangular_native_shell(
        &fixture(0.000125, true),
        &[1],
        0.001,
        1e-7
    )
    .is_err());
}

#[test]
fn exact_rational_knot_union_preserves_original_homogeneous_geometry() {
    use witness_x::{
        healing::reconcile_and_repair_rational_rectangular_native_shell,
        refine::{insert_knot, Direction},
    };
    let mut faces = fixture(0.0001220703125, false);
    for f in &mut faces {
        let s = f.region.surface();
        let poles = s.poles().iter().map(|p| p.map(|x| 3. * x)).collect();
        let w = [1., 0.5, 1.];
        let weights = (0..3)
            .flat_map(|i| (0..3).map(move |j| w[i] * w[j]))
            .collect();
        let refined = Surface::new(s.axes().0.clone(), s.axes().1.clone(), poles, weights).unwrap();
        f.region = FreeTrimRegion::untrimmed(refined).unwrap();
    }
    let f = &mut faces[2];
    let refined = insert_knot(f.region.surface(), Direction::U, 0.5).unwrap();
    f.region = FreeTrimRegion::untrimmed(refined).unwrap();
    let old = faces.clone();
    assert!(repair_rectangular_native_shell(&faces, &[1], 0.003, 1e-7).is_err());
    let result =
        reconcile_and_repair_rational_rectangular_native_shell(&faces, &[1], 0.003, 1e-7).unwrap();
    assert_eq!(faces, old);
    assert!(result.matches_sources(&faces));
    assert_eq!(result.exact_insertions, 3);
    assert_eq!(
        (
            result.repair.shell.faces().len(),
            result.repair.shell.edges().len(),
            result.repair.shell.vertex_count()
        ),
        (6, 12, 8)
    );
    let mut measured = 0.0_f64;
    for f in result.repair.shell.faces() {
        let source = old.iter().find(|q| q.id == f.id).unwrap();
        assert_eq!(f.region.loops(), source.region.loops());
        assert!(f.region.surface().weights().iter().any(|&w| w != 1.));
        for j in 0..=20 {
            for k in 0..=20 {
                let uv = [j as f64 / 20., k as f64 / 20.];
                let p = source
                    .region
                    .surface()
                    .jet_ordered(uv[0], uv[1], 0)
                    .unwrap()[0][0];
                let q = f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                let d = (p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]);
                assert!(d <= result.repair.max_support_displacement_upper_mm + 1e-13);
                if f.id == 1 {
                    assert!(d < 1e-13);
                }
                measured = measured.max(d);
            }
        }
    }
    assert!(result
        .repair
        .shell
        .edges()
        .iter()
        .any(|e| e.evidence.stations > 17));
    assert!(result
        .repair
        .shell
        .edges()
        .iter()
        .all(|e| e.evidence.lift_gap_bound_mm <= 1e-7));
    println!(
        "rational exact insertions {}, measured displacement {}, whole bound {}",
        result.exact_insertions, measured, result.repair.max_support_displacement_upper_mm
    );
    // .8 interior weight combined with arbitrary positions generally cannot
    // be exactly dehomogenized in binary64: refuse rather than rounding.
    let mut inexact = fixture(0.000125, true);
    let f = &mut inexact[2];
    f.region =
        FreeTrimRegion::untrimmed(insert_knot(f.region.surface(), Direction::U, 0.5).unwrap())
            .unwrap();
    assert!(
        reconcile_and_repair_rational_rectangular_native_shell(&inexact, &[1], 0.003, 1e-7)
            .is_err()
    );
}
