use witness_x::{
    healing::{repair_rectangular_native_shell, ShellHealError},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewFace},
    trim::FreeTrimRegion,
};
fn faces(gap: f64) -> Vec<NativeSewFace> {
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
                    point[d] += if [0, 2, 5].contains(&i) { -0.05 } else { 0.05 };
                }
                net.push(point);
            }
        }
        let mut weights = vec![1.; 9];
        weights[4] = 0.8;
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
    let a = faces(0.000125);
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
    let a = faces(0.000125);
    assert!(matches!(
        repair_rectangular_native_shell(&a, &[1, 3], 0.001, 1e-7),
        Err(ShellHealError::ProtectedConflict)
    ));
    assert!(repair_rectangular_native_shell(&a, &[1], 0.0002, 1e-7).is_err());
    let mut bad = a.clone();
    bad[0].arcs[0].vertices.swap(0, 1);
    assert!(repair_rectangular_native_shell(&bad, &[], 0.001, 1e-7).is_err());
}
