use witness_x::{
    boundary::{rank_quad_layouts, QuadAlternativeError, QuadAlternativeOptions},
    nurbs::{Axis, IsoCurve},
};
fn fixture() -> Vec<IsoCurve> {
    let p = [
        [0., 0., 0.],
        [6., 0., 0.2],
        [6., 5., 0.5],
        [4., 5., 0.3],
        [4., 2., -0.1],
        [2., 2., 0.2],
        [2., 5., 0.6],
        [0., 5., 0.],
    ];
    (0..p.len())
        .map(|i| {
            let a = p[i];
            let b = p[(i + 1) % p.len()];
            let m = [
                (a[0] + b[0]) * 0.5,
                (a[1] + b[1]) * 0.5,
                (a[2] + b[2]) * 0.5 + 0.05,
            ];
            let lo = 2. + i as f64;
            let hi = lo + 3.;
            IsoCurve::new(
                Axis::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap(),
                vec![a, m, b],
                vec![1., 0.8, 1.],
            )
            .unwrap()
        })
        .collect()
}
#[test]
fn concave_spatial_rational_loop_has_distinct_verified_quad_alternatives() {
    let edges = fixture();
    let snapshot = edges.clone();
    let base = rank_quad_layouts(&edges, [0., 0., 1.], QuadAlternativeOptions::default()).unwrap();
    eprintln!(
        "layouts: {:?}",
        base.ranked
            .iter()
            .map(|c| (
                c.patches.len(),
                c.regions
                    .iter()
                    .map(|r| r.vertices.clone())
                    .collect::<Vec<_>>(),
                c.max_sampled_gap_mm,
                c.min_sampled_normalized_jacobian
            ))
            .collect::<Vec<_>>()
    );
    assert_eq!(edges, snapshot);
    assert!(base.ranked.len() >= 2);
    assert!(base.ranked.iter().all(|c| c.sources.len() == 8
        && c.max_sampled_gap_mm <= 1e-8
        && c.min_native_projected_normal_bound > 0.
        && c.min_sampled_normalized_jacobian > 0.));
    assert!(base
        .ranked
        .windows(2)
        .all(|w| w[0].patches.len() <= w[1].patches.len()));
    assert!(base.ranked.iter().any(|c| c
        .regions
        .iter()
        .any(|r| r.vertices.len() == 4 && r.patch_count == 1)));
    for c in base.ranked {
        for s in &c.sources {
            let e = &edges[s.original_curve];
            assert_eq!(
                s.segments.first().unwrap().source_span[0],
                e.axis().domain()[0]
            );
            assert_eq!(
                s.segments.last().unwrap().source_span[1],
                e.axis().domain()[1]
            );
            assert!(s.max_sampled_gap_mm < 1e-8);
        }
        assert!(c.diagonals.iter().all(|d| d.max_sampled_gap_mm < 1e-8));
        assert!(c.spokes.iter().all(|d| d.max_sampled_gap_mm < 1e-8));
    }
}
#[test]
fn constraints_are_enforced_not_rank_only() {
    let e = fixture();
    let base = rank_quad_layouts(&e, [0., 0., 1.], QuadAlternativeOptions::default()).unwrap();
    let max = base.ranked[0].patches.len();
    let restricted = rank_quad_layouts(
        &e,
        [0., 0., 1.],
        QuadAlternativeOptions {
            max_patches: max,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(restricted.ranked.iter().all(|c| c.patches.len() <= max));
    assert!(matches!(
        rank_quad_layouts(
            &e,
            [0., 0., 1.],
            QuadAlternativeOptions {
                min_sampled_normalized_jacobian: 10.,
                ..Default::default()
            }
        ),
        Err(QuadAlternativeError::NoFeasibleLayout { .. })
    ));
    assert!(matches!(
        rank_quad_layouts(
            &e,
            [0., 0., 1.],
            QuadAlternativeOptions {
                continuity_order: 1,
                ..Default::default()
            }
        ),
        Err(QuadAlternativeError::UnsupportedContinuity { .. })
    ));
    let mut complex = e.clone();
    let a = complex[0].poles()[0];
    let b = *complex[0].poles().last().unwrap();
    let poles = (0..8)
        .map(|i| {
            let f = i as f64 / 7.;
            std::array::from_fn(|k| a[k] + (b[k] - a[k]) * f)
        })
        .collect();
    let mut knots = vec![0.; 8];
    knots.extend(vec![1.; 8]);
    complex[0] = IsoCurve::new(Axis::new(7, knots).unwrap(), poles, vec![1.; 8]).unwrap();
    assert!(matches!(
        rank_quad_layouts(&complex, [0., 0., 1.], Default::default()),
        Err(QuadAlternativeError::SourceComplexity { .. })
    ));
}
