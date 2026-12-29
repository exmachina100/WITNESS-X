use witness_x::{
    intersection::{
        discover_surface_pair_seeds, trace_surface_pair, SeedSearchOptions, SeedSearchStatus,
        TraceOptions,
    },
    nurbs::{Axis, Surface},
};

fn bowl_plane(r: f64, variant: usize) -> (Surface, Surface) {
    let u = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let v = Axis::new(2, vec![1., 1., 1., 5., 5., 5.]).unwrap();
    let pu = Axis::new(1, vec![0., 0., 2., 2.]).unwrap();
    let pv = Axis::new(1, vec![-1., -1., 3., 3.]).unwrap();
    let q = [1., -1., 1.];
    let shift = [variant as f64 * 0.01, -(variant as f64) * 0.02, 0.3];
    let tf = |p: [f64; 3]| {
        let b = match variant % 3 {
            0 => p,
            1 => [p[2], p[0], p[1]],
            _ => [p[1], p[2], p[0]],
        };
        std::array::from_fn(|k| b[k] + shift[k])
    };
    let a = Surface::new(
        u,
        v,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| tf([i as f64 - 1., j as f64 - 1., q[i] + q[j]])))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    let b = Surface::new(
        pu,
        pv,
        [
            [-1., -1., r * r],
            [1., -1., r * r],
            [-1., 1., r * r],
            [1., 1., r * r],
        ]
        .map(tf)
        .to_vec(),
        vec![1.; 4],
    )
    .unwrap();
    (a, b)
}

#[test]
fn forty_closed_intersection_outlines_are_seeded_without_user_uv() {
    for i in 0..40 {
        let radius = 0.35 + (i % 20) as f64 * 0.025;
        let (a, b) = bowl_plane(radius, i);
        let original = (a.clone(), b.clone());
        let result = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        assert_ne!(result.status, SeedSearchStatus::Separated);
        assert!(result.seeds.len() >= 4, "case {i} {:?}", result);
        // At least four distinct quadrants in A's original native UV.
        let mut signs = [false; 4];
        for k in &result.seeds {
            let s = k.sample;
            let x = (s.a_uv[0] + 2.) / 5. * 2. - 1.;
            let y = (s.a_uv[1] - 1.) / 4. * 2. - 1.;
            signs[usize::from(x >= 0.) + 2 * usize::from(y >= 0.)] = true;
            assert!((x * x + y * y - radius * radius).abs() < 1e-8);
            let p = a.jet_ordered(s.a_uv[0], s.a_uv[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(s.b_uv[0], s.b_uv[1], 0).unwrap()[0][0];
            assert!(
                p.into_iter()
                    .zip(q)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt()
                    <= 1e-8
            );
            assert!(s.gap_mm <= 1e-8);
        }
        assert!(signs.into_iter().all(|x| x), "case {i}");
        assert_eq!((a, b), original);
    }
}
#[test]
fn separated_tangent_and_budget_are_distinguished() {
    let (a, b) = bowl_plane(0., 0);
    let tangent = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
    assert_eq!(tangent.status, SeedSearchStatus::Unresolved);
    assert!(tangent.seeds.is_empty());
    let far = Surface::new(
        b.axes().0.clone(),
        b.axes().1.clone(),
        b.poles().iter().map(|p| [p[0], p[1], p[2] + 20.]).collect(),
        b.weights().to_vec(),
    )
    .unwrap();
    let separated = discover_surface_pair_seeds(&a, &far, SeedSearchOptions::default()).unwrap();
    assert_eq!(separated.status, SeedSearchStatus::Separated);
    let (a, b) = bowl_plane(0.6, 0);
    let options = SeedSearchOptions {
        max_corrections: 1,
        ..SeedSearchOptions::default()
    };
    let budget = discover_surface_pair_seeds(&a, &b, options).unwrap();
    assert_eq!(budget.status, SeedSearchStatus::BudgetExhausted);
    assert!(budget.correction_attempts <= 1);
    assert!(budget.unvisited_leaves > 0);
    assert_eq!(
        budget.seeded_leaves + budget.unresolved_leaves + budget.unvisited_leaves,
        budget.candidate_leaves
    );
}
#[test]
fn found_seed_is_directly_usable_by_native_tracer() {
    let (a, b) = bowl_plane(0.6, 0);
    let result = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
    let first = &result.seeds[0];
    let s = first.sample;
    let p = [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]];
    let axis = first.gauge;
    // Try a nearby step in either direction when admitted by the local gauge.
    let k = axis.index();
    let directions = [-0.015, 0.015];
    assert!(directions.into_iter().any(|d| trace_surface_pair(
        &a,
        &b,
        p,
        axis,
        p[k] + d,
        TraceOptions::default()
    )
    .is_ok_and(|r| r.samples.len() > 1)));
}

#[test]
fn automatically_find_seeds_on_two_separate_branches() {
    let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let v = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let z = [0.1875, -0.3125, 0.1875];
    let a = Surface::new(
        axis.clone(),
        v,
        (0..3)
            .flat_map(|j| [[0., j as f64 / 2., z[j]], [1., j as f64 / 2., z[j]]])
            .collect(),
        vec![1.; 6],
    )
    .unwrap();
    let b = Surface::new(
        axis.clone(),
        axis,
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let r = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
    assert_eq!(r.status, SeedSearchStatus::SeedsFound);
    assert!(r
        .seeds
        .iter()
        .any(|s| (s.sample.a_uv[1] - 0.25).abs() < 1e-8));
    assert!(r
        .seeds
        .iter()
        .any(|s| (s.sample.a_uv[1] - 0.75).abs() < 1e-8));
    assert!(r
        .seeds
        .iter()
        .all(|s| (s.sample.a_uv[1] - 0.25).abs() < 1e-8 || (s.sample.a_uv[1] - 0.75).abs() < 1e-8));
}

#[test]
fn automatic_non_graph_curved_pair_seeds() {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    for i in 0..10 {
        let l = 10. + i as f64 * 0.2;
        let h = 1. + i as f64 * 0.04;
        let base = 2.;
        let amp = 1.5 + i as f64 * 0.1;
        let a = Surface::new(
            u.clone(),
            v.clone(),
            [0., 10.]
                .into_iter()
                .flat_map(|y| [[0., y, 0.], [l / 2., y, h], [l, y, 0.]])
                .collect(),
            vec![1.; 6],
        )
        .unwrap();
        let b = Surface::new(
            u.clone(),
            v.clone(),
            [-2., 5.]
                .into_iter()
                .flat_map(|z| [[0., base, z], [l / 2., base, z], [l, base + amp, z]])
                .collect(),
            vec![1.; 6],
        )
        .unwrap();
        let r = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        assert_eq!(r.status, SeedSearchStatus::SeedsFound);
        assert!(r.seeds.len() >= 3);
        for seed in r.seeds {
            let s = seed.sample;
            let x = s.a_uv[0];
            assert!((s.a_uv[1] - (base + amp * x * x) / 10.).abs() < 1e-8);
            assert!((s.b_uv[0] - x).abs() < 1e-8);
            assert!(s.gap_mm <= 1e-8);
        }
    }
}
