use witness_x::{
    intersection::{
        discover_surface_pair_seeds, trace_regular_closed_intersection, LoopTraceOptions,
        LoopTraceStatus, SeedSearchOptions, TraceAxis,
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

fn polar(uv: [f64; 2]) -> [f64; 2] {
    [(uv[0] + 2.) / 5. * 2. - 1., (uv[1] - 1.) / 4. * 2. - 1.]
}
fn winding(samples: &[witness_x::intersection::LoopTraceSample]) -> f64 {
    samples
        .windows(2)
        .map(|w| {
            let a = polar(w[0].sample.a_uv);
            let b = polar(w[1].sample.a_uv);
            (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1])
        })
        .sum()
}
#[test]
fn forty_native_closed_curves_trace_from_discovered_seeds() {
    for i in 0..40 {
        let radius = 0.35 + (i % 20) as f64 * 0.025;
        let (a, b) = bowl_plane(radius, i);
        let original = (a.clone(), b.clone());
        let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        assert!(!seeds.seeds.is_empty());
        let chosen = &seeds.seeds[i % seeds.seeds.len()];
        let s = chosen.sample;
        let seed = [s.a_uv[0], s.a_uv[1], s.b_uv[0], s.b_uv[1]];
        let report = trace_regular_closed_intersection(
            &a,
            &b,
            seed,
            chosen.gauge,
            LoopTraceOptions::default(),
        )
        .unwrap();
        assert_eq!(
            report.status,
            LoopTraceStatus::Closed,
            "case {i}: {:?} len {}",
            report.status,
            report.samples.len()
        );
        assert!(report.samples.len() > 15);
        assert!(report.closure_normalized_gap.unwrap() <= 1e-7);
        assert!(report.closure_world_gap_mm.unwrap() <= 1e-8);
        assert!((winding(&report.samples).abs() - 2. * std::f64::consts::PI).abs() < 0.01);
        let mut signs = [false; 4];
        for sample in &report.samples {
            let s = sample.sample;
            let [x, y] = polar(s.a_uv);
            signs[usize::from(x >= 0.) + 2 * usize::from(y >= 0.)] = true;
            assert!((x * x + y * y - radius * radius).abs() < 1e-8);
            let a0 = a.jet_ordered(s.a_uv[0], s.a_uv[1], 0).unwrap()[0][0];
            let b0 = b.jet_ordered(s.b_uv[0], s.b_uv[1], 0).unwrap()[0][0];
            assert!(
                a0.into_iter()
                    .zip(b0)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt()
                    <= 1e-8
            );
        }
        assert!(signs.into_iter().all(|s| s));
        assert_eq!((a, b), original);
    }
}
#[test]
fn reverse_orientation_and_budget_are_explicit() {
    let (a, b) = bowl_plane(0.6, 0);
    let found = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
    let s = &found.seeds[0];
    let p = [
        s.sample.a_uv[0],
        s.sample.a_uv[1],
        s.sample.b_uv[0],
        s.sample.b_uv[1],
    ];
    let forward =
        trace_regular_closed_intersection(&a, &b, p, s.gauge, LoopTraceOptions::default()).unwrap();
    let reverse = trace_regular_closed_intersection(
        &a,
        &b,
        p,
        s.gauge,
        LoopTraceOptions {
            reverse: true,
            ..LoopTraceOptions::default()
        },
    )
    .unwrap();
    assert_eq!(forward.status, LoopTraceStatus::Closed);
    assert_eq!(reverse.status, LoopTraceStatus::Closed);
    assert!(winding(&forward.samples) * winding(&reverse.samples) < 0.);
    let limited = trace_regular_closed_intersection(
        &a,
        &b,
        p,
        s.gauge,
        LoopTraceOptions {
            max_samples: 4,
            ..LoopTraceOptions::default()
        },
    )
    .unwrap();
    assert_eq!(limited.status, LoopTraceStatus::BudgetExhausted);
    assert!(limited.closure_world_gap_mm.is_none());
}
#[test]
fn tangent_and_open_curves_are_not_false_closures() {
    let (a, b) = bowl_plane(0., 0);
    let tangent = trace_regular_closed_intersection(
        &a,
        &b,
        [0.5, 3., 1., 1.],
        TraceAxis::AU,
        LoopTraceOptions::default(),
    )
    .unwrap();
    assert_ne!(tangent.status, LoopTraceStatus::Closed);
    assert!(tangent.samples.is_empty());
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let a = Surface::new(
        v.clone(),
        v.clone(),
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let b = Surface::new(
        v.clone(),
        v,
        vec![[0., 0.5, -1.], [1., 0.5, -1.], [0., 0.5, 1.], [1., 0.5, 1.]],
        vec![1.; 4],
    )
    .unwrap();
    let open = trace_regular_closed_intersection(
        &a,
        &b,
        [0.5, 0.5, 0.5, 0.5],
        TraceAxis::AU,
        LoopTraceOptions::default(),
    )
    .unwrap();
    assert_ne!(open.status, LoopTraceStatus::Closed);
    assert!(open.samples.len() > 5);
    assert!(open.closure_world_gap_mm.is_none());
}

#[test]
fn ten_closed_nonplanar_curves_on_two_curved_native_surfaces() {
    use witness_x::refine::{reparameterize, UvAffineMap};
    let u = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let v = Axis::new(2, vec![1., 1., 1., 5., 5., 5.]).unwrap();
    let q = [1., -1., 1.];
    for i in 0..10 {
        let radius = 0.4 + i as f64 * 0.035;
        let make = |offset: bool| {
            let p = (0..3)
                .flat_map(|j| {
                    (0..3).map(move |k| {
                        let x = k as f64 - 1.;
                        let y = j as f64 - 1.;
                        let mut z = 0.6 * q[k] - 0.2 * q[j] + 0.3 * x * y;
                        if offset {
                            z += q[k] + q[j] - radius * radius;
                        }
                        match i % 3 {
                            0 => [x, y, z],
                            1 => [z, x, y],
                            _ => [y, z, x],
                        }
                    })
                })
                .collect();
            Surface::new(u.clone(), v.clone(), p, vec![1.; 9]).unwrap()
        };
        let a = make(false);
        let b = make(true);
        let map = UvAffineMap::new(
            [[-2., 3.], [1., 5.]],
            [[0., 2.], [-1., 3.]],
            i % 2 == 1,
            [i % 3 == 0, i % 4 == 0],
        )
        .unwrap();
        let b = reparameterize(&b, &map).unwrap();
        let seeds = discover_surface_pair_seeds(&a, &b, SeedSearchOptions::default()).unwrap();
        let s = &seeds.seeds[0];
        let seed = [
            s.sample.a_uv[0],
            s.sample.a_uv[1],
            s.sample.b_uv[0],
            s.sample.b_uv[1],
        ];
        let r =
            trace_regular_closed_intersection(&a, &b, seed, s.gauge, LoopTraceOptions::default())
                .unwrap();
        assert_eq!(r.status, LoopTraceStatus::Closed, "case {i} {:?}", r.status);
        assert!((winding(&r.samples).abs() - 2. * std::f64::consts::PI).abs() < 0.01);
        let mut zmin = f64::INFINITY;
        let mut zmax = f64::NEG_INFINITY;
        for p in &r.samples {
            let [x, y] = polar(p.sample.a_uv);
            assert!((x * x + y * y - radius * radius).abs() < 1e-8);
            let k = [2, 0, 1][i % 3];
            let z = p.sample.xyz_a[k];
            assert!((z - (0.6 * x * x - 0.2 * y * y + 0.3 * x * y)).abs() < 1e-8);
            zmin = zmin.min(z);
            zmax = zmax.max(z);
            assert!(p.sample.gap_mm <= 1e-8);
        }
        assert!(zmax - zmin > 0.02);
    }
}
