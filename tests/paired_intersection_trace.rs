use witness_x::{
    intersection::{trace_surface_pair, TraceAxis, TraceOptions, TraceStatus},
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
};

fn surfaces(i: usize) -> (Surface, Surface, [f64; 4], [f64; 2]) {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let l = 8. + i as f64 * 0.2;
    let y = 2. + (i % 7) as f64 * 0.4;
    let height = 1. + i as f64 * 0.06;
    let rotate = |p: [f64; 3]| {
        let mut q = match i % 3 {
            0 => p,
            1 => [p[2], p[0], p[1]],
            _ => [p[1], p[2], p[0]],
        };
        q[0] += i as f64 * 0.3;
        q[1] -= i as f64 * 0.2;
        q
    };
    let a = Surface::new(
        u,
        v.clone(),
        [0., 10.]
            .into_iter()
            .flat_map(|b| [[0., b, 0.], [l * 0.5, b, height], [l, b, 0.]].map(rotate))
            .collect(),
        vec![
            1.,
            0.7 + (i % 4) as f64 * 0.08,
            1.,
            1.,
            0.7 + (i % 4) as f64 * 0.08,
            1.,
        ],
    )
    .unwrap();
    let b = Surface::new(
        v.clone(),
        v,
        [[0., y, -2.], [l, y, -2.], [0., y, 5.], [l, y, 5.]]
            .map(rotate)
            .to_vec(),
        vec![1.; 4],
    )
    .unwrap();
    let swapped = i % 2 == 1;
    let rev = [i % 4 >= 2, i % 5 == 0];
    let map = UvAffineMap::new([[0., 1.]; 2], [[2., 7.], [-4., 3.]], swapped, rev).unwrap();
    let b = reparameterize(&b, &map).unwrap();
    let p = a.jet_ordered(0.1, y / 10., 0).unwrap()[0][0];
    // Native B guess intentionally approximate; corrector must recover exact crossing.
    let seed = [0.1, y / 10. + 0.025, 4.5, -0.5];
    let expected = [y / 10., p[0]];
    (a, b, seed, expected)
}

#[test]
fn forty_curved_pairs_trace_both_native_parameter_spaces() {
    for i in 0..40 {
        let (a, b, mut seed, expected) = surfaces(i);
        // use a nearby physical B guess from original X and Z, not fixed matching axes
        let u = 0.1;
        let l = 8. + i as f64 * 0.2;
        let height = 1. + i as f64 * 0.06;
        let w = 0.7 + (i % 4) as f64 * 0.08;
        let den = (1.0 - u) * (1.0 - u) + 2.0 * w * u * (1.0 - u) + u * u;
        let x = l * (w * u * (1.0 - u) + u * u) / den;
        let z = 2.0 * w * u * (1.0 - u) * height / den;
        let native = [x / l, (z + 2.) / 7.];
        let swapped = i % 2 == 1;
        let rev = [i % 4 >= 2, i % 5 == 0];
        for k in 0..2 {
            let j = if swapped { 1 - k } else { k };
            let f = if rev[k] { 1. - native[j] } else { native[j] };
            let domain = [[2., 7.], [-4., 3.]][k];
            seed[k + 2] = domain[0] + (domain[1] - domain[0]) * f;
        }
        let frozen = (a.clone(), b.clone());
        let output =
            trace_surface_pair(&a, &b, seed, TraceAxis::AU, 0.9, TraceOptions::default()).unwrap();
        assert_eq!(
            output.status,
            TraceStatus::ReachedTarget,
            "case {i} {:?}",
            output.status
        );
        assert!(output.samples.len() >= 9);
        assert_eq!(output.samples.last().unwrap().a_uv[0], 0.9);
        for s in &output.samples {
            let p = a.jet_ordered(s.a_uv[0], s.a_uv[1], 0).unwrap()[0][0];
            let q = b.jet_ordered(s.b_uv[0], s.b_uv[1], 0).unwrap()[0][0];
            assert!((s.a_uv[1] - expected[0]).abs() < 1e-8);
            assert!(
                p.into_iter()
                    .zip(q)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt()
                    < 1e-8
            );
            assert!(s.gap_mm < 1e-8);
            assert!((s.tangent_xyz.into_iter().map(|x| x * x).sum::<f64>() - 1.).abs() < 1e-8);
        }
        assert_eq!((a, b), frozen);
    }
}

#[test]
fn invalid_budget_and_singular_coincidence_do_not_report_a_completed_trace() {
    let (a, b, seed, _) = surfaces(0);
    let invalid = TraceOptions {
        max_samples: 1,
        ..TraceOptions::default()
    };
    assert!(trace_surface_pair(&a, &b, seed, TraceAxis::AU, 0.9, invalid).is_err());
    let identical = trace_surface_pair(
        &a,
        &a,
        [0.2, 0.4, 0.2, 0.4],
        TraceAxis::AU,
        0.8,
        TraceOptions::default(),
    )
    .unwrap();
    assert_ne!(identical.status, TraceStatus::ReachedTarget);
    assert!(identical.samples.is_empty());
}

fn branch_pair(tangent: bool) -> (Surface, Surface) {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let v = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let c = if tangent { 0.25 } else { 0.1875 };
    let z = [c, c - 0.5, c];
    let p = (0..3)
        .flat_map(|j| [[0., j as f64 / 2., z[j]], [1., j as f64 / 2., z[j]]])
        .collect();
    let s = Surface::new(a.clone(), v, p, vec![1.; 6]).unwrap();
    let plane = Surface::new(
        a.clone(),
        a,
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    (s, plane)
}
#[test]
fn separately_seeded_disconnected_branches_stay_distinct() {
    let (a, b) = branch_pair(false);
    for v in [0.25, 0.75] {
        let r = trace_surface_pair(
            &a,
            &b,
            [0.1, v + 0.02, 0.1, v + 0.02],
            TraceAxis::AU,
            0.85,
            TraceOptions::default(),
        )
        .unwrap();
        assert_eq!(r.status, TraceStatus::ReachedTarget);
        assert!(r.samples.iter().all(|s| (s.a_uv[1] - v).abs() < 1e-7));
    }
}
#[test]
fn reversed_gauge_and_explicit_budget_stop() {
    let (a, b) = branch_pair(false);
    let r = trace_surface_pair(
        &a,
        &b,
        [0.9, 0.25, 0.9, 0.25],
        TraceAxis::BU,
        0.1,
        TraceOptions::default(),
    )
    .unwrap();
    assert_eq!(r.status, TraceStatus::ReachedTarget);
    for s in &r.samples {
        assert!(s.tangent_xyz[0] < -0.999999);
    }
    let tiny = TraceOptions {
        max_samples: 3,
        ..TraceOptions::default()
    };
    let partial =
        trace_surface_pair(&a, &b, [0.1, 0.25, 0.1, 0.25], TraceAxis::AU, 0.9, tiny).unwrap();
    assert_eq!(partial.status, TraceStatus::BudgetExhausted);
    assert_eq!(partial.samples.len(), 3);
    assert!(partial.samples.last().unwrap().a_uv[0] < 0.9);
}
#[test]
fn true_tangent_seed_is_not_a_regular_curve() {
    let (a, b) = branch_pair(true);
    let t = trace_surface_pair(
        &a,
        &b,
        [0.2, 0.5, 0.2, 0.5],
        TraceAxis::AU,
        0.8,
        TraceOptions::default(),
    )
    .unwrap();
    assert_eq!(t.status, TraceStatus::SingularOrTangential);
    assert!(t.samples.is_empty());
}

#[test]
fn v_gauge_for_either_original_surface() {
    let (a, b) = branch_pair(false);
    let map = UvAffineMap::new([[0., 1.]; 2], [[4., 6.], [7., 11.]], true, [false, true]).unwrap();
    let a = reparameterize(&a, &map).unwrap();
    let b = reparameterize(&b, &map).unwrap();
    for axis in [TraceAxis::AV, TraceAxis::BV] {
        let r = trace_surface_pair(
            &a,
            &b,
            [4.5, 10.6, 4.5, 10.6],
            axis,
            7.4,
            TraceOptions::default(),
        )
        .unwrap();
        assert_eq!(r.status, TraceStatus::ReachedTarget);
        assert!(r.samples.iter().all(|s| (s.a_uv[0] - 4.5).abs() < 1e-8
            && s.gap_mm <= 1e-8
            && s.tangent_xyz[0] > 0.999999));
    }
}

#[test]
fn twenty_genuinely_curved_pairs_need_no_common_projection() {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    for i in 0..20 {
        let l = 10. + 0.1 * i as f64;
        let h = 1. + 0.02 * i as f64;
        let base = 2.;
        let amp = 2. + 0.1 * i as f64;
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
        // B is an exactly extruded native parabola in its own parameter
        // (vertical projection collapses one direction, unlike A).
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
        let start = 0.1;
        let seed = [
            start,
            (base + amp * start * start) / 10. + 0.01,
            start,
            (2. + 2. * h * start * (1. - start)) / 7.,
        ];
        let r =
            trace_surface_pair(&a, &b, seed, TraceAxis::AU, 0.9, TraceOptions::default()).unwrap();
        assert_eq!(r.status, TraceStatus::ReachedTarget);
        assert!(r.samples.iter().any(|s| s.gauge_determinant < 0.999));
        for s in r.samples {
            let x = s.a_uv[0];
            assert!((s.a_uv[1] - (base + amp * x * x) / 10.).abs() < 1e-8);
            assert!((s.b_uv[0] - x).abs() < 1e-8);
            assert!((s.b_uv[1] - (2. + 2. * h * x * (1. - x)) / 7.).abs() < 1e-8);
            assert!(s.gap_mm < 1e-8);
        }
    }
}
