#[path = "support/multiverse_tradeoff_fixture.rs"]
mod fixture;
use fixture::tradeoff_fixture;
use witness_x::{
    constraints::SolveError,
    multiverse::{
        generate_variants, generate_variants_with_preferences, MultiverseError, SourceLock,
        VariantMetrics, VariantRejection, VariantState,
    },
    network::NetworkError,
};
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |s, (x, y)| s.hypot(x - y))
}
fn dominates(a: VariantMetrics, b: VariantMetrics) -> bool {
    a.fairness <= b.fairness
        && a.rms_displacement_mm <= b.rms_displacement_mm
        && a.weighted_preference_rms_mm <= b.weighted_preference_rms_mm
        && (a.fairness < b.fairness
            || a.rms_displacement_mm < b.rms_displacement_mm
            || a.weighted_preference_rms_mm < b.weighted_preference_rms_mm)
}
#[test]
fn independent_native_handles_produce_real_pareto_tradeoffs_with_unchanged_locks() {
    let (mut doc, request, preferences) = tradeoff_fixture();
    let source = doc.network().surfaces().to_vec();
    let set = generate_variants_with_preferences(&doc, &request, &preferences).unwrap();
    assert_eq!(set.reports().len(), 30);
    assert_eq!(set.ranked_ids().len(), 8, "{:?}", set.reports());
    assert!(set.minimum_pairwise_rms_mm().unwrap() > request.options.minimum_rms_separation_mm);
    let mut first_front = 0;
    let mut dominated = 0;
    for (i, &id) in set.ranked_ids().iter().enumerate() {
        let r = &set.reports()[id];
        let VariantState::Feasible {
            metrics,
            rank,
            pareto_front,
        } = r.state
        else {
            panic!("infeasible ranked");
        };
        assert_eq!(rank, i + 1);
        if pareto_front == 1 {
            first_front += 1;
        } else {
            dominated += 1;
        }
        let surfaces = &set.candidate(id).unwrap().surfaces;
        for (h, &offset) in request.handles.iter().zip(&r.offsets_mm) {
            let original = source[h.patch].jet_ordered(h.uv[0], h.uv[1], 0).unwrap()[0][0];
            let actual = surfaces[h.patch].jet_ordered(h.uv[0], h.uv[1], 0).unwrap()[0][0];
            assert!(distance(actual, [original[0], original[1], original[2] + offset]) <= 1e-8);
        }
        for lock in &request.shared_locks {
            match *lock {
                SourceLock::Pole { patch, u, v } => assert!(
                    distance(
                        source[patch].poles()[v * 5 + u],
                        surfaces[patch].poles()[v * 5 + u]
                    ) <= 1e-8
                ),
                SourceLock::Point { patch, uv } => assert!(
                    distance(
                        source[patch].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0],
                        surfaces[patch].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
                    ) <= 1e-8
                ),
            }
        }
        for k in 0..=200 {
            let t = k as f64 / 200.;
            let a = surfaces[0].jet_ordered(1., t, 2).unwrap();
            let b = surfaces[1].jet_ordered(0., t, 2).unwrap();
            for k in 0..=2 {
                assert!(distance(a[k][0], b[k][0]) / 100_f64.powi(k as i32) <= 1e-8);
            }
        }
        let mut sum = 0.;
        let mut weight = 0.;
        for (p, d) in preferences.iter().zip(&r.preference_residuals) {
            let original = source[p.patch].jet_ordered(p.uv[0], p.uv[1], 0).unwrap()[0][0];
            let actual = surfaces[p.patch].jet_ordered(p.uv[0], p.uv[1], 0).unwrap()[0][0];
            let target = std::array::from_fn(|k| original[k] + p.preferred_offset_mm[k]);
            let error = distance(actual, target);
            assert_eq!(d.actual_mm, actual);
            assert_eq!(d.target_mm, target);
            assert!((d.error_mm - error).abs() < 1e-12);
            sum += p.weight * error * error;
            weight += p.weight;
        }
        assert_eq!(r.preference_residuals.len(), preferences.len());
        assert!((metrics.weighted_preference_rms_mm - (sum / weight).sqrt()).abs() < 1e-12);
        assert!(
            (r.preference_residuals[3].error_mm - 1.).abs() < 1e-8,
            "protected point preference must remain unmet"
        );
        for &other in set.ranked_ids() {
            let VariantState::Feasible {
                metrics: b,
                pareto_front: f,
                ..
            } = set.reports()[other].state
            else {
                unreachable!()
            };
            if dominates(metrics, b) {
                assert!(pareto_front < f);
            }
        }
    }
    assert!(
        first_front >= 2 && dominated >= 1,
        "first={first_front}, dominated={dominated}"
    );
    assert_eq!(
        set.reports()
            .iter()
            .filter(|r| matches!(
                r.state,
                VariantState::Rejected(VariantRejection::Network(NetworkError::Solve(
                    SolveError::Infeasible
                )))
            ))
            .count(),
        15
    );
    assert!(set.reports().iter().any(|r| matches!(
        r.state,
        VariantState::Rejected(VariantRejection::VariantDuplicate { .. })
    )));
    assert!(set.reports().iter().any(|r| matches!(
        r.state,
        VariantState::Rejected(VariantRejection::MovementLimit { .. })
    )));
    let winner = set.ranked_ids()[0];
    assert_eq!(&set.reports()[winner].offsets_mm[..2], &[3., -3.]);
    let chosen = set.candidate(winner).unwrap().surfaces.clone();
    set.commit(&mut doc, winner).unwrap();
    assert_eq!(doc.network().surfaces(), chosen);
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), source);
}
#[test]
fn preferences_change_only_order_not_geometry_and_invalid_preferences_are_rejected() {
    let (doc, request, prefs) = tradeoff_fixture();
    let no_prefs = generate_variants(&doc, &request).unwrap();
    let ranked = generate_variants_with_preferences(&doc, &request, &prefs).unwrap();
    let repeat = generate_variants_with_preferences(&doc, &request, &prefs).unwrap();
    assert_eq!(ranked.reports(), repeat.reports());
    assert_eq!(ranked.ranked_ids(), repeat.ranked_ids());
    assert_ne!(no_prefs.ranked_ids()[0], ranked.ranked_ids()[0]);
    for &id in ranked.ranked_ids() {
        assert_eq!(ranked.candidate(id), no_prefs.candidate(id));
        assert_eq!(ranked.candidate(id), repeat.candidate(id));
    }
    let mut invalid = prefs.clone();
    invalid[0].weight = 0.;
    assert!(matches!(
        generate_variants_with_preferences(&doc, &request, &invalid),
        Err(MultiverseError::InvalidInput)
    ));
    invalid = prefs.clone();
    invalid[0].uv = [2., 2.];
    assert!(matches!(
        generate_variants_with_preferences(&doc, &request, &invalid),
        Err(MultiverseError::InvalidInput)
    ));
    assert_eq!(doc.revision(), 0);
}
