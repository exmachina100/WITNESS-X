#[path = "support/multiverse_fixture.rs"]
mod fixture;
use fixture::fixture;
use witness_x::{
    constraints::SolveError,
    multiverse::{generate_variants, MultiverseError, SourceLock, VariantRejection, VariantState},
    network::NetworkError,
    spline_network::{SplineDocument, SplineNetwork},
};
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |d, (x, y)| d.hypot(x - y))
}
#[test]
fn three_distinct_guarded_alternatives_with_exact_shared_locks_and_native_seam() {
    let (document, request) = fixture();
    let source = document.network().surfaces().to_vec();
    let original_handle = source[0].jet_ordered(1., 0.5, 0).unwrap()[0][0];
    let set = generate_variants(&document, &request).unwrap();
    assert_eq!(set.reports().len(), 12);
    assert_eq!(set.ranked_ids().len(), 3, "{:?}", set.reports());
    assert!(set.minimum_pairwise_rms_mm().unwrap() >= request.options.minimum_rms_separation_mm);
    assert_eq!(set.source_revision(), 0);
    for (rank, &id) in set.ranked_ids().iter().enumerate() {
        let report = &set.reports()[id];
        let VariantState::Feasible {
            metrics,
            rank: reported_rank,
            ..
        } = report.state
        else {
            panic!("rejected ranked alternative")
        };
        assert_eq!(rank + 1, reported_rank);
        assert!(
            metrics.max_lock_residual_mm <= 1e-8
                && metrics.max_handle_residual_mm <= 1e-8
                && metrics.max_seam_residual <= 1e-8
        );
        let surfaces = &set.candidate(id).unwrap().surfaces;
        let p = surfaces[0].jet_ordered(1., 0.5, 0).unwrap()[0][0];
        assert!(
            gap(
                p,
                [
                    original_handle[0],
                    original_handle[1],
                    original_handle[2] + report.offsets_mm[0]
                ]
            ) <= 1e-8
        );
        for lock in &request.shared_locks {
            match *lock {
                SourceLock::Pole { patch, u, v } => assert!(
                    gap(
                        source[patch].poles()[v * 5 + u],
                        surfaces[patch].poles()[v * 5 + u]
                    ) <= 1e-8
                ),
                SourceLock::Point { patch, uv } => assert!(
                    gap(
                        source[patch].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0],
                        surfaces[patch].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
                    ) <= 1e-8
                ),
            }
        }
        // Independently replay dense original native seam stations, through
        // parametric order 2 in the shared physical-width coordinate.
        for i in 0..=200 {
            let t = i as f64 / 200.;
            let a = surfaces[0].jet_ordered(1., t, 2).unwrap();
            let b = surfaces[1].jet_ordered(0., t, 2).unwrap();
            for k in 0..=2 {
                assert!(gap(a[k][0], b[k][0]) / 100_f64.powi(k as i32) <= 1e-8);
            }
        }
        for (a, b) in surfaces.iter().zip(&source) {
            assert_eq!(a.axes(), b.axes());
            assert_eq!(a.weights(), b.weights());
        }
    }
    // Six conflicting nonzero targets on a locked point are explicitly refused.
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
        6
    );
    assert!(set.reports().iter().any(|r| matches!(
        r.state,
        VariantState::Rejected(VariantRejection::SourceDuplicate { .. })
    )));
    assert!(set.reports().iter().any(|r| matches!(
        r.state,
        VariantState::Rejected(VariantRejection::VariantDuplicate { .. })
    )));
    assert!(set.reports().iter().any(|r| matches!(
        r.state,
        VariantState::Rejected(VariantRejection::MovementLimit { .. })
    )));
    assert_eq!(document.network().surfaces(), source);
    assert_eq!(document.revision(), 0);
}
#[test]
fn deterministic_pareto_ranking_and_transactional_selection_rollback() {
    let (mut document, request) = fixture();
    let source = document.network().surfaces().to_vec();
    let a = generate_variants(&document, &request).unwrap();
    let b = generate_variants(&document, &request).unwrap();
    assert_eq!(a.reports(), b.reports());
    assert_eq!(a.ranked_ids(), b.ranked_ids());
    for &id in a.ranked_ids() {
        assert_eq!(a.candidate(id), b.candidate(id));
    }
    // No later feasible candidate dominates an earlier feasible candidate
    // on both of the declared physical objectives.
    for (i, &a_id) in a.ranked_ids().iter().enumerate() {
        let VariantState::Feasible { metrics: x, .. } = a.reports()[a_id].state else {
            unreachable!()
        };
        for &b_id in &a.ranked_ids()[i + 1..] {
            let VariantState::Feasible { metrics: y, .. } = a.reports()[b_id].state else {
                unreachable!()
            };
            assert!(
                !(y.fairness <= x.fairness
                    && y.rms_displacement_mm <= x.rms_displacement_mm
                    && (y.fairness < x.fairness || y.rms_displacement_mm < x.rms_displacement_mm))
            );
        }
    }
    let id = a.ranked_ids()[0];
    let candidate = a.candidate(id).unwrap().surfaces.clone();
    a.commit(&mut document, id).unwrap();
    assert_eq!(document.revision(), 1);
    assert_eq!(document.network().surfaces(), candidate);
    assert_eq!(
        b.commit(&mut document, id),
        Err(MultiverseError::Commit(NetworkError::StaleProposal))
    );
    document.undo().unwrap();
    assert_eq!(document.network().surfaces(), source);
    assert_eq!(document.revision(), 2);
}
#[test]
fn reject_unadmitted_request_and_foreign_or_refused_alternative_without_mutation() {
    let (mut doc, request) = fixture();
    let source = doc.network().surfaces().to_vec();
    let mut bad = request.clone();
    bad.handles[0].direction = [0.; 3];
    assert!(matches!(
        generate_variants(&doc, &bad),
        Err(MultiverseError::InvalidInput)
    ));
    let mut bad = request.clone();
    bad.handles
        .extend([bad.handles[0].clone(), bad.handles[0].clone()]);
    assert!(matches!(
        generate_variants(&doc, &bad),
        Err(MultiverseError::InvalidInput)
    ));
    let unguarded =
        SplineDocument::new(SplineNetwork::new(source.clone(), vec![]).unwrap()).unwrap();
    assert!(matches!(
        generate_variants(&unguarded, &request),
        Err(MultiverseError::UnguardedNetwork)
    ));
    let set = generate_variants(&doc, &request).unwrap();
    assert_eq!(
        set.commit(&mut doc, 1),
        Err(MultiverseError::RejectedVariant)
    );
    let (mut foreign, _) = fixture();
    let set = generate_variants(&doc, &request).unwrap();
    let id = set.ranked_ids()[0];
    assert_eq!(
        set.commit(&mut foreign, id),
        Err(MultiverseError::Commit(NetworkError::StaleProposal))
    );
    assert_eq!(doc.revision(), 0);
    assert_eq!(foreign.revision(), 0);
    assert_eq!(doc.network().surfaces(), source);
    assert_eq!(foreign.network().surfaces(), source);
}
