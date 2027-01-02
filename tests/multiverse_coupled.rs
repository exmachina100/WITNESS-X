#[path = "support/multiverse_tradeoff_fixture.rs"]
mod fixture;

use fixture::tradeoff_fixture;
use witness_x::multiverse::{
    generate_coupled_variants, generate_variants_with_preferences, CoupledHandle,
    CoupledVariantRequest, MultiverseError, SourceLock, VariantRejection, VariantState,
};

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |d, (x, y)| d.hypot(x - y))
}

fn coupled() -> (
    witness_x::spline_network::SplineDocument,
    CoupledVariantRequest,
    Vec<witness_x::multiverse::PreferenceTarget>,
) {
    let (doc, original, prefs) = tradeoff_fixture();
    let handles = original
        .handles
        .iter()
        .map(|h| CoupledHandle {
            patch: h.patch,
            uv: h.uv,
            direction: h.direction,
        })
        .collect();
    let offsets_mm = vec![
        vec![-3., 3., 0.],
        vec![-2., 2., 0.],
        vec![-1., 1., 0.],
        vec![0., 0., 0.],
        vec![1., -1., 0.],
        vec![2., -2., 0.],
        vec![3., -3., 0.],
        vec![3., -3., 0.],
        vec![3., -3., 1.],
        vec![60., -60., 0.],
    ];
    (
        doc,
        CoupledVariantRequest {
            shared_locks: original.shared_locks,
            handles,
            offsets_mm,
            options: original.options,
        },
        prefs,
    )
}

#[test]
fn sparse_linked_recipes_are_real_alternatives_without_a_cartesian_explosion() {
    let (mut doc, request, preferences) = coupled();
    let source = doc.network().surfaces().to_vec();
    let set = generate_coupled_variants(&doc, &request, &preferences).unwrap();
    let repeat = generate_coupled_variants(&doc, &request, &preferences).unwrap();
    assert_eq!(set.reports(), repeat.reports());
    assert_eq!(set.ranked_ids(), repeat.ranked_ids());
    assert_eq!(set.reports().len(), request.offsets_mm.len());
    assert_eq!(set.ranked_ids().len(), 6, "{:?}", set.reports());
    for (id, r) in set.reports().iter().enumerate() {
        assert_eq!(r.id, id);
        assert_eq!(r.offsets_mm, request.offsets_mm[id]);
        match r.state {
            VariantState::Feasible { rank, .. } => {
                assert_eq!(set.ranked_ids()[rank - 1], id);
                let candidate = set.candidate(id).unwrap();
                assert_eq!(repeat.candidate(id), Some(candidate));
                for (h, &amplitude) in request.handles.iter().zip(&r.offsets_mm) {
                    let old = source[h.patch].jet_ordered(h.uv[0], h.uv[1], 0).unwrap()[0][0];
                    let new = candidate.surfaces[h.patch]
                        .jet_ordered(h.uv[0], h.uv[1], 0)
                        .unwrap()[0][0];
                    assert!(distance(new, [old[0], old[1], old[2] + amplitude]) <= 1e-8);
                }
                for lock in &request.shared_locks {
                    let (old, new) = match *lock {
                        SourceLock::Pole { patch, u, v } => (
                            source[patch].poles()[v * 5 + u],
                            candidate.surfaces[patch].poles()[v * 5 + u],
                        ),
                        SourceLock::Point { patch, uv } => (
                            source[patch].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0],
                            candidate.surfaces[patch]
                                .jet_ordered(uv[0], uv[1], 0)
                                .unwrap()[0][0],
                        ),
                    };
                    assert!(distance(old, new) <= 1e-8);
                }
                for k in 0..=200 {
                    let t = k as f64 / 200.;
                    let a = candidate.surfaces[0].jet_ordered(1., t, 2).unwrap();
                    let b = candidate.surfaces[1].jet_ordered(0., t, 2).unwrap();
                    for k in 0..=2 {
                        assert!(distance(a[k][0], b[k][0]) / 100_f64.powi(k as i32) <= 1e-8);
                    }
                }
                for (a, b) in source.iter().zip(&candidate.surfaces) {
                    assert_eq!(a.axes(), b.axes());
                    assert_eq!(a.weights(), b.weights());
                }
            }
            VariantState::Rejected(_) => assert!(set.candidate(id).is_none()),
        }
    }
    assert!(matches!(
        set.reports()[3].state,
        VariantState::Rejected(VariantRejection::SourceDuplicate { .. })
    ));
    assert!(matches!(
        set.reports()[7].state,
        VariantState::Rejected(VariantRejection::VariantDuplicate {
            preferred_id: 6,
            ..
        })
    ));
    assert!(matches!(
        set.reports()[8].state,
        VariantState::Rejected(VariantRejection::Network(_))
    ));
    assert!(matches!(
        set.reports()[9].state,
        VariantState::Rejected(VariantRejection::MovementLimit { .. })
    ));
    let winner = set.ranked_ids()[0];
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.network().surfaces(), source);
    let chosen = set.candidate(winner).unwrap().surfaces.clone();
    set.commit(&mut doc, winner).unwrap();
    assert_eq!(doc.network().surfaces(), chosen);
    assert!(repeat.commit(&mut doc, winner).is_err());
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), source);
}

#[test]
fn explicit_full_product_matches_legacy_exactly() {
    let (doc, original, prefs) = tradeoff_fixture();
    let legacy = generate_variants_with_preferences(&doc, &original, &prefs).unwrap();
    let mut request = coupled().1;
    request.offsets_mm = legacy
        .reports()
        .iter()
        .map(|r| r.offsets_mm.clone())
        .collect();
    let explicit = generate_coupled_variants(&doc, &request, &prefs).unwrap();
    assert_eq!(legacy.reports(), explicit.reports());
    assert_eq!(legacy.ranked_ids(), explicit.ranked_ids());
    assert_eq!(
        legacy.minimum_pairwise_rms_mm(),
        explicit.minimum_pairwise_rms_mm()
    );
    for id in 0..legacy.reports().len() {
        assert_eq!(legacy.candidate(id), explicit.candidate(id));
    }
}

#[test]
fn malformed_recipes_fail_before_any_edit() {
    let (doc, request, prefs) = coupled();
    let mut invalids = Vec::new();
    let mut r = request.clone();
    r.offsets_mm.clear();
    invalids.push(r);
    let mut r = request.clone();
    r.offsets_mm = vec![vec![1., -1., 0.]; 33];
    invalids.push(r);
    let mut r = request.clone();
    r.offsets_mm[0].pop();
    invalids.push(r);
    let mut r = request.clone();
    r.offsets_mm[0].push(0.);
    invalids.push(r);
    let mut r = request.clone();
    r.offsets_mm[0][0] = f64::NAN;
    invalids.push(r);
    let mut r = request.clone();
    r.offsets_mm[0][0] = 1000001.;
    invalids.push(r);
    let mut r = request.clone();
    r.handles[0].direction = [0.; 3];
    invalids.push(r);
    for invalid in invalids {
        assert!(matches!(
            generate_coupled_variants(&doc, &invalid, &prefs),
            Err(MultiverseError::InvalidInput)
        ));
    }
    assert_eq!(doc.revision(), 0);
}
