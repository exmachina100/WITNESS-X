use witness_x::{
    differential::analyze,
    healing::repair_rectangular_native_shell,
    immunity::{
        Actionability, DefectKind, ImmunityDocument, ImmunityError, ImmunityPolicy,
        ImmunityPreview, MixedImmunityPreview, ProtectedHardpoint, RefusalReason, RepairMethod,
    },
    nurbs::{Axis, Surface},
    sewing::{NativeSewArc, NativeSewFace},
    trim::FreeTrimRegion,
};
fn fixture(gap: f64, rational: bool) -> Vec<NativeSewFace> {
    let c = [
        [0., 0., 0.],
        [3., 0., 0.],
        [3., 3., 0.],
        [0., 3., 0.],
        [0., 0., 3.],
        [3., 0., 3.],
        [3., 3., 3.],
        [0., 3., 3.],
    ];
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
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
        let corners = [c[v[0]], c[v[1]], c[v[3]], c[v[2]]];
        let mut poles = Vec::new();
        for j in 0..3 {
            for k in 0..3 {
                let u = k as f64 / 2.;
                let v = j as f64 / 2.;
                let mut p = std::array::from_fn(|d| {
                    (1. - u) * (1. - v) * corners[0][d]
                        + u * (1. - v) * corners[1][d]
                        + (1. - u) * v * corners[2][d]
                        + u * v * corners[3][d]
                });
                p[0] += gap * i as f64;
                if j == 1 && k == 1 {
                    p[[2, 2, 1, 0, 1, 0][i]] += if [0, 2, 5].contains(&i) {
                        -0.1875
                    } else {
                        0.1875
                    };
                }
                poles.push(p);
            }
        }
        let w = [1., 0.5, 1.];
        let weights = if rational {
            (0..3)
                .flat_map(|j| (0..3).map(move |k| w[j] * w[k]))
                .collect()
        } else {
            vec![1.; 9]
        };
        let surface = Surface::new(axis.clone(), axis.clone(), poles, weights).unwrap();
        NativeSewFace {
            id: i as u64 + 1,
            region: FreeTrimRegion::untrimmed(surface).unwrap(),
            reversed: false,
            arcs: (0..4)
                .map(|j| {
                    let a = v[j] as u64;
                    let b = v[(j + 1) % 4] as u64;
                    NativeSewArc {
                        edge_id: 100 + 10 * a.min(b) + a.max(b),
                        vertices: [a + 1, b + 1],
                    }
                })
                .collect(),
        }
    })
    .collect()
}
fn curvature_fixture(bulge: f64) -> Vec<NativeSewFace> {
    let mut faces = fixture(0., true);
    for (i, f) in faces.iter_mut().enumerate() {
        let s = f.region.surface();
        let axis = [2, 2, 1, 0, 1, 0][i];
        let plane = s.poles()[0][axis];
        let mut poles = s.poles().to_vec();
        poles[4][axis] = plane + if [2, 4].contains(&i) { bulge } else { 0. };
        let candidate = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            poles,
            s.weights().to_vec(),
        )
        .unwrap();
        f.region = FreeTrimRegion::untrimmed(candidate).unwrap();
    }
    faces
}

const GAP: f64 = 0.0001220703125;
const BULGE: f64 = 0.001953125;
fn mixed() -> Vec<NativeSewFace> {
    let mut faces = curvature_fixture(BULGE);
    // Face 4 lies exactly on x=3; tangent shift in y at the midpoint of
    // its first boundary arc creates a genuine G0 gap without bending it.
    let face = &mut faces[3];
    let old = face.region.surface();
    let mut poles = old.poles().to_vec();
    poles[1][1] += GAP;
    face.region = FreeTrimRegion::untrimmed(
        Surface::new(
            old.axes().0.clone(),
            old.axes().1.clone(),
            poles,
            old.weights().to_vec(),
        )
        .unwrap(),
    )
    .unwrap();
    faces
}
fn policy_mixed() -> ImmunityPolicy {
    ImmunityPolicy {
        repair_budget_mm: 0.003,
        sewing_tolerance_mm: 1e-7,
        protected_face_ids: vec![1, 2, 6],
        protected_hardpoints: vec![ProtectedHardpoint {
            face_id: 1,
            uv: [0.5, 0.5],
            max_move_mm: 1e-12,
        }],
        max_abs_principal_curvature_per_mm: Some(1e-5),
    }
}
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}
// Downstream exhaustive matching remains valid without a wildcard.
fn legacy_exhaustive_method_match(method: RepairMethod) -> u8 {
    match method {
        RepairMethod::Compatible => 0,
        RepairMethod::ExactRationalReconcile => 1,
        RepairMethod::PlanarCurvatureRelaxation => 2,
    }
}
#[test]
fn mixed_real_gap_and_curvature_defects_repair_once_or_not_at_all() {
    let original = mixed();
    let oracle = curvature_fixture(0.);
    let mut doc = ImmunityDocument::new(original.clone(), policy_mixed()).unwrap();
    let before = doc.diagnose();
    assert!(before
        .issues
        .iter()
        .any(|x| matches!(x.kind, DefectKind::SeamGap { .. })
            && x.actionability == Actionability::RepairCandidate));
    for face_id in [3, 5] {
        assert!(before.issues.iter().any(|x| matches!(x.kind,
            DefectKind::CurvatureExceeded { face_id: id, measured_per_mm, .. }
            if id == face_id && measured_per_mm > 1e-5)
            && x.actionability == Actionability::RepairCandidate));
    }
    assert_eq!(doc.faces(), original);
    assert_eq!(doc.revision(), 0);
    assert!(matches!(doc.preview(), ImmunityPreview::Refused(r)
        if r.reason == RefusalReason::NoAdmittedRepair));
    assert_eq!(legacy_exhaustive_method_match(RepairMethod::Compatible), 0);
    assert_eq!(
        legacy_exhaustive_method_match(RepairMethod::ExactRationalReconcile),
        1
    );
    assert_eq!(
        legacy_exhaustive_method_match(RepairMethod::PlanarCurvatureRelaxation),
        2
    );
    let MixedImmunityPreview::Repair(proposal) = doc.preview_mixed() else {
        panic!("mixed source defects need a single admitted atomic repair");
    };

    assert_eq!(proposal.before(), &before);
    // Independently run the two pre-existing bounded operators on the
    // same immutable source; the mixed proposal must equal their admitted
    // composition rather than merely publishing a healthy-looking result.
    let policy = policy_mixed();
    let seam = repair_rectangular_native_shell(
        &original,
        &[1, 2, 3, 5, 6],
        policy.repair_budget_mm,
        policy.sewing_tolerance_mm,
    )
    .unwrap();
    let mid = ImmunityDocument::new(seam.shell.faces().to_vec(), policy).unwrap();
    let report = mid.diagnose();
    assert!(report.original_or_candidate_sewing_error.is_none());
    assert!(report.issues.iter().all(|issue| {
        issue.actionability != Actionability::Refuse
            && (issue.actionability != Actionability::RepairCandidate
                || matches!(issue.kind, DefectKind::CurvatureExceeded { .. }))
    }));
    assert!(
        matches!(mid.preview_mixed(), MixedImmunityPreview::Refused(r)
        if r.reason == RefusalReason::NoAdmittedRepair)
    );
    let ImmunityPreview::Repair(planar) = mid.preview() else {
        panic!("independent second stage must admit original curvature targets");
    };
    assert_eq!(planar.method(), RepairMethod::PlanarCurvatureRelaxation);
    assert_eq!(planar.shell(), proposal.shell());
    let mut composed = 0.0_f64;
    for &(id, seam_bound) in &seam.face_bounds_mm {
        let planar_bound = planar
            .measurements()
            .curvature_repairs
            .iter()
            .find(|r| r.face_id == id)
            .map_or(0.0, |r| r.displacement_upper_mm);
        if [3, 5].contains(&id) {
            assert_eq!(seam_bound, 0.);
        }
        if id == 4 {
            assert_eq!(planar_bound, 0.);
        }
        let bound = if seam_bound == 0. {
            planar_bound
        } else if planar_bound == 0. {
            seam_bound
        } else {
            (seam_bound + planar_bound).next_up()
        };
        composed = composed.max(bound);
    }
    assert_eq!(
        composed,
        proposal.measurements().whole_support_displacement_upper_mm
    );
    let before_gap = before
        .seams
        .iter()
        .map(|s| s.max_sample_gap_mm)
        .fold(0.0_f64, f64::max);
    assert!((before_gap - GAP / 3.).abs() <= 1e-12);
    println!("mixed independent stages: source seam gap={before_gap:e}, seam bound={:e}, planar bound={:e}, composed per-face bound={composed:e}, intermediate sewn=true",
        seam.max_support_displacement_upper_mm, planar.measurements().whole_support_displacement_upper_mm);
    let out = proposal.shell().faces();
    assert_eq!(
        (
            out.len(),
            proposal.shell().edges().len(),
            proposal.shell().vertex_count()
        ),
        (6, 12, 8)
    );
    assert!(proposal.after().is_healthy());
    assert!(proposal.measurements().whole_support_displacement_upper_mm <= 0.003);
    assert!(proposal.measurements().max_paired_lift_bound_mm <= 1e-7);
    assert!(proposal.measurements().min_projected_normal_lower_bound > 0.);
    assert!(proposal.measurements().max_protected_hardpoint_move_mm <= 1e-12);
    assert_eq!(proposal.measurements().curvature_repairs.len(), 2);
    for c in &proposal.measurements().curvature_repairs {
        assert!(c.before_peak_curvature_per_mm > 1e-5);
        assert_eq!(c.certified_planar_curvature_per_mm, 0.);
        assert!(c.after_peak_curvature_per_mm <= 1e-5);
    }
    let mut max_deviation = 0.0_f64;
    for old in &original {
        let new = out.iter().find(|f| f.id == old.id).unwrap();
        let expected = oracle.iter().find(|f| f.id == old.id).unwrap();
        assert_eq!(new.arcs, old.arcs);
        assert_eq!(new.reversed, old.reversed);
        assert_eq!(new.region.loops(), old.region.loops());
        let a = old.region.surface();
        let b = new.region.surface();
        let c = expected.region.surface();
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        if [1, 2, 6].contains(&old.id) {
            assert_eq!(new, old);
        }
        for k in 0..a.poles().len() {
            let allowed = ([3, 5].contains(&old.id) && k == 4) || (old.id == 4 && k == 1);
            if !allowed {
                assert_eq!(a.poles()[k], b.poles()[k]);
            }
            assert_eq!(b.poles()[k], c.poles()[k]);
        }
        for i in 0..=20 {
            for j in 0..=20 {
                let [u, v] = [i as f64 / 20., j as f64 / 20.];
                let p = a.jet(u, v).unwrap()[0][0];
                let jet = b.jet(u, v).unwrap();
                let q = jet[0][0];
                let reference = c.jet(u, v).unwrap()[0][0];
                max_deviation = max_deviation.max(distance(p, q));
                assert!(distance(q, reference) <= 1e-12);
                assert!(analyze(&jet)
                    .unwrap()
                    .principal
                    .iter()
                    .all(|x| x.abs() <= 1e-5));
            }
        }
    }
    let mut paired = std::collections::BTreeMap::<u64, Vec<(&NativeSewFace, usize)>>::new();
    for f in out {
        for (i, arc) in f.arcs.iter().enumerate() {
            paired.entry(arc.edge_id).or_default().push((f, i));
        }
    }
    assert_eq!(paired.len(), 12);
    let mut paired_peak = 0.0_f64;
    for uses in paired.values() {
        let [(a, i), (b, j)] = uses.as_slice() else {
            panic!("unpaired edge")
        };
        let same = a.arcs[*i].vertices == b.arcs[*j].vertices;
        let lift = |f: &NativeSewFace, arc: usize, t: f64| {
            let c = &f.region.loops()[0][arc];
            let [lo, hi] = c.axis().domain();
            let uv = c.jet(lo + (hi - lo) * t).unwrap()[0];
            f.region.surface().jet(uv[0], uv[1]).unwrap()[0][0]
        };
        for k in 0..=24 {
            let t = k as f64 / 24.;
            paired_peak = paired_peak.max(distance(
                lift(a, *i, t),
                lift(b, *j, if same { t } else { 1. - t }),
            ));
        }
    }
    assert!(paired_peak <= 1e-7);
    assert!(max_deviation <= proposal.measurements().whole_support_displacement_upper_mm + 1e-12);
    println!("mixed 2646 original stations max displacement={max_deviation:e}, 300 paired stations gap={paired_peak:e}, measurements={:?}",proposal.measurements());
    assert_eq!(doc.faces(), original);
    let mut foreign = ImmunityDocument::new(original.clone(), policy_mixed()).unwrap();
    assert!(matches!(
        foreign.commit_mixed(&proposal),
        Err(ImmunityError::ForeignProposal)
    ));
    assert_eq!(foreign.faces(), original);
    assert_eq!(foreign.revision(), 0);
    doc.commit_mixed(&proposal).unwrap();
    assert_eq!(doc.revision(), 1);
    assert!(matches!(
        doc.commit_mixed(&proposal),
        Err(ImmunityError::StaleProposal)
    ));
    assert_eq!(doc.revision(), 1);
    assert_eq!(doc.faces(), proposal.shell().faces());
    assert!(matches!(
        doc.preview_mixed(),
        MixedImmunityPreview::Healthy(_)
    ));
}
#[test]
fn mixed_over_budget_or_protected_internal_target_does_not_partially_publish() {
    for pol in [
        ImmunityPolicy {
            protected_face_ids: vec![1, 2, 4, 6],
            ..policy_mixed()
        },
        ImmunityPolicy {
            repair_budget_mm: 0.001,
            ..policy_mixed()
        },
        ImmunityPolicy {
            protected_hardpoints: vec![ProtectedHardpoint {
                face_id: 3,
                uv: [0.5, 0.5],
                max_move_mm: 1e-12,
            }],
            ..policy_mixed()
        },
    ] {
        let original = mixed();
        let doc = ImmunityDocument::new(original.clone(), pol).unwrap();
        assert!(matches!(
            doc.preview_mixed(),
            MixedImmunityPreview::Refused(_)
        ));
        assert_eq!(doc.faces(), original);
        assert_eq!(doc.revision(), 0);
    }
}
