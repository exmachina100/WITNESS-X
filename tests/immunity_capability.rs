use witness_x::{
    immunity::{
        Actionability, DefectKind, ImmunityDocument, ImmunityError, ImmunityPolicy,
        ImmunityPreview, ProtectedHardpoint, RefusalReason, RepairMethod,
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
fn policy() -> ImmunityPolicy {
    ImmunityPolicy {
        repair_budget_mm: 0.003,
        sewing_tolerance_mm: 1e-7,
        protected_face_ids: vec![1],
        protected_hardpoints: vec![ProtectedHardpoint {
            face_id: 1,
            uv: [0.5, 0.5],
            max_move_mm: 1e-12,
        }],
        max_abs_principal_curvature_per_mm: None,
    }
}
#[test]
fn diagnose_repair_independent_validation_and_revision_bound_acceptance() {
    let faces = fixture(0.0001220703125, true);
    let snapshot = faces.clone();
    let mut doc = ImmunityDocument::new(faces.clone(), policy()).unwrap();
    let initial = doc.diagnose();
    assert!(!initial.is_healthy());
    assert!(
        initial
            .issues
            .iter()
            .filter(|q| q.actionability == Actionability::RepairCandidate)
            .count()
            > 1
    );
    assert!(initial
        .issues
        .iter()
        .any(|q| matches!(q.kind, DefectKind::SeamGap { .. })));
    assert_eq!(doc.faces(), &snapshot);
    let ImmunityPreview::Repair(p) = doc.preview() else {
        panic!("expected repair")
    };
    assert_eq!(p.method(), RepairMethod::Compatible);
    println!(
        "compatible diagnostics: {} issues, before seams {:.6e} mm, after {:.6e} mm, {:?}",
        initial.issues.len(),
        p.before()
            .seams
            .iter()
            .map(|s| s.max_sample_gap_mm)
            .fold(0.0_f64, f64::max),
        p.after()
            .seams
            .iter()
            .map(|s| s.max_sample_gap_mm)
            .fold(0.0_f64, f64::max),
        p.measurements()
    );
    assert!(p.after().is_healthy());
    assert_eq!(p.shell().faces().len(), 6);
    assert_eq!(p.shell().edges().len(), 12);
    assert_eq!(p.shell().vertex_count(), 8);
    assert!(p.measurements().whole_support_displacement_upper_mm <= 0.003);
    assert!(
        p.measurements().max_sampled_support_displacement_mm
            <= p.measurements().whole_support_displacement_upper_mm + 1e-12
    );
    assert!(p.measurements().max_protected_hardpoint_move_mm <= 1e-12);
    assert_eq!(doc.faces(), &snapshot);
    let mut foreign = ImmunityDocument::new(faces, policy()).unwrap();
    assert!(matches!(
        foreign.commit(&p),
        Err(ImmunityError::ForeignProposal)
    ));
    let report = doc.commit(&p).unwrap();
    assert_eq!(doc.revision(), 1);
    assert!(report.is_healthy());
    assert!(matches!(doc.commit(&p), Err(ImmunityError::StaleProposal)));
    assert!(matches!(doc.preview(), ImmunityPreview::Healthy(_)));
}
#[test]
fn rational_multiknot_defects_select_actual_exact_reconciliation() {
    use witness_x::refine::{insert_knot, Direction};
    let mut faces = fixture(0.0001220703125, true);
    let f = &mut faces[2];
    f.region =
        FreeTrimRegion::untrimmed(insert_knot(f.region.surface(), Direction::U, 0.5).unwrap())
            .unwrap();
    let mut doc = ImmunityDocument::new(faces.clone(), policy()).unwrap();
    let ImmunityPreview::Repair(p) = doc.preview() else {
        panic!("expected rational reconciliation")
    };
    assert_eq!(p.method(), RepairMethod::ExactRationalReconcile);
    println!(
        "rational multiknot: before {} issues, after {} issues, {:?}",
        p.before().issues.len(),
        p.after().issues.len(),
        p.measurements()
    );
    assert!(p.measurements().exact_insertions >= 3);
    assert!(p.after().is_healthy());
    assert!(p.shell().edges().iter().any(|e| e.evidence.stations > 17));
    assert_eq!(doc.faces(), &faces);
    doc.commit(&p).unwrap();
}
#[test]
fn conflict_budget_and_irreparable_topology_never_mutate() {
    for (case, (faces, pol)) in [
        (fixture(0.02, true), policy()),
        (
            fixture(0.0004, true),
            ImmunityPolicy {
                repair_budget_mm: 0.0012,
                ..policy()
            },
        ),
        (
            fixture(0.0001220703125, true),
            ImmunityPolicy {
                protected_face_ids: vec![1, 3],
                ..policy()
            },
        ),
        (
            fixture(0.0001220703125, true),
            ImmunityPolicy {
                protected_hardpoints: vec![ProtectedHardpoint {
                    face_id: 3,
                    uv: [0., 0.],
                    max_move_mm: 1e-12,
                }],
                ..policy()
            },
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let doc = ImmunityDocument::new(faces.clone(), pol).unwrap();
        let ImmunityPreview::Refused(r) = doc.preview() else {
            panic!("expected conflict refusal")
        };
        println!("refusal {case}: {:?}", r.reason);
        match case {
            0 => assert!(matches!(r.reason, RefusalReason::DisqualifyingDefect)),
            1 => assert!(matches!(
                r.reason,
                RefusalReason::BoundedRepair(
                    witness_x::healing::ShellHealError::OutsideBudget { .. }
                )
            )),
            2 => assert!(matches!(
                r.reason,
                RefusalReason::BoundedRepair(witness_x::healing::ShellHealError::ProtectedConflict)
            )),
            _ => assert!(matches!(
                r.reason,
                RefusalReason::HardpointMoved { face_id: 3, .. }
            )),
        }
        assert_eq!(doc.faces(), &faces);
        assert_eq!(doc.revision(), 0);
    }
    let mut faces = fixture(0., true);
    faces.pop();
    let doc = ImmunityDocument::new(faces.clone(), policy()).unwrap();
    assert!(doc
        .diagnose()
        .issues
        .iter()
        .any(|q| matches!(q.kind, DefectKind::EdgeIncidence { .. })));
    assert!(matches!(doc.preview(), ImmunityPreview::Refused(_)));
    assert_eq!(doc.faces(), &faces);
}
#[test]
fn sampled_curvature_and_singularity_are_distinct_nonrepairable_diagnostics() {
    let faces = fixture(0., true);
    let doc = ImmunityDocument::new(
        faces.clone(),
        ImmunityPolicy {
            max_abs_principal_curvature_per_mm: Some(0.001),
            ..policy()
        },
    )
    .unwrap();
    assert!(doc
        .diagnose()
        .issues
        .iter()
        .any(|q| matches!(q.kind, DefectKind::CurvatureExceeded { .. })));
    assert!(matches!(doc.preview(), ImmunityPreview::Refused(_)));
    let mut bad = faces;
    let f = &mut bad[3];
    let s = f.region.surface();
    let collapsed = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        vec![[1.; 3]; s.poles().len()],
        s.weights().to_vec(),
    )
    .unwrap();
    f.region = FreeTrimRegion::untrimmed(collapsed).unwrap();
    let doc = ImmunityDocument::new(bad.clone(), policy()).unwrap();
    assert!(doc
        .diagnose()
        .issues
        .iter()
        .any(|q| matches!(q.kind, DefectKind::SingularSurface { .. })));
    assert!(matches!(doc.preview(), ImmunityPreview::Refused(_)));
    assert_eq!(doc.faces(), &bad);
}

#[test]
fn genuinely_curved_trim_defect_detected_on_original_native_sphere_but_not_auto_repaired() {
    use witness_x::{
        graph_lens::{build_native_regular_sphere, NativeSphereSpec},
        immunity::SeamBasis,
    };
    let sphere = build_native_regular_sphere(NativeSphereSpec {
        center_mm: [2., -1., 3.],
        axes: [0, 1, 2],
        radius_mm: 482205. / 65536.,
        position_tolerance_mm: 1e-4,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    })
    .unwrap();
    let policy = ImmunityPolicy {
        repair_budget_mm: 0.003,
        sewing_tolerance_mm: 1e-4,
        protected_face_ids: vec![],
        protected_hardpoints: vec![],
        max_abs_principal_curvature_per_mm: None,
    };
    let source = sphere.shell().faces().to_vec();
    let healthy = ImmunityDocument::new(source.clone(), policy.clone()).unwrap();
    assert!(healthy.diagnose().is_healthy());
    let mut damaged = source;
    let f = &mut damaged[0];
    let s = f.region.surface();
    let shifted = s
        .poles()
        .iter()
        .map(|p| [p[0] + 0.0025, p[1], p[2]])
        .collect();
    let altered = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        shifted,
        s.weights().to_vec(),
    )
    .unwrap();
    f.region = FreeTrimRegion::new(altered, f.region.loops()[0].clone(), vec![]).unwrap();
    let doc = ImmunityDocument::new(damaged.clone(), policy).unwrap();
    let d = doc.diagnose();
    assert!(d
        .seams
        .iter()
        .any(|s| s.basis == SeamBasis::UnsupportedTrim && s.max_sample_gap_mm > 0.0024));
    assert!(d
        .issues
        .iter()
        .any(|i| i.actionability == Actionability::Refuse
            && matches!(i.kind, DefectKind::SeamGap { .. })));
    assert!(matches!(doc.preview(), ImmunityPreview::Refused(_)));
    assert_eq!(doc.faces(), &damaged);
    assert_eq!(doc.revision(), 0);
    println!(
        "curved trimmed sphere: {} source seams, max gap {}",
        d.seams.len(),
        d.seams
            .iter()
            .map(|s| s.max_sample_gap_mm)
            .fold(0.0_f64, f64::max)
    );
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
#[test]
fn actual_curvature_anomaly_removed_on_two_rational_source_faces_with_exact_planar_perimeters() {
    let source = curvature_fixture(0.001953125);
    let mut doc = ImmunityDocument::new(
        source.clone(),
        ImmunityPolicy {
            max_abs_principal_curvature_per_mm: Some(1e-5),
            protected_hardpoints: vec![
                ProtectedHardpoint {
                    face_id: 1,
                    uv: [0.5, 0.5],
                    max_move_mm: 1e-12,
                },
                ProtectedHardpoint {
                    face_id: 3,
                    uv: [0., 0.],
                    max_move_mm: 1e-12,
                },
            ],
            ..policy()
        },
    )
    .unwrap();
    let before = doc.diagnose();
    assert!(before.original_or_candidate_sewing_error.is_none());
    let targets = before
        .issues
        .iter()
        .filter(|i| matches!(i.kind, DefectKind::CurvatureExceeded { .. }))
        .collect::<Vec<_>>();
    assert_eq!(targets.len(), 2);
    assert!(targets
        .iter()
        .all(|i| i.actionability == Actionability::RepairCandidate));
    let ImmunityPreview::Repair(p) = doc.preview() else {
        panic!("expected curvature correction")
    };
    assert_eq!(p.method(), RepairMethod::PlanarCurvatureRelaxation);
    assert_eq!(p.measurements().curvature_repairs.len(), 2);
    assert!(p.after().is_healthy());
    for cert in &p.measurements().curvature_repairs {
        assert!(cert.before_peak_curvature_per_mm > 1e-5);
        assert_eq!(cert.certified_planar_curvature_per_mm, 0.);
        assert!(cert.after_peak_curvature_per_mm < 1e-10);
        let src = source.iter().find(|f| f.id == cert.face_id).unwrap();
        let fixed = p
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == cert.face_id)
            .unwrap();
        let s = src.region.surface();
        let t = fixed.region.surface();
        assert_eq!(src.region.loops(), fixed.region.loops());
        assert_eq!(s.axes(), t.axes());
        assert_eq!(s.weights(), t.weights());
        for (i, point) in t.poles().iter().enumerate() {
            assert_eq!(point[cert.plane_axis], cert.plane_coordinate_mm);
            if i != 4 {
                assert_eq!(s.poles()[i], *point);
            }
        }
    }
    assert!(p.measurements().max_protected_hardpoint_move_mm <= 1e-12);
    assert!(p.measurements().whole_support_displacement_upper_mm <= 0.003);
    println!("curvature repair {:?}", p.measurements());
    assert_eq!(doc.faces(), &source);
    doc.commit(&p).unwrap();
    assert!(matches!(doc.preview(), ImmunityPreview::Healthy(_)));
    assert!(matches!(doc.commit(&p), Err(ImmunityError::StaleProposal)));
}
#[test]
fn curvature_repair_over_budget_protected_interior_and_nonplanar_boundaries_refuse() {
    let pol = ImmunityPolicy {
        max_abs_principal_curvature_per_mm: Some(1e-5),
        ..policy()
    };
    let s = curvature_fixture(0.0078125);
    let doc = ImmunityDocument::new(s.clone(), pol.clone()).unwrap();
    assert!(matches!(doc.preview(), ImmunityPreview::Refused(_)));
    assert_eq!(doc.faces(), &s);
    let s = curvature_fixture(0.001953125);
    let doc = ImmunityDocument::new(
        s.clone(),
        ImmunityPolicy {
            protected_hardpoints: vec![ProtectedHardpoint {
                face_id: 3,
                uv: [0.5, 0.5],
                max_move_mm: 1e-12,
            }],
            ..pol.clone()
        },
    )
    .unwrap();
    let ImmunityPreview::Refused(r) = doc.preview() else {
        panic!("protected moved")
    };
    assert!(matches!(
        r.reason,
        RefusalReason::HardpointMoved { face_id: 3, .. }
    ));
    assert_eq!(doc.faces(), &s);
    // Make a real single shared boundary corner noncoplanar, consistently
    // on all incident rational faces. This is not an interior-only anomaly.
    let mut s = curvature_fixture(0.);
    for f in &mut s {
        let t = f.region.surface();
        let mut poles = t.poles().to_vec();
        for p in &mut poles {
            if *p == [3., 3., 3.] {
                p[2] += 0.001953125;
            }
        }
        f.region = FreeTrimRegion::untrimmed(
            Surface::new(
                t.axes().0.clone(),
                t.axes().1.clone(),
                poles,
                t.weights().to_vec(),
            )
            .unwrap(),
        )
        .unwrap();
    }
    let doc = ImmunityDocument::new(s.clone(), pol).unwrap();
    assert!(doc
        .diagnose()
        .issues
        .iter()
        .any(|i| matches!(i.kind, DefectKind::CurvatureExceeded { .. })
            && i.actionability == Actionability::Refuse));
    assert!(matches!(doc.preview(), ImmunityPreview::Refused(_)));
    assert_eq!(doc.faces(), &s);
}
