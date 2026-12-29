use witness_x_surfacing_adapter::*;

fn line(id: &str, a: [f64; 3], b: [f64; 3]) -> BoundaryInput {
    BoundaryInput {
        source_id: id.into(),
        curve: CurveData {
            axis: AxisData {
                degree: 1,
                knots: vec![2., 2., 7., 7.],
            },
            poles_mm: vec![a, b],
            weights: vec![1., 1.],
        },
        continuity: Continuity::G0,
        neighbor: None,
    }
}
fn square() -> Vec<SessionSource> {
    let p = [[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]];
    (0..4)
        .map(|i| SessionSource::boundary(line(&format!("edge-{i}"), p[i], p[(i + 1) % 4])))
        .collect()
}
fn command(method: FillMethod) -> PreviewCommand {
    PreviewCommand {
        method,
        boundaries: (0..4)
            .map(|i| BoundaryPick {
                source_id: format!("edge-{i}"),
                continuity: Continuity::G0,
            })
            .collect(),
        guides: vec![],
        projected_guides: vec![],
        options: FillOptions::default(),
    }
}
fn close(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.into_iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-8),
        "{a:?} != {b:?}"
    );
}
#[test]
fn exact_native_preview_commit_source_links_and_single_undo_redo() {
    let mut d = PreviewSession::new(square()).unwrap();
    let original = d.sources().clone();
    let p = d.preview(&command(FillMethod::CoonsFour)).unwrap();
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    assert_eq!(*d.sources(), original);
    let expected = p.result().clone();
    let encoded = serde_json::to_string(&p).unwrap();
    let p2: PreviewProposal = serde_json::from_str(&encoded).unwrap();
    let receipt = d.commit(p2).unwrap();
    assert_eq!(receipt.revision, 1);
    assert_eq!(d.committed().len(), 1);
    let committed = d.committed()[0].clone();
    assert_eq!(committed.result(), &expected);
    assert_eq!(committed.patches().len(), 1);
    assert_eq!(committed.links().len(), 4);
    let patch = &committed.patches()[0];
    close(
        patch.surface().jet_ordered(4.5, 4.5, 0).unwrap()[0][0],
        [1.5, 1., 0.],
    );
    assert!(committed
        .links()
        .iter()
        .all(|l| matches!(&l.target,NativeLinkTarget::Grid{patch:p,..} if *p==patch.id())));
    assert_eq!(*d.sources(), original);
    let undo = d.undo().unwrap();
    assert_eq!(undo.fill_id, receipt.fill_id);
    assert_eq!(undo.revision, 2);
    assert!(d.committed().is_empty());
    let redo = d.redo().unwrap();
    assert_eq!(redo.fill_id, receipt.fill_id);
    assert_eq!(redo.revision, 3);
    assert_eq!(d.committed(), &[committed]);
    assert_eq!(*d.sources(), original);
}
#[test]
fn stale_foreign_and_tampered_proposals_never_change_document() {
    let mut d = PreviewSession::new(square()).unwrap();
    let mut other = PreviewSession::new(square()).unwrap();
    let a = d.preview(&command(FillMethod::CoonsFour)).unwrap();
    let b = d.preview(&command(FillMethod::CoonsFour)).unwrap();
    assert!(matches!(
        other.commit(a.clone()),
        Err(SessionError::ForeignProposal)
    ));
    let discarded = d.preview(&command(FillMethod::CoonsFour)).unwrap();
    d.discard(&discarded).unwrap();
    assert!(matches!(
        d.commit(discarded),
        Err(SessionError::UnknownProposal)
    ));
    let mut tampered = serde_json::to_value(&a).unwrap();
    tampered["result"]["patches"][0]["surface"]["poles_mm"][0][0] = serde_json::json!(42.);
    let forged: PreviewProposal = serde_json::from_value(tampered).unwrap();
    assert!(matches!(
        d.commit(forged),
        Err(SessionError::TamperedProposal)
    ));
    let mut tampered = serde_json::to_value(&a).unwrap();
    tampered["result"]["patches"][0]["surface"]["poles_mm"][0][0] = serde_json::json!(-0.0);
    let forged: PreviewProposal = serde_json::from_value(tampered).unwrap();
    assert!(matches!(
        d.commit(forged),
        Err(SessionError::TamperedProposal)
    ));
    let mut tampered = serde_json::to_value(&a).unwrap();
    tampered["command"]["boundaries"][0]["source_id"] = serde_json::json!("edge-1");
    let forged: PreviewProposal = serde_json::from_value(tampered).unwrap();
    assert!(matches!(
        d.commit(forged),
        Err(SessionError::TamperedProposal)
    ));
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    assert!(other.committed().is_empty());
    d.commit(a).unwrap();
    assert!(matches!(d.commit(b), Err(SessionError::StaleProposal)));
    assert_eq!(d.revision(), 1);
    assert_eq!(d.committed().len(), 1);
}
#[test]
fn planar_trim_commit_has_native_trim_arcs_and_stable_source_links() {
    let mut d = PreviewSession::new(square()).unwrap();
    let mut c = command(FillMethod::PlanarLoop);
    c.options.plane = Some(PlaneData {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    });
    let p = d.preview(&c).unwrap();
    let expected = p.result().clone();
    let id = d.commit(p).unwrap().fill_id;
    let f = &d.committed()[0];
    let patch = &f.patches()[0];
    assert_eq!(patch.id().fill_id, id);
    assert_eq!(patch.trim_arcs().len(), 4);
    assert_eq!(f.result(), &expected);
    for l in f.links() {
        let NativeLinkTarget::Trim {
            patch: p,
            arc,
            native_span,
        } = l.target
        else {
            panic!("not native trim mapping")
        };
        assert_eq!(p, patch.id());
        let t = (native_span[0] + native_span[1]) * 0.5;
        let x = patch.trim_arcs()[arc]
            .lifted_jet(patch.surface(), t)
            .unwrap()[0];
        let SessionSource::Boundary(b) = &d.sources()[&l.source_id] else {
            panic!()
        };
        let q = std::array::from_fn(|i| (b.curve.poles_mm[0][i] + b.curve.poles_mm[1][i]) * 0.5);
        close(x, q);
    }
}
#[test]
fn mapped_guides_selected_from_registry_and_refusals_are_atomic() {
    let mut sources = square();
    sources.push(SessionSource::MappedGuide(GuideInput {
        source_id: "inside-guide".into(),
        curve: CurveData {
            axis: AxisData {
                degree: 2,
                knots: vec![0., 0., 0., 1., 1., 1.],
            },
            poles_mm: vec![[0.75, 1., 0.1], [1.5, 1., 0.2], [2.25, 1., 0.1]],
            weights: vec![1.; 3],
        },
        direction: GuideDirection::U,
        fixed: 4.5,
        span: [3.25, 5.75],
        reverse: false,
    }));
    let mut d = PreviewSession::new(sources).unwrap();
    let mut c = command(FillMethod::CoonsFour);
    c.guides.push("inside-guide".into());
    c.options.quality = Quality::High;
    let p = d.preview(&c).unwrap();
    assert_eq!(p.result().guides[0].source_id, "inside-guide");
    let id = d.commit(p).unwrap().fill_id;
    assert_eq!(
        d.committed()[0].request().options.guides[0].source_id,
        "inside-guide"
    );
    let center = d.committed()[0].patches()[0]
        .surface()
        .jet_ordered(4.5, 4.5, 0)
        .unwrap()[0][0];
    close(center, [1.5, 1., 0.15]);
    d.undo().unwrap();
    c.boundaries[0].continuity = Continuity::G1; // no registered neighboring face
    assert!(matches!(d.preview(&c), Err(SessionError::Kernel(_))));
    assert_eq!(d.revision(), 2);
    assert!(d.committed().is_empty());
    let redo = d.redo().unwrap();
    assert_eq!(redo.fill_id, id);
    d.undo().unwrap();
    let p = d.preview(&command(FillMethod::CoonsFour)).unwrap();
    let id2 = d.commit(p).unwrap().fill_id;
    assert!(id2 > id);
    assert!(matches!(d.redo(), Err(SessionError::NoRedo)));
}
#[test]
fn duplicate_unknown_wrong_kind_and_embedded_geometry_are_refused() {
    let mut s = square();
    s.push(s[0].clone());
    assert!(matches!(
        PreviewSession::new(s),
        Err(SessionError::DuplicateSourceId(_))
    ));
    let mut d = PreviewSession::new(square()).unwrap();
    let mut c = command(FillMethod::CoonsFour);
    c.boundaries[0].source_id = "missing".into();
    assert!(matches!(
        d.preview(&c),
        Err(SessionError::MissingSourceId(_))
    ));
    c = command(FillMethod::RuledTwo);
    c.boundaries.truncate(2);
    c.guides.push("edge-2".into());
    assert!(matches!(
        d.preview(&c),
        Err(SessionError::WrongSourceKind(_))
    ));
    c = command(FillMethod::CoonsFour);
    c.options.projected_guides.push(ProjectedGuideInput {
        source_id: "embedded".into(),
        curve: line("q", [0., 0., 0.], [1., 1., 0.]).curve,
    });
    assert!(matches!(
        d.preview(&c),
        Err(SessionError::InvalidCommand(_))
    ));
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
}

#[test]
fn n_sided_multi_patch_is_one_native_history_entry() {
    let mut d = PreviewSession::new(square()).unwrap();
    let p = d.preview(&command(FillMethod::ClosedLoop)).unwrap();
    assert_eq!(p.result().patches.len(), 4);
    let receipt = d.commit(p).unwrap();
    let f = d.committed()[0].clone();
    assert_eq!(f.patches().len(), 4);
    assert_eq!(f.links().len(), 8);
    assert!(f.links().iter().all(|l|matches!(l.target,NativeLinkTarget::Grid{patch,..} if patch.fill_id==receipt.fill_id&&patch.patch_index<4)));
    d.undo().unwrap();
    assert!(d.committed().is_empty());
    d.redo().unwrap();
    assert_eq!(d.committed(), &[f]);
    assert_eq!(d.revision(), 3);
}

#[test]
fn same_face_id_cannot_resolve_to_conflicting_immutable_geometry() {
    let mut s = square();
    let surface = SurfaceData {
        u: AxisData {
            degree: 1,
            knots: vec![2., 2., 7., 7.],
        },
        v: AxisData {
            degree: 1,
            knots: vec![0., 0., 1., 1.],
        },
        poles_mm: vec![[0., -1., 0.], [3., -1., 0.], [0., 0., 0.], [3., 0., 0.]],
        weights: vec![1.; 4],
    };
    for (i, source) in s.iter_mut().enumerate().take(2) {
        let SessionSource::Boundary(b) = source else {
            panic!()
        };
        let mut data = surface.clone();
        if i == 1 {
            data.poles_mm[0][2] = 0.2;
        }
        b.neighbor = Some(NeighborData::Grid {
            face_id: "same-face".into(),
            surface: data,
            edge: GridSide::VMax,
            native_span: [2., 7.],
            reverse: false,
            mapping: NeighborMap::default(),
        });
    }
    assert!(matches!(
        PreviewSession::new(s),
        Err(SessionError::ConflictingFaceIdentity(_))
    ));
}
