use witness_x_surfacing_adapter::*;
fn axis(a: f64, b: f64) -> AxisData {
    AxisData {
        degree: 1,
        knots: vec![a, a, b, b],
    }
}
fn source_curve(a: [f64; 3], b: [f64; 3]) -> CurveData {
    CurveData {
        axis: axis(2., 7.),
        poles_mm: vec![a, b],
        weights: vec![1.; 2],
    }
}
fn ring(p: Vec<[f64; 2]>) -> Vec<TrimArcData> {
    (0..p.len())
        .map(|i| TrimArcData {
            axis: axis(2., 7.),
            poles_uv: vec![p[i], p[(i + 1) % p.len()]],
            weights: vec![1.; 2],
        })
        .collect()
}
fn grid() -> NeighborData {
    NeighborData::Grid {
        face_id: "grid-face".into(),
        surface: SurfaceData {
            u: axis(2., 7.),
            v: axis(2., 7.),
            poles_mm: vec![[0., -2., 0.], [3., -2., 0.], [0., 0., 0.], [3., 0., 0.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMax,
        native_span: [2., 7.],
        reverse: false,
        mapping: Default::default(),
    }
}
fn trimmed() -> NeighborData {
    NeighborData::Trimmed {
        face_id: "trimmed-face".into(),
        surface: SurfaceData {
            u: axis(-4., 7.),
            v: axis(-4., 6.),
            poles_mm: vec![[-4., -4., 0.], [7., -4., 0.], [-4., 6., 0.], [7., 6., 0.]],
            weights: vec![1.; 4],
        },
        rings: vec![
            ring(vec![[-4., -4.], [7., -4.], [7., 6.], [-4., 6.]]),
            ring(vec![[0., 0.], [3., 0.], [3., 2.], [0., 2.]]),
        ],
        ring: 1,
        arc: 0,
        native_span: [2., 7.],
        reverse: false,
        mapping: Default::default(),
        uv_offset: [0., -2.],
    }
}
fn multisource() -> MultiFaceBoundarySource {
    MultiFaceBoundarySource {
        source_id: "edge-0".into(),
        curve: source_curve([0., 0., 0.], [3., 0., 0.]),
        adjacent_faces: vec![grid(), trimmed()],
    }
}
fn sources() -> Vec<SessionSource> {
    let p = [[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]];
    let mut out = vec![SessionSource::multi_face_boundary(multisource())];
    for i in 1..4 {
        out.push(SessionSource::boundary(BoundaryInput {
            source_id: format!("edge-{i}"),
            curve: source_curve(p[i], p[(i + 1) % 4]),
            continuity: Continuity::G0,
            neighbor: None,
        }));
    }
    out
}
fn command() -> PreviewCommand {
    PreviewCommand {
        method: FillMethod::CoonsFour,
        boundaries: (0..4)
            .map(|i| BoundaryPick {
                source_id: format!("edge-{i}"),
                continuity: if i == 0 {
                    Continuity::G1
                } else {
                    Continuity::G0
                },
            })
            .collect(),
        guides: vec![],
        projected_guides: vec![],
        options: Default::default(),
    }
}
fn pick(face: &str) -> NeighborFacePick {
    NeighborFacePick {
        source_id: "edge-0".into(),
        face_id: face.into(),
    }
}
#[test]
fn actual_grid_and_original_trim_face_selections_share_one_canonical_edge_and_replay() {
    let mut d = PreviewSession::new(sources()).unwrap();
    let snapshot = d.sources().clone();
    let c = command();
    assert!(matches!(d.preview(&c),Err(SessionError::MissingFaceSelection(id)) if id=="edge-0"));
    let a = d.preview_with_faces(&c, &[pick("grid-face")]).unwrap();
    let b = d
        .preview_with_faces(&c, &[pick("trimmed-face")])
        .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(a.selected_faces(), &[pick("grid-face")]);
    assert_eq!(b.selected_faces(), &[pick("trimmed-face")]);
    for (p, face) in [(&a, "grid-face"), (&b, "trimmed-face")] {
        assert_eq!(p.request().boundaries[0].source_id, "edge-0");
        assert_eq!(p.request().boundaries[0].curve, multisource().curve);
        let result = &p.result().boundaries[0];
        assert_eq!(result.source_id, "edge-0");
        assert_eq!(result.neighbor_face_id.as_deref(), Some(face));
        assert_eq!(result.requested_continuity, Continuity::G1);
        assert!(result.max_neighbor_gap_mm.unwrap() < 1e-8);
        assert!(result.max_neighbor_normal_angle_deg.unwrap() < 0.1);
    }
    let mut tampered = serde_json::to_value(&a).unwrap();
    tampered["selected_faces"][0]["face_id"] = serde_json::json!("trimmed-face");
    let forged: PreviewProposal = serde_json::from_value(tampered).unwrap();
    assert!(matches!(
        d.commit(forged),
        Err(SessionError::TamperedProposal)
    ));
    assert_eq!(d.revision(), 0);
    let encoded = serde_json::to_string(&b).unwrap();
    let decoded = serde_json::from_str::<PreviewProposal>(&encoded).unwrap();
    let receipt = d.commit(decoded).unwrap();
    assert_eq!(receipt.revision, 1);
    let f = &d.committed()[0];
    assert_eq!(f.links()[0].source_id, "edge-0");
    assert_eq!(
        f.links()[0].neighbor_face_id.as_deref(),
        Some("trimmed-face")
    );
    assert!(matches!(d.commit(a), Err(SessionError::StaleProposal)));
    assert_eq!(*d.sources(), snapshot);
    d.undo().unwrap();
    d.redo().unwrap();
    assert_eq!(
        d.committed()[0].links()[0].neighbor_face_id.as_deref(),
        Some("trimmed-face")
    );
    assert_eq!(*d.sources(), snapshot);
}
#[test]
fn unknown_duplicate_or_foreign_face_selection_is_refused() {
    let mut d = PreviewSession::new(sources()).unwrap();
    let c = command();
    assert!(
        matches!(d.preview_with_faces(&c,&[pick("not-adjacent")]),Err(SessionError::UnknownAdjacentFace{source_id,face_id}) if source_id=="edge-0"&&face_id=="not-adjacent")
    );
    assert!(
        matches!(d.preview_with_faces(&c,&[pick("grid-face"),pick("trimmed-face")]),Err(SessionError::DuplicateFaceSelection(id)) if id=="edge-0")
    );
    assert!(
        matches!(d.preview_with_faces(&c,&[pick("grid-face"),NeighborFacePick{source_id:"unselected".into(),face_id:"trimmed-face".into()}]),Err(SessionError::UnexpectedFaceSelection(id)) if id=="unselected")
    );
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    let mut another = PreviewSession::new(sources()).unwrap();
    let p = d.preview_with_faces(&c, &[pick("grid-face")]).unwrap();
    assert!(matches!(
        another.commit(p),
        Err(SessionError::ForeignProposal)
    ));
}
#[test]
fn registry_refuses_wrong_original_pcurve_narrow_grid_gap_and_conflicting_face_identity() {
    let mut m = multisource();
    let NeighborData::Trimmed { arc, .. } = &mut m.adjacent_faces[1] else {
        panic!()
    };
    *arc = 1; // valid native arc, but it is a different canonical edge.
    assert!(
        matches!(PreviewSession::new(vec![SessionSource::multi_face_boundary(m)]),Err(SessionError::InvalidSourceGeometry{source_id,..}) if source_id=="edge-0")
    );
    let mut m = multisource();
    let NeighborData::Grid {
        surface,
        native_span,
        ..
    } = &mut m.adjacent_faces[0]
    else {
        panic!()
    };
    surface.u = AxisData {
        degree: 1,
        knots: vec![0., 0., 0.501, 0.502, 0.503, 1., 1.],
    };
    let ts = [0., 0.501, 0.502, 0.503, 1.];
    surface.poles_mm = [-2., 0.]
        .into_iter()
        .flat_map(|y| {
            ts.into_iter()
                .map(move |t| [3. * t, y, if t == 0.502 { 0.001 } else { 0. }])
        })
        .collect();
    surface.weights = vec![1.; 10];
    *native_span = [0., 1.];
    let e = PreviewSession::new(vec![SessionSource::multi_face_boundary(m)]).unwrap_err();
    let SessionError::InvalidSourceGeometry { source_id, failure } = e else {
        panic!("{e:?}")
    };
    assert_eq!(source_id, "edge-0");
    assert!(failure.observed.unwrap() >= 0.0009);

    let mut m = multisource();
    let NeighborData::Trimmed { face_id, .. } = &mut m.adjacent_faces[1] else {
        panic!()
    };
    *face_id = "grid-face".into();
    assert!(matches!(
        PreviewSession::new(vec![SessionSource::multi_face_boundary(m)]),
        Err(SessionError::DuplicateAdjacentFace { .. })
    ));

    let a = multisource();
    let mut b = multisource();
    b.source_id = "another-edge".into();
    let NeighborData::Grid { surface, .. } = &mut b.adjacent_faces[0] else {
        panic!()
    };
    surface.poles_mm[0][2] = 0.5; // same selected edge; different immutable face beyond it.
    assert!(
        matches!(PreviewSession::new(vec![SessionSource::multi_face_boundary(a),SessionSource::multi_face_boundary(b)]),Err(SessionError::ConflictingFaceIdentity(id)) if id=="grid-face")
    );
}
