use witness_x::trim::TrimLocation;
use witness_x_surfacing_adapter::*;
fn fixtures() -> (Vec<SessionSource>, Vec<Native3dxCommand>) {
    let holes: SpatialHolesPreviewRequest = serde_json::from_str(
        include_str!("fixtures/spatial_holes_requests.jsonl")
            .lines()
            .next()
            .unwrap(),
    )
    .unwrap();
    let quads: RankedQuadPreviewRequest =
        serde_json::from_str(include_str!("fixtures/ranked_quad_request.json")).unwrap();
    let network: FillRequest =
        serde_json::from_str(include_str!("fixtures/fan_multispan_trim_request.json")).unwrap();
    let mut registry = vec![];
    for c in holes
        .outer
        .iter()
        .chain(holes.holes.iter().flat_map(|h| &h.curves))
    {
        registry.push(SessionSource::boundary(BoundaryInput {
            source_id: c.source_id.clone(),
            curve: c.curve.clone(),
            continuity: Continuity::G0,
            neighbor: None,
        }));
    }
    for c in &quads.boundaries {
        registry.push(SessionSource::boundary(BoundaryInput {
            source_id: c.source_id.clone(),
            curve: c.curve.clone(),
            continuity: Continuity::G0,
            neighbor: None,
        }));
    }
    for b in &network.boundaries {
        registry.push(SessionSource::boundary(b.clone()));
    }
    let ops = vec![
        Native3dxCommand::SpatialHoles(Native3dxSpatialHolesCommand {
            outer: holes.outer.map(|c| c.source_id),
            holes: holes
                .holes
                .into_iter()
                .map(|h| Native3dxLoopPick {
                    loop_id: h.loop_id,
                    source_ids: h.curves.into_iter().map(|c| c.source_id).collect(),
                })
                .collect(),
            frame: holes.frame,
        }),
        Native3dxCommand::RankedQuads(Native3dxRankedQuadCommand {
            boundaries: quads
                .boundaries
                .into_iter()
                .map(|c| BoundaryPick {
                    source_id: c.source_id,
                    continuity: c.continuity,
                })
                .collect(),
            options: quads.options,
            selected_rank: 1,
        }),
        Native3dxCommand::Fill(BatchPreviewItem {
            command: PreviewCommand {
                method: network.method,
                boundaries: network
                    .boundaries
                    .into_iter()
                    .map(|b| BoundaryPick {
                        source_id: b.source_id,
                        continuity: b.continuity,
                    })
                    .collect(),
                guides: vec![],
                projected_guides: vec![],
                options: network.options,
            },
            selected_faces: vec![],
        }),
    ];
    (registry, ops)
}
#[test]
fn actual_mixed_multiloop_ranked_quad_and_g2_network_transaction() {
    let (sources, commands) = fixtures();
    let mut d = Native3dxSession::new(sources).unwrap();
    let originals = d.sources().clone();
    let p = d.preview(&commands).unwrap();
    assert_eq!(p.base_revision(), d.revision_token());
    assert_eq!(p.commands(), commands);
    assert_eq!(p.requests().len(), 3);
    assert_eq!(p.results().len(), 3);
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    let stale = d.preview(&commands).unwrap();
    let raw = serde_json::to_string(&p).unwrap();
    let wire: Native3dxPreview = serde_json::from_str(&raw).unwrap();
    let receipt = d.commit(wire).unwrap();
    assert_eq!(receipt.operation_ids, vec![1, 2, 3]);
    assert_eq!(receipt.revision, 1);
    assert_eq!(d.transaction_count(), 1);
    let Native3dxOperation::SpatialHoles(h) = &d.committed()[0] else {
        panic!("actual multi-loop")
    };
    assert_eq!(h.id().fill_id, 1);
    assert_eq!(h.region().loops().len(), 3);
    assert_eq!(h.links().len(), 12);
    assert_eq!(
        h.region().classify([-0.5, 15.]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(
        h.region().classify([2.5, 15.]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(
        h.region().classify([1., 15.]).unwrap(),
        TrimLocation::Inside
    );
    assert!(h
        .links()
        .iter()
        .all(|m| originals.contains_key(&m.source_id) && m.lift_gap_bound_mm <= 1e-8));
    let Native3dxOperation::RankedQuads(q) = &d.committed()[1] else {
        panic!("actual selected quad")
    };
    assert_eq!(q.id(), 2);
    assert_eq!(q.selected_rank(), 1);
    assert_eq!(q.result().ranked[0].patches.len(), 3);
    assert_eq!(q.candidate().patches.len(), 18);
    assert_eq!(q.patches().len(), 18);
    assert!(q
        .patches()
        .iter()
        .all(|p| p.id().fill_id == 2 && p.trim_arcs().is_empty()));
    assert!(!q.candidate().diagonals.is_empty() && !q.candidate().spokes.is_empty());
    assert!(q
        .links()
        .iter()
        .all(|l| originals.contains_key(&l.source_id)));
    let Native3dxOperation::Fill(f) = &d.committed()[2] else {
        panic!("actual G2 network")
    };
    assert_eq!(f.id(), 3);
    assert_eq!(f.result().fan_joins.len(), 4);
    assert_eq!(
        f.result().boundaries[0].requested_continuity,
        Continuity::G2
    );
    assert!(
        f.result().boundaries[0]
            .max_neighbor_shape_operator_gap
            .unwrap()
            <= 1e-7
    );
    assert!(f
        .links()
        .iter()
        .all(|l| originals.contains_key(&l.source_id)));
    let committed = d.committed().to_vec();
    assert!(matches!(d.commit(stale), Err(SessionError::StaleProposal)));
    assert_eq!(d.undo().unwrap().operation_ids, vec![1, 2, 3]);
    assert!(d.committed().is_empty());
    assert_eq!(d.redo().unwrap().operation_ids, vec![1, 2, 3]);
    assert_eq!(d.committed(), committed);
    assert_eq!(*d.sources(), originals);
    assert_eq!(d.revision(), 3);
}
#[test]
fn no_partial_preview_or_commit_on_infeasible_rank_higher_orders_or_tampered_mixed_ticket() {
    let (sources, commands) = fixtures();
    let mut d = Native3dxSession::new(sources.clone()).unwrap();
    let mut c = commands.clone();
    let Native3dxCommand::RankedQuads(q) = &mut c[1] else {
        panic!()
    };
    q.selected_rank = 99;
    assert!(matches!(
        d.preview(&c),
        Err(SessionError::InvalidCommand(_))
    ));
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    let mut c = commands.clone();
    let Native3dxCommand::RankedQuads(q) = &mut c[1] else {
        panic!()
    };
    q.boundaries[0].continuity = Continuity::G1;
    assert!(
        matches!(d.preview(&c),Err(SessionError::Kernel(e)) if e.code==FailureCode::Unsupported)
    );
    let mut c = commands.clone();
    let Native3dxCommand::SpatialHoles(h) = &mut c[0] else {
        panic!()
    };
    h.holes[0].source_ids[0] = "missing".into();
    assert!(matches!(
        d.preview(&c),
        Err(SessionError::MissingSourceId(_))
    ));
    let p = d.preview(&commands).unwrap();
    assert_eq!(p.ticket_id(), "3dx:1");
    let mut foreign = Native3dxSession::new(sources).unwrap();
    assert!(matches!(
        foreign.commit(p.clone()),
        Err(SessionError::ForeignProposal)
    ));
    for change in 0..4 {
        let mut v = serde_json::to_value(&p).unwrap();
        match change {
            0 => v["commands"][1]["data"]["selected_rank"] = serde_json::json!(0),
            1 => v["results"][0]["data"]["surface"]["poles_mm"][0][0] = serde_json::json!(42.),
            2 => v["results"].as_array_mut().unwrap().swap(1, 2),
            _ => {
                v["requests"].as_array_mut().unwrap().pop();
            }
        }
        assert!(matches!(
            d.commit(serde_json::from_value(v).unwrap()),
            Err(SessionError::TamperedProposal)
        ));
    }
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    assert!(foreign.committed().is_empty());
    let receipt = d.commit(p).unwrap();
    assert_eq!(receipt.operation_ids, vec![1, 2, 3]);
}

fn broad_graph_face(id: &str, upper: bool) -> NativeFaceSource {
    let axis = AxisData {
        degree: 2,
        knots: vec![0., 0., 0., 1., 1., 1.],
    };
    let c = [0., 0., 4.];
    NativeFaceSource {
        source_id: id.into(),
        surface: SurfaceData {
            u: axis.clone(),
            v: axis,
            poles_mm: (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        [
                            i as f64,
                            j as f64,
                            c[i] / 8. + c[j] / 16. + if upper { i as f64 / 2. } else { 0. },
                        ]
                    })
                })
                .collect(),
            weights: vec![1.; 9],
        },
    }
}
// Analytic exact restriction of B18's admitted crossing graph fixture.
// On x in [1,2], z=2+x²/8+y²/16±(x−1)/2; source U is [.5,1].
// Degree-two Bernstein coefficients of x² are [1,2,4], not point samples.
fn graph_face(id: &str, upper: bool) -> NativeFaceSource {
    let mut f = broad_graph_face(id, upper);
    f.surface.u.knots = vec![0.5, 0.5, 0.5, 1., 1., 1.];
    let x = [1., 1.5, 2.];
    let x2 = [1., 2., 4.];
    let y2 = [0., 0., 4.];
    f.surface.poles_mm = (0..3)
        .flat_map(|j| {
            (0..3).map(move |i| {
                [
                    x[i],
                    j as f64,
                    2. + x2[i] / 8.
                        + y2[j] / 16.
                        + if upper {
                            (x[i] - 1.) / 2.
                        } else {
                            -(x[i] - 1.) / 2.
                        },
                ]
            })
        })
        .collect();
    f
}
#[test]
fn graph_wedge_preserves_exact_source_surfaces_and_atomic_mixed_history() {
    let (mut sources, mut commands) = fixtures();
    let lower = graph_face("body-lower", false);
    let upper = graph_face("body-upper", true);
    sources.extend([
        SessionSource::native_face(lower.clone()),
        SessionSource::native_face(upper.clone()),
    ]);
    let mut session = Native3dxSession::new(sources).unwrap();
    let original = session.sources().clone();
    commands.truncate(1);
    commands.push(Native3dxCommand::GraphWedge(Native3dxGraphWedgeCommand {
        lower_source_id: lower.source_id.clone(),
        upper_source_id: upper.source_id.clone(),
        projection_axes: [0, 1, 2],
        tolerance_mm: 1e-8,
    }));
    let p = session.preview(&commands).unwrap();
    let stale = session.preview(&commands).unwrap();
    let Native3dxResult::GraphWedge(w) = &p.results()[1] else {
        panic!("actual wedge");
    };
    assert!(w.enclosure_verified);
    assert_eq!(
        (
            w.faces.len(),
            w.edges,
            w.vertices,
            w.euler_characteristic,
            w.genus
        ),
        (5, 9, 6, 2, 0)
    );
    assert_eq!(w.collapsed_side, 3);
    assert_eq!(
        w.faces.iter().filter(|f| f.outer_ring.len() == 3).count(),
        2
    );
    assert!(w.volume_bounds_mm3[0] <= 1. && w.volume_bounds_mm3[1] >= 1.);
    assert!(w.volume_bounds_mm3[1] - w.volume_bounds_mm3[0] < 1e-8);
    assert_eq!(w.source_links[0].source_id, lower.source_id);
    assert_eq!(w.source_links[1].source_id, upper.source_id);
    let mut incidences = std::collections::BTreeMap::<u64, usize>::new();
    for f in &w.faces {
        for a in &f.outer_ring {
            *incidences.entry(a.edge_id).or_default() += 1;
        }
    }
    assert_eq!(incidences.len(), 9);
    assert!(incidences.values().all(|n| *n == 2));
    let wire = serde_json::to_string(&p).unwrap();
    let receipt = session
        .commit(serde_json::from_str(&wire).unwrap())
        .unwrap();
    assert_eq!(receipt.operation_ids, vec![1, 2]);
    let Native3dxOperation::GraphWedge(w) = &session.committed()[1] else {
        panic!("actual committed wedge");
    };
    for (link, face) in w.links().iter().zip([lower, upper]) {
        let src = face.surface.native().unwrap();
        let dst = w
            .solid()
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == link.native_face_id)
            .unwrap()
            .region
            .surface();
        assert_eq!(dst, &src);
        for u in [0.5, 0.6, 0.8, 1.] {
            for v in [0., 0.4, 0.9, 1.] {
                assert_eq!(
                    src.jet_ordered(u, v, 1).unwrap(),
                    dst.jet_ordered(u, v, 1).unwrap()
                );
            }
        }
    }
    let committed = session.committed().to_vec();
    assert_eq!(session.commit(stale), Err(SessionError::StaleProposal));
    assert_eq!(session.undo().unwrap().operation_ids, vec![1, 2]);
    assert_eq!(session.redo().unwrap().operation_ids, vec![1, 2]);
    assert_eq!(session.committed(), committed);
    assert_eq!(session.sources(), &original);
}
#[test]
fn graph_wedge_refuses_wrong_order_and_tampered_or_foreign_ticket_without_partial_action() {
    let (mut sources, mut commands) = fixtures();
    sources.extend([
        SessionSource::native_face(graph_face("body-lower", false)),
        SessionSource::native_face(graph_face("body-upper", true)),
    ]);
    let mut session = Native3dxSession::new(sources.clone()).unwrap();
    let mut foreign = Native3dxSession::new(sources).unwrap();
    commands.truncate(1);
    let wedge = Native3dxGraphWedgeCommand {
        lower_source_id: "body-lower".into(),
        upper_source_id: "body-upper".into(),
        projection_axes: [0, 1, 2],
        tolerance_mm: 1e-8,
    };
    let mut reversed = wedge.clone();
    std::mem::swap(&mut reversed.lower_source_id, &mut reversed.upper_source_id);
    commands.push(Native3dxCommand::GraphWedge(reversed));
    assert!(matches!(
        session.preview(&commands),
        Err(SessionError::Kernel(_))
    ));
    assert_eq!(session.revision(), 0);
    assert!(session.committed().is_empty());
    commands[1] = Native3dxCommand::GraphWedge(wedge);
    let p = session.preview(&commands).unwrap();
    let mut wire = serde_json::to_value(&p).unwrap();
    wire["results"][1]["data"]["source_links"][0]["source_id"] = serde_json::json!("body-upper");
    assert_eq!(
        session.commit(serde_json::from_value(wire).unwrap()),
        Err(SessionError::TamperedProposal)
    );
    assert_eq!(
        foreign.commit(p.clone()),
        Err(SessionError::ForeignProposal)
    );
    assert!(session.committed().is_empty());
    assert_eq!(session.commit(p).unwrap().operation_ids, vec![1, 2]);
}

#[test]
fn graph_wedge_refuses_native_trim_constraint_beyond_admitted_geometry() {
    let (mut sources, mut commands) = fixtures();
    sources.extend([
        SessionSource::native_face(broad_graph_face("broad-lower", false)),
        SessionSource::native_face(broad_graph_face("broad-upper", true)),
    ]);
    let mut session = Native3dxSession::new(sources).unwrap();
    let original = session.sources().clone();
    commands.truncate(1);
    commands.push(Native3dxCommand::GraphWedge(Native3dxGraphWedgeCommand {
        lower_source_id: "broad-lower".into(),
        upper_source_id: "broad-upper".into(),
        projection_axes: [0, 1, 2],
        tolerance_mm: 1e-8,
    }));
    let Err(SessionError::Kernel(error)) = session.preview(&commands) else {
        panic!("broader curved native trim constraint must refuse without fallback");
    };
    assert!(error.message.contains("Geometry(ConstraintViolation)"));
    assert_eq!(session.revision(), 0);
    assert!(session.committed().is_empty());
    assert_eq!(session.sources(), &original);
}

fn clipped_graph() -> NativeFaceSource {
    let q = AxisData {
        degree: 2,
        knots: vec![0., 0., 0., 1., 1., 1.],
    };
    let p = [0., 0.5, 1.];
    let sq = [0., 0., 1.];
    NativeFaceSource {
        source_id: "offset-original-graph".into(),
        surface: SurfaceData {
            u: q.clone(),
            v: q,
            poles_mm: (0..3)
                .flat_map(|j| (0..3).map(move |i| [p[i], p[j], 0.25 * sq[i] + 0.125 * sq[j]]))
                .collect(),
            weights: vec![1.; 9],
        },
    }
}
fn clipped_side(id: &str, c: f64) -> NativeFaceSource {
    NativeFaceSource {
        source_id: id.into(),
        surface: SurfaceData {
            u: AxisData {
                degree: 1,
                knots: vec![0., 0., 1., 1.],
            },
            v: AxisData {
                degree: 1,
                knots: vec![-1., -1., 2., 2.],
            },
            poles_mm: vec![[1., c, -1.], [c, 1., -1.], [1., c, 2.], [c, 1., 2.]],
            weights: vec![1.; 4],
        },
    }
}
fn clipped_command(id: &str, c: f64, sign: f64) -> Native3dxVariableOffsetCommand {
    Native3dxVariableOffsetCommand {
        graph_source_id: "offset-original-graph".into(),
        cut_side_source_id: id.into(),
        cut: c,
        displacement_u_mm: [0.0625, 0.09375, 0.1875].map(|x| x * sign),
        displacement_v_mm: [0.0625, 0.0625, 0.1875].map(|x| x * sign),
        tolerance_mm: 1e-6,
    }
}
#[test]
fn variable_offset_two_signed_fields_atomic_with_native_spatial_holes() {
    let (mut sources, mut ops) = fixtures();
    let graph = clipped_graph();
    let sides = [
        clipped_side("offset-side-half", 0.5),
        clipped_side("offset-side-threequarter", 0.75),
    ];
    sources.push(SessionSource::native_face(graph.clone()));
    sources.extend(sides.iter().cloned().map(SessionSource::native_face));
    let mut d = Native3dxSession::new(sources).unwrap();
    let original = d.sources().clone();
    ops.truncate(1);
    ops.extend([
        Native3dxCommand::VariableOffset(clipped_command(&sides[0].source_id, 0.5, 1.)),
        Native3dxCommand::VariableOffset(clipped_command(&sides[1].source_id, 0.75, -1.)),
    ]);
    let p = d.preview(&ops).unwrap();
    let stale = d.preview(&ops).unwrap();
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    for (i, (expected_volume, sign)) in [(553. / 3072., 1.), (10229. / 49152., -1.)]
        .into_iter()
        .enumerate()
    {
        let Native3dxResult::VariableOffset(r) = &p.results()[i + 1] else {
            panic!("actual native variable offset preview");
        };
        assert!(r.enclosure_verified);
        assert_eq!(
            (
                r.faces.len(),
                r.edges,
                r.vertices,
                r.euler_characteristic,
                r.genus
            ),
            (7, 15, 10, 2, 0)
        );
        assert_eq!(
            (
                r.source_links[0].source_id.as_str(),
                r.source_links[1].source_id.as_str()
            ),
            (graph.source_id.as_str(), sides[i].source_id.as_str())
        );
        assert_eq!(
            r.source_links[0].native_face_id,
            if sign > 0. { 1 } else { 2 }
        );
        assert_eq!(r.source_links[1].native_face_id, 5);
        assert_eq!(r.generated_offset.graph_source_id, graph.source_id);
        assert_eq!(
            r.generated_offset.native_offset_face_id,
            if sign > 0. { 2 } else { 1 }
        );
        assert_eq!(r.thickness_bounds_mm, [0.125, 0.375]);
        assert!(
            r.volume_bounds_mm3[0] <= expected_volume && expected_volume <= r.volume_bounds_mm3[1]
        );
        assert!(r.volume_bounds_mm3[1] - r.volume_bounds_mm3[0] < 1e-12);
        assert!(r.max_shell_lift_gap_bound_mm < 1e-6);
        assert!(r.max_trace_correspondence_gap < 1e-8 && r.trace_correspondence_stations > 0);
        for seam in &r.cut_seams {
            let a = r
                .faces
                .iter()
                .find(|f| f.native_face_id == seam.cap_face_id)
                .unwrap();
            let b = r
                .faces
                .iter()
                .find(|f| f.native_face_id == seam.cut_side_face_id)
                .unwrap();
            assert_eq!(
                a.outer_ring[seam.cap_arc_index].edge_id,
                seam.native_edge_id
            );
            assert_eq!(
                b.outer_ring[seam.side_arc_index].edge_id,
                seam.native_edge_id
            );
            assert_eq!(a.outer_ring[seam.cap_arc_index].pcurve, seam.cap_pcurve);
            assert_eq!(seam.side_ring_reversed, seam.cap_face_id == 2);
            assert!(seam.lift_gap_bound_mm < 1e-6);
        }
    }
    let wire = serde_json::to_string(&p).unwrap();
    assert_eq!(
        d.commit(serde_json::from_str(&wire).unwrap())
            .unwrap()
            .operation_ids,
        vec![1, 2, 3]
    );
    for (i, sign) in [1., -1.].into_iter().enumerate() {
        let Native3dxOperation::VariableOffset(op) = &d.committed()[i + 1] else {
            panic!("actual committed shell");
        };
        let shell = op.solid().shell();
        let face = |id| shell.faces().iter().find(|f| f.id == id).unwrap();
        let source = graph.surface.native().unwrap();
        assert_eq!(face(op.links()[0].native_face_id).region.surface(), &source);
        assert_eq!(
            face(op.links()[1].native_face_id).region.surface(),
            &sides[i].surface.native().unwrap()
        );
        let displaced = face(op.result().generated_offset.native_offset_face_id)
            .region
            .surface();
        for u in [0., 0.2, 0.7, 1.] {
            for v in [0., 0.3, 0.6, 1.] {
                if u + v > 1. + op.request().command.cut {
                    continue;
                }
                let a = source.jet_ordered(u, v, 0).unwrap()[0][0];
                let b = displaced.jet_ordered(u, v, 0).unwrap()[0][0];
                assert!(
                    ((b[2] - a[2]) - sign * (0.125 + 0.0625 * u + 0.0625 * u * u + 0.125 * v * v))
                        .abs()
                        < 1e-12
                );
            }
        }
        for seam in &op.result().cut_seams {
            let edge = shell
                .edges()
                .iter()
                .find(|e| e.id == seam.native_edge_id)
                .unwrap();
            assert!(edge
                .uses
                .iter()
                .any(|u| u.face_id == seam.cap_face_id && u.arc_index == seam.cap_arc_index));
            assert!(edge
                .uses
                .iter()
                .any(|u| u.face_id == seam.cut_side_face_id && u.arc_index == seam.side_arc_index));
        }
    }
    let committed = d.committed().to_vec();
    assert_eq!(d.commit(stale), Err(SessionError::StaleProposal));
    assert_eq!(d.undo().unwrap().operation_ids, vec![1, 2, 3]);
    assert_eq!(d.redo().unwrap().operation_ids, vec![1, 2, 3]);
    assert_eq!(d.committed(), committed);
    assert_eq!(d.sources(), &original);
}
#[test]
fn variable_offset_invalid_field_side_and_tampering_refuse_atomically() {
    let (mut sources, mut ops) = fixtures();
    sources.extend([
        SessionSource::native_face(clipped_graph()),
        SessionSource::native_face(clipped_side("offset-side-half", 0.5)),
        SessionSource::native_face(clipped_side("wrong-side", 0.75)),
    ]);
    let mut d = Native3dxSession::new(sources.clone()).unwrap();
    let mut foreign = Native3dxSession::new(sources).unwrap();
    let original = d.sources().clone();
    ops.truncate(1);
    let good = clipped_command("offset-side-half", 0.5, 1.);
    let mut crossing = good.clone();
    crossing.displacement_u_mm[1] = -0.25;
    let mut constant = good.clone();
    constant.displacement_u_mm = [0.125; 3];
    constant.displacement_v_mm = [0.125; 3];
    let mut wrong_side = good.clone();
    wrong_side.cut_side_source_id = "wrong-side".into();
    for invalid in [crossing, constant, wrong_side] {
        let attempt = [ops[0].clone(), Native3dxCommand::VariableOffset(invalid)];
        assert!(matches!(d.preview(&attempt), Err(SessionError::Kernel(_))));
        assert_eq!(d.revision(), 0);
        assert!(d.committed().is_empty());
    }
    let mut missing = good.clone();
    missing.cut_side_source_id = "missing-side".into();
    assert_eq!(
        d.preview(&[Native3dxCommand::VariableOffset(missing)]),
        Err(SessionError::MissingSourceId("missing-side".into()))
    );
    ops.push(Native3dxCommand::VariableOffset(good));
    let p = d.preview(&ops).unwrap();
    let mut wire = serde_json::to_value(&p).unwrap();
    wire["results"][1]["data"]["generated_offset"]["graph_source_id"] =
        serde_json::json!("wrong-side");
    assert_eq!(
        d.commit(serde_json::from_value(wire).unwrap()),
        Err(SessionError::TamperedProposal)
    );
    assert_eq!(
        foreign.commit(p.clone()),
        Err(SessionError::ForeignProposal)
    );
    assert_eq!(d.revision(), 0);
    assert!(d.committed().is_empty());
    assert_eq!(d.sources(), &original);
    assert_eq!(d.commit(p).unwrap().operation_ids, vec![1, 2]);
}
