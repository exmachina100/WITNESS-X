use witness_x::{
    boundary::trim_edge_strip,
    differential::{compare_ordered, NormalAlignment},
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
use witness_x_surfacing_adapter::*;

fn bezier(p: usize, a: f64, b: f64) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}

fn face(upper: bool, weight: f64) -> (FreeTrimRegion, usize, [f64; 2]) {
    let u = bezier(1, 0., 10.);
    let v = bezier(2, 0., 10.);
    // Distinct original nonplanar quadratic wall supports. Native poles
    // reproduce x=u, y=v, z=0.06u+kv^2+z0 without a sampled surface fit.
    let k = if upper { 0.025 } else { 0.02 };
    let z0 = if upper { 0.1 } else { 0. };
    let mut p = Vec::new();
    for (j, y) in [0., 5., 10.].into_iter().enumerate() {
        for x in [0., 10.] {
            p.push([x, y, 0.06 * x + if j == 2 { 100. * k } else { 0. } + z0]);
        }
    }
    let surface = Surface::new(u, v, p, vec![1.; 6]).unwrap();
    let verts = if upper {
        [[2., 6.], [8., 6.], [8., 9.], [2., 9.]]
    } else {
        [[2., 1.], [8., 1.], [8., 2.], [2., 2.]]
    };
    let arc_index = if upper { 0 } else { 2 };
    let arcs = (0..4)
        .map(|i| {
            let a = verts[i];
            let b = verts[(i + 1) % 4];
            if i == arc_index {
                // A genuine curved non-isoparametric original trim.
                UvCurve::new(
                    bezier(2, -3., 5.),
                    vec![a, [5., a[1] + 0.3], b],
                    vec![1., weight, 1.],
                )
                .unwrap()
            } else {
                UvCurve::new(bezier(1, -3., 5.), vec![a, b], vec![1.; 2]).unwrap()
            }
        })
        .collect();
    (
        FreeTrimRegion::new(surface, arcs, vec![]).unwrap(),
        arc_index,
        if upper { [0., 0.25] } else { [0., -0.25] },
    )
}
fn axis_data(a: &Axis) -> AxisData {
    AxisData {
        degree: a.degree(),
        knots: a.knots().to_vec(),
    }
}
fn surface_data(s: &Surface) -> SurfaceData {
    SurfaceData {
        u: axis_data(s.axes().0),
        v: axis_data(s.axes().1),
        poles_mm: s.poles().to_vec(),
        weights: s.weights().to_vec(),
    }
}
fn boundary(
    upper: bool,
    region: &FreeTrimRegion,
    arc: usize,
    offset: [f64; 2],
    continuity: Continuity,
    span: [f64; 2],
) -> BoundaryInput {
    let original = trim_edge_strip(region, 0, arc, span, offset).unwrap();
    let count = original.axes().0.pole_count();
    BoundaryInput {
        source_id: format!("original-opposite-arc-{upper}"),
        curve: CurveData {
            axis: axis_data(original.axes().0),
            poles_mm: original.poles()[..count].to_vec(),
            weights: original.weights()[..count].to_vec(),
        },
        continuity,
        neighbor: Some(NeighborData::Trimmed {
            face_id: format!("immutable-original-face-{upper}"),
            surface: surface_data(region.surface()),
            rings: region
                .loops()
                .iter()
                .map(|ring| {
                    ring.iter()
                        .map(|c| TrimArcData {
                            axis: axis_data(c.axis()),
                            poles_uv: c.poles().to_vec(),
                            weights: c.weights().to_vec(),
                        })
                        .collect()
                })
                .collect(),
            ring: 0,
            arc,
            native_span: span,
            reverse: false,
            mapping: NeighborMap {
                infer_corner_map: true,
                ..NeighborMap::default()
            },
            uv_offset: offset,
        }),
    }
}
type SourceFace = (FreeTrimRegion, usize, [f64; 2]);

fn fixture(orders: [Continuity; 2]) -> (FillRequest, [SourceFace; 2]) {
    fixture_profile(orders, [[-3., 5.]; 2], 1.)
}
fn fixture_profile(
    orders: [Continuity; 2],
    spans: [[f64; 2]; 2],
    weight: f64,
) -> (FillRequest, [SourceFace; 2]) {
    fixture_profiles(orders, spans, [weight; 2])
}
fn fixture_profiles(
    orders: [Continuity; 2],
    spans: [[f64; 2]; 2],
    weights: [f64; 2],
) -> (FillRequest, [SourceFace; 2]) {
    let source = [face(false, weights[0]), face(true, weights[1])];
    let req = FillRequest {
        schema_version: 1,
        base_revision: "opposite-curved-original-faces".into(),
        method: FillMethod::RuledTwo,
        boundaries: source
            .iter()
            .zip(orders)
            .enumerate()
            .map(|(i, ((r, a, d), order))| boundary(i == 1, r, *a, *d, order, spans[i]))
            .collect(),
        options: FillOptions {
            normal_direction: [0., 0., -1.],
            reverse_second: true,
            ..FillOptions::default()
        },
    };
    (req, source)
}

fn attest(orders: [Continuity; 2]) {
    attest_profile(orders, [[-3., 5.]; 2], 1.);
}

const PARTIAL_SPANS: [[f64; 2]; 2] = [[-2., 2.5], [-0.5, 4.]];

fn attest_profile(orders: [Continuity; 2], spans: [[f64; 2]; 2], weight: f64) {
    attest_profiles(orders, spans, [weight; 2]);
}
fn attest_profiles(orders: [Continuity; 2], spans: [[f64; 2]; 2], weights: [f64; 2]) {
    let (req, source) = fixture_profiles(orders, spans, weights);
    let before = req.clone();
    let response: FillResponse =
        serde_json::from_str(&fill_surface_json(&serde_json::to_string(&req).unwrap())).unwrap();
    let FillResponse::Success { result } = response else {
        panic!("opposite original trim bridge {:?}: {response:?}", orders)
    };
    assert_eq!(result.patches.len(), 1);
    let patch = result.patches[0].surface.native().unwrap();
    let new_seed_warning = result
        .warnings
        .iter()
        .any(|w| w.contains("Stationary transverse rational denominators"));
    assert_eq!(new_seed_warning, weights[0] != weights[1]);
    if new_seed_warning {
        let nu = patch.axes().0.pole_count();
        let nv = patch.axes().1.pole_count();
        assert_eq!(nv, 6);
        let w = patch.weights();
        for i in 0..nu {
            assert_eq!(w[i], w[nu + i]);
            assert_eq!(w[i], w[2 * nu + i]);
            assert_eq!(w[3 * nu + i], w[4 * nu + i]);
            assert_eq!(w[3 * nu + i], w[5 * nu + i]);
        }
        // The actual returned patch has genuinely different along profiles,
        // not a common reweighted or approximated original boundary.
        let ratio = w[0] / w[5 * nu];
        assert!((0..nu).any(|i| (w[i] - ratio * w[5 * nu + i]).abs() > 1e-3));
    }
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut shape = 0.0_f64;
    for (i, ((region, arc, offset), report)) in source.iter().zip(&result.boundaries).enumerate() {
        let order = if orders[i] == Continuity::G2 { 2 } else { 1 };
        let ev = report.free_bridge_map.as_ref().unwrap();
        let trim = ev.original_trim.as_ref().unwrap();
        assert_eq!(trim.arc, *arc);
        assert_eq!(trim.inward_uv_offset, *offset);
        assert_eq!(trim.requested_order, order);
        assert_eq!(trim.selected_native_span, Some(spans[i]));
        assert_eq!(trim.original_pcurve_weight_range, Some([weights[i], 1.]));
        assert_eq!(ev.original_reverse, i == 1);
        assert_eq!(ev.full_original_native_span, [-3., 5.]);
        assert!(ev.chosen_scale > 10. && ev.chosen_scale < 30.);
        assert_eq!(report.source_id, req.boundaries[i].source_id);
        assert!(report.max_neighbor_gap_mm.unwrap() <= 1e-8);
        assert!(report.max_neighbor_normal_angle_deg.unwrap() <= 0.1);
        // Independent original pcurve and original *whole* native face
        // evaluate against returned patch. No auxiliary strip is the source
        // of the acceptance residuals.
        let curve = &region.loops()[0][*arc];
        let mid = |[a, b]: [f64; 2]| a + (b - a) * 0.5;
        let source_mid = curve.jet(mid(spans[i])).unwrap();
        assert_eq!(trim.midpoint_uv, source_mid[0]);
        assert_eq!(curve.weights(), &[1., weights[i], 1.]);
        let source_jet = region
            .surface()
            .jet_ordered(source_mid[0][0], source_mid[0][1], order)
            .unwrap();
        let tangent: [f64; 3] = std::array::from_fn(|k| {
            source_jet[1][0][k] * source_mid[1][0] + source_jet[0][1][k] * source_mid[1][1]
        });
        let cross: [f64; 3] = std::array::from_fn(|k| {
            source_jet[1][0][k] * offset[0] + source_jet[0][1][k] * offset[1]
        });
        let perpendicular_norm = |d: [f64; 3]| {
            let dot =
                |a: [f64; 3], b: [f64; 3]| a.into_iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
            let projection = dot(d, tangent) / dot(tangent, tangent);
            dot(
                std::array::from_fn(|k| d[k] - projection * tangent[k]),
                std::array::from_fn(|k| d[k] - projection * tangent[k]),
            )
            .sqrt()
        };
        let (other_region, other_arc, _) = &source[1 - i];
        let other_uv = other_region.loops()[0][*other_arc]
            .jet(mid(spans[1 - i]))
            .unwrap()[0];
        if weights[0] == weights[1] {
            assert!((other_uv[0] - source_mid[0][0]).abs() < 1e-12);
        } else if spans == PARTIAL_SPANS {
            // Genuine distinct rational parameterizations. Midpoints
            // cannot be silently snapped to equal world x.
            assert!((other_uv[0] - source_mid[0][0]).abs() > 1e-3);
        }
        let other_xyz = other_region
            .surface()
            .jet_ordered(other_uv[0], other_uv[1], 0)
            .unwrap()[0][0];
        let other_gap =
            perpendicular_norm(std::array::from_fn(|k| other_xyz[k] - source_jet[0][0][k]));
        assert!((ev.midpoint_source_transverse_mm - perpendicular_norm(cross)).abs() < 1e-12);
        assert!((ev.midpoint_original_gap_mm - other_gap).abs() < 1e-12);
        assert!((ev.chosen_scale - other_gap / perpendicular_norm(cross)).abs() < 1e-10);
        let [a, b] = patch.axes().0.domain();
        let [v0, v1] = patch.axes().1.domain();
        for j in 0..=128 {
            let f = j as f64 / 128.;
            let [lo, hi] = spans[i];
            let t = lo + (hi - lo) * if i == 0 { f } else { 1. - f };
            let uv = curve.jet(t).unwrap()[0];
            let old = region.surface().jet_ordered(uv[0], uv[1], order).unwrap();
            let new = patch
                .jet_ordered(a + (b - a) * f, if i == 0 { v0 } else { v1 }, order)
                .unwrap();
            let q = compare_ordered(&old, &new, NormalAlignment::Opposite, order).unwrap();
            gap = gap.max(q.position_gap_mm);
            angle = angle.max(q.normal_angle_deg.unwrap());
            if order == 2 {
                shape = shape.max(q.shape_operator_gap.unwrap());
            }
        }
    }
    assert!(
        gap <= 1e-8 && angle <= 0.1 && shape <= 1e-7,
        "{gap} {angle} {shape}"
    );
    let [ua, ub] = patch.axes().0.domain();
    let [va, vb] = patch.axes().1.domain();
    let midpoint = patch
        .jet_ordered((ua + ub) * 0.5, (va + vb) * 0.5, 1)
        .unwrap()[0][0];
    assert!((2.0..6.5).contains(&midpoint[1]));
    assert_eq!(req, before);
    println!("original opposed trimmed orders {orders:?} spans {spans:?} weights {weights:?}: 258 independent source stations; position gap {gap:.12e} mm, angle {angle:.12e} deg, shape {shape:.12e} 1/mm, midpoint {midpoint:?}");
}

#[test]
fn both_original_curved_trimmed_faces_g1() {
    attest([Continuity::G1; 2]);
}

#[test]
fn both_original_curved_trimmed_faces_g2() {
    attest([Continuity::G2; 2]);
}

#[test]
fn mixed_original_trimmed_orders() {
    attest([Continuity::G1, Continuity::G2]);
}

#[test]
fn wrong_retained_side_refuses_instead_of_downgrade() {
    let (mut req, _) = fixture([Continuity::G2; 2]);
    let Some(NeighborData::Trimmed { uv_offset, .. }) = &mut req.boundaries[0].neighbor else {
        panic!()
    };
    *uv_offset = uv_offset.map(|x| -x);
    let r = fill_surface(&req).unwrap_err();
    assert_eq!(r.code, FailureCode::Unsupported);
    assert!(r.message.contains("TransverseSide"), "{r:?}");
}

#[test]
fn shape_controls_change_actual_native_handles_without_source_mutation() {
    let (first, _) = fixture([Continuity::G1, Continuity::G2]);
    let mut second = first.clone();
    second.options.flatness = Some(0.2);
    second.options.tension = Some(0.1);
    let a = fill_surface(&first).unwrap();
    let b = fill_surface(&second).unwrap();
    assert_ne!(a.patches[0].surface.poles_mm, b.patches[0].surface.poles_mm);
    assert!(b
        .boundaries
        .iter()
        .all(
            |r| r.free_bridge_map.as_ref().unwrap().shape_handle_factor > 1.
                && r.max_neighbor_gap_mm.unwrap() <= 1e-8
                && r.max_neighbor_normal_angle_deg.unwrap() <= 0.1
        ));
}

#[test]
fn partial_selected_original_polynomial_trim_g2() {
    attest_profile([Continuity::G2; 2], PARTIAL_SPANS, 1.);
}

#[test]
fn partial_selected_original_nonunit_rational_trim_mixed_g1_g2() {
    attest_profile([Continuity::G1, Continuity::G2], PARTIAL_SPANS, 0.8);
}

#[test]
fn whole_original_nonunit_rational_trim_g2() {
    attest_profile([Continuity::G2; 2], [[-3., 5.]; 2], 0.8);
}

#[test]
fn partial_original_rational_wrong_side_refuses() {
    let (mut req, _) = fixture_profile([Continuity::G2; 2], PARTIAL_SPANS, 0.8);
    let Some(NeighborData::Trimmed { uv_offset, .. }) = &mut req.boundaries[1].neighbor else {
        panic!()
    };
    *uv_offset = uv_offset.map(|x| -x);
    let r = fill_surface(&req).unwrap_err();
    assert_eq!(r.code, FailureCode::Unsupported);
    assert!(r.message.contains("TransverseSide"), "{r:?}");
}

#[test]
fn invalid_partial_interval_refuses() {
    let (mut req, _) = fixture_profile([Continuity::G2; 2], PARTIAL_SPANS, 0.8);
    let Some(NeighborData::Trimmed { native_span, .. }) = &mut req.boundaries[0].neighbor else {
        panic!()
    };
    *native_span = [-4., 2.5];
    let r = fill_surface(&req).unwrap_err();
    assert_eq!(r.code, FailureCode::InvalidInput);
    assert!(
        r.message.contains("original trim arc") || r.message.contains("interval"),
        "{r:?}"
    );
}

#[test]
fn partial_original_rational_source_mismatch_preserves_distance_gate() {
    let (mut req, _) = fixture_profile([Continuity::G2; 2], PARTIAL_SPANS, 0.8);
    for pole in &mut req.boundaries[0].curve.poles_mm {
        pole[2] += 0.001;
    }
    let r = fill_surface(&req).unwrap_err();
    assert_eq!(r.code, FailureCode::ToleranceExceeded);
    assert!(r.observed.unwrap() > 1e-8);
    assert_eq!(r.target, Some(1e-8));
    assert_eq!(r.unit.as_deref(), Some("mm"));
    assert_eq!(r.source_id.as_deref(), Some("original-opposite-arc-false"));
}

#[test]
fn partial_selected_original_nonunit_rational_trim_both_g1() {
    attest_profile([Continuity::G1; 2], PARTIAL_SPANS, 0.8);
}

#[test]
fn partial_selected_original_nonunit_rational_trim_both_g2() {
    attest_profile([Continuity::G2; 2], PARTIAL_SPANS, 0.8);
}

#[test]
fn partial_rational_original_selection_replays_only_exact_immutable_interval() {
    attest_replay([0.8; 2]);
}

fn attest_replay(weights: [f64; 2]) {
    let (req, _) = fixture_profiles([Continuity::G1, Continuity::G2], PARTIAL_SPANS, weights);
    let mut session = PreviewSession::new(
        req.boundaries
            .iter()
            .cloned()
            .map(SessionSource::boundary)
            .collect(),
    )
    .unwrap();
    let immutable = session.sources().clone();
    let command = PreviewCommand {
        method: req.method,
        boundaries: req
            .boundaries
            .iter()
            .map(|b| BoundaryPick {
                source_id: b.source_id.clone(),
                continuity: b.continuity,
            })
            .collect(),
        guides: vec![],
        projected_guides: vec![],
        options: req.options.clone(),
    };
    let proposal = session.preview(&command).unwrap();
    for (i, report) in proposal.result().boundaries.iter().enumerate() {
        let evidence = report.free_bridge_map.as_ref().unwrap();
        assert_eq!(evidence.full_original_native_span, [-3., 5.]);
        assert_eq!(
            evidence
                .original_trim
                .as_ref()
                .unwrap()
                .selected_native_span,
            Some(PARTIAL_SPANS[i])
        );
    }
    let mut forged = serde_json::to_value(&proposal).unwrap();
    forged["result"]["boundaries"][0]["free_bridge_map"]["original_trim"]["selected_native_span"] =
        serde_json::json!([-3., 5.]);
    let forged = serde_json::from_value::<PreviewProposal>(forged).unwrap();
    assert!(matches!(
        session.commit(forged),
        Err(SessionError::TamperedProposal)
    ));
    assert_eq!(session.revision(), 0);
    let receipt = session
        .commit(serde_json::from_str(&serde_json::to_string(&proposal).unwrap()).unwrap())
        .unwrap();
    assert_eq!(receipt.revision, 1);
    let fill = &session.committed()[0];
    for (i, source) in req.boundaries.iter().enumerate() {
        let link = fill
            .links()
            .iter()
            .find(|link| link.source_id == source.source_id)
            .unwrap();
        let mut actual = link.source_span;
        actual.sort_by(f64::total_cmp);
        assert_eq!(actual, PARTIAL_SPANS[i]);
        assert_eq!(link.requested_continuity, source.continuity);
        assert_eq!(
            link.neighbor_face_id.as_deref(),
            Some(if i == 0 {
                "immutable-original-face-false"
            } else {
                "immutable-original-face-true"
            })
        );
    }
    assert_eq!(*session.sources(), immutable);
    assert!(matches!(
        session.commit(proposal),
        Err(SessionError::StaleProposal)
    ));
}

#[test]
fn partial_selected_distinct_rational_denominator_both_g2() {
    attest_profiles([Continuity::G2; 2], PARTIAL_SPANS, [0.8, 0.55]);
}

#[test]
fn partial_selected_distinct_rational_denominator_both_g1() {
    attest_profiles([Continuity::G1; 2], PARTIAL_SPANS, [0.8, 0.55]);
}

#[test]
fn partial_selected_distinct_rational_denominator_mixed_g1_g2() {
    attest_profiles([Continuity::G1, Continuity::G2], PARTIAL_SPANS, [0.8, 0.55]);
}

#[test]
fn partial_selected_distinct_rational_denominator_replay() {
    attest_replay([0.8, 0.55]);
}

#[test]
fn distinct_rational_denominator_wrong_side_and_original_distance_refuse() {
    let (req, _) = fixture_profiles([Continuity::G2; 2], PARTIAL_SPANS, [0.8, 0.55]);
    let mut wrong = req.clone();
    let Some(NeighborData::Trimmed { uv_offset, .. }) = &mut wrong.boundaries[1].neighbor else {
        panic!()
    };
    *uv_offset = uv_offset.map(|x| -x);
    let refusal = fill_surface(&wrong).unwrap_err();
    assert_eq!(refusal.code, FailureCode::Unsupported);
    assert!(refusal.message.contains("TransverseSide"));

    let mut moved = req;
    for p in &mut moved.boundaries[0].curve.poles_mm {
        p[2] += 0.001;
    }
    let refusal = fill_surface(&moved).unwrap_err();
    assert_eq!(refusal.code, FailureCode::ToleranceExceeded);
    assert_eq!(refusal.target, Some(1e-8));
    assert!(refusal.observed.unwrap() > 1e-8);
}

#[test]
fn distinct_rational_denominator_nonstationary_original_cross_weights_refuse() {
    let (mut req, source) = fixture_profiles([Continuity::G2; 2], PARTIAL_SPANS, [0.8, 0.55]);
    let (original, arc, offset) = &source[0];
    let s = original.surface();
    let different = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles().to_vec(),
        vec![1., 1., 0.8, 0.8, 0.6, 0.6],
    )
    .unwrap();
    let region = FreeTrimRegion::new(different, original.loops()[0].clone(), vec![]).unwrap();
    req.boundaries[0] = boundary(
        false,
        &region,
        *arc,
        *offset,
        Continuity::G2,
        PARTIAL_SPANS[0],
    );
    let r = fill_surface(&req).unwrap_err();
    assert!(
        matches!(
            r.code,
            FailureCode::KernelRefusal | FailureCode::Unsupported
        ),
        "{r:?}"
    );
    println!("nonstationary original rational denominator refusal: {r:?}");
}
