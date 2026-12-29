use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    nurbs::Axis,
    trim::UvCurve,
};
use witness_x_surfacing_adapter::{
    preview_closed_trim_ring, preview_closed_trim_ring_json, ClosedTrimPreviewRequest,
    ClosedTrimPreviewResponse, Continuity, FailureCode, GridSide,
};
const FIXTURE: &str = include_str!("fixtures/closed_trim_ring_requests.jsonl");
fn uv(a: &witness_x_surfacing_adapter::TrimArcData) -> UvCurve {
    UvCurve::new(
        Axis::new(a.axis.degree, a.axis.knots.clone()).unwrap(),
        a.poles_uv.clone(),
        a.weights.clone(),
    )
    .unwrap()
}
fn param([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
#[test]
fn typed_and_json_exact_native_maps_and_residuals() {
    for line in FIXTURE.lines() {
        let req: ClosedTrimPreviewRequest = serde_json::from_str(line).unwrap();
        let immutable = req.clone();
        let typed = preview_closed_trim_ring(&req).unwrap();
        assert_eq!(req, immutable);
        let transport: ClosedTrimPreviewResponse =
            serde_json::from_str(&preview_closed_trim_ring_json(line)).unwrap();
        let ClosedTrimPreviewResponse::Success { result } = transport else {
            panic!("{transport:?}")
        };
        assert_eq!(*result, typed);
        assert_eq!(result.source_id, req.source_id);
        assert_eq!(result.neighbor_face_id, req.neighbor_face_id);
        assert_eq!(result.base_revision, req.base_revision);
        assert_eq!(result.continuity, Continuity::G2);
        assert_eq!(result.cap_patch, 8);
        assert_eq!(result.patches.len(), 9);
        assert_eq!(result.boundary.len(), 8);
        assert_eq!(result.cap_links.len(), 8);
        assert!(result.require_revision(&req.base_revision).is_ok());
        assert_eq!(
            result.require_revision("different").unwrap_err().code,
            FailureCode::StaleRevision
        );
        assert!(
            result.max_original_curve_gap_mm < 1e-8
                && result.max_projected_gap_mm < 1e-8
                && result.max_spoke_jet_coefficient_gap < 1e-8
                && result.max_spoke_shape_operator_gap < 1e-7
                && result.max_cap_gap_mm < 1e-8
                && result.max_cap_shape_operator_gap < 1e-7
        );
        let surface = req.neighbor_surface.native().unwrap();
        let cap = result.patches[result.cap_patch].surface.native().unwrap();
        let mut last = req.curve.axis.knots[0];
        for (e, c) in result.boundary.iter().zip(&result.cap_links) {
            assert_eq!(e.closed_span[0], last);
            last = e.closed_span[1];
            assert_eq!(e.ring_patch, c.ring_patch);
            assert_eq!(e.ring_side, GridSide::VMin);
            assert_eq!(c.ring_side, GridSide::VMax);
            assert_eq!(e.closed_span, c.ring_span);
            assert_eq!(e.continuity, Continuity::G2);
            assert_eq!(e.source_ring, req.hole_ring);
            assert_eq!(e.stations, 33);
            assert!(e.max_gap_mm < 1e-8 && e.max_shape_operator_gap < 1e-7);
            let p = result.patches[e.ring_patch].surface.native().unwrap();
            let source = uv(&req.neighbor_rings[e.source_ring][e.source_arc]);
            let cap_arc = uv(&result.patches[c.cap_patch].trim_arcs[c.cap_arc]);
            assert_eq!(cap_arc.axis().domain(), c.cap_span);
            for f in [0., 0.193, 0.471, 1.] {
                let t = param(e.closed_span, f);
                let q = source
                    .jet(param(e.source_span, if e.reverse { 1. - f } else { f }))
                    .unwrap()[0];
                let a = p.jet_ordered(t, 0., 2).unwrap();
                let b = surface.jet_ordered(q[0], q[1], 2).unwrap();
                let rep = compare_ordered(
                    &a,
                    &b,
                    if e.reverse {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    },
                    2,
                )
                .unwrap();
                assert!(
                    rep.position_gap_mm < 1e-8
                        && rep.normal_angle_deg.unwrap() < 0.1
                        && rep.shape_operator_gap.unwrap() < 1e-7
                );
                let q = cap_arc
                    .jet(param(c.cap_span, if c.reverse { 1. - f } else { f }))
                    .unwrap()[0];
                let a = p.jet_ordered(t, 1., 2).unwrap();
                let b = cap.jet_ordered(q[0], q[1], 2).unwrap();
                let rep = compare_ordered(
                    &a,
                    &b,
                    if c.reverse {
                        NormalAlignment::Opposite
                    } else {
                        NormalAlignment::Same
                    },
                    2,
                )
                .unwrap();
                assert!(rep.position_gap_mm < 1e-8 && rep.shape_operator_gap.unwrap() < 1e-7);
            }
        }
        assert_eq!(last, *req.curve.axis.knots.last().unwrap());
        println!("CLOSED-TRIM-PREVIEW source={} patches={} coeff_gap={:.12e} native_gap={:.12e} cap_gap={:.12e}",req.source_id,result.patches.len(),result.max_spoke_jet_coefficient_gap,result.max_original_curve_gap_mm,result.max_cap_gap_mm);
    }
}
#[test]
fn refusal_is_strict_no_result() {
    let mut req: ClosedTrimPreviewRequest =
        serde_json::from_str(FIXTURE.lines().next().unwrap()).unwrap();
    req.correspondence[0].source_arc = 1;
    req.correspondence[1].source_arc = 0;
    let raw = serde_json::to_string(&req).unwrap();
    let refusal: ClosedTrimPreviewResponse =
        serde_json::from_str(&preview_closed_trim_ring_json(&raw)).unwrap();
    let ClosedTrimPreviewResponse::Refused { error } = refusal else {
        panic!("unexpected success")
    };
    assert_eq!(error.code, FailureCode::ToleranceExceeded);
    assert_eq!(error.source_id.as_deref(), Some(req.source_id.as_str()));
    assert!(error.observed.unwrap() > error.target.unwrap());
    let mut raw: serde_json::Value = serde_json::from_str(FIXTURE.lines().next().unwrap()).unwrap();
    raw["commit"] = true.into();
    let out: serde_json::Value =
        serde_json::from_str(&preview_closed_trim_ring_json(&raw.to_string())).unwrap();
    assert_eq!(out["status"], "refused");
    assert_eq!(out["error"]["code"], "invalid_input");
    assert!(out.get("result").is_none());
    raw.as_object_mut().unwrap().remove("commit");
    raw["correspondence"][0]["extra"] = true.into();
    let out: serde_json::Value =
        serde_json::from_str(&preview_closed_trim_ring_json(&raw.to_string())).unwrap();
    assert_eq!(out["status"], "refused");
    assert_eq!(out["error"]["code"], "invalid_input");
}
