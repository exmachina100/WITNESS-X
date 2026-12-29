use witness_x::{
    nurbs::{Axis, IsoCurve},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};
use witness_x_surfacing_adapter::{
    preview_spatial_holes, preview_spatial_holes_json, CurveData, FailureCode,
    SpatialHolesPreviewRequest, SpatialHolesPreviewResponse, TrimArcData,
};
const FIXTURE: &str = include_str!("fixtures/spatial_holes_requests.jsonl");
fn uv(a: &TrimArcData) -> UvCurve {
    UvCurve::new(
        Axis::new(a.axis.degree, a.axis.knots.clone()).unwrap(),
        a.poles_uv.clone(),
        a.weights.clone(),
    )
    .unwrap()
}
fn curve(a: &CurveData) -> IsoCurve {
    IsoCurve::new(
        Axis::new(a.axis.degree, a.axis.knots.clone()).unwrap(),
        a.poles_mm.clone(),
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
fn typed_json_multiloop_region_original_maps_and_classification() {
    for line in FIXTURE.lines() {
        let req: SpatialHolesPreviewRequest = serde_json::from_str(line).unwrap();
        let immutable = req.clone();
        let result = preview_spatial_holes(&req).unwrap();
        assert_eq!(req, immutable);
        let response: SpatialHolesPreviewResponse =
            serde_json::from_str(&preview_spatial_holes_json(line)).unwrap();
        let SpatialHolesPreviewResponse::Success { result: json } = response else {
            panic!("{response:?}")
        };
        assert_eq!(*json, result);
        assert_eq!(result.base_revision, req.base_revision);
        assert!(result.require_revision(&req.base_revision).is_ok());
        assert_eq!(
            result.require_revision("stale").unwrap_err().code,
            FailureCode::StaleRevision
        );
        assert_eq!(result.rings.len(), 3);
        assert_eq!(result.source_maps.len(), 12);
        assert!(
            result.max_lift_gap_bound_mm <= 1e-8
                && result.max_sample_gap_mm < 1e-8
                && result.projected_normal_lower_bound > 0.
        );
        assert_eq!(result.projection.native_bounds, [[-2., 4.], [10., 20.]]);
        let mut rings = result
            .rings
            .iter()
            .map(|r| r.iter().map(uv).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let outer = rings.remove(0);
        let region = FreeTrimRegion::new(result.surface.native().unwrap(), outer, rings).unwrap();
        assert_eq!(region.classify([-0.5, 15.]).unwrap(), TrimLocation::Outside);
        assert_eq!(region.classify([2.5, 15.]).unwrap(), TrimLocation::Outside);
        assert_eq!(region.classify([1., 15.]).unwrap(), TrimLocation::Inside);
        for m in &result.source_maps {
            let original = if m.ring == 0 {
                assert!(m.loop_id.is_none());
                &req.outer[m.source_curve]
            } else {
                let h = &req.holes[m.ring - 1];
                assert_eq!(m.loop_id.as_ref(), Some(&h.loop_id));
                &h.curves[m.source_curve]
            };
            assert_eq!(m.source_id, original.source_id);
            let c = curve(&original.curve);
            let pc = &region.loops()[m.ring][m.arc];
            assert_eq!(pc.axis().domain(), m.native_span);
            assert_eq!(m.native_span, m.source_span);
            assert!(
                m.denominator_lower_bound > 0.
                    && m.floating_margin_mm > 0.
                    && m.lift_gap_bound_mm >= m.max_sample_gap_mm
                    && m.stations == 33
            );
            if m.ring == 2 {
                assert_eq!(pc.weights(), original.curve.weights);
            }
            for f in [0., 0.197, 0.619, 1.] {
                let p = pc.jet(param(m.native_span, f)).unwrap()[0];
                let y = region.surface().jet_ordered(p[0], p[1], 0).unwrap()[0][0];
                let x = c
                    .jet_ordered(param(m.source_span, if m.reverse { 1. - f } else { f }), 0)
                    .unwrap()[0];
                let gap = (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
                assert!(gap <= m.lift_gap_bound_mm);
            }
        }
        println!(
            "SPATIAL-HOLES-PREVIEW rings={} maps={} proof={:.12e} actual={:.12e}",
            result.rings.len(),
            result.source_maps.len(),
            result.max_lift_gap_bound_mm,
            result.max_sample_gap_mm
        );
    }
}
#[test]
fn numerical_source_refusal_overlap_duplicate_and_unknown_fields() {
    let original: SpatialHolesPreviewRequest =
        serde_json::from_str(FIXTURE.lines().next().unwrap()).unwrap();
    let mut req = original.clone();
    req.holes[0].curves[0].curve.poles_mm[2][2] += 0.05;
    let out = preview_spatial_holes(&req).unwrap_err();
    assert_eq!(out.code, FailureCode::ToleranceExceeded);
    assert_eq!(out.source_id.as_deref(), Some("left-closed"));
    assert!(out.observed.unwrap() > out.target.unwrap());
    let raw = preview_spatial_holes_json(&serde_json::to_string(&req).unwrap());
    let v: serde_json::Value = serde_json::from_str(&raw).unwrap();
    assert_eq!(v["status"], "refused");
    assert!(v.get("result").is_none());
    let mut overlap = original.clone();
    overlap.holes[1].curves = overlap.holes[0].curves.clone();
    overlap.holes[1].curves[0].source_id = "overlap-curve".into();
    assert_eq!(
        preview_spatial_holes(&overlap).unwrap_err().code,
        FailureCode::KernelRefusal
    );
    let mut req = original.clone();
    req.holes[1].loop_id = req.holes[0].loop_id.clone();
    assert_eq!(
        preview_spatial_holes(&req).unwrap_err().code,
        FailureCode::InvalidInput
    );
    let mut raw: serde_json::Value = serde_json::from_str(FIXTURE.lines().next().unwrap()).unwrap();
    raw["commit"] = true.into();
    let v: serde_json::Value =
        serde_json::from_str(&preview_spatial_holes_json(&raw.to_string())).unwrap();
    assert_eq!(v["status"], "refused");
    assert_eq!(v["error"]["code"], "invalid_input");
    assert!(v.get("result").is_none());
}
