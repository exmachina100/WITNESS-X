use witness_x::nurbs::{Axis, IsoCurve, Surface};
use witness_x_surfacing_adapter::*;
fn request() -> RankedQuadPreviewRequest {
    serde_json::from_str(include_str!("fixtures/ranked_quad_request.json")).unwrap()
}
fn interp(s: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        s[0]
    } else if f == 1. {
        s[1]
    } else {
        s[0] + (s[1] - s[0]) * f
    }
}
fn eval_output(patches: &[Surface], out: &OutputLocation, f: f64) -> [f64; 3] {
    let OutputLocation::Grid {
        patch,
        side,
        native_span,
    } = out
    else {
        panic!("unexpected trim")
    };
    let s = &patches[*patch];
    let [a, b] = s.axes().0.domain();
    let [c, d] = s.axes().1.domain();
    let t = interp(*native_span, f);
    let [u, v] = match side {
        GridSide::UMin => [a, t],
        GridSide::UMax => [b, t],
        GridSide::VMin => [t, c],
        GridSide::VMax => [t, d],
    };
    s.jet_ordered(u, v, 0).unwrap()[0][0]
}
fn eval_map(p: &[Surface], s: &[BoundarySegment], t: f64) -> [f64; 3] {
    let m = s
        .iter()
        .find(|m| t >= m.source_span[0] && t <= m.source_span[1])
        .unwrap();
    eval_output(
        p,
        &m.output,
        (t - m.source_span[0]) / (m.source_span[1] - m.source_span[0]),
    )
}
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}
#[test]
fn rank_actual_native_patch_geometry_and_all_source_diagonal_spoke_links() {
    let req = request();
    let snapshot = req.clone();
    let out = preview_ranked_quads(&req).unwrap();
    assert_eq!(req, snapshot);
    assert_eq!(
        out.original_source_ids,
        req.boundaries
            .iter()
            .map(|b| b.source_id.clone())
            .collect::<Vec<_>>()
    );
    assert_eq!(out.base_revision, req.base_revision);
    assert!(out.require_revision(&req.base_revision).is_ok());
    assert_eq!(
        out.require_revision("stale").unwrap_err().code,
        FailureCode::StaleRevision
    );
    assert_eq!(
        out.ranked
            .iter()
            .map(|c| c.patches.len())
            .collect::<Vec<_>>(),
        vec![3, 18]
    );
    let mut n = 0;
    let mut gap = 0.0_f64;
    for (rank, c) in out.ranked.iter().enumerate() {
        assert_eq!(c.rank, rank);
        let p = c
            .patches
            .iter()
            .map(|p| p.surface.native().unwrap())
            .collect::<Vec<_>>();
        for l in &c.boundaries {
            let r = &req.boundaries[l.source_curve_index];
            assert_eq!(l.source_id, r.source_id);
            let x = &r.curve;
            let curve = IsoCurve::new(
                Axis::new(x.axis.degree, x.axis.knots.clone()).unwrap(),
                x.poles_mm.clone(),
                x.weights.clone(),
            )
            .unwrap();
            assert_eq!(l.achieved_continuity, Continuity::G0);
            for s in &l.segments {
                for i in 0..65 {
                    let f = i as f64 / 64.;
                    let t = interp(s.source_span, f);
                    gap = gap.max(distance(
                        curve.jet_ordered(t, 0).unwrap()[0],
                        eval_output(&p, &s.output, f),
                    ));
                    n += 1;
                }
            }
        }
        for d in &c.diagonals {
            assert_eq!(
                d.vertex_source_ids,
                d.vertices.map(|i| req.boundaries[i].source_id.clone())
            );
            let a = req.boundaries[d.vertices[0]].curve.poles_mm[0];
            let b = req.boundaries[d.vertices[1]].curve.poles_mm[0];
            for i in 0..65 {
                let f = i as f64 / 64.;
                let x = std::array::from_fn(|k| a[k] + (b[k] - a[k]) * f);
                let y = eval_map(&p, &d.sides[0], f);
                let z = eval_map(&p, &d.sides[1], f);
                gap = gap
                    .max(distance(y, z))
                    .max(distance(x, y))
                    .max(distance(x, z));
                n += 1;
            }
        }
        for s in &c.spokes {
            assert_eq!(s.achieved_continuity, Continuity::G0);
            for i in 0..65 {
                let f = i as f64 / 64.;
                gap = gap.max(distance(
                    eval_output(&p, &s.sides[0], f),
                    eval_output(&p, &s.sides[1], f),
                ));
                n += 1;
            }
        }
        for r in &c.regions {
            assert_eq!(
                r.vertex_source_ids,
                r.vertices
                    .iter()
                    .map(|i| req.boundaries[*i].source_id.clone())
                    .collect::<Vec<_>>()
            );
        }
    }
    eprintln!("independent actual native mapping checks: {n}, maximum {gap:e} mm");
    assert!(n > 1000 && gap < 1e-8);
    let json = serde_json::to_string(&req).unwrap();
    let decoded: RankedQuadPreviewResponse =
        serde_json::from_str(&preview_ranked_quads_json(&json)).unwrap();
    assert_eq!(
        decoded,
        RankedQuadPreviewResponse::Ranked {
            result: Box::new(out)
        }
    );
}
#[test]
fn refuses_stale_schema_duplicate_and_unadmitted_constraints_and_never_falls_back() {
    let mut r = request();
    r.options.max_patches = 3;
    let o = preview_ranked_quads(&r).unwrap();
    assert_eq!(o.ranked.len(), 1);
    assert_eq!(o.ranked[0].patches.len(), 3);
    r.options.min_sampled_normalized_jacobian = 1.;
    assert_eq!(
        preview_ranked_quads(&r).unwrap_err().code,
        FailureCode::KernelRefusal
    );
    let mut r = request();
    r.boundaries[1].continuity = Continuity::G1;
    let e = preview_ranked_quads(&r).unwrap_err();
    assert_eq!(e.code, FailureCode::Unsupported);
    assert_eq!(
        e.source_id.as_deref(),
        Some(r.boundaries[1].source_id.as_str())
    );
    let mut r = request();
    r.options.shared_continuity = Continuity::G2;
    assert_eq!(
        preview_ranked_quads(&r).unwrap_err().code,
        FailureCode::Unsupported
    );
    let mut r = request();
    r.boundaries[1].source_id = r.boundaries[0].source_id.clone();
    assert_eq!(
        preview_ranked_quads(&r).unwrap_err().code,
        FailureCode::InvalidInput
    );
    let mut r = request();
    r.schema_version = 99;
    assert_eq!(
        preview_ranked_quads(&r).unwrap_err().code,
        FailureCode::InvalidInput
    );
    let mut r = request();
    r.options.distance_tolerance_mm = 0.01;
    assert_eq!(
        preview_ranked_quads(&r).unwrap_err().code,
        FailureCode::InvalidInput
    );
    assert!(matches!(
        serde_json::from_str::<RankedQuadPreviewResponse>(&preview_ranked_quads_json("{}"))
            .unwrap(),
        RankedQuadPreviewResponse::Refused { .. }
    ));
}
