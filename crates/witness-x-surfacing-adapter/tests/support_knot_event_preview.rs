use witness_x_surfacing_adapter::{
    fill_surface, fill_surface_json, FillRequest, FillResponse, SupportKnotEventKind,
    SupportKnotSide,
};
#[test]
fn coincident_original_trim_uses_actual_retained_support_side() {
    let axis = |a: f64, b: f64| serde_json::json!({"degree":1,"knots":[a,a,b,b]});
    let line = |id: &str, a: [f64; 3], b: [f64; 3]| serde_json::json!({"source_id":id,"curve":{"axis":axis(0.,1.),"poles_mm":[a,b],"weights":[1.,1.]}});
    let a = [0.5, 0., 0.];
    let b = [1., 0., 0.];
    let c = [1., 1., 0.];
    let d = [0.5, 1., 0.];
    let ring = [[0., 0.], [0.5, 0.], [0.5, 1.], [0., 1.]];
    let arcs=(0..4).map(|i|serde_json::json!({"axis":axis(0.,1.),"poles_uv":[ring[i],ring[(i+1)%4]],"weights":[1.,1.]})).collect::<Vec<_>>();
    let mut lines = vec![
        line("bottom", a, b),
        line("right", b, c),
        line("top", c, d),
        line("original-left", d, a),
    ];
    lines[3]["continuity"] = serde_json::json!("G2");
    lines[3]["neighbor"] = serde_json::json!({"kind":"trimmed","face_id":"retained-half","surface":{"u":{"degree":1,"knots":[0.,0.,0.5,1.,1.]},"v":axis(0.,1.),"poles_mm":[[0.,0.,0.],[0.5,0.,0.],[1.,0.,0.5],[0.,1.,0.],[0.5,1.,0.],[1.,1.,0.5]],"weights":[1.,1.,1.,1.,1.,1.]},"rings":[arcs],"ring":0,"arc":1,"native_span":[0.,1.],"reverse":true,"uv_offset":[-0.1,0.],"mapping":{"scale":5.}});
    let value = serde_json::json!({"schema_version":1,"base_revision":"coincident-original","method":"coons_four","boundaries":lines});
    let req: FillRequest = serde_json::from_value(value.clone()).unwrap();
    let out = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    let r = &out.boundaries[3];
    assert_eq!(r.support_knot_events_complete, Some(true));
    assert!(r
        .support_knot_events
        .iter()
        .any(|e| e.event.kind == SupportKnotEventKind::Coincident
            && e.selected_coincident_side == Some(SupportKnotSide::Lower)));
    assert!(
        r.max_neighbor_normal_angle_deg.unwrap() < 0.1
            && r.max_neighbor_shape_operator_gap.unwrap() < 1e-7
    );
    let response: FillResponse =
        serde_json::from_str(&fill_surface_json(&value.to_string())).unwrap();
    assert_eq!(
        response,
        FillResponse::Success {
            result: Box::new(out)
        }
    );
}
