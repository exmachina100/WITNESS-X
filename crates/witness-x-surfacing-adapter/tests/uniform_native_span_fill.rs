use witness_x::nurbs::{Axis, IsoCurve};
use witness_x_surfacing_adapter::*;

fn request(spans: usize) -> FillRequest {
    let mut knots = vec![0.; 4];
    knots.extend((1..spans).map(|i| i as f64 / spans as f64));
    knots.extend([1.; 4]);
    let count = spans + 3;
    let boundaries = (0..4)
        .map(|edge| {
            let poles_mm = (0..count)
                .map(|i| {
                    let g = knots[i + 1..i + 4].iter().sum::<f64>() / 3.;
                    let x = 10. * g;
                    let z = if i == 0 || i == count - 1 {
                        0.
                    } else {
                        0.05 * (edge + 1) as f64 * (1. + (i % 3) as f64)
                    };
                    match edge {
                        0 => [x, 0., z],
                        1 => [10., x, z],
                        2 => [10. - x, 10., z],
                        _ => [0., 10. - x, z],
                    }
                })
                .collect();
            BoundaryInput {
                source_id: format!("original-{edge}"),
                curve: CurveData {
                    axis: AxisData {
                        degree: 3,
                        knots: knots.clone(),
                    },
                    poles_mm,
                    weights: vec![1.; count],
                },
                continuity: Continuity::G0,
                neighbor: None,
            }
        })
        .collect();
    FillRequest {
        schema_version: SCHEMA_VERSION,
        base_revision: "uniform-native".into(),
        method: FillMethod::CoonsFour,
        boundaries,
        options: FillOptions::default(),
    }
}

#[test]
fn app_json_uniform_native_spans_and_original_boundary_correspondence() {
    for spans in [3, 5, 6, 12] {
        let req = request(spans);
        let saved = req.clone();
        let response: FillResponse =
            serde_json::from_str(&fill_surface_json(&serde_json::to_string(&req).unwrap()))
                .unwrap();
        let FillResponse::Success { result } = response else {
            panic!("uniform {spans} spans: {response:?}")
        };
        assert_eq!(result.patches.len(), 1);
        let patch = &result.patches[0];
        let surface = patch.surface.native().unwrap();
        assert_eq!(surface.axes().0.pole_count(), spans + 3);
        assert_eq!(surface.axes().1.pole_count(), spans + 3);
        assert!(patch.projected_normal_lower_bound > 0.);
        let mut saw_bound = false;
        for (edge, b) in req.boundaries.iter().enumerate() {
            let report = &result.boundaries[edge];
            assert_eq!(report.source_id, b.source_id);
            assert!(report.max_gap_mm < 1e-8);
            if let Some(bound) = report.native_uniform_reverse_bound_mm {
                assert!(bound > 0. && bound <= 1e-9);
                saw_bound = true;
            }
            let c = IsoCurve::new(
                Axis::new(b.curve.axis.degree, b.curve.axis.knots.clone()).unwrap(),
                b.curve.poles_mm.clone(),
                b.curve.weights.clone(),
            )
            .unwrap();
            for station in 0..=128 {
                let t = station as f64 / 128.;
                let [u, v] = match edge {
                    0 => [t, 0.],
                    1 => [1., t],
                    2 => [1. - t, 1.],
                    _ => [0., 1. - t],
                };
                let src = c.jet_ordered(t, 0).unwrap()[0];
                let dst = surface.jet_ordered(u, v, 0).unwrap()[0][0];
                let gap = (src[0] - dst[0])
                    .hypot(src[1] - dst[1])
                    .hypot(src[2] - dst[2]);
                assert!(
                    gap < 1e-8,
                    "span {spans} edge {edge} station {station}: {gap}"
                );
            }
        }
        assert!(
            saw_bound,
            "nonbinary uniform span grid unexpectedly did not use boundary proof"
        );
        assert_eq!(req, saved);
    }
}

#[test]
fn mismatched_nonuniform_source_axis_is_not_snapped() {
    let mut req = request(5);
    req.boundaries[2].curve.axis.knots[4] += 0.01;
    let response: FillResponse =
        serde_json::from_str(&fill_surface_json(&serde_json::to_string(&req).unwrap())).unwrap();
    assert!(matches!(response, FillResponse::Refused { .. }));
}
