use witness_x::{
    boundary::trim_edge_strip,
    nurbs::Axis,
    trim::{FreeTrimRegion, UvCurve},
};
use witness_x_surfacing_adapter::*;
fn axis_data(p: usize) -> AxisData {
    AxisData {
        degree: p,
        knots: [vec![0.; p + 1], vec![1.; p + 1]].concat(),
    }
}
fn uv_arc(poles: Vec<[f64; 2]>, weights: Vec<f64>) -> TrimArcData {
    TrimArcData {
        axis: axis_data(poles.len() - 1),
        poles_uv: poles,
        weights,
    }
}
fn plane() -> SurfaceData {
    let a = AxisData {
        degree: 1,
        knots: vec![-10., -10., 10., 10.],
    };
    SurfaceData {
        u: a.clone(),
        v: a,
        poles_mm: vec![
            [-10., -10., 0.],
            [10., -10., 0.],
            [-10., 10., 0.],
            [10., 10., 0.],
        ],
        weights: vec![1.; 4],
    }
}
fn source(i: usize, weight: f64, continuity: Continuity) -> BoundaryInput {
    let vertices = [[-3., 0.], [0., -3.], [3., 0.], [0., 3.]];
    let a = vertices[i];
    let b = vertices[(i + 1) % 4];
    let off = [(b[1] - a[1]) / 6., -(b[0] - a[0]) / 6.];
    let bulge = if i == 1 || weight != 1. { 0.25 } else { 0. };
    let m = std::array::from_fn(|k| (a[k] + b[k]) * 0.5 + off[k] * bulge);
    let aa = std::array::from_fn(|k| a[k] + 2. * off[k]);
    let bb = std::array::from_fn(|k| b[k] + 2. * off[k]);
    let ring = vec![
        uv_arc(vec![b, m, a], vec![1., weight, 1.]),
        uv_arc(vec![a, aa], vec![1.; 2]),
        uv_arc(vec![aa, bb], vec![1.; 2]),
        uv_arc(vec![bb, b], vec![1.; 2]),
    ];
    BoundaryInput {
        source_id: format!("original-projected-arc-{i}"),
        curve: CurveData {
            axis: axis_data(2),
            poles_mm: [a, m, b].map(|p| [p[0], p[1], 0.]).to_vec(),
            weights: vec![1., weight, 1.],
        },
        continuity,
        neighbor: Some(NeighborData::Trimmed {
            face_id: format!("original-outer-region-{i}"),
            surface: plane(),
            rings: vec![ring],
            ring: 0,
            arc: 0,
            native_span: [0., 1.],
            reverse: true,
            mapping: NeighborMap {
                infer_corner_map: true,
                ..NeighborMap::default()
            },
            uv_offset: off,
        }),
    }
}
#[test]
fn actual_app_mixed_selected_trim_orders_on_curved_projected_loop() {
    let orders = [
        Continuity::G0,
        Continuity::G1,
        Continuity::G0,
        Continuity::G2,
    ];
    let req = FillRequest {
        schema_version: 1,
        base_revision: "actual-curved-boundary-fan".into(),
        method: FillMethod::ClosedLoop,
        boundaries: orders
            .into_iter()
            .enumerate()
            .map(|(i, o)| source(i, 1., o))
            .collect(),
        options: FillOptions {
            spoke_continuity: vec![Continuity::G0; 4],
            ..FillOptions::default()
        },
    };
    let saved = req.clone();
    let result = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(result.patches.len(), 4);
    for (report, order) in result.boundaries.iter().zip(orders) {
        assert!(report.max_gap_mm <= 1e-8 && report.max_neighbor_gap_mm.unwrap() <= 1e-8);
        assert_eq!(report.fan_trim_halves.len(), 2);
        if order != Continuity::G0 {
            assert!(report.max_neighbor_normal_angle_deg.unwrap() <= 0.1);
        }
        if order == Continuity::G2 {
            assert!(report.max_neighbor_shape_operator_gap.unwrap() <= 1e-7);
        }
    }
    assert_eq!(req, saved);
}
#[test]
fn actual_rational_affine_face_trim_keeps_original_denominator_degree() {
    let b = source(0, 0.8, Continuity::G1);
    let Some(NeighborData::Trimmed {
        surface,
        rings,
        uv_offset,
        ..
    }) = b.neighbor
    else {
        panic!("original selection")
    };
    let outer = rings[0]
        .iter()
        .map(|a| {
            UvCurve::new(
                Axis::new(a.axis.degree, a.axis.knots.clone()).unwrap(),
                a.poles_uv.clone(),
                a.weights.clone(),
            )
            .unwrap()
        })
        .collect();
    let face = FreeTrimRegion::new(surface.native().unwrap(), outer, vec![]).unwrap();
    let strip = trim_edge_strip(&face, 0, 0, [0., 1.], uv_offset).unwrap();
    assert_eq!(strip.axes().0.degree(), 2);
    assert_eq!(strip.weights(), &[1., 0.8, 1., 1., 0.8, 1.]);
    for i in 0..=64 {
        let t = i as f64 / 64.;
        let c = face.loops()[0][0].jet(t).unwrap()[0];
        for s in [0., 0.5, 1.] {
            let p = face
                .surface()
                .jet_ordered(c[0] + s * uv_offset[0], c[1] + s * uv_offset[1], 0)
                .unwrap()[0][0];
            let q = strip.jet_ordered(t, s, 0).unwrap()[0][0];
            assert!((p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]) <= 1e-8);
        }
    }
}
