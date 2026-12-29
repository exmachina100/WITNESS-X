use witness_x::{
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};
use witness_x_surfacing_adapter::*;
fn data(a: &Axis) -> AxisData {
    AxisData {
        degree: a.degree(),
        knots: a.knots().to_vec(),
    }
}
fn edge(s: &Surface, n: usize, reverse: bool, id: String) -> SpatialHoleCurveInput {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let (axis, mut ids) = match n {
        0 => (u, (0..nu).collect::<Vec<_>>()),
        1 => (u, ((nv - 1) * nu..nv * nu).collect()),
        2 => (v, (0..nv).map(|j| j * nu).collect()),
        _ => (v, (0..nv).map(|j| j * nu + nu - 1).collect()),
    };
    let mut a = data(axis);
    if reverse {
        ids.reverse();
        let [lo, hi] = axis.domain();
        a.knots = a.knots.iter().rev().map(|k| lo + (hi - k)).collect();
    }
    SpatialHoleCurveInput {
        source_id: id,
        curve: CurveData {
            axis: a,
            poles_mm: ids.iter().map(|&i| s.poles()[i]).collect(),
            weights: ids.iter().map(|&i| s.weights()[i]).collect(),
        },
    }
}
fn fixture() -> (Surface, SpatialHolesPreviewRequest) {
    let u = Axis::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let z = [0., 0.08, 0.16, 0.02];
    let mut poles = vec![];
    for y in [0., 1.] {
        for (i, (x, h)) in [0., 0.25, 0.75, 1.].into_iter().zip(z).enumerate() {
            poles.push([x, y, h + 0.03 * y * i as f64]);
        }
    }
    let s = Surface::new(u, v, poles, vec![1.; 8]).unwrap();
    let holes = [[0.125, 0.375], [0.625, 0.875]]
        .into_iter()
        .enumerate()
        .map(|(i, u)| {
            let part = restrict_surface(&s, [u, [0.25, 0.75]]).unwrap();
            let curves = [(2, false), (1, false), (3, true), (0, true)]
                .into_iter()
                .enumerate()
                .map(|(k, (n, r))| edge(&part, n, r, format!("hole-{i}-{k}")))
                .collect();
            SpatialHoleLoopInput {
                loop_id: format!("hole-{i}"),
                curves,
            }
        })
        .collect();
    let req = SpatialHolesPreviewRequest {
        schema_version: 1,
        base_revision: "original-multispan-hole".into(),
        outer: std::array::from_fn(|i| edge(&s, i, false, format!("outer-{i}"))),
        holes,
        frame: PlaneData {
            origin_mm: [0.; 3],
            u_direction: [1., 0., 0.],
            v_direction: [0., 1., 0.],
        },
    };
    (s, req)
}
#[test]
fn actual_native_app_multispan_graph_with_two_real_native_holes() {
    let (original, req) = fixture();
    let saved = req.clone();
    let response: SpatialHolesPreviewResponse = serde_json::from_str(&preview_spatial_holes_json(
        &serde_json::to_string(&req).unwrap(),
    ))
    .unwrap();
    let SpatialHolesPreviewResponse::Success { result } = response else {
        panic!("{response:?}")
    };
    assert_eq!(result.surface.u.knots, original.axes().0.knots());
    assert_eq!(
        result.rings.iter().map(Vec::len).collect::<Vec<_>>(),
        vec![6, 4, 4]
    );
    assert_eq!(result.source_maps.len(), 14);
    assert!(result.max_lift_gap_bound_mm <= 1e-8 && result.max_sample_gap_mm <= 1e-8);
    let mut rings = result
        .rings
        .iter()
        .map(|ring| {
            ring.iter()
                .map(|a| {
                    UvCurve::new(
                        Axis::new(a.axis.degree, a.axis.knots.clone()).unwrap(),
                        a.poles_uv.clone(),
                        a.weights.clone(),
                    )
                    .unwrap()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let region =
        FreeTrimRegion::new(result.surface.native().unwrap(), rings.remove(0), rings).unwrap();
    assert_eq!(region.classify([0.25, 0.5]).unwrap(), TrimLocation::Outside);
    assert_eq!(region.classify([0.75, 0.5]).unwrap(), TrimLocation::Outside);
    assert_eq!(region.classify([0.5, 0.5]).unwrap(), TrimLocation::Inside);
    for u in [0.1, 0.35, 0.5, 0.65, 0.9] {
        for v in [0.1, 0.3, 0.8] {
            let a = original.jet_ordered(u, v, 0).unwrap()[0][0];
            let b = region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
            assert!((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]) < 1e-8);
        }
    }
    assert_eq!(req, saved);
}
