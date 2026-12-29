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

fn face(upper: bool) -> (FreeTrimRegion, usize, [f64; 2]) {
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
                    vec![1.; 3],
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
) -> BoundaryInput {
    let span = region.loops()[0][arc].axis().domain();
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
fn fixture(orders: [Continuity; 2]) -> (FillRequest, [(FreeTrimRegion, usize, [f64; 2]); 2]) {
    let source = [face(false), face(true)];
    let req = FillRequest {
        schema_version: 1,
        base_revision: "opposite-curved-original-faces".into(),
        method: FillMethod::RuledTwo,
        boundaries: source
            .iter()
            .zip(orders)
            .enumerate()
            .map(|(i, ((r, a, d), order))| boundary(i == 1, r, *a, *d, order))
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
    let (req, source) = fixture(orders);
    let before = req.clone();
    let response: FillResponse =
        serde_json::from_str(&fill_surface_json(&serde_json::to_string(&req).unwrap())).unwrap();
    let FillResponse::Success { result } = response else {
        panic!("opposite original trim bridge {:?}: {response:?}", orders)
    };
    assert_eq!(result.patches.len(), 1);
    let patch = result.patches[0].surface.native().unwrap();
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
        let source_mid = curve.jet(1.).unwrap();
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
        let other_uv = other_region.loops()[0][*other_arc].jet(1.).unwrap()[0];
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
            let t = -3. + 8. * if i == 0 { f } else { 1. - f };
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
    println!("original opposed trimmed orders {orders:?}: 258 independent source stations; position gap {gap:.12e} mm, angle {angle:.12e} deg, shape {shape:.12e} 1/mm, midpoint {midpoint:?}");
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
