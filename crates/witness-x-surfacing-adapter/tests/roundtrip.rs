use witness_x_surfacing_adapter::*;

fn line(id: &str, a: [f64; 3], b: [f64; 3]) -> BoundaryInput {
    BoundaryInput {
        source_id: id.into(),
        curve: CurveData {
            axis: AxisData {
                degree: 1,
                knots: vec![2., 2., 7., 7.],
            },
            poles_mm: vec![a, b],
            weights: vec![1., 1.],
        },
        continuity: Continuity::G0,
        neighbor: None,
    }
}
fn request(method: FillMethod, boundaries: Vec<BoundaryInput>) -> FillRequest {
    FillRequest {
        schema_version: 1,
        base_revision: "rev-5".into(),
        method,
        boundaries,
        options: FillOptions::default(),
    }
}
fn square() -> Vec<BoundaryInput> {
    let [a, b, c, d] = [[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]];
    vec![
        line("a", a, b),
        line("b", b, c),
        line("c", c, d),
        line("d", d, a),
    ]
}
#[test]
fn forty_native_constructs_preserve_source_and_serialized_surface() {
    for i in 1..=40 {
        let mut req = request(FillMethod::CoonsFour, square());
        for b in &mut req.boundaries {
            for p in &mut b.curve.poles_mm {
                p[2] = i as f64 * 0.01 * p[0] * p[1];
            }
        }
        let before = req.clone();
        let out = fill_surface(&req).unwrap();
        assert_eq!(req, before);
        assert_eq!(out.base_revision, "rev-5");
        assert_eq!(out.patches.len(), 1);
        assert_eq!(out.boundaries.len(), 4);
        assert!(out.boundaries.iter().all(|b| b.max_gap_mm <= 1e-10));
        let json = serde_json::to_string(&req).unwrap();
        let reply: FillResponse = serde_json::from_str(&fill_surface_json(&json)).unwrap();
        match reply {
            FillResponse::Success { result } => assert_eq!(*result, out),
            _ => panic!("native json refusal"),
        }
    }
}
#[test]
fn ruled_two_and_n_loop_are_real_patches() {
    let req = request(
        FillMethod::RuledTwo,
        vec![
            line("a", [0., 0., 0.], [3., 0., 0.]),
            line("b", [0., 2., 0.], [3., 2., 1.]),
        ],
    );
    assert_eq!(fill_surface(&req).unwrap().patches.len(), 1);
    let req = request(FillMethod::ClosedLoop, square());
    let out = fill_surface(&req).unwrap();
    assert_eq!(out.patches.len(), 4);
    assert!(out.boundaries.iter().all(|b| b.max_gap_mm <= 1e-10));
    assert!(out.boundaries.iter().all(|b| b.segments.len() == 2));
}
#[test]
fn planar_loop_returns_native_pcurves_not_just_support() {
    let mut req = request(FillMethod::PlanarLoop, square());
    req.options.plane = Some(PlaneData {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    });
    let out = fill_surface(&req).unwrap();
    assert_eq!(out.patches.len(), 1);
    assert_eq!(out.patches[0].trim_arcs.len(), 4);
    assert!(out.boundaries.iter().all(|b| b.max_gap_mm <= 1e-10));
}
#[test]
fn rejects_unimplemented_options_bad_inputs_and_open_boundaries() {
    let mut req = request(FillMethod::CoonsFour, square());
    req.options.flatness = Some(0.95);
    assert!(fill_surface(&req).is_ok());
    req.options.flatness = None;
    req.boundaries[0].continuity = Continuity::G1;
    assert_eq!(
        fill_surface(&req).unwrap_err().code,
        FailureCode::InvalidInput
    );
    req.boundaries[0].continuity = Continuity::G0;
    req.boundaries[0].curve.poles_mm[0][0] = 0.1;
    assert!(fill_surface(&req).is_err());
    let reply: FillResponse = serde_json::from_str(&fill_surface_json("{\"unknown\":1}")).unwrap();
    assert!(matches!(reply, FillResponse::Refused { .. }));
}

#[test]
fn spatial_loop_returns_ring_native_parameter_map_and_cap_trims() {
    let w = 1. / 2.0_f64.sqrt();
    let mut req = request(
        FillMethod::SpatialLoop,
        vec![BoundaryInput {
            source_id: "spatial-ellipse".into(),
            curve: CurveData {
                axis: AxisData {
                    degree: 2,
                    knots: vec![-2., -2., -2., 0., 0., 2., 2., 5., 5., 9., 9., 9.],
                },
                poles_mm: vec![
                    [4., 0., 0.5],
                    [4., 3., 0.2],
                    [0., 3., -0.5],
                    [-4., 3., 0.1],
                    [-4., 0., 0.5],
                    [-4., -3., 0.15],
                    [0., -3., -0.5],
                    [4., -3., -0.3],
                    [4., 0., 0.5],
                ],
                weights: vec![1., w, 1., w, 1., w, 1., w, 1.],
            },
            continuity: Continuity::G0,
            neighbor: None,
        }],
    );
    req.options.plane = Some(PlaneData {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    });
    req.options.spatial_center_uv = Some([0., 0.]);
    req.options.spatial_inner_scale = Some(0.4);
    let out = fill_surface(&req).unwrap();
    let joins = out.spatial_join.unwrap();
    assert!(joins.center_patch >= 4);
    assert_eq!(
        out.patches[joins.center_patch].trim_arcs.len(),
        joins.center_patch
    );
    assert_eq!(out.boundaries[0].segments.len(), joins.center_patch);
    assert!(out.boundaries[0].max_gap_mm < 1e-8);
    assert!(joins.max_center_shape_operator_gap < 1e-7);
}

#[test]
fn floating_guide_changes_geometry_and_keeps_boundary() {
    let mut req = request(FillMethod::CoonsFour, square());
    req.options.guides.push(GuideInput {
        source_id: "floating".into(),
        direction: GuideDirection::U,
        fixed: 4.5,
        span: [3.25, 5.75],
        reverse: false,
        curve: CurveData {
            axis: AxisData {
                degree: 2,
                knots: vec![0., 0., 0., 1., 1., 1.],
            },
            poles_mm: vec![[0.75, 1., 0.1], [1.5, 1., 0.2], [2.25, 1., 0.1]],
            weights: vec![1.; 3],
        },
    });
    req.options.flatness = Some(0.95);
    req.options.quality = Quality::High;
    let out = fill_surface(&req).unwrap();
    assert!(out.patches[0].surface.v.degree >= 4);
    assert!(out.guides[0].max_distance_bound_mm < 1e-8);
    assert!(out.boundaries.iter().all(|e| e.max_gap_mm < 1e-8));
    let center = out.patches[0]
        .surface
        .native()
        .unwrap()
        .jet_ordered(4.5, 4.5, 0)
        .unwrap()[0][0];
    assert!((center[2] - 0.15).abs() < 1e-8);
    assert!(out.require_revision("rev-6").is_err());
}

#[test]
fn mixed_trim_and_grid_neighbor_continuities_are_verified() {
    let mut req = request(FillMethod::CoonsFour, square());
    let axis = |a, b| AxisData {
        degree: 1,
        knots: vec![a, a, b, b],
    };
    let surface = SurfaceData {
        u: axis(-4., 7.),
        v: axis(-4., 6.),
        poles_mm: vec![[-4., -4., 0.], [7., -4., 0.], [-4., 6., 0.], [7., 6., 0.]],
        weights: vec![1.; 4],
    };
    let ring = |p: [[f64; 2]; 4]| {
        (0..4)
            .map(|i| TrimArcData {
                axis: axis(2., 7.),
                poles_uv: vec![p[i], p[(i + 1) % 4]],
                weights: vec![1.; 2],
            })
            .collect::<Vec<_>>()
    };
    let rings = vec![
        ring([[-4., -4.], [7., -4.], [7., 6.], [-4., 6.]]),
        ring([[0., 0.], [3., 0.], [3., 2.], [0., 2.]]),
    ];
    let offsets = [[0., -2.], [3., 0.], [0., 2.], [-3., 0.]];
    for i in 0..4 {
        req.boundaries[i].continuity = [
            Continuity::G2,
            Continuity::G1,
            Continuity::G0,
            Continuity::G2,
        ][i];
        req.boundaries[i].neighbor = Some(NeighborData::Trimmed {
            face_id: "retained-face".into(),
            surface: surface.clone(),
            rings: rings.clone(),
            ring: 1,
            arc: i,
            native_span: [2., 7.],
            reverse: false,
            uv_offset: offsets[i],
            mapping: NeighborMap::default(),
        });
    }
    // Mix original native edge with retained trimmed hole edges in one solve.
    req.boundaries[2].neighbor = Some(NeighborData::Grid {
        face_id: "top-neighbor".into(),
        surface: SurfaceData {
            u: axis(2., 7.),
            v: axis(2., 7.),
            poles_mm: vec![[0., 2., 0.], [3., 2., 0.], [0., 4., 0.], [3., 4., 0.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMin,
        native_span: [2., 7.],
        reverse: true,
        mapping: NeighborMap::default(),
    });
    let out = fill_surface(&req).unwrap();
    for b in &out.boundaries {
        assert!(b.max_gap_mm < 1e-8);
        assert!(b.max_neighbor_gap_mm.unwrap() < 1e-8);
        if b.requested_continuity != Continuity::G0 {
            assert!(b.max_neighbor_normal_angle_deg.unwrap() < 0.1);
        }
        if b.requested_continuity == Continuity::G2 {
            assert!(b.max_neighbor_shape_operator_gap.unwrap() < 1e-7);
        }
    }
}

#[test]
fn forty_two_edge_bridges_allow_generated_side_rails_to_follow_tangent_constraints() {
    for case in 0..40 {
        let width = 3. + case as f64 * 0.125;
        let height = 2. + case as f64 * 0.0625;
        let slope = 0.1 + (case % 5) as f64 * 0.025;
        let mut req = request(
            FillMethod::RuledTwo,
            vec![
                line("lower", [0., 0., 0.], [width, 0., 0.]),
                line("upper", [0., height, 0.], [width, height, 0.]),
            ],
        );
        let axis = || AxisData {
            degree: 1,
            knots: vec![0., 0., 1., 1.],
        };
        for (i, boundary) in req.boundaries.iter_mut().enumerate() {
            boundary.continuity = if case % 2 == 0 {
                Continuity::G1
            } else {
                Continuity::G2
            };
            boundary.neighbor = Some(NeighborData::Grid {
                face_id: format!("neighbor-{i}"),
                surface: SurfaceData {
                    u: axis(),
                    v: axis(),
                    poles_mm: if i == 0 {
                        vec![
                            [0., -height, -slope * height],
                            [width, -height, -slope * height],
                            [0., 0., 0.],
                            [width, 0., 0.],
                        ]
                    } else {
                        vec![
                            [0., height, 0.],
                            [width, height, 0.],
                            [0., 2. * height, -slope * height],
                            [width, 2. * height, -slope * height],
                        ]
                    },
                    weights: vec![1.; 4],
                },
                edge: if i == 0 {
                    GridSide::VMax
                } else {
                    GridSide::VMin
                },
                native_span: [0., 1.],
                reverse: false,
                mapping: NeighborMap::default(),
            });
        }
        let out = fill_surface(&req).unwrap_or_else(|e| panic!("bridge {case}: {e:?}"));
        assert_eq!(out.patches.len(), 1);
        assert!(out
            .boundaries
            .iter()
            .all(|b| b.max_gap_mm <= 1e-8 && b.max_neighbor_normal_angle_deg.unwrap() <= 0.1));
        if case % 2 == 1 {
            assert!(out
                .boundaries
                .iter()
                .all(|b| b.max_neighbor_shape_operator_gap.unwrap() <= 1e-7));
        }
    }
}

#[test]
fn incompatible_corner_reports_unavoidable_angular_residual() {
    let mut req = request(FillMethod::CoonsFour, square());
    let axis = || AxisData {
        degree: 1,
        knots: vec![0., 0., 1., 1.],
    };
    // Two neighboring planar faces meeting at 90 degrees along the
    // corner's two selected edges. No single regular tangent plane can
    // be within 0.1 degree of both at their common endpoint.
    req.boundaries[0].continuity = Continuity::G1;
    req.boundaries[0].neighbor = Some(NeighborData::Grid {
        face_id: "bottom-neighbor".into(),
        surface: SurfaceData {
            u: axis(),
            v: axis(),
            poles_mm: vec![[0., 0., -2.], [3., 0., -2.], [0., 0., 0.], [3., 0., 0.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMax,
        native_span: [0., 1.],
        reverse: false,
        mapping: NeighborMap::default(),
    });
    req.boundaries[1].continuity = Continuity::G2;
    req.boundaries[1].neighbor = Some(NeighborData::Grid {
        face_id: "right-neighbor".into(),
        surface: SurfaceData {
            u: axis(),
            v: axis(),
            poles_mm: vec![[3., 0., 0.], [3., 2., 0.], [3., 0., -2.], [3., 2., -2.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMin,
        native_span: [0., 1.],
        reverse: false,
        mapping: NeighborMap::default(),
    });
    let error = fill_surface(&req).unwrap_err();
    assert_eq!(error.code, FailureCode::ToleranceExceeded);
    assert_eq!(error.unit.as_deref(), Some("degree"));
    assert_eq!(error.target, Some(0.1));
    assert!((error.observed.unwrap() - 45.).abs() < 1e-10);
    assert!(error.message.contains("corner") && error.message.contains("90"));
    // Same exact boundaries are fillable when the user explicitly asks G0.
    for b in &mut req.boundaries {
        b.continuity = Continuity::G0;
        b.neighbor = None;
    }
    let p = fill_surface(&req).unwrap();
    assert!(p.boundaries.iter().all(|b| b.max_gap_mm <= 1e-8));
}

#[test]
fn projected_diagonal_and_boundary_flow_are_real_native_choices() {
    let mut req = request(FillMethod::CoonsFour, square());
    req.options.quality = Quality::Max;
    req.options.projected_guides = vec![ProjectedGuideInput {
        source_id: "floating-diagonal".into(),
        curve: CurveData {
            axis: AxisData {
                degree: 4,
                knots: vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.],
            },
            poles_mm: (0..5)
                .map(|i| {
                    let f = 0.25 + 0.5 * i as f64 / 4.;
                    [
                        3. * f,
                        2. * f,
                        [9. / 256., 15. / 256., 59. / 768., 15. / 256., 9. / 256.][i],
                    ]
                })
                .collect(),
            weights: vec![1.; 5],
        },
    }];
    for flow in [
        BoundaryFlow::Natural,
        BoundaryFlow::Normal,
        BoundaryFlow::Next,
        BoundaryFlow::Adjacent,
    ] {
        req.options.boundary_flow = flow;
        let out = fill_surface(&req).unwrap();
        assert_eq!(out.projected_guides.len(), 1);
        assert_eq!(out.projected_guides[0].source_id, "floating-diagonal");
        assert!(out.projected_guides[0].max_distance_bound_mm <= 1e-8);
        assert!(out.boundaries.iter().all(|b| b.max_gap_mm <= 1e-8));
    }
}
#[test]
fn concave_spatial_loop_returns_all_original_boundary_maps_and_diagonals() {
    let v: [[f64; 2]; 8] = [
        [0., 0.],
        [8., 0.],
        [8., 7.],
        [5., 7.],
        [5., 3.],
        [3., 3.],
        [3., 7.],
        [0., 7.],
    ];
    let pts: Vec<[f64; 3]> = v
        .iter()
        .enumerate()
        .map(|(i, p)| [p[0], p[1], 0.07 * (i as f64).sin()])
        .collect();
    let boundaries = (0..8)
        .map(|i| {
            let j = (i + 1) % 8;
            let a = v[i];
            let b = v[j];
            let d = [b[0] - a[0], b[1] - a[1]];
            let len = d[0].hypot(d[1]);
            let mid = [
                (a[0] + b[0]) * 0.5 - d[1] / len * 0.04,
                (a[1] + b[1]) * 0.5 + d[0] / len * 0.04,
                0.3 + 0.02 * i as f64,
            ];
            BoundaryInput {
                source_id: format!("edge-{i}"),
                curve: CurveData {
                    axis: AxisData {
                        degree: 2,
                        knots: vec![0., 0., 0., 1., 1., 1.],
                    },
                    poles_mm: vec![pts[i], mid, pts[j]],
                    weights: vec![1., 0.65, 1.],
                },
                continuity: Continuity::G0,
                neighbor: None,
            }
        })
        .collect();
    let mut req = request(FillMethod::ConcaveSpatialLoop, boundaries);
    req.options.plane = Some(PlaneData {
        origin_mm: [0.; 3],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    });
    let out = fill_surface(&req).unwrap();
    let join = out.concave_spatial_join.unwrap();
    assert_eq!((join.regions.len(), join.diagonals.len()), (6, 5));
    assert!(join.max_diagonal_gap_mm <= 1e-8 && join.max_boundary_gap_mm <= 1e-8);
    assert!(out
        .boundaries
        .iter()
        .all(|b| b.max_gap_mm <= 1e-8 && !b.segments.is_empty()));
    assert_eq!(out.patches.len(), 24);
}

#[test]
fn vertical_wall_opposite_bridge_retains_tangent_edges_and_spatial_regularity() {
    for order in [Continuity::G1, Continuity::G2] {
        let mut req = request(
            FillMethod::RuledTwo,
            vec![
                line("lower", [0., 0., 0.], [3., 0., 0.]),
                line("upper", [0., 2., 0.], [3., 2., 0.]),
            ],
        );
        let axis = || AxisData {
            degree: 1,
            knots: vec![0., 0., 1., 1.],
        };
        for (i, b) in req.boundaries.iter_mut().enumerate() {
            b.continuity = order;
            b.neighbor = Some(NeighborData::Grid {
                face_id: format!("vertical-wall-{i}"),
                surface: SurfaceData {
                    u: axis(),
                    v: axis(),
                    poles_mm: if i == 0 {
                        vec![[0., 0., -2.], [3., 0., -2.], [0., 0., 0.], [3., 0., 0.]]
                    } else {
                        vec![[0., 2., 0.], [3., 2., 0.], [0., 2., -2.], [3., 2., -2.]]
                    },
                    weights: vec![1.; 4],
                },
                edge: if i == 0 {
                    GridSide::VMax
                } else {
                    GridSide::VMin
                },
                native_span: [0., 1.],
                reverse: false,
                mapping: NeighborMap::default(),
            });
        }
        let out = fill_surface(&req).unwrap_or_else(|e| panic!("{order:?}: {e:?}"));
        let cert = out.bridge_regularity.unwrap();
        assert_eq!(cert.zero_projected_normal_on_v_edges, [true; 2]);
        assert!(cert.spatial_normal_lower_bound > 0.);
        assert!(out
            .boundaries
            .iter()
            .all(|b| b.max_gap_mm <= 1e-8 && b.max_neighbor_normal_angle_deg.unwrap() <= 0.1));
    }
}

#[test]
fn picked_n_sided_fan_matches_each_half_and_returns_internal_spokes() {
    let mut req = request(FillMethod::ClosedLoop, square());
    req.options.spoke_continuity = vec![
        Continuity::G1,
        Continuity::G0,
        Continuity::G1,
        Continuity::G0,
    ];
    let axis = || AxisData {
        degree: 1,
        knots: vec![0., 0., 1., 1.],
    };
    let points: [[f64; 3]; 4] = [[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]];
    for (i, b) in req.boundaries.iter_mut().enumerate() {
        b.continuity = [
            Continuity::G0,
            Continuity::G1,
            Continuity::G2,
            Continuity::G1,
        ][i];
        let a = points[i];
        let z = points[(i + 1) % 4];
        let d = [z[0] - a[0], z[1] - a[1], 0.];
        let cross_half = if i % 2 == 0 { 1.0 } else { 1.5 };
        let len = d[0].hypot(d[1]);
        let off = [d[1] / len * cross_half, -d[0] / len * cross_half, 0.];
        b.neighbor = Some(NeighborData::Grid {
            face_id: format!("outer-{i}"),
            surface: SurfaceData {
                u: axis(),
                v: axis(),
                poles_mm: vec![
                    a,
                    z,
                    std::array::from_fn(|k| a[k] + off[k]),
                    std::array::from_fn(|k| z[k] + off[k]),
                ],
                weights: vec![1.; 4],
            },
            edge: GridSide::VMin,
            native_span: [0., 1.],
            reverse: false,
            mapping: NeighborMap::default(),
        });
    }
    let out = fill_surface(&req).unwrap();
    assert_eq!(out.patches.len(), 4);
    assert_eq!(out.fan_joins.len(), 4);
    assert!(out.boundaries.iter().all(|b| b.segments.len() == 2
        && b.max_gap_mm <= 1e-8
        && b.max_neighbor_gap_mm.unwrap() <= 1e-8));
    assert_eq!(
        out.fan_joins
            .iter()
            .map(|j| j.requested_order)
            .collect::<Vec<_>>(),
        vec![1, 0, 1, 0]
    );
}

#[test]
fn rational_projected_guide_preserves_exact_weighted_uv_mapping() {
    let mut req = request(FillMethod::CoonsFour, square());
    let choose = |n: usize, k: usize| (0..k).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64);
    let mul = |a: &[f64], b: &[f64]| {
        let (p, q) = (a.len() - 1, b.len() - 1);
        let mut out = vec![0.; p + q + 1];
        for (i, &x) in a.iter().enumerate() {
            for (j, &y) in b.iter().enumerate() {
                out[i + j] += x * y * choose(p, i) * choose(q, j) / choose(p + q, i + j);
            }
        }
        out
    };
    let w = [1., 0.7];
    let u = [0.15, 0.85 * 0.7];
    let v = [0.2, 0.75 * 0.7];
    let w2 = mul(&w, &w);
    let w3 = mul(&w2, &w);
    let w4 = mul(&w3, &w);
    let x = mul(&u, &w3);
    let y = mul(&v, &w3);
    let z = mul(
        &mul(&u, &[w[0] - u[0], w[1] - u[1]]),
        &mul(&v, &[w[0] - v[0], w[1] - v[1]]),
    );
    req.options.projected_guides = vec![ProjectedGuideInput {
        source_id: "rational-floating".into(),
        curve: CurveData {
            axis: AxisData {
                degree: 4,
                knots: [vec![0.; 5], vec![1.; 5]].concat(),
            },
            poles_mm: (0..5)
                .map(|i| [3. * x[i] / w4[i], 2. * y[i] / w4[i], z[i] / w4[i]])
                .collect(),
            weights: w4.clone(),
        },
    }];
    let out = fill_surface(&req).unwrap();
    let g = &out.projected_guides[0];
    assert_eq!(g.uv_weights, w4);
    assert_eq!(g.uv_poles.len(), 5);
    assert!(g.min_composed_denominator > 0. && g.max_distance_bound_mm <= 1e-8);
    assert!(out.patches[0]
        .surface
        .poles_mm
        .iter()
        .any(|p| p[2].abs() > 1e-3));
}

#[test]
fn automatic_corner_map_recovers_fixed_fan_geometry() {
    let mut req = request(FillMethod::ClosedLoop, square());
    req.options.spoke_continuity = vec![
        Continuity::G1,
        Continuity::G0,
        Continuity::G1,
        Continuity::G0,
    ];
    let axis = || AxisData {
        degree: 1,
        knots: vec![0., 0., 1., 1.],
    };
    let points: [[f64; 3]; 4] = [[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]];
    for (i, b) in req.boundaries.iter_mut().enumerate() {
        b.continuity = [
            Continuity::G0,
            Continuity::G1,
            Continuity::G2,
            Continuity::G1,
        ][i];
        let a = points[i];
        let z = points[(i + 1) % 4];
        let d = [z[0] - a[0], z[1] - a[1], 0.];
        // Width is deliberately not the opposite picked side's half width.
        let off = [d[1] * 0.5, -d[0] * 0.5, 0.];
        b.neighbor = Some(NeighborData::Grid {
            face_id: format!("outer-auto-{i}"),
            surface: SurfaceData {
                u: axis(),
                v: axis(),
                poles_mm: vec![
                    a,
                    z,
                    std::array::from_fn(|k| a[k] + off[k]),
                    std::array::from_fn(|k| z[k] + off[k]),
                ],
                weights: vec![1.; 4],
            },
            edge: GridSide::VMin,
            native_span: [0., 1.],
            reverse: false,
            mapping: NeighborMap {
                infer_corner_map: true,
                ..NeighborMap::default()
            },
        });
    }
    let out = fill_surface(&req).unwrap();
    assert_eq!(out.fan_joins.len(), 4);
    assert!(out
        .boundaries
        .iter()
        .all(|b| b.max_neighbor_gap_mm.unwrap() <= 1e-8));
    assert_eq!(out.boundaries[1].inferred_neighbor_maps.len(), 2);
    assert!(out
        .boundaries
        .iter()
        .flat_map(|b| &b.inferred_neighbor_maps)
        .any(|m| (m.scale - 1.).abs() > 0.1));
    assert!(out
        .boundaries
        .iter()
        .flat_map(|b| &b.inferred_neighbor_maps)
        .all(|m| m.locked_endpoints == [true, false]));
}
#[test]
fn multispan_rational_projected_circle_preserves_one_original_identity() {
    let mut req = request(FillMethod::CoonsFour, square());
    let knots = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
    let w = 0.5_f64.sqrt();
    let weights = vec![1., w, 1., w, 1., w, 1., w, 1.];
    req.options.projected_guides = vec![ProjectedGuideInput {
        source_id: "closed-native-circle".into(),
        curve: CurveData {
            axis: AxisData {
                degree: 2,
                knots: knots.clone(),
            },
            poles_mm: vec![
                [2., 1., 0.],
                [2., 1.5, 0.],
                [1.5, 1.5, 0.],
                [1., 1.5, 0.],
                [1., 1., 0.],
                [1., 0.5, 0.],
                [1.5, 0.5, 0.],
                [2., 0.5, 0.],
                [2., 1., 0.],
            ],
            weights: weights.clone(),
        },
    }];
    let result = fill_surface(&req).unwrap();
    assert_eq!(result.projected_guides.len(), 1);
    let g = &result.projected_guides[0];
    assert_eq!(g.source_id, "closed-native-circle");
    assert_eq!(g.guide_index, 0);
    assert_eq!(g.uv_degree, 2);
    assert_eq!(g.uv_knots, knots);
    assert_eq!(g.uv_weights, weights);
    assert!(g.closed && g.max_distance_bound_mm < 1e-8);
    assert_eq!(g.spans.len(), 4);
    for (i, s) in g.spans.iter().enumerate() {
        assert_eq!(s.source_domain, [i as f64, (i + 1) as f64]);
        assert!(s.min_composed_denominator > 0.);
    }
}
#[test]
fn concave_polynomial_diagonal_g1_is_joint_and_source_preserving() {
    let v: [[f64; 2]; 8] = [
        [0., 0.],
        [8., 0.],
        [8., 7.],
        [5., 7.],
        [5., 3.],
        [3., 3.],
        [3., 7.],
        [0., 7.],
    ];
    let pts: Vec<[f64; 3]> = v
        .iter()
        .enumerate()
        .map(|(i, p)| [p[0] + 2., p[1] - 3., 4.2 + 0.07 * (i as f64).cos()])
        .collect();
    let boundaries = (0..8)
        .map(|i| {
            let j = (i + 1) % 8;
            let a = v[i];
            let b = v[j];
            let d = [b[0] - a[0], b[1] - a[1]];
            let len = d[0].hypot(d[1]);
            let bow = if i % 2 == 0 { 0.03 } else { -0.02 };
            let mid = [
                2. + (a[0] + b[0]) * 0.5 - d[1] / len * bow,
                -3. + (a[1] + b[1]) * 0.5 + d[0] / len * bow,
                4.35 + 0.03 * i as f64,
            ];
            let lo = -2. + i as f64;
            let hi = lo + 1.5 + 0.1 * i as f64;
            BoundaryInput {
                source_id: format!("smooth-{i}"),
                curve: CurveData {
                    axis: AxisData {
                        degree: 2,
                        knots: vec![lo, lo, lo, hi, hi, hi],
                    },
                    poles_mm: vec![pts[i], mid, pts[j]],
                    weights: vec![1.; 3],
                },
                continuity: Continuity::G0,
                neighbor: None,
            }
        })
        .collect();
    let mut req = request(FillMethod::ConcaveSpatialLoop, boundaries);
    req.options.plane = Some(PlaneData {
        origin_mm: [2., -3., 4.],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    });
    req.options.concave_diagonal_continuity = Continuity::G1;
    let out = fill_surface(&req).unwrap();
    let join = out.concave_spatial_join.unwrap();
    assert_eq!(join.diagonal_g1.len(), 5);
    assert!(join
        .diagonal_g1
        .iter()
        .all(|r| r.max_output_angle_deg <= 0.1));
    assert!(join
        .diagonal_g1
        .iter()
        .any(|r| r.max_input_angle_deg > 0.01));
    assert!(join.max_projected_gap_mm.unwrap() < 1e-8);
    assert!(out.boundaries.iter().all(|b| b.max_gap_mm < 1e-8));
    assert!(join
        .diagonal_g1
        .iter()
        .all(|r| r.order == 1 && r.max_output_shape_operator_gap.is_none()));
    req.options.concave_diagonal_continuity = Continuity::G2;
    let out = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    let join = out.concave_spatial_join.unwrap();
    assert_eq!(join.diagonal_g1.len(), 5);
    assert!(join.diagonal_g1.iter().all(|r| r.order == 2
        && r.max_output_shape_operator_gap.unwrap() < 1e-7
        && r.max_output_angle_deg < 0.1));
    assert!(join
        .diagonal_g1
        .iter()
        .any(|r| r.max_input_shape_operator_gap.unwrap() > 0.01));
    assert!(join.max_projected_gap_mm.unwrap() < 1e-8);
    assert!(out.boundaries.iter().all(|r| r.max_gap_mm < 1e-8));
}

#[test]
fn auxiliary_two_axis_trim_has_explicit_jet_only_evidence() {
    use witness_x::{
        boundary::trim_edge_jet_strip,
        nurbs::{Axis, Surface},
        trim::{FreeTrimRegion, UvCurve},
    };
    let mkaxis = |d: usize, k: f64| {
        Axis::new(d, [vec![0.; d + 1], vec![k], vec![10.; d + 1]].concat()).unwrap()
    };
    let u = mkaxis(3, 4.);
    let v = mkaxis(3, 6.);
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let greville = |a: &Axis, i: usize| {
        a.knots()[i + 1..=i + a.degree()].iter().sum::<f64>() / a.degree() as f64
    };
    let mut poles = vec![];
    for j in 0..nv {
        for i in 0..nu {
            let x = greville(&u, i);
            let y = greville(&v, j);
            poles.push([
                x,
                y,
                0.08 * ((i * 7) % 5) as f64 + 0.07 * ((j * 3) % 7) as f64 + 0.01 * x * y,
            ]);
        }
    }
    let s = Surface::new(u, v, poles, vec![1.; nu * nv]).unwrap();
    let vtx = [[2., 2.], [8., 8.], [8., 9.], [2., 9.]];
    let line_axis = Axis::new(1, vec![-2., -2., 4., 4.]).unwrap();
    let rings = (0..4)
        .map(|i| {
            UvCurve::new(
                line_axis.clone(),
                vec![vtx[i], vtx[(i + 1) % 4]],
                vec![1.; 2],
            )
            .unwrap()
        })
        .collect::<Vec<_>>();
    let face = FreeTrimRegion::new(s.clone(), rings.clone(), vec![]).unwrap();
    let span = [-1.8, 3.8];
    let outside = trim_edge_jet_strip(&face, 0, 0, span, [0.25, -0.25], 1).unwrap();
    let axisdata = |a: &Axis| AxisData {
        degree: a.degree(),
        knots: a.knots().to_vec(),
    };
    let n = outside.axes().0.pole_count();
    let a = BoundaryInput {
        source_id: "two-axis-trim".into(),
        curve: CurveData {
            axis: axisdata(outside.axes().0),
            poles_mm: outside.poles()[..n].to_vec(),
            weights: outside.weights()[..n].to_vec(),
        },
        continuity: Continuity::G1,
        neighbor: Some(NeighborData::Trimmed {
            face_id: "retained".into(),
            surface: SurfaceData {
                u: axisdata(s.axes().0),
                v: axisdata(s.axes().1),
                poles_mm: s.poles().to_vec(),
                weights: s.weights().to_vec(),
            },
            rings: vec![rings
                .iter()
                .map(|r| TrimArcData {
                    axis: axisdata(r.axis()),
                    poles_uv: r.poles().to_vec(),
                    weights: r.weights().to_vec(),
                })
                .collect()],
            ring: 0,
            arc: 0,
            native_span: span,
            reverse: false,
            uv_offset: [-0.25, 0.25],
            mapping: NeighborMap::default(),
        }),
    };
    let b = BoundaryInput {
        source_id: "opposite-free".into(),
        curve: CurveData {
            axis: axisdata(outside.axes().0),
            poles_mm: outside.poles()[n..2 * n].to_vec(),
            weights: outside.weights()[n..2 * n].to_vec(),
        },
        continuity: Continuity::G0,
        neighbor: None,
    };
    let mut req = request(FillMethod::RuledTwo, vec![a, b]);
    req.options.normal_direction = [0., 0., -1.];
    let out = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(out.boundaries[0].used_auxiliary_jet_strip);
    assert!(out.boundaries[0].max_neighbor_gap_mm.unwrap() <= 1e-8);
    assert!(out.boundaries[0].max_neighbor_normal_angle_deg.unwrap() <= 0.1);
}

#[test]
fn tangent_compatible_corner_can_have_incompatible_g2_curvature() {
    let mut req = request(FillMethod::CoonsFour, square());
    let axis = AxisData {
        degree: 1,
        knots: vec![0., 0., 1., 1.],
    };
    req.boundaries[0].continuity = Continuity::G2;
    req.boundaries[0].neighbor = Some(NeighborData::Grid {
        face_id: "plane".into(),
        surface: SurfaceData {
            u: axis.clone(),
            v: axis.clone(),
            poles_mm: vec![[0., -1., 0.], [3., -1., 0.], [0., 0., 0.], [3., 0., 0.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMax,
        native_span: [0., 1.],
        reverse: false,
        mapping: NeighborMap::default(),
    });
    req.boundaries[1].continuity = Continuity::G2;
    req.boundaries[1].neighbor = Some(NeighborData::Grid {
        face_id: "curved".into(),
        surface: SurfaceData {
            u: axis,
            v: AxisData {
                degree: 2,
                knots: vec![0., 0., 0., 1., 1., 1.],
            },
            poles_mm: vec![
                [3., 0., 0.],
                [3., 2., 0.],
                [3.5, 0., 0.],
                [3.5, 2., 0.],
                [4., 0., 0.5],
                [4., 2., 0.5],
            ],
            weights: vec![1.; 6],
        },
        edge: GridSide::VMin,
        native_span: [0., 1.],
        reverse: false,
        mapping: NeighborMap::default(),
    });
    let e = fill_surface(&req).unwrap_err();
    assert_eq!(e.code, FailureCode::ToleranceExceeded);
    assert_eq!(e.unit.as_deref(), Some("1/mm"));
    assert_eq!(e.target, Some(1e-7));
    assert!(e.observed.unwrap() > 0.1);
}

#[test]
fn mapped_and_projected_guides_share_one_native_solve() {
    let mut req = request(FillMethod::CoonsFour, square());
    let curve = |poles| CurveData {
        axis: AxisData {
            degree: 2,
            knots: vec![0., 0., 0., 1., 1., 1.],
        },
        poles_mm: poles,
        weights: vec![1.; 3],
    };
    req.options.guides.push(GuideInput {
        source_id: "mapped".into(),
        direction: GuideDirection::U,
        fixed: 4.5,
        span: [3.25, 5.75],
        reverse: false,
        curve: curve(vec![[0.75, 1., 0.15], [1.5, 1., 0.25], [2.25, 1., 0.15]]),
    });
    req.options.projected_guides.push(ProjectedGuideInput {
        source_id: "projected".into(),
        curve: curve(vec![[1.5, 0.5, 0.15], [1.5, 1., 0.25], [1.5, 1.5, 0.15]]),
    });
    let saved = req.clone();
    let out = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(req, saved);
    assert_eq!(out.guides[0].source_id, "mapped");
    assert_eq!(out.projected_guides[0].source_id, "projected");
    assert!(out.guides[0].max_distance_bound_mm < 1e-8);
    assert!(out.projected_guides[0].max_distance_bound_mm < 1e-8);
    assert!(out.boundaries.iter().all(|b| b.max_gap_mm < 1e-8));
    let center = out.patches[0]
        .surface
        .native()
        .unwrap()
        .jet_ordered(4.5, 4.5, 0)
        .unwrap()[0][0];
    assert!((center[2] - 0.2).abs() < 1e-8);
    req.options.projected_guides[0].curve.poles_mm[1][2] += 0.1;
    assert!(fill_surface(&req).is_err());
}

#[test]
fn n_sided_trim_and_grid_neighbor_native_roundtrip() {
    let points = [[2., 2., 0.], [8., 8., 0.], [2., 14., 0.], [-4., 8., 0.]];
    let mut req = request(
        FillMethod::ClosedLoop,
        (0..4)
            .map(|i| line(&format!("edge-{i}"), points[i], points[(i + 1) % 4]))
            .collect(),
    );
    let a = AxisData {
        degree: 1,
        knots: vec![0., 0., 5., 16., 16.],
    };
    let support = SurfaceData {
        u: a.clone(),
        v: a,
        poles_mm: [0., 5., 16.]
            .into_iter()
            .flat_map(|y| [0., 5., 16.].into_iter().map(move |x| [x, y, 0.]))
            .collect(),
        weights: vec![1.; 9],
    };
    let outline = [[2., 2.], [8., 8.], [8., 2.]];
    let ring = (0..3)
        .map(|i| TrimArcData {
            axis: AxisData {
                degree: 1,
                knots: vec![-2., -2., 4., 4.],
            },
            poles_uv: vec![outline[i], outline[(i + 1) % 3]],
            weights: vec![1.; 2],
        })
        .collect();
    req.boundaries[0].continuity = Continuity::G2;
    req.boundaries[0].neighbor = Some(NeighborData::Trimmed {
        face_id: "diagonal-trim".into(),
        surface: support,
        rings: vec![ring],
        ring: 0,
        arc: 0,
        native_span: [-2., 4.],
        reverse: false,
        uv_offset: [0.25, -0.25],
        mapping: NeighborMap {
            infer_corner_map: true,
            ..NeighborMap::default()
        },
    });
    let u = AxisData {
        degree: 1,
        knots: vec![0., 0., 1., 1.],
    };
    req.boundaries[1].neighbor = Some(NeighborData::Grid {
        face_id: "grid-neighbor".into(),
        surface: SurfaceData {
            u: u.clone(),
            v: u,
            poles_mm: vec![points[1], points[2], [9., 9., 0.], [3., 15., 0.]],
            weights: vec![1.; 4],
        },
        edge: GridSide::VMin,
        native_span: [0., 1.],
        reverse: false,
        mapping: NeighborMap::default(),
    });
    let out = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(out.patches.len(), 4);
    let e = &out.boundaries[0];
    assert!(e.used_auxiliary_jet_strip);
    assert_eq!(e.segments.len(), 2);
    assert!(
        e.max_neighbor_gap_mm.unwrap() < 1e-8
            && e.max_neighbor_normal_angle_deg.unwrap() < 0.1
            && e.max_neighbor_shape_operator_gap.unwrap() < 1e-7
    );
    assert!(out.fan_joins.iter().all(|j| j.requested_order == 1
        && j.max_gap_mm < 1e-8
        && j.max_normal_angle_deg.unwrap() < 0.1));
    let value: FillResponse =
        serde_json::from_str(&fill_surface_json(&serde_json::to_string(&req).unwrap())).unwrap();
    assert_eq!(
        value,
        FillResponse::Success {
            result: Box::new(out)
        }
    );
}

#[test]
fn projected_guide_on_curved_coons_chart_keeps_native_inverse() {
    let mut boundaries = vec![
        line("bottom", [0., 0., 0.], [10., 0., 0.]),
        line("right", [10., 0., 0.], [10., 12., 0.]),
        line("top", [10., 12., 0.], [0., 12., 0.]),
        line("left", [0., 12., 0.], [0., 0., 0.]),
    ];
    for (i, mid) in [(0, [5., 1.5, 0.]), (2, [5., 13.5, 0.])] {
        boundaries[i].curve.axis = AxisData {
            degree: 2,
            knots: vec![2., 2., 2., 7., 7., 7.],
        };
        boundaries[i].curve.poles_mm.insert(1, mid);
        boundaries[i].curve.weights = vec![1.; 3];
    }
    let mut req = request(FillMethod::CoonsFour, boundaries);
    req.options.projected_guides.push(ProjectedGuideInput {
        source_id: "sheared-inverse".into(),
        curve: CurveData {
            axis: AxisData {
                degree: 2,
                knots: vec![4., 4., 4., 9., 9., 9.],
            },
            poles_mm: vec![
                [5., 3.75, 0.28125],
                [5., 6.75, 0.46875],
                [5., 9.75, 0.28125],
            ],
            weights: vec![1.; 3],
        },
    });
    let result = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    let report = &result.projected_guides[0];
    assert!(
        matches!(report.chart,ProjectedChartEvidence::TriangularQuadraticShear{coefficient} if (coefficient-0.25).abs()<1e-12)
    );
    assert!(report.max_distance_bound_mm < 1e-8);
    assert!(result.boundaries.iter().all(|r| r.max_gap_mm < 1e-8));
    let center = result.patches[0]
        .surface
        .native()
        .unwrap()
        .jet_ordered(4.5, 4.5, 0)
        .unwrap()[0][0];
    assert!((center[2] - 0.375).abs() < 1e-8);
    let r: FillResponse =
        serde_json::from_str(&fill_surface_json(&serde_json::to_string(&req).unwrap())).unwrap();
    assert_eq!(
        r,
        FillResponse::Success {
            result: Box::new(result)
        }
    );
}

#[test]
fn projected_guide_on_transposed_quadratic_chart() {
    let mut boundaries = vec![
        line("bottom", [0., 0., 0.], [10., 0., 0.]),
        line("right", [10., 0., 0.], [10., 12., 0.]),
        line("top", [10., 12., 0.], [0., 12., 0.]),
        line("left", [0., 12., 0.], [0., 0., 0.]),
    ];
    for (i, mid) in [(1, [11.25, 6., 0.]), (3, [1.25, 6., 0.])] {
        boundaries[i].curve.axis = AxisData {
            degree: 2,
            knots: vec![2., 2., 2., 7., 7., 7.],
        };
        boundaries[i].curve.poles_mm.insert(1, mid);
        boundaries[i].curve.weights = vec![1.; 3];
    }
    let mut req = request(FillMethod::CoonsFour, boundaries);
    req.options.projected_guides.push(ProjectedGuideInput {
        source_id: "transposed-inverse".into(),
        curve: CurveData {
            axis: AxisData {
                degree: 2,
                knots: vec![4., 4., 4., 9., 9., 9.],
            },
            poles_mm: vec![
                [3.125, 6., 0.28125],
                [5.625, 6., 0.46875],
                [8.125, 6., 0.28125],
            ],
            weights: vec![1.; 3],
        },
    });
    let result = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    let report = &result.projected_guides[0];
    assert!(
        matches!(report.chart,ProjectedChartEvidence::TransposedQuadraticShear{coefficient} if (coefficient-0.25).abs()<1e-12)
    );
    assert!(report.max_distance_bound_mm < 1e-8);
    assert!(result.boundaries.iter().all(|r| r.max_gap_mm < 1e-8));
    let center = result.patches[0]
        .surface
        .native()
        .unwrap()
        .jet_ordered(4.5, 4.5, 0)
        .unwrap()[0][0];
    assert!((center[2] - 0.375).abs() < 1e-8);
}
