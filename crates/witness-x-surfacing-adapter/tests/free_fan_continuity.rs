use witness_x_surfacing_adapter::*;
fn request(orders: Vec<Continuity>) -> FillRequest {
    let n = orders.len();
    let vertices: Vec<_> = (0..n)
        .map(|i| {
            let theta = std::f64::consts::TAU * i as f64 / n as f64 + 0.35;
            [10. * theta.cos(), 10. * theta.sin(), 0.]
        })
        .collect();
    let boundaries = (0..n)
        .map(|i| {
            let a = vertices[i];
            let b = vertices[(i + 1) % n];
            BoundaryInput {
                source_id: format!("original-curved-edge-{i}"),
                curve: CurveData {
                    axis: AxisData {
                        degree: 2,
                        knots: vec![0., 0., 0., 1., 1., 1.],
                    },
                    poles_mm: vec![
                        a,
                        [
                            (a[0] + b[0]) * 0.5,
                            (a[1] + b[1]) * 0.5,
                            0.12 * (1. + i as f64 * 0.1),
                        ],
                        b,
                    ],
                    weights: vec![1.; 3],
                },
                continuity: Continuity::G0,
                neighbor: None,
            }
        })
        .collect();
    FillRequest {
        schema_version: 1,
        base_revision: "free-native-fan".into(),
        method: FillMethod::ClosedLoop,
        boundaries,
        options: FillOptions {
            spoke_continuity: orders,
            ..FillOptions::default()
        },
    }
}
#[test]
fn actual_app_smooth_nonaxis_nonplanar_fan_without_fabricated_neighbors() {
    for orders in [
        vec![Continuity::G2; 4],
        vec![
            Continuity::G1,
            Continuity::G0,
            Continuity::G2,
            Continuity::G1,
            Continuity::G1,
        ],
    ] {
        let req = request(orders.clone());
        let saved = req.clone();
        let result = fill_surface(&req).unwrap_or_else(|e| panic!("spokes {orders:?}: {e:?}"));
        assert_eq!(result.patches.len(), orders.len());
        assert_eq!(result.fan_joins.len(), orders.len());
        for (report, order) in result.fan_joins.iter().zip(orders) {
            assert_eq!(
                report.requested_order,
                match order {
                    Continuity::G0 => 0,
                    Continuity::G1 => 1,
                    Continuity::G2 => 2,
                }
            );
            assert!(report.max_gap_mm <= 1e-8);
            if order != Continuity::G0 {
                assert!(report.max_normal_angle_deg.unwrap() <= 0.1);
            }
            if order == Continuity::G2 {
                assert!(report.max_shape_operator_gap.unwrap() <= 1e-7);
            }
        }
        assert!(result.boundaries.iter().all(|b| b.max_gap_mm <= 1e-8
            && b.segments.len() == 2
            && b.neighbor_face_id.is_none()));
        assert_eq!(req, saved);
    }
}
