use std::collections::BTreeMap;
use witness_x::{
    extraordinary_subd::{
        approximate_extraordinary_central_fan, ExtraordinaryError, ExtraordinaryOptions,
        ExtraordinarySubdFan,
    },
    subd_conversion::SubdVertex,
};
fn fan(n: usize) -> ExtraordinarySubdFan {
    let mut ids = BTreeMap::new();
    let mut next = 100u64;
    let rays = (0..n)
        .map(|k| {
            let t = std::f64::consts::TAU * k as f64 / n as f64;
            [t.cos() * 8., t.sin() * 8.]
        })
        .collect::<Vec<_>>();
    let mut sectors = Vec::new();
    let mut faces = Vec::new();
    for s in 0..n {
        sectors.push(std::array::from_fn(|k| {
            let i = k % 4;
            let j = k / 4;
            let (s, i, j) = if i == 0 && j == 0 {
                (0, 0, 0)
            } else if i == 0 {
                ((s + 1) % n, j, 0)
            } else {
                (s, i, j)
            };
            let id = *ids.entry((s, i, j)).or_insert_with(|| {
                next += 1;
                next
            });
            let x = i as f64 * rays[s][0] + j as f64 * rays[(s + 1) % n][0];
            let y = i as f64 * rays[s][1] + j as f64 * rays[(s + 1) % n][1];
            SubdVertex {
                id,
                point: [
                    x + 2.,
                    y - 3.,
                    5. + 0.012 * x * x + 0.008 * y * y + 0.003 * x * y + 0.04 * x,
                ],
            }
        }));
        faces.push(std::array::from_fn(|k| 1000 + (s * 9 + k) as u64));
    }
    ExtraordinarySubdFan::new(sectors, faces).unwrap()
}
#[test]
fn actual_extraordinary_source_caps_with_interval_deviation_and_seam_bounds() {
    for n in [3, 5, 6] {
        let source = fan(n);
        let original = source.clone();
        let o = ExtraordinaryOptions {
            max_deviation_mm: 0.1,
            max_seam_normal_angle_deg: 5.,
            max_refinement_depth: 15,
        };
        let p = approximate_extraordinary_central_fan(&source, o).unwrap();
        assert_eq!(source, original);
        assert_eq!(p.patches.len(), n);
        assert_eq!(p.seams.len(), n);
        assert_eq!(p.excluded_outer_face_ids.len(), 8 * n);
        assert!(p.outside_original_central_face_domain_unconverted);
        assert_eq!(p.independent_dense_stations, 81 * n);
        assert!(
            p.source_cage_deviation_upper_mm <= o.max_deviation_mm
                && p.independent_dense_deviation_upper_mm <= p.source_cage_deviation_upper_mm
        );
        let angle = p
            .seams
            .iter()
            .map(|s| s.normal_angle_upper_deg)
            .fold(0., f64::max);
        assert!(angle <= o.max_seam_normal_angle_deg);
        for (s, a) in p.patches.iter().enumerate() {
            let b = &p.patches[(s + n - 1) % n];
            assert_eq!(a.original_face_id, source.original_face_ids()[s][0]);
            assert_eq!(a.surface.weights(), &[1.; 4]);
            assert_eq!(a.surface.axes().0.degree(), 1);
            assert!(a.original_uv_domain[1] < 1.);
            assert_eq!(a.surface.poles()[0], b.surface.poles()[0]);
            assert_eq!(a.surface.poles()[1], b.surface.poles()[2]);
            let h = a.original_uv_domain[1];
            for i in 0..=16 {
                let t = h * i as f64 / 16.;
                let p0 = a.surface.jet_ordered(t, 0., 0).unwrap()[0][0];
                let p1 = b.surface.jet_ordered(0., t, 0).unwrap()[0][0];
                assert!(p0.iter().zip(p1).all(|(x, y)| (x - y).abs() < 1e-10));
            }
        }
        eprintln!("actual valence {n}: depth {}, native caps {}, dense source stations {}, proven cage upper {:.12e} mm, independent dense upper {:.12e} mm, radial seam normal cone bound {:.12e} deg, source domain {:?}",p.depth,p.patches.len(),p.independent_dense_stations,p.source_cage_deviation_upper_mm,p.independent_dense_deviation_upper_mm,angle,p.patches[0].original_uv_domain);
    }
}
#[test]
fn refuses_unproved_tolerance_and_invalid_original_ray_identity() {
    let s = fan(5);
    let bad = ExtraordinaryOptions {
        max_deviation_mm: 1e-9,
        max_refinement_depth: 1,
        ..Default::default()
    };
    assert!(matches!(
        approximate_extraordinary_central_fan(&s, bad),
        Err(ExtraordinaryError::PositionTolerance { .. })
    ));
    assert!(matches!(
        approximate_extraordinary_central_fan(
            &s,
            ExtraordinaryOptions {
                max_deviation_mm: 100.,
                max_seam_normal_angle_deg: 1e-12,
                max_refinement_depth: 1
            }
        ),
        Err(ExtraordinaryError::SeamTolerance { .. })
    ));
    let mut vertices = s.source_sectors().to_vec();
    vertices[0][4].id += 10_000;
    assert_eq!(
        ExtraordinarySubdFan::new(vertices, s.original_face_ids().to_vec()),
        Err(ExtraordinaryError::InvalidSource)
    );
}

#[test]
fn source_limit_chart_evaluation_preserves_original_ids_and_refuses_unproved_regions() {
    use witness_x::extraordinary_subd::{
        evaluate_extraordinary_source, ExtraordinaryEvaluationError, ExtraordinarySourceEvaluation,
    };
    let source = fan(5);
    let mut pmax = 0.0_f64;
    let mut jmax = 0.0_f64;
    let mut count = 0;
    for s in 0..5 {
        for uv in [
            [0.53, 0.81],
            [0.43, 0.25],
            [0.019, 0.011],
            [0.003, 0.004],
            [0.0, 0.21],
            [0.49, 0.0],
            [1.4, 0.41],
            [0.41, 1.4],
            [1.55, 1.62],
        ] {
            let q = evaluate_extraordinary_source(&source, s, uv, 15).unwrap();
            let ExtraordinarySourceEvaluation::Regular {
                region,
                original_uv,
                source_jets,
                native_jets,
                max_position_residual_upper_mm,
                max_first_second_jet_residual_upper,
            } = q
            else {
                panic!("regular source station")
            };
            assert_eq!(original_uv, uv);
            assert_eq!(region.sector, s);
            assert_eq!(
                region.original_face_id,
                source.original_face_ids()[s]
                    [3 * (uv[1].floor() as usize) + (uv[0].floor() as usize)]
            );
            for (i, u) in uv.into_iter().enumerate() {
                assert!(
                    u >= region.original_uv_domain[i][0] && u <= region.original_uv_domain[i][1]
                );
            }
            assert_eq!(
                region.surface.axes().0.domain(),
                region.original_uv_domain[0]
            );
            assert_eq!(
                region.surface.axes().1.domain(),
                region.original_uv_domain[1]
            );
            assert!(source_jets
                .iter()
                .flat_map(|j| j.lower.into_iter().zip(j.upper))
                .all(|(a, b)| a.is_finite() && b.is_finite() && a <= b));
            assert!(native_jets.iter().flatten().all(|v| v.is_finite()));
            pmax = pmax.max(max_position_residual_upper_mm);
            jmax = jmax.max(max_first_second_jet_residual_upper);
            count += 1;
        }
    }
    assert_eq!(count, 45);
    assert!(pmax < 1e-8 && jmax < 1e-5);
    let center = evaluate_extraordinary_source(&source, 0, [0., 0.], 8).unwrap();
    assert!(
        matches!(center,ExtraordinarySourceEvaluation::ExtraordinaryVertex{original_vertex_id,..} if original_vertex_id==source.source_sectors()[0][0].id)
    );
    assert_eq!(
        evaluate_extraordinary_source(&source, 0, [1e-8, 1e-8], 2),
        Err(ExtraordinaryEvaluationError::RefinementBudget)
    );
    assert_eq!(
        evaluate_extraordinary_source(&source, 0, [2.01, 0.5], 8),
        Err(ExtraordinaryEvaluationError::InvalidChart)
    );
    eprintln!("actual original extraordinary/regular chart source evaluator {count} positions; interval residual pos {pmax:.12e} mm, first/second jet {jmax:.12e}; extraordinary center position only, near-center budget and unspecified outer face refused");
}

#[test]
fn complete_admissible_sector_network_pairs_transitions_and_covers_four_original_faces() {
    use witness_x::extraordinary_subd::{
        convert_extraordinary_admissible_fan, convert_extraordinary_central_network,
        evaluate_extraordinary_source, ExtraordinaryNetworkPatchKind,
        ExtraordinarySourceEvaluation,
    };
    for n in [3, 5, 6] {
        let source = fan(n);
        let o = ExtraordinaryOptions {
            max_deviation_mm: 0.1,
            max_seam_normal_angle_deg: 5.,
            max_refinement_depth: 15,
        };
        if n == 3 {
            let central = convert_extraordinary_central_network(&source, o).unwrap();
            assert_eq!(central.original_admissible_chart_coverage, [0., 1.]);
            assert_eq!(central.patches.len(), n * (3 * central.depth + 1));
        }
        let net = convert_extraordinary_admissible_fan(&source, o).unwrap();
        assert_eq!(net.original_central_chart_coverage, [0., 1.]);
        assert_eq!(net.original_admissible_chart_coverage, [0., 2.]);
        assert_eq!(net.excluded_support_face_ids.len(), 5 * n);
        assert_eq!(net.patches.len(), n * (3 * net.depth + 4));
        assert_eq!(
            net.patches
                .iter()
                .filter(|p| p.kind == ExtraordinaryNetworkPatchKind::ApproximateCenter)
                .count(),
            n
        );
        assert!(
            net.maximum_source_deviation_upper_mm <= o.max_deviation_mm
                && net.maximum_seam_position_upper_mm < 1e-8
                && net.maximum_seam_angle_upper_deg <= o.max_seam_normal_angle_deg
        );
        let mut stations = 0;
        let mut max_observed = 0.0_f64;
        for s in 0..n {
            let patches = net
                .patches
                .iter()
                .filter(|p| p.sector == s)
                .collect::<Vec<_>>();
            let area = patches
                .iter()
                .map(|p| {
                    let [u, v] = p.original_uv_domain;
                    (u[1] - u[0]) * (v[1] - v[0])
                })
                .sum::<f64>();
            assert_eq!(area, 4.);
            for (i, p) in patches.iter().enumerate() {
                let [u, v] = p.original_uv_domain;
                assert_eq!(
                    p.original_face_id,
                    source.original_face_ids()[s]
                        [3 * (v[0].floor() as usize) + (u[0].floor() as usize)]
                );
                for q in patches.iter().skip(i + 1) {
                    let [a, b] = q.original_uv_domain;
                    assert!(
                        (u[1].min(a[1]) - u[0].max(a[0])) <= 0.
                            || (v[1].min(b[1]) - v[0].max(b[0])) <= 0.
                    );
                }
                for a in [0.13, 0.41, 0.79] {
                    for b in [0.17, 0.51, 0.83] {
                        let uv = [u[0] + (u[1] - u[0]) * a, v[0] + (v[1] - v[0]) * b];
                        let src = evaluate_extraordinary_source(&source, s, uv, 21).unwrap();
                        let ExtraordinarySourceEvaluation::Regular { source_jets, .. } = src else {
                            panic!("offgrid should be regular")
                        };
                        let actual = p.surface.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                        let d = actual
                            .into_iter()
                            .zip(source_jets[0].lower.into_iter().zip(source_jets[0].upper))
                            .fold(0.0_f64, |r, (a, (lo, hi))| {
                                r.hypot((a - lo).abs().max((a - hi).abs()))
                            });
                        assert!(
                            d <= p.source_deviation_upper_mm + 1e-8,
                            "d={d} bound={}",
                            p.source_deviation_upper_mm
                        );
                        max_observed = max_observed.max(d);
                        stations += 1;
                    }
                }
            }
        }
        assert!(net.seams.iter().any(|e| e.touches_approximate_center));
        assert!(net.seams.iter().any(|e| e.source_ray_vertex_ids.is_some()));
        assert!(net
            .seams
            .iter()
            .all(|e| e.patch_indices[0] != e.patch_indices[1]));
        eprintln!("actual full admissible valence{n}: depth {} patches {} seams {} outer segments {} max source cage {:.12e} mm seam coefficient {:.12e} mm seam angle {:.12e} deg; independent exact-source offgrid stations {stations} observed {:.12e} mm",net.depth,net.patches.len(),net.seams.len(),net.outer_boundary.len(),net.maximum_source_deviation_upper_mm,net.maximum_seam_position_upper_mm,net.maximum_seam_angle_upper_deg,max_observed);
    }
}

#[test]
fn complete_original_fixed_boundary_fan_covers_every_face_with_real_source_subdivision() {
    use witness_x::extraordinary_subd::{
        convert_extraordinary_complete_fixed_boundary_fan,
        evaluate_extraordinary_source_fixed_boundary, ExtraordinaryNetworkPatchKind,
        ExtraordinarySourceEvaluation,
    };
    for n in [3, 5, 6] {
        let source = fan(n);
        let o = ExtraordinaryOptions {
            max_deviation_mm: 0.1,
            max_seam_normal_angle_deg: 5.,
            max_refinement_depth: 15,
        };
        let net = convert_extraordinary_complete_fixed_boundary_fan(&source, o).unwrap();
        assert_eq!(net.original_admissible_chart_coverage, [0., 3.]);
        assert!(net.excluded_support_face_ids.is_empty());
        assert_eq!(net.patches.len(), n * (3 * net.depth + 9));
        assert_eq!(net.outer_boundary.len(), 6 * n);
        assert_eq!(net.independent_full_source_stations, n * 625);
        assert!(net.independent_full_source_max_deviation_upper_mm < 1e-8);
        assert!(
            net.maximum_source_deviation_upper_mm <= o.max_deviation_mm
                && net.maximum_seam_position_upper_mm < 1e-8
                && net.maximum_seam_angle_upper_deg <= o.max_seam_normal_angle_deg
        );
        let original_ids = source
            .original_face_ids()
            .iter()
            .flatten()
            .copied()
            .collect::<std::collections::BTreeSet<_>>();
        let actual_ids = net
            .patches
            .iter()
            .map(|p| p.original_face_id)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(actual_ids, original_ids);
        let mut offgrid = 0;
        let mut max_error = 0.0_f64;
        for s in 0..n {
            let p = net
                .patches
                .iter()
                .filter(|p| p.sector == s)
                .collect::<Vec<_>>();
            assert_eq!(
                p.iter()
                    .map(|q| {
                        let [u, v] = q.original_uv_domain;
                        (u[1] - u[0]) * (v[1] - v[0])
                    })
                    .sum::<f64>(),
                9.
            );
            // All physical original root boundary faces and corners, exact source chart.
            for q in p
                .iter()
                .filter(|q| q.original_uv_domain[0][0] == 2. || q.original_uv_domain[1][0] == 2.)
            {
                for uv in [
                    [
                        q.original_uv_domain[0][0] + 0.35,
                        q.original_uv_domain[1][0] + 0.61,
                    ],
                    [q.original_uv_domain[0][1], q.original_uv_domain[1][1]],
                ] {
                    let src =
                        evaluate_extraordinary_source_fixed_boundary(&source, s, uv, 15).unwrap();
                    let ExtraordinarySourceEvaluation::Regular { source_jets, .. } = src else {
                        panic!("regular physical boundary chart")
                    };
                    let actual = q.surface.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    let d = actual
                        .into_iter()
                        .zip(source_jets[0].lower.into_iter().zip(source_jets[0].upper))
                        .fold(0.0_f64, |r, (a, (lo, hi))| {
                            r.hypot((a - lo).abs().max((a - hi).abs()))
                        });
                    assert!(d < 1e-8);
                    max_error = max_error.max(d);
                    offgrid += 1;
                }
            }
            let center = net
                .patches
                .iter()
                .find(|q| {
                    q.sector == s && q.kind == ExtraordinaryNetworkPatchKind::ApproximateCenter
                })
                .unwrap();
            assert!(center.original_uv_domain[0][1] < 1.);
        }
        assert_eq!(offgrid, 10 * n);
        let edge_ids = source
            .source_sectors()
            .iter()
            .flatten()
            .map(|v| v.id)
            .collect::<std::collections::BTreeSet<_>>();
        assert!(net
            .outer_boundary
            .iter()
            .flat_map(|e| e.original_source_edge_vertex_ids)
            .all(|id| edge_ids.contains(&id)));
        eprintln!("complete fixed physical boundary valence{n}: {} original faces, {} native patches, {} whole seams, {} physical outer edges, proven max source {:.12e} mm seam position {:.12e} mm angle {:.12e} deg; {} independent complete source dyadic vertices upper {:.12e} mm plus {offgrid} original boundary offgrid upper {max_error:.12e} mm",actual_ids.len(),net.patches.len(),net.seams.len(),net.outer_boundary.len(),net.maximum_source_deviation_upper_mm,net.maximum_seam_position_upper_mm,net.maximum_seam_angle_upper_deg,net.independent_full_source_stations,net.independent_full_source_max_deviation_upper_mm);
    }
}
