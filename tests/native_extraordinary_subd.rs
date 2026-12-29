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
