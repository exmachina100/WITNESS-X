use witness_x::{
    differential::{
        offset_health::{refit_surface_normal_offset, OffsetHealthSpec, OffsetRefitError},
        offset_sample,
    },
    nurbs::{Axis, Surface},
};

fn source() -> Surface {
    let mut poles = Vec::new();
    for y in [0., 1., 3., 4.] {
        for x in [0., 1.25, 3.75, 5.] {
            poles.push([
                17. + x,
                -9. + y,
                3. + 0.02 * x * x + 0.01 * y * y + 0.015 * x * y,
            ]);
        }
    }
    Surface::new(
        Axis::new(2, vec![-2., -2., -2., 0.5, 3., 3., 3.]).unwrap(),
        Axis::new(2, vec![4., 4., 4., 6., 8., 8., 8.]).unwrap(),
        poles,
        vec![
            1., 0.95, 1.1, 0.9, 1.05, 1.08, 0.94, 1., 0.96, 1.12, 1.02, 0.97, 1.09, 0.98, 1.06,
            1.03,
        ],
    )
    .unwrap()
}
fn spec(distance_mm: f64) -> OffsetHealthSpec {
    OffsetHealthSpec {
        distance_mm,
        uv: Some([[0.3, 0.7], [5.8, 6.2]]),
        max_boxes: 16_384,
        max_depth: 20,
    }
}
#[test]
fn true_offset_native_bilinear_refit_on_four_original_rational_cells() {
    let s = source();
    let before = s.clone();
    for distance in [-0.3, 0.3] {
        let a = refit_surface_normal_offset(&s, spec(distance), 0.01).unwrap();
        assert_eq!(s, before);
        assert!(a.tiles.len() >= 4 && a.max_deviation_mm <= 0.01);
        let mut area = 0.;
        let mut max_actual = 0.0_f64;
        for tile in &a.tiles {
            let [u, v] = tile.uv;
            assert!(u[1] <= 0.5 || u[0] >= 0.5);
            assert!(v[1] <= 6. || v[0] >= 6.);
            area += (u[1] - u[0]) * (v[1] - v[0]);
            assert!(tile.focal_factor_lower > 1e-10);
            for i in 0..5 {
                for j in 0..5 {
                    let x = u[0] + (u[1] - u[0]) * (i as f64 + 0.29) / 5.;
                    let y = v[0] + (v[1] - v[0]) * (j as f64 + 0.41) / 5.;
                    let original = offset_sample(&s.jet(x, y).unwrap(), distance)
                        .unwrap()
                        .point;
                    let p = tile.surface.jet(x, y).unwrap()[0][0];
                    let e = (0..3)
                        .map(|k| (p[k] - original[k]).powi(2))
                        .sum::<f64>()
                        .sqrt();
                    assert!(e <= tile.max_deviation_mm + 1e-10);
                    max_actual = max_actual.max(e);
                }
            }
        }
        assert!((area - 0.16).abs() < 1e-12);
        eprintln!("offset {distance}, {} tiles, {} original stations, maximum measured {max_actual:.9e} mm, whole tile bound {:.9e} mm", a.tiles.len(), 25*a.tiles.len(), a.max_deviation_mm);
    }
}

#[test]
fn bounded_refit_refuses_unreasonable_certificate_budget() {
    let s = source();
    assert!(matches!(
        refit_surface_normal_offset(&s, spec(0.3), f64::NAN),
        Err(OffsetRefitError::InvalidSpec)
    ));
    assert!(refit_surface_normal_offset(
        &s,
        OffsetHealthSpec {
            max_boxes: 4,
            max_depth: 0,
            ..spec(0.3)
        },
        1e-14,
    )
    .is_err());
}
