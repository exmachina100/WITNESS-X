use witness_x::{
    graph_lens::{
        extrude_native_planar_region, thicken_native_cylinder_variable_normal,
        EmbeddedNativePlanarExtrusion, NativePlanarExtrusionSpec, NativeVariableThicknessError,
        NativeVariableThicknessSpec,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn source() -> EmbeddedNativePlanarExtrusion {
    let a = Axis::new(1, vec![-8., -8., 8., 8.]).unwrap();
    let sf = Surface::new(
        a.clone(),
        a,
        vec![[-8., -8., 0.], [8., -8., 0.], [-8., 8., 0.], [8., 8., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let p = [
        [3., 0.],
        [3., 3.],
        [0., 3.],
        [-3., 3.],
        [-3., 0.],
        [-3., -3.],
        [0., -3.],
        [3., -3.],
        [3., 0.],
    ];
    let w = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
    let ring = (0..4)
        .map(|i| {
            UvCurve::new(
                Axis::new(
                    2,
                    vec![
                        i as f64,
                        i as f64,
                        i as f64,
                        (i + 1) as f64,
                        (i + 1) as f64,
                        (i + 1) as f64,
                    ],
                )
                .unwrap(),
                p[2 * i..=2 * i + 2].to_vec(),
                w[2 * i..=2 * i + 2].to_vec(),
            )
            .unwrap()
        })
        .collect();
    extrude_native_planar_region(
        &FreeTrimRegion::new(sf, ring, vec![]).unwrap(),
        NativePlanarExtrusionSpec {
            axes: [0, 1, 2],
            uv_signs: [1, 1],
            signed_distance_mm: 5.,
            interior_witness_uv: [0., 0.],
            position_tolerance_mm: 1e-6,
            jet_tolerance_mm_per_native_parameter: 1e-8,
            volume_relative_tolerance: 1e-3,
            max_area_subdivision_depth: 16,
        },
    )
    .unwrap()
}
#[test]
fn actual_variable_normal_material_layer_on_original_cylinder() {
    let o = source();
    let q = thicken_native_cylinder_variable_normal(
        &o,
        NativeVariableThicknessSpec {
            base_thickness_mm: 0.5,
            terminal_thickness_mm: 1.5,
            position_tolerance_mm: 1e-6,
        },
    )
    .unwrap();
    assert_eq!(q.original, o);
    assert_eq!(q.shell.faces().len(), 10);
    assert_eq!(q.shell.genus(), 1);
    for i in 0..6 {
        assert_eq!(
            q.shell.faces()[i].region.surface(),
            o.shell().faces()[i].region.surface()
        );
    }
    let vol = std::f64::consts::PI * 5. * (3. * 2. + (0.25 + 0.75 + 2.25) / 3.);
    assert!(q.volume_bounds_mm3[0] <= vol && vol <= q.volume_bounds_mm3[1]);
    assert!(q.max_true_signed_normal_gap_mm < 1e-10 && q.max_thickness_gap_mm < 1e-10);
    println!("actual linear variable true normal thickness .5→1.5 mm, genus1 10F24E16V, {} original normal displacement stations gap {:.6e} mm, signed thickness gap {:.6e}, paired full lift {:.6e}, analytic volume {vol:.12} in {:?}",q.independent_original_stations,q.max_true_signed_normal_gap_mm,q.max_thickness_gap_mm,q.max_paired_lift_bound_mm,q.volume_bounds_mm3);
}
#[test]
fn collapse_and_unsupported_outer_cap_extent_refuse() {
    let o = source();
    for d in [0., 6.] {
        assert!(matches!(
            thicken_native_cylinder_variable_normal(
                &o,
                NativeVariableThicknessSpec {
                    base_thickness_mm: 0.5,
                    terminal_thickness_mm: d,
                    position_tolerance_mm: 1e-6
                }
            ),
            Err(NativeVariableThicknessError::IncompatibleThickness)
        ))
    }
}
