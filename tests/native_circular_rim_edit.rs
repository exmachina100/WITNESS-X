use witness_x::{
    graph_lens::{
        edit_native_circular_terminal_rim, extrude_native_planar_region, CircularRimEditError,
        CircularRimEditSpec, CircularRimOperation, EmbeddedNativePlanarExtrusion,
        NativePlanarExtrusionSpec,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat()).unwrap()
}
fn cylinder(axes: [usize; 3], signs: [i8; 2], length: f64) -> EmbeddedNativePlanarExtrusion {
    ellipse_extrusion(axes, signs, length, [4., 4.])
}
fn ellipse_extrusion(
    axes: [usize; 3],
    signs: [i8; 2],
    length: f64,
    radii: [f64; 2],
) -> EmbeddedNativePlanarExtrusion {
    let spec = NativePlanarExtrusionSpec {
        axes,
        uv_signs: signs,
        signed_distance_mm: length,
        interior_witness_uv: [0., 0.],
        position_tolerance_mm: 1e-6,
        jet_tolerance_mm_per_native_parameter: 1e-8,
        volume_relative_tolerance: 1e-3,
        max_area_subdivision_depth: 16,
    };
    let mut p = vec![];
    for v in [0., 12.] {
        for u in [0., 12.] {
            let mut q = [2., -3., 5.];
            q[axes[0]] += u * f64::from(signs[0]);
            q[axes[1]] += v * f64::from(signs[1]);
            p.push(q);
        }
    }
    let s = Surface::new(axis(1, -6., 6.), axis(1, -6., 6.), p, vec![1.; 4]).unwrap();
    let [x, y] = radii;
    let q = [
        [x, 0.],
        [x, y],
        [0., y],
        [-x, y],
        [-x, 0.],
        [-x, -y],
        [0., -y],
        [x, -y],
        [x, 0.],
    ];
    let w = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
    let ring = (0..4)
        .map(|i| {
            UvCurve::new(
                axis(2, i as f64 * 2., i as f64 * 2. + 1.5),
                q[2 * i..=2 * i + 2].to_vec(),
                w[2 * i..=2 * i + 2].to_vec(),
            )
            .unwrap()
        })
        .collect();
    let region = FreeTrimRegion::new(s, ring, vec![]).unwrap();
    extrude_native_planar_region(&region, spec).unwrap()
}
fn spec(
    orig: &EmbeddedNativePlanarExtrusion,
    operation: CircularRimOperation,
) -> CircularRimEditSpec {
    CircularRimEditSpec {
        selected_terminal_rim_edges: std::array::from_fn(|i| {
            orig.shell().faces()[1].arcs[i].edge_id
        }),
        operation,
        position_tolerance_mm: 1e-6,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
fn assert_retained(
    original: &EmbeddedNativePlanarExtrusion,
    q: &witness_x::graph_lens::EmbeddedCircularRimEdit,
) {
    assert_eq!(q.original(), original);
    assert!(q.enclosure_verified());
    assert_eq!(q.shell().faces().len(), 10);
    assert_eq!(q.shell().edges().len(), 20);
    assert_eq!(q.shell().vertex_count(), 12);
    assert_eq!(q.shell().euler_characteristic(), 2);
    assert_eq!(q.shell().genus(), 0);
    for i in 0..6 {
        assert_eq!(
            q.shell().faces()[i].region.surface(),
            original.shell().faces()[i].region.surface()
        );
    }
    assert_eq!(q.shell().faces()[0], original.shell().faces()[0]);
    assert!(q.removed_original_terminal_rim_edges.iter().all(|id| q
        .shell()
        .edges()
        .iter()
        .all(|e| e.id != *id)));
    assert!(q
        .cylinder_shoulder_edges
        .iter()
        .chain(&q.new_terminal_rim_edges)
        .all(|id| q.shell().edges().iter().any(|e| e.id == *id)));
}
#[test]
fn actual_cylinder_plane_rolling_ball_fillet_with_closed_trimmed_original_faces() {
    let original = cylinder([0, 1, 2], [1, 1], 6.);
    let q = edit_native_circular_terminal_rim(
        &original,
        spec(
            &original,
            CircularRimOperation::ConstantRadiusFillet { radius_mm: 1. },
        ),
    )
    .unwrap();
    assert_retained(&original, &q);
    assert!(q.certificate.toroidal_rolling_ball && q.certificate.exact_source_tangency_g1);
    let pi = std::f64::consts::PI;
    let analytic = pi * (16. * 5. + 9. + 3. * pi / 2. + 2. / 3.);
    let vb = q.volume_bounds_mm3();
    assert!(vb[0] <= analytic && analytic <= vb[1]);
    assert!(vb[1] < original.volume_bounds_mm3()[0]);
    let e = q.evidence;
    eprintln!("native patch position {:.6e} mm, all seam gap {:.6e} mm, internal band shape gap {:.6e}/mm, normal {:.6e} deg",e.max_new_patch_position_gap_mm,e.max_seam_gap_mm,e.max_patch_meridian_shape_gap_per_mm,e.max_patch_meridian_normal_angle_deg);

    assert!(
        e.max_edited_rim_normal_angle_deg < 1e-8
            && e.max_fillet_shape_jump_error_per_mm.unwrap() < 1e-8
    );
    // Independent actual toroidal section law at off-grid points.
    let base = original.source().surface().jet_ordered(0., 0., 0).unwrap()[0][0];
    let mut gap = 0.0_f64;
    for id in q.new_transition_face_ids {
        let s = q.shell().faces()[(id - 1) as usize].region.surface();
        assert_eq!(s.axes().1.degree(), 2);
        for i in 0..19 {
            let u = s.axes().0.domain()[0] + 1.5 * (i as f64 + 0.371) / 19.;
            for j in 0..17 {
                let v = (j as f64 + 0.381) / 17.;
                let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
                let rho = (p[0] - base[0]).hypot(p[1] - base[1]);
                let z = p[2] - base[2];
                gap = gap.max(((rho - 3.).hypot(z - 5.) - 1.).abs());
            }
        }
    }
    assert!(gap < 1e-10);
    eprintln!("G24 actual toroidal rolling-ball radius1, 1292 independent torus-band positions radius gap {gap:.6e}, closed 10F/20E/12V, volume {analytic:.12} within {:?}; source seams G1 angle {:.6e}, shape jump error {:.6e}, full paired lift {:.6e}, independent {} patch + {} seam positions",vb,e.max_edited_rim_normal_angle_deg,e.max_fillet_shape_jump_error_per_mm.unwrap(),e.max_paired_lift_bound_mm,e.new_patch_stations,e.seam_stations);
}
#[test]
fn actual_distinct_conical_chamfer_signed_axis_and_dimensional_law() {
    let original = cylinder([2, 0, 1], [-1, 1], -6.);
    let q = edit_native_circular_terminal_rim(
        &original,
        spec(
            &original,
            CircularRimOperation::Chamfer {
                radial_setback_mm: 0.75,
                axial_setback_mm: 1.25,
            },
        ),
    )
    .unwrap();
    assert_retained(&original, &q);
    assert!(!q.certificate.toroidal_rolling_ball && !q.certificate.exact_source_tangency_g1);
    assert_eq!(q.certificate.retained_terminal_radius_mm, 3.25);
    assert_eq!(q.certificate.retained_cylinder_length_mm, 4.75);
    let analytic =
        std::f64::consts::PI * (16. * 4.75 + 1.25 * (16. + 4. * 3.25 + 3.25 * 3.25) / 3.);
    let vb = q.volume_bounds_mm3();
    assert!(vb[0] <= analytic && analytic <= vb[1]);
    assert!(vb[1] < original.volume_bounds_mm3()[0]);
    let e = q.evidence;
    eprintln!("native patch position {:.6e} mm, all seam gap {:.6e} mm, internal band shape gap {:.6e}/mm, normal {:.6e} deg",e.max_new_patch_position_gap_mm,e.max_seam_gap_mm,e.max_patch_meridian_shape_gap_per_mm,e.max_patch_meridian_normal_angle_deg);

    assert!(
        e.max_edited_rim_normal_angle_deg > 20.
            && e.max_edited_rim_angle_error_deg < 1e-8
            && e.max_fillet_shape_jump_error_per_mm.is_none()
    );
    let base = original.source().surface().jet_ordered(0., 0., 0).unwrap()[0][0];
    let mut gap = 0.0_f64;
    for id in q.new_transition_face_ids {
        let s = q.shell().faces()[(id - 1) as usize].region.surface();
        assert_eq!(s.axes().1.degree(), 1);
        for i in 0..19 {
            let u = s.axes().0.domain()[0] + 1.5 * (i as f64 + 0.371) / 19.;
            for j in 0..17 {
                let v = (j as f64 + 0.381) / 17.;
                let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
                let rho = (p[2] - base[2]).hypot(p[0] - base[0]);
                let z = (base[1] - p[1]) - 4.75;
                gap = gap.max((rho - (4. - 0.75 * z / 1.25)).abs());
            }
        }
    }
    assert!(gap < 1e-10);
    eprintln!("G28 actual conical radial .75 axial 1.25, 1292 independent cone positions gap {gap:.6e}, closed 10F/20E/12V, volume {analytic:.12} within {:?}; intended sharp angles {:.6e}/{:.6e}, measured max error {:.6e}, full lift {:.6e}, independent {} patch + {} seam positions",vb,q.certificate.expected_shoulder_normal_angle_deg,q.certificate.expected_cap_normal_angle_deg,e.max_edited_rim_angle_error_deg,e.max_paired_lift_bound_mm,e.new_patch_stations,e.seam_stations);
}
#[test]
fn wrong_selected_rim_impossible_dimensions_and_nonpositive_setbacks_refuse() {
    let original = cylinder([0, 1, 2], [1, 1], 6.);
    let ellipse = ellipse_extrusion([0, 1, 2], [1, 1], 6., [4., 3.]);
    assert!(matches!(
        edit_native_circular_terminal_rim(
            &ellipse,
            spec(
                &ellipse,
                CircularRimOperation::ConstantRadiusFillet { radius_mm: 1. }
            )
        ),
        Err(CircularRimEditError::UnsupportedCircularSource)
    ));
    let mut bad = spec(
        &original,
        CircularRimOperation::ConstantRadiusFillet { radius_mm: 1. },
    );
    bad.selected_terminal_rim_edges[0] = 1;
    assert!(matches!(
        edit_native_circular_terminal_rim(&original, bad),
        Err(CircularRimEditError::IncompatibleSelectedRim)
    ));
    for op in [
        CircularRimOperation::ConstantRadiusFillet { radius_mm: 4. },
        CircularRimOperation::Chamfer {
            radial_setback_mm: 1.,
            axial_setback_mm: 6.,
        },
        CircularRimOperation::Chamfer {
            radial_setback_mm: 0.,
            axial_setback_mm: 1.,
        },
    ] {
        assert!(matches!(
            edit_native_circular_terminal_rim(&original, spec(&original, op)),
            Err(CircularRimEditError::IncompatibleDimensions { .. })
        ));
    }
}
#[test]
fn actual_curvature_matched_noncircular_quintic_terminal_rim() {
    let original = cylinder([0, 1, 2], [1, 1], 6.);
    let op = CircularRimOperation::CurvatureMatchedBlend {
        radial_setback_mm: 1.,
        axial_setback_mm: 1.5,
    };
    let q = edit_native_circular_terminal_rim(&original, spec(&original, op)).unwrap();
    assert_retained(&original, &q);
    assert!(
        q.certificate.exact_source_curvature_g2
            && q.certificate.exact_source_tangency_g1
            && !q.certificate.toroidal_rolling_ball
    );
    let ev = q.evidence;
    assert!(ev.max_g2_blend_shape_gap_per_mm.unwrap() < 1e-8);
    assert!(ev.max_edited_rim_normal_angle_deg < 1e-8);
    assert!(ev.max_fillet_shape_jump_error_per_mm.is_none());
    let center = original.source().surface().jet_ordered(0., 0., 0).unwrap()[0][0];
    let mut maxgap: f64 = 0.;
    for id in q.new_transition_face_ids {
        let s = q.shell().faces()[(id - 1) as usize].region.surface();
        assert_eq!(s.axes().1.degree(), 5);
        for i in 0..19 {
            let u = s.axes().0.domain()[0] + 1.5 * (i as f64 + 0.371) / 19.;
            for j in 0..17 {
                let t = (j as f64 + 0.381) / 17.;
                let v = 1. - t;
                let p = s.jet_ordered(u, t, 0).unwrap()[0][0];
                let rho = (p[0] - center[0]).hypot(p[1] - center[1]);
                let z = p[2] - center[2];
                maxgap = maxgap
                    .max((rho - (4. - 2.5 * v * t.powi(4) - t.powi(5))).abs())
                    .max((z - (6. - 1.5 * (v.powi(5) + 2.5 * t * v.powi(4)))).abs());
            }
        }
    }
    assert!(maxgap < 1e-10);
    let bound = q.volume_bounds_mm3();
    let mut vol = 16. * 4.5;
    for i in 0..10000 {
        let t = (i as f64 + 0.5) / 10000.;
        let v = 1. - t;
        let rho = 4. - 2.5 * v * t.powi(4) - t.powi(5);
        let dz = 1.5 * (2.5 * v.powi(4) + 10. * t * v.powi(3));
        vol += rho * rho * dz / 10000.;
    }
    vol *= std::f64::consts::PI;
    let analytic =
        std::f64::consts::PI * (16. * 4.5 + 1.5 * (9. + 6. * 323. / 336. + 16771. / 18018.));
    assert!(bound[0] <= analytic && analytic <= bound[1]);
    assert!((vol - analytic).abs() < 1e-5);
    println!("actual G26 quintic original cylinder/plane G2 blend 1292 independent position residual {maxgap:.6e} mm; true source normal {:.6e} deg shape {:.6e}/mm, full lift {:.6e}, quadrature {vol:.12}, analytic volume {analytic:.12} enclosed {bound:?}",ev.max_edited_rim_normal_angle_deg,ev.max_g2_blend_shape_gap_per_mm.unwrap(),ev.max_paired_lift_bound_mm);
}
