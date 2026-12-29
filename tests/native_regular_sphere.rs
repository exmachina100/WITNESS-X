use witness_x::{
    differential::{compare_ordered, NormalAlignment},
    graph_lens::{build_native_regular_sphere, NativeSphereError, NativeSphereSpec},
    Point,
};
fn spec(center: Point, axes: [usize; 3], r: f64) -> NativeSphereSpec {
    NativeSphereSpec {
        center_mm: center,
        axes,
        radius_mm: r,
        position_tolerance_mm: 1e-4,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
fn norm(a: Point) -> f64 {
    a.into_iter().fold(0.0_f64, f64::hypot)
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[test]
fn eight_exact_regular_octants_close_actual_native_sphere_with_true_poles() {
    let r = 482205. / 65536.;
    for spec in [
        spec([2., -1., 3.], [0, 1, 2], r),
        spec([-2., 4., 1.], [2, 1, 0], r / 2.),
    ] {
        let q = build_native_regular_sphere(spec).unwrap();
        assert!(q.enclosure_verified());
        assert_eq!(q.shell().faces().len(), 8);
        assert_eq!(q.shell().edges().len(), 20);
        assert_eq!(q.shell().vertex_count(), 14);
        assert_eq!(q.shell().euler_characteristic(), 2);
        assert_eq!(q.shell().genus(), 0);
        let r = spec.radius_mm;
        let vol = 4. * std::f64::consts::PI * r.powi(3) / 3.;
        let area = 4. * std::f64::consts::PI * r * r;
        let vb = q.volume_bounds_mm3();
        let ab = q.area_bounds_mm2();
        assert!(vb[0] <= vol && vol <= vb[1]);
        assert!(ab[0] <= area && area <= ab[1]);
        let mut max = 0.0_f64;
        let mut n = 0;
        let mut pole_area = f64::INFINITY;
        for f in q.shell().faces() {
            let s = f.region.surface();
            let pole = s.jet_ordered(0., 0., 1).unwrap();
            let dz = pole[0][0][spec.axes[2]] - spec.center_mm[spec.axes[2]];
            assert!((dz.abs() - r).abs() < 1e-12);
            for &k in &spec.axes[..2] {
                assert!((pole[0][0][k] - spec.center_mm[k]).abs() < 1e-12);
            }
            pole_area = pole_area.min(norm(cross(pole[1][0], pole[0][1])));
            for i in 0..19 {
                let u = 525. * (i as f64 + 0.37) / 19.;
                for j in 0..17 {
                    let v = 525. * (j as f64 + 0.57) / 17.;
                    if u * u + v * v >= 525. * 525. {
                        continue;
                    }
                    let p = s.jet_ordered(u, v, 1).unwrap();
                    let radius = norm(std::array::from_fn(|k| p[0][0][k] - spec.center_mm[k]));
                    max = max.max((radius - r).abs());
                    assert!(
                        norm(cross(p[1][0], p[0][1])) >= q.jacobian_area_lower_mm2_per_native_uv
                    );
                    n += 1;
                }
            }
        }
        let mut gap = 0.0_f64;
        let mut angle = 0.0_f64;
        let mut shape = 0.0_f64;
        for edge in q.shell().edges() {
            let [a, b] = edge.uses;
            let fa = &q.shell().faces()[(a.face_id - 1) as usize];
            let fb = &q.shell().faces()[(b.face_id - 1) as usize];
            let ca = &fa.region.loops()[0][a.arc_index];
            let cb = &fb.region.loops()[0][b.arc_index];
            let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
            for j in 0..19 {
                let t = (j as f64 + 0.217) / 19.;
                let x = ca.jet(t).unwrap()[0];
                let y = cb.jet(if same { t } else { 1. - t }).unwrap()[0];
                let a = fa.region.surface().jet_ordered(x[0], x[1], 2).unwrap();
                let b = fb.region.surface().jet_ordered(y[0], y[1], 2).unwrap();
                let z = compare_ordered(
                    &a,
                    &b,
                    if fa.reversed == fb.reversed {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    },
                    2,
                )
                .unwrap();
                gap = gap.max(z.position_gap_mm);
                angle = angle.max(z.normal_angle_deg.unwrap());
                shape = shape.max(z.shape_operator_gap.unwrap());
            }
        }
        assert!(
            max < 1e-10
                && gap < 1e-10
                && angle < 1e-8
                && shape < 1e-8
                && pole_area >= q.jacobian_area_lower_mm2_per_native_uv
        );
        assert_eq!(q.evidence.regular_pole_face_stations, 8);
        eprintln!("native exact sphere r={r}: {n} independent cap positions radius gap {max:.6e} mm, 380 independent all-seam comparisons gap {gap:.6e}, normal {angle:.6e} deg, G2 shape {shape:.6e}/mm, regular actual pole min Jacobian {pole_area:.6e}, whole bound {:.6e}, full lift {:.6e}; 8F20E14V, volume {vol:.12} within {vb:?}",q.jacobian_area_lower_mm2_per_native_uv,q.evidence.max_paired_lift_bound_mm);
    }
}
#[test]
fn invalid_and_nonrepresentable_sphere_primitive_refuses() {
    assert!(matches!(
        build_native_regular_sphere(spec([0.; 3], [0, 1, 2], 0.)),
        Err(NativeSphereError::InvalidInput)
    ));
    assert!(matches!(
        build_native_regular_sphere(spec([0.; 3], [0, 1, 2], 1.)),
        Err(NativeSphereError::InexactArithmetic)
    ));
}
