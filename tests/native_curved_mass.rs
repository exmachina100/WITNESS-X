use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, cylinder_boolean, CylinderBooleanOp, NativeCylinderSpec,
    },
    graph_lens::{
        extrude_native_planar_region, revolve_native_closed_rational_meridian,
        NativePlanarExtrusionSpec, NativeRationalRevolveSpec,
    },
    mass_properties::*,
    nurbs::{Axis, IsoCurve, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat()).unwrap()
}
fn spec(axes: [usize; 3], signs: [i8; 2], length: f64) -> NativePlanarExtrusionSpec {
    NativePlanarExtrusionSpec {
        axes,
        uv_signs: signs,
        signed_distance_mm: length,
        interior_witness_uv: [0., 0.],
        position_tolerance_mm: 1e-6,
        jet_tolerance_mm_per_native_parameter: 1e-8,
        volume_relative_tolerance: 1e-3,
        max_area_subdivision_depth: 16,
    }
}
fn plane(s: NativePlanarExtrusionSpec) -> Surface {
    let mut poles = vec![];
    for v in [0., 12.] {
        for u in [0., 12.] {
            let mut p = [2., -3., 5.];
            p[s.axes[0]] += u * f64::from(s.uv_signs[0]);
            p[s.axes[1]] += v * f64::from(s.uv_signs[1]);
            poles.push(p);
        }
    }
    Surface::new(axis(1, -6., 6.), axis(1, -6., 6.), poles, vec![1.; 4]).unwrap()
}
fn arc(p: Vec<[f64; 2]>, w: Vec<f64>, k: usize) -> UvCurve {
    UvCurve::new(axis(p.len() - 1, 2. * k as f64, 2. * k as f64 + 1.5), p, w).unwrap()
}
fn ellipse(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let points = [
        [2., 0.],
        [2., 3.],
        [0., 3.],
        [-2., 3.],
        [-2., 0.],
        [-2., -3.],
        [0., -3.],
        [2., -3.],
        [2., 0.],
    ];
    let w = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
    let ring = (0..4)
        .map(|i| {
            arc(
                points[2 * i..=2 * i + 2].to_vec(),
                w[2 * i..=2 * i + 2].to_vec(),
                i,
            )
        })
        .collect();
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}
fn rounded(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let ring = vec![
        arc(vec![[4., -2.], [4., 2.]], vec![1.; 2], 0),
        arc(vec![[4., 2.], [4., 3.], [3., 3.]], vec![0.5, 0.5, 1.], 1),
        arc(vec![[3., 3.], [-3., 3.]], vec![1.; 2], 2),
        arc(vec![[-3., 3.], [-4., 3.], [-4., 2.]], vec![0.5, 0.5, 1.], 3),
        arc(vec![[-4., 2.], [-4., -2.]], vec![1.; 2], 4),
        arc(
            vec![[-4., -2.], [-4., -3.], [-3., -3.]],
            vec![0.5, 0.5, 1.],
            5,
        ),
        arc(vec![[-3., -3.], [3., -3.]], vec![1.; 2], 6),
        arc(vec![[3., -3.], [4., -3.], [4., -2.]], vec![0.5, 0.5, 1.], 7),
    ];
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}
const Q: [[f64; 2]; 9] = [
    [1., 0.],
    [1., 1.],
    [0., 1.],
    [-1., 1.],
    [-1., 0.],
    [-1., -1.],
    [0., -1.],
    [1., -1.],
    [1., 0.],
];
const W: [f64; 9] = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
fn torus_spec(
    axes: [usize; 3],
    ms: i8,
    asign: i8,
    major: f64,
    minor: f64,
) -> NativeRationalRevolveSpec {
    NativeRationalRevolveSpec {
        axes,
        axis_center_mm: [2., -1.],
        axial_center_mm: 3.,
        major_radius_mm: major,
        minor_radius_mm: minor,
        meridian_sign: ms,
        angular_sign: asign,
        position_tolerance_mm: 1e-6,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
fn profile(s: NativeRationalRevolveSpec) -> IsoCurve {
    let mut poles = vec![];
    for xy in Q {
        let mut p = [0.; 3];
        p[s.axes[0]] = s.axis_center_mm[0] + s.major_radius_mm + s.minor_radius_mm * xy[0];
        p[s.axes[1]] = s.axis_center_mm[1];
        p[s.axes[2]] = s.axial_center_mm + s.minor_radius_mm * xy[1] * f64::from(s.meridian_sign);
        poles.push(p);
    }
    IsoCurve::new(
        Axis::new(
            2,
            vec![-3., -3., -3., 0., 0., 5., 5., 7., 7., 11., 11., 11.],
        )
        .unwrap(),
        poles,
        W.to_vec(),
    )
    .unwrap()
}

fn assert_tight(i: MassBounds, v: f64, width: f64) {
    assert!(i.contains(v), "{i:?} excludes {v}");
    assert!(i.width() <= width, "{i:?} too wide");
}
#[test]
fn exact_native_torus_and_cylinders_world_moments() {
    let o = MassPropertiesOptions::default();
    for s in [
        torus_spec([0, 1, 2], 1, 1, 5., 1.5),
        torus_spec([2, 1, 0], -1, -1, 7., 2.),
    ] {
        let c = profile(s);
        let q = revolve_native_closed_rational_meridian(&c, s).unwrap();
        let m = native_torus_mass_properties(&q, s, o).unwrap();
        let r = s.minor_radius_mm;
        let major = s.major_radius_mm;
        let pi = std::f64::consts::PI;
        // Independent volume integration cylindrical coordinates: disk area,
        // disk second moments, and azimuthal mean cos²=1/2.
        let v = 2. * pi * major * (pi * r * r);
        let axial = 2. * pi * (major.powi(3) * pi * r * r + 3. * major * pi * r.powi(4) / 4.);
        let radial = axial / 2. + 2. * pi * major * pi * r.powi(4) / 4.;
        assert_tight(m.volume_mm3, v, 1e-9);
        assert_tight(m.area_mm2, (2. * pi * major) * (2. * pi * r), 1e-9);
        for k in 0..3 {
            assert_tight(
                m.centroid_mm[s.axes[k]],
                if k == 2 {
                    s.axial_center_mm
                } else {
                    s.axis_center_mm[k]
                },
                1e-10,
            );
            assert_tight(
                m.central_inertia_mm5[s.axes[k]][s.axes[k]],
                if k == 2 { axial } else { radial },
                1e-8,
            );
        }
        let mut forged = q.clone();
        forged.certificate.embedded_periodic_surface = false;
        assert_eq!(
            native_torus_mass_properties(&forged, s, o),
            Err(MassPropertiesError::UnsupportedSupport)
        );
        eprintln!("torus axes {:?}: {m:?}", s.axes);
    }
    let a = NativeCylinderSpec {
        center_mm: [3., -2.],
        radius_mm: 3.,
        z_mm: [-1., 4.],
    };
    let b = NativeCylinderSpec {
        radius_mm: 1.25,
        ..a
    };
    let cyl = build_native_cylinder(a, 1e-7).unwrap();
    let tool = build_native_cylinder(b, 1e-7).unwrap();
    let ring = cylinder_boolean(&cyl, &tool, CylinderBooleanOp::Difference, 1e-7).unwrap();
    assert_eq!(ring.shell().genus(), 1);
    for (m, inner) in [
        (native_cylinder_mass_properties(&cyl, o).unwrap(), 0.),
        (
            native_annular_cylinder_mass_properties(&ring, o).unwrap(),
            1.25,
        ),
    ] {
        let p = std::f64::consts::PI;
        let h = 5.;
        let r = 3f64;
        let t: f64 = inner;
        let v = p * h * (r * r - t * t);
        let disk_i = p * (r.powi(4) - t.powi(4)) / 4.;
        assert_tight(m.volume_mm3, v, 1e-9);
        assert_tight(
            m.area_mm2,
            2. * p * (r * r - t * t) + 2. * p * (r + t) * h,
            1e-9,
        );
        assert_tight(
            m.central_inertia_mm5[0][0],
            h * disk_i + v * h * h / 12.,
            1e-8,
        );
        assert_tight(m.central_inertia_mm5[2][2], 2. * h * disk_i, 1e-8);
        for (i, x) in [3., -2., 1.5].into_iter().enumerate() {
            assert_tight(m.centroid_mm[i], x, 1e-10);
        }
        eprintln!("native cylinder inner={inner}: {m:?}");
    }
}
#[test]
fn actual_native_rational_extrusion_green_integrals_and_refusal() {
    let o = RationalExtrusionMassOptions::default();
    for (s, round) in [
        (spec([0, 1, 2], [1, 1], 5.), false),
        (spec([2, 0, 1], [-1, 1], -3.5), true),
    ] {
        let original = if round { rounded(s) } else { ellipse(s) };
        let source = extrude_native_planar_region(&original, s).unwrap();
        let m = native_rational_extrusion_mass_properties(&source, o).unwrap();
        let p = std::f64::consts::PI;
        let h = s.signed_distance_mm.abs();
        let (a, perimeter, xx, yy) = if round {
            // Rounded rectangle: central horizontal bar, side bars, four unit quarter disks.
            let area = 44. + p;
            let xx = 4. * 8f64.powi(3) / 12.
                + 2. * 6f64.powi(3) / 12.
                + 4. * (9. * p / 4. + 2. + p / 16.);
            let yy = 8. * 4f64.powi(3) / 12.
                + 2. * 6. * (4. + 2. + 1. / 3.)
                + 4. * (p + 4. / 3. + p / 16.);
            // x moment: bars decomposition central 8x4 and two 6x1, four quarter disks.
            (area, 20. + 2. * p, xx, yy)
        } else {
            let n = 20000;
            let dt = 2. * p / n as f64;
            let length = (0..n)
                .map(|i| {
                    let t = (i as f64 + 0.5) * dt;
                    (4. * t.sin().powi(2) + 9. * t.cos().powi(2)).sqrt() * dt
                })
                .sum::<f64>();
            (6. * p, length, 6. * p, 13.5 * p)
        };
        assert_tight(m.volume_mm3, a * h, 0.1);
        assert_tight(m.area_mm2, 2. * a + perimeter * h, 0.05);
        let mut center = original.surface().jet_ordered(0., 0., 0).unwrap()[0][0];
        center[s.axes[2]] += s.signed_distance_mm / 2.;
        for (i, x) in center.into_iter().enumerate() {
            assert_tight(m.centroid_mm[i], x, 0.03);
        }
        {
            assert_tight(
                m.central_inertia_mm5[s.axes[0]][s.axes[0]],
                h * yy + a * h.powi(3) / 12.,
                3.,
            );
            assert_tight(
                m.central_inertia_mm5[s.axes[1]][s.axes[1]],
                h * xx + a * h.powi(3) / 12.,
                3.,
            );
            assert_tight(
                m.central_inertia_mm5[s.axes[2]][s.axes[2]],
                h * (xx + yy),
                3.,
            );
        }
        for (i, row) in m.central_inertia_mm5.iter().enumerate() {
            for (j, &moment) in row.iter().enumerate() {
                if i != j {
                    assert_tight(moment, 0., 3.);
                }
            }
        }
        assert!(matches!(
            native_rational_extrusion_mass_properties(
                &source,
                RationalExtrusionMassOptions {
                    area_width_mm2: 1e-9,
                    max_subdivision_depth: 2,
                    ..o
                }
            ),
            Err(MassPropertiesError::AreaTolerance { .. })
        ));
        eprintln!(
            "native extrusion rounded={round}, actual source arcs {}: {m:?}",
            original.loops()[0].len()
        );
    }
}

#[test]
fn sheared_translated_original_rational_profile_has_nonzero_product_inertia() {
    let s = spec([1, 2, 0], [-1, 1], -4.);
    let base = ellipse(s);
    let ring = base.loops()[0]
        .iter()
        .map(|c| {
            UvCurve::new(
                c.axis().clone(),
                c.poles()
                    .iter()
                    .map(|p| [p[0] + 0.5 * p[1] + 0.5, p[1] - 0.5])
                    .collect(),
                c.weights().to_vec(),
            )
            .unwrap()
        })
        .collect();
    let original = FreeTrimRegion::new(plane(s), ring, vec![]).unwrap();
    let source = extrude_native_planar_region(&original, s).unwrap();
    let m =
        native_rational_extrusion_mass_properties(&source, RationalExtrusionMassOptions::default())
            .unwrap();
    let pi = std::f64::consts::PI;
    let h = 4.;
    let area = 6. * pi;
    let xx = 6. * pi + 0.25 * 13.5 * pi;
    let xy = 0.5 * 13.5 * pi;
    let yy = 13.5 * pi;
    let n = 20000;
    let dt = 2. * pi / n as f64;
    let perimeter = (0..n)
        .map(|i| {
            let t = (i as f64 + 0.5) * dt;
            (-2. * t.sin() + 1.5 * t.cos()).hypot(3. * t.cos()) * dt
        })
        .sum::<f64>();
    assert_tight(m.volume_mm3, area * h, 0.1);
    assert_tight(m.area_mm2, 2. * area + h * perimeter, 0.05);
    let mut center = original.surface().jet_ordered(0.5, -0.5, 0).unwrap()[0][0];
    center[s.axes[2]] += s.signed_distance_mm / 2.;
    for (i, v) in center.into_iter().enumerate() {
        assert_tight(m.centroid_mm[i], v, 0.03);
    }
    assert_tight(
        m.central_inertia_mm5[s.axes[0]][s.axes[0]],
        h * yy + area * h.powi(3) / 12.,
        3.,
    );
    assert_tight(
        m.central_inertia_mm5[s.axes[1]][s.axes[1]],
        h * xx + area * h.powi(3) / 12.,
        3.,
    );
    // World U reflection flips product moment sign; inertia uses negative covariance.
    assert_tight(m.central_inertia_mm5[s.axes[0]][s.axes[1]], h * xy, 3.);
    assert!(m.central_inertia_mm5[s.axes[0]][s.axes[1]].lower > 0.);
    assert_tight(
        m.central_inertia_mm5[s.axes[2]][s.axes[2]],
        h * (xx + yy),
        3.,
    );
    eprintln!("asymmetric reflected original profile: {m:?}");
}
