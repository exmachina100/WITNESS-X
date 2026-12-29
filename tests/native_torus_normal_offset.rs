use witness_x::{
    graph_lens::{
        offset_native_torus_normal, revolve_native_closed_rational_meridian,
        thicken_native_torus_layer, NativeRationalRevolveSpec, TorusLayerSpec,
        TorusNormalOffsetError, TorusNormalOffsetSpec,
    },
    nurbs::{Axis, IsoCurve},
    Point,
};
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
fn source(
    axes: [usize; 3],
    sign: i8,
    major: f64,
    r: f64,
) -> (
    witness_x::graph_lens::NativeRationalRevolve,
    NativeRationalRevolveSpec,
) {
    let spec = NativeRationalRevolveSpec {
        axes,
        axis_center_mm: [2., -1.],
        axial_center_mm: 3.,
        major_radius_mm: major,
        minor_radius_mm: r,
        meridian_sign: sign,
        angular_sign: sign,
        position_tolerance_mm: 1e-6,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    };
    let p = Q
        .into_iter()
        .map(|q| {
            let mut p = [0.; 3];
            p[axes[0]] = 2. + major + r * q[0];
            p[axes[1]] = -1.;
            p[axes[2]] = 3. + r * q[1] * f64::from(sign);
            p
        })
        .collect();
    let c = IsoCurve::new(
        Axis::new(
            2,
            vec![-3., -3., -3., 0., 0., 5., 5., 7., 7., 11., 11., 11.],
        )
        .unwrap(),
        p,
        W.to_vec(),
    )
    .unwrap();
    (
        revolve_native_closed_rational_meridian(&c, spec).unwrap(),
        spec,
    )
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: Point) -> f64 {
    a.into_iter().fold(0.0_f64, f64::hypot)
}
fn spec(d: f64) -> TorusNormalOffsetSpec {
    TorusNormalOffsetSpec {
        signed_distance_mm: d,
        position_tolerance_mm: 1e-8,
        normal_tolerance_deg: 1e-7,
    }
}
#[test]
fn genuine_original_normal_offset_closed_periodic_torus_and_nested_layer() {
    for (axes, sign, major, r, d) in [([0, 1, 2], 1, 5., 1.5, 0.5), ([2, 1, 0], -1, 7., 2., -0.25)]
    {
        let (original, source_spec) = source(axes, sign, major, r);
        let immutable = original.clone();
        let q = offset_native_torus_normal(&original, source_spec, spec(d)).unwrap();
        assert_eq!(original, immutable);
        assert_eq!(q.original, original);
        assert_eq!(q.offset_spec.minor_radius_mm, r + d);
        assert_eq!(q.offset.shell.edges().len(), 32);
        assert_eq!(q.offset.shell.genus(), 1);
        assert_eq!(q.offset.face_sources, original.face_sources);
        let mut gap = 0.0_f64;
        let mut signed = 0.0_f64;
        for (a, b) in original.shell.faces().iter().zip(q.offset.shell.faces()) {
            assert_eq!(a.arcs, b.arcs);
            assert_eq!(a.region.surface().axes(), b.region.surface().axes());
            let x = a.region.surface();
            let y = b.region.surface();
            for i in 0..11 {
                let [lo, hi] = x.axes().0.domain();
                let u = lo + (hi - lo) * (i as f64 + 0.373) / 11.;
                for j in 0..9 {
                    let [lo, hi] = x.axes().1.domain();
                    let v = lo + (hi - lo) * (j as f64 + 0.293) / 9.;
                    let p = x.jet_ordered(u, v, 1).unwrap();
                    let t = y.jet_ordered(u, v, 0).unwrap()[0][0];
                    let n = cross(p[1][0], p[0][1]);
                    let n = n.map(|v| v / norm(n) * if a.reversed { -1. } else { 1. });
                    let diff: Point = std::array::from_fn(|k| t[k] - p[0][0][k]);
                    gap = gap.max(norm(std::array::from_fn(|k| diff[k] - d * n[k])));
                    signed =
                        signed.max((diff.iter().zip(n).map(|(a, b)| a * b).sum::<f64>() - d).abs());
                }
            }
        }
        assert!(gap < 1e-10 && signed < 1e-10 && q.evidence.max_outward_normal_angle_deg < 1e-8);
        eprintln!("true normal native torus R={major} r={r} d={d}: 1584 independent original positions gap {gap:.6e} mm signed {signed:.6e}, {} native evidence stations normal {:.6e} deg, same sewn periodic topology",q.evidence.stations,q.evidence.max_outward_normal_angle_deg);
    }
    let (original, source_spec) = source([0, 1, 2], 1, 5., 1.5);
    let layer = thicken_native_torus_layer(
        &original,
        source_spec,
        TorusLayerSpec {
            inner_distance_mm: -0.25,
            outer_distance_mm: 0.5,
            position_tolerance_mm: 1e-8,
            normal_tolerance_deg: 1e-7,
        },
    )
    .unwrap();
    assert!(layer.enclosure_verified());
    assert_eq!(layer.signed_thickness_mm, 0.75);
    assert_eq!(layer.inner_material_shell.genus(), 1);
    assert_eq!(layer.outer_material_shell().genus(), 1);
    for (a, b) in layer
        .inner_material_shell
        .faces()
        .iter()
        .zip(layer.inner.offset.shell.faces())
    {
        assert_ne!(a.reversed, b.reversed);
        assert_eq!(a.region, b.region);
    }
    let true_volume = 2. * std::f64::consts::PI.powi(2) * 5. * (4. - 1.5625);
    let vol = layer.volume_bounds_mm3();
    assert!(vol[0] <= true_volume && true_volume <= vol[1]);
    assert!(layer.max_thickness_position_gap_mm < 1e-10);
    eprintln!("two actual nested native closed torus shells, thickness .75, {} actual thickness positions gap {:.6e} mm, analytic volume {true_volume:.12} within {vol:?}",layer.independent_thickness_stations,layer.max_thickness_position_gap_mm);
}
#[test]
fn collapse_horn_spindle_wrong_source_and_inverted_layer_refuse() {
    let (original, s) = source([0, 1, 2], 1, 5., 1.5);
    assert!(matches!(
        offset_native_torus_normal(&original, s, spec(-1.5)),
        Err(TorusNormalOffsetError::MinorRadiusCollapse { .. })
    ));
    assert!(matches!(
        offset_native_torus_normal(&original, s, spec(3.5)),
        Err(TorusNormalOffsetError::HornOrSpindle { .. })
    ));
    let mut wrong = original.clone();
    wrong.angular_wrap_edges[0] = 999;
    assert!(matches!(
        offset_native_torus_normal(&wrong, s, spec(0.5)),
        Err(TorusNormalOffsetError::SourceMismatch)
    ));
    assert!(matches!(
        thicken_native_torus_layer(
            &original,
            s,
            TorusLayerSpec {
                inner_distance_mm: 1.,
                outer_distance_mm: 0.,
                position_tolerance_mm: 1e-8,
                normal_tolerance_deg: 1e-7
            }
        ),
        Err(TorusNormalOffsetError::InvalidLayerOrder)
    ));
}
