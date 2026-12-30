//! Regression for exact WITNESS-3DX curved-solid refusal dimensions.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    nurbs::Surface,
    orthogonal::{Box3, OrthogonalSolid},
    sewing::NativeHoledTrimShell,
    shell_boolean::{
        boolean_shells, boolean_shells_flush, measure_shell, NativeSolid, ShellBooleanError,
        ShellBooleanOptions,
    },
    trim::UvCurve,
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

fn add(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k] + b[k])
}
fn scale(a: P, s: f64) -> P {
    a.map(|x| x * s)
}
fn unit(a: P) -> P {
    let n = a[0].hypot(a[1]).hypot(a[2]);
    a.map(|x| x / n)
}
fn round(
    start: P,
    direction: P,
    radii: [f64; 2],
    length: f64,
    factor: f64,
) -> NativeHoledTrimShell {
    let z = unit(direction);
    let h = if z[0].abs() < 0.9 {
        [1., 0., 0.]
    } else {
        [0., 1., 0.]
    };
    let n = unit(z);
    let x = unit(cross(cross(n, h), n));
    let y = cross(z, x);
    let point = |h: f64, uv: [f64; 2]| -> P {
        scale(
            add(
                add(add(start, scale(x, uv[0])), scale(y, uv[1])),
                scale(z, h),
            ),
            factor,
        )
    };
    const RING: [[f64; 2]; 8] = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
    ];
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let mut faces = vec![];
    for q in 0..4 {
        let poles = [0., length]
            .into_iter()
            .zip(radii)
            .flat_map(|(h, r)| (0..3).map(move |k| point(h, RING[(2 * q + k) % 8].map(|x| x * r))))
            .collect();
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            poles,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        let o = outline(&s, &[], &[]);
        faces.push((s, o));
    }
    for (r, h) in radii.into_iter().zip([0., length]) {
        let b = 1.25 * r;
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-b, -b], [b, -b], [-b, b], [b, b]]
                .map(|uv| point(h, uv))
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let o = (0..4)
            .map(|q| {
                let uv = |k: usize| RING[(2 * q + k) % 8].map(|x| 0.5 + 0.4 * x);
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    vec![uv(0), uv(1), uv(2)],
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        faces.push((s, o));
    }
    sew(faces, point(0.5 * length, [0.; 2]))
}
fn app_box(hi: P, factor: f64) -> NativeHoledTrimShell {
    let hi = hi.map(|x| x * factor);
    let a = OrthogonalSolid::from_boxes(&[Box3::new([0.; 3], hi).unwrap()]).unwrap();
    let faces = a
        .faces()
        .iter()
        .map(|f| {
            let s = f.surface().unwrap();
            let o = outline(&s, &[], &[]);
            (s, o)
        })
        .collect();
    sew(faces, hi.map(|x| x * 0.5))
}
fn cone_case(factor: f64) -> (NativeHoledTrimShell, NativeHoledTrimShell) {
    (
        app_box(
            [215.21537295936304, 194.7669868516167, 178.940684177091],
            factor,
        ),
        round(
            [19.46696115195782, 177.4617344153959, 121.87405001755813],
            [0.500899255564867, -0.8506537632081155, 0.11519830343589632],
            [2.3702287369193726, 1.5179860863113963],
            205.2362484362435,
            factor,
        ),
    )
}
fn cylinder_case(factor: f64) -> (NativeHoledTrimShell, NativeHoledTrimShell) {
    (
        app_box(
            [289.878079374189, 118.37096883445784, 97.10752955435024],
            factor,
        ),
        round(
            [277.2097581840488, 29.543940550056305, 96.8194983871023],
            [0.15793091201031095, -0.9918723108934584, 0.7976457514374753],
            [47.08146370575957; 2],
            368.55418068134395,
            factor,
        ),
    )
}
fn result(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
    count: usize,
) -> NativeSolid {
    result_with_options(a, b, op, count, ShellBooleanOptions::default())
}
fn result_with_options(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
    count: usize,
    options: ShellBooleanOptions,
) -> NativeSolid {
    let before = (a.clone(), b.clone());
    let r = boolean_shells_flush(a, b, op, options).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    assert_eq!(before, (a.clone(), b.clone()));
    assert_eq!(r.shells().len(), count);
    for (i, shell) in r.shells().iter().enumerate() {
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(shell.genus(), 0);
        for e in shell.edges() {
            assert!(e.evidence.lift_gap_bound_mm <= options.tolerance_mm);
        }
        for face in shell.faces() {
            let source = r.face_source(i, face.id).unwrap();
            let original = [a, b][source.operand]
                .faces()
                .iter()
                .find(|f| f.id == source.face_id)
                .unwrap();
            assert_eq!(face.region.surface(), original.region.surface());
        }
    }
    r
}

fn reference(r: &NativeSolid, factor: f64, volume: f64, area: f64, label: &str) {
    let actual_volume = r.measure().volume_mm3 / factor.powi(3);
    let actual_area = r.measure().area_mm2 / factor.powi(2);
    println!(
        "{label}: V={actual_volume:.12} A={actual_area:.12} errors={:.3e} mm3 {:.3e} mm2",
        (actual_volume - volume).abs(),
        (actual_area - area).abs()
    );
    // These are operation regressions in the same app-normalized units
    // as the call, not claims about the unscaled kernel's error bound.
    assert!((actual_volume - volume).abs() * factor.powi(3) <= 1e-6);
    assert!((actual_area - area).abs() * factor.powi(2) <= 1e-5);
}

#[test]
fn thin_slanted_cone() {
    let factor = 1. / 256.;
    let (a, b) = cone_case(factor);
    let va = 215.21537295936304 * 194.7669868516167 * 178.940684177091;
    let (r0, r1, l) = (
        2.3702287369193726_f64,
        1.5179860863113963_f64,
        205.2362484362435_f64,
    );
    let vb = PI * l * (r0 * r0 + r0 * r1 + r1 * r1) / 3.;
    let ab = 2.
        * (215.21537295936304 * 194.7669868516167
            + 215.21537295936304 * 178.940684177091
            + 194.7669868516167 * 178.940684177091);
    let aa = PI * (r0 * r0 + r1 * r1 + (r0 + r1) * l.hypot(r0 - r1));
    // Exact rational frustum envelope, including the oblique cut plane:
    // each world coordinate has its full circular range at both ends.
    let z = unit([0.500899255564867, -0.8506537632081155, 0.11519830343589632]);
    let start = [19.46696115195782, 177.4617344153959, 121.87405001755813];
    for (center, r) in [(start, r0), (add(start, scale(z, l)), r1)] {
        for k in 0..3 {
            let extent = r * (1. - z[k] * z[k]).sqrt();
            assert!(center[k] - extent > 1.);
            assert!(
                center[k] + extent < [215.21537295936304, 194.7669868516167, 178.940684177091][k]
            );
        }
    }
    for ((op, n), (v, area)) in [Union, Intersection, Difference]
        .into_iter()
        .zip([1, 1, 2])
        .zip([(va, ab), (vb, aa), (va - vb, ab + aa)])
    {
        let r = result(&a, &b, op, n);
        reference(&r, factor, v, area, &format!("cone {op:?}"));
        assert!((r.measure().volume_mm3 / factor.powi(3) - v).abs() < 1e-5);
        if op == Difference {
            assert_eq!(
                r.shells()
                    .iter()
                    .filter(|s| measure_shell(s).unwrap().volume_mm3 < 0.)
                    .count(),
                1
            );
        }
    }
    let u = result(&b, &a, Union, 1);
    reference(&u, factor, va, ab, "cone swapped union");
    let i = result(&b, &a, Intersection, 1);
    reference(&i, factor, vb, aa, "cone swapped common");
    assert!(result(&b, &a, Difference, 0).shells().is_empty());
}

#[test]
fn oblique_cylinder_crosses_box_edge() {
    let factor = 1. / 512.;
    let (a, b) = cylinder_case(factor);
    // Independent OCCT 7.8.1.1 on the same original analytic solids,
    // adaptive geometry integrals (1e-11), all one valid solid/shell.
    let rows = [
        (Union, 5_873_576.162_328_779, 264_444.080_234_120_83),
        (Intersection, 25_047.236_366_929_537, 6_424.316_114_679_196),
        (Difference, 3_307_017.903_911_825_3, 146_863.786_568_825_83),
    ];
    assert!(matches!(
        boolean_shells(&a, &b, Union, ShellBooleanOptions::default()),
        Err(ShellBooleanError::EdgeMismatch { .. })
    ));
    let values = rows.map(|(op, v, a_ref)| {
        let r = result(&a, &b, op, 1);
        reference(&r, factor, v, a_ref, &format!("cylinder {op:?}"));
        assert!((r.measure().volume_mm3 / factor.powi(3) - v).abs() < 0.02);
        assert!((r.measure().area_mm2 / factor.powi(2) - a_ref).abs() < 0.001);
        r.measure().volume_mm3
    });
    let va = measure_shell(&a).unwrap().volume_mm3;
    let vb = measure_shell(&b).unwrap().volume_mm3;
    println!(
        "identity residuals={} {}",
        (values[0] + values[1] - va - vb).abs(),
        (values[1] + values[2] - va).abs()
    );
    assert!((values[0] + values[1] - va - vb).abs() < 1e-7);
    assert!((values[1] + values[2] - va).abs() < 1e-7);
}

#[test]
fn boxlike_bounds_are_not_a_containment_certificate() {
    let a = block(&UNIT);
    // The curved top at its minimum has z=1.0. This tool lies inside the
    // top's support bounding box but above the actual curved solid.
    let b = boxed(&UNIT, [0.38, 0.38, 1.5], [0.42, 0.42, 1.6]);
    let opt = ShellBooleanOptions::default();
    assert!(boolean_shells_flush(&a, &b, Intersection, opt)
        .unwrap()
        .shells()
        .is_empty());
    let u = boolean_shells_flush(&a, &b, Union, opt).unwrap();
    assert_eq!(u.shells().len(), 2);
    let expected = measure_shell(&a).unwrap().volume_mm3 + 0.04 * 0.04 * 0.1;
    assert!((u.measure().volume_mm3 - expected).abs() < 1e-8);
}

#[test]
fn oblique_cylinder_swapped() {
    let factor = 1. / 512.;
    let (a, b) = cylinder_case(factor);
    for (op, v, area) in [
        (Union, 5_873_576.162_328_779, 264_444.080_234_120_83),
        (Intersection, 25_047.236_366_929_537, 6_424.316_114_679_196),
        (Difference, 2_541_511.022_075_974_4, 124_004.609_779_974_2),
    ] {
        let r = result(&b, &a, op, 1);
        reference(&r, factor, v, area, &format!("swapped cylinder {op:?}"));
        assert!((r.measure().volume_mm3 / factor.powi(3) - v).abs() < 0.02);
        assert!((r.measure().area_mm2 / factor.powi(2) - area).abs() < 0.001);
    }
}

/// The app's precise 0.5*largest sewing allowance divided by the dyadic
/// unit is slightly stricter than the native default for this case.
#[test]
fn oblique_cylinder_actual_app_tolerance() {
    let factor = 1. / 512.;
    let (a, b) = cylinder_case(factor);
    let options = ShellBooleanOptions {
        tolerance_mm: 0.5 * 1e-3 * factor,
        ..ShellBooleanOptions::default()
    };
    for (op, v, area) in [
        (Union, 5_873_576.162_328_779, 264_444.080_234_120_83),
        (Intersection, 25_047.236_366_929_537, 6_424.316_114_679_196),
        (Difference, 3_307_017.903_911_825_3, 146_863.786_568_825_83),
    ] {
        let r = result_with_options(&a, &b, op, 1, options);
        reference(
            &r,
            factor,
            v,
            area,
            &format!("app tolerance cylinder {op:?}"),
        );
        assert!((r.measure().volume_mm3 / factor.powi(3) - v).abs() < 0.02);
        assert!((r.measure().area_mm2 / factor.powi(2) - area).abs() < 0.001);
    }
}
