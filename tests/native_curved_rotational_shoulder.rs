//! A real circular meridian, not another piecewise-linear frustum.
use witness_x::{
    graph_lens::{revolve_native_capped_profile, ProfileRevolveResult, ProfileRevolveSpec},
    nurbs::{Axis, IsoCurve},
    shell_boolean::measure_shell,
    solid_fillet::{fillet_native_circular_meridian_shoulder, RotationalShoulderError},
};
fn spec() -> ProfileRevolveSpec {
    ProfileRevolveSpec {
        axes: [0, 1, 2],
        base_center_mm: [0.; 3],
        position_tolerance_mm: 1e-7,
        jet_tolerance: 1e-8,
        normal_tolerance_deg: 1e-6,
        shape_tolerance_per_mm: 1e-6,
    }
}
fn source(s: ProfileRevolveSpec, scale: f64, weight: f64) -> ProfileRevolveResult {
    source_with_lower(s, scale, weight, 4.)
}
fn source_with_lower(
    s: ProfileRevolveSpec,
    scale: f64,
    weight: f64,
    lower: f64,
) -> ProfileRevolveResult {
    let p = [
        [lower, 0.],
        [(lower + 4.) / 2., 1.5],
        [4., 3.],
        [25. / 7., 25. / 7.],
        [3., 4.],
    ];
    let c = IsoCurve::new(
        Axis::new(2, vec![-2., -2., -2., 1., 1., 5., 5., 5.]).unwrap(),
        p.into_iter()
            .map(|p| {
                let mut q = s.base_center_mm;
                q[s.axes[0]] += p[0] * scale;
                q[s.axes[2]] += p[1] * scale;
                q
            })
            .collect(),
        vec![1., 1., 1., weight, 1.],
    )
    .unwrap();
    revolve_native_capped_profile(&c, s).unwrap()
}
const SHARP: [u64; 4] = [5, 6, 7, 8];
#[test]
fn genuine_sphere_to_cylinder_closed_native_shoulder() {
    let s = spec();
    let source = source(s, 1., 0.98_f64.sqrt());
    let f = fillet_native_circular_meridian_shoulder(&source, s, SHARP, 0.25).unwrap();
    assert!(f.matches_source(&source));
    let shell = f.shell();
    assert_eq!(
        (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            shell.genus(),
            shell.euler_characteristic()
        ),
        (14, 28, 16, 0, 2)
    );
    for old in source.shell().faces() {
        let new = shell.faces().iter().find(|new| new.id == old.id).unwrap();
        assert_eq!(new.region.surface(), old.region.surface());
        if old.id <= 2 {
            assert_eq!(new, old);
        }
    }
    let z = 8.5_f64.sqrt();
    let h = [5. * 3.75 / 4.75, 5. * z / 4.75];
    let expect = [[4., z], h];
    for (a, b) in f.contact_meridians().into_iter().zip(expect) {
        assert!((a[0] - b[0]).hypot(a[1] - b[1]) < 1e-10);
    }
    let theta = z.atan2(3.75);
    // Independently integrate true physical toroidal rolling band, cylinder,
    // and unchanged original sphere segment, not native Green integrator.
    let n = 16384;
    let dt = theta / n as f64;
    let pi = std::f64::consts::PI;
    let (mut v, mut area) = (0., 0.);
    for i in 0..=n {
        let t = i as f64 * dt;
        let w = if i == 0 || i == n {
            1.
        } else if i % 2 == 0 {
            2.
        } else {
            4.
        };
        let r = 3.75 + 0.25 * t.cos();
        v += w * pi * r * r * 0.25 * t.cos();
        area += w * 2. * pi * r * 0.25;
    }
    let sphere_v = pi * (25. * (4. - h[1]) - (64. - h[1].powi(3)) / 3.);
    let sphere_a = 10. * pi * (4. - h[1]);
    let volume = 16. * pi * z + v * dt / 3. + sphere_v;
    let expected_area = 8. * pi * z + area * dt / 3. + sphere_a + 25. * pi;
    let got = measure_shell(shell).unwrap();
    assert!((got.volume_mm3 - volume).abs() < 1e-5);
    assert!((got.area_mm2 - expected_area).abs() < 1e-4);
    assert!(f.max_whole_seam_mm() <= 1e-7 && f.max_measured_g1_angle_deg() <= 1e-6);
    for i in 0..4 {
        let src = source
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == 3 + i)
            .unwrap();
        let blend = shell
            .faces()
            .iter()
            .find(|f| f.id == 11 + i)
            .unwrap()
            .region
            .surface();
        for a in 0..=12 {
            let u = i as f64 + a as f64 / 12.;
            let p = src.region.surface().jet_ordered(u, -2., 0).unwrap()[0][0];
            let center = [p[0] * 3.75 / 4., p[1] * 3.75 / 4., z];
            for b in 0..=12 {
                let q = blend.jet_ordered(u, b as f64 / 12., 0).unwrap()[0][0];
                let d = (q[0] - center[0])
                    .hypot(q[1] - center[1])
                    .hypot(q[2] - center[2]);
                assert!((d - 0.25).abs() < 1e-10);
                assert!(q[0].hypot(q[1]) <= 4. + 1e-10);
                assert!(q[0].hypot(q[1]).hypot(q[2]) <= 5. + 1e-10);
                if a % 4 == 0 && b % 4 == 0 {
                    println!(
                        "CURVED_SHOULDER_P {i} {a} {b} {:.17} {:.17} {:.17}",
                        q[0], q[1], q[2]
                    );
                }
            }
        }
    }
    println!(
        "CURVED_SHOULDER_RESULT {:.17} {:.17}",
        got.volume_mm3, got.area_mm2
    );
}
#[test]
fn perturbed_non_circular_and_collapsed_offset_refuse() {
    let s = spec();
    let p = source(s, 1., 0.98_f64.sqrt());
    assert!(matches!(
        fillet_native_circular_meridian_shoulder(&p, s, SHARP, 5.),
        Err(RotationalShoulderError::InsufficientClearance)
    ));
    let noncircle = source(s, 1., 0.97_f64.sqrt());
    assert!(matches!(
        fillet_native_circular_meridian_shoulder(&noncircle, s, SHARP, 0.25),
        Err(RotationalShoulderError::UnsupportedSource)
    ));
}

#[test]
fn translated_permuted_original_cone_sphere_and_reversed_selection() {
    let mut s = spec();
    s.axes = [2, 0, 1];
    s.base_center_mm = [2., 4., -3.];
    let p = source_with_lower(s, 7., 0.98_f64.sqrt(), 3.);
    let f = fillet_native_circular_meridian_shoulder(&p, s, [8, 7, 6, 5], 1.75).unwrap();
    assert!(f.matches_source(&p));
    let [l, h] = f.contact_meridians();
    let c = f.center_meridian();
    assert!((c[0].hypot(c[1]) - 33.25).abs() < 1e-9);
    assert!((h[0].hypot(h[1]) - 35.).abs() < 1e-9);
    assert!((l[0] - 21. - l[1] / 3.).abs() < 1e-9);
    let out = f.shell();
    assert_eq!(
        (
            out.faces().len(),
            out.edges().len(),
            out.vertex_count(),
            out.genus()
        ),
        (14, 28, 16, 0)
    );
    assert!(f.max_whole_seam_mm() <= 1e-7 && f.max_measured_g1_angle_deg() <= 1e-6);
    for old in p.shell().faces() {
        assert_eq!(
            out.faces()
                .iter()
                .find(|x| x.id == old.id)
                .unwrap()
                .region
                .surface(),
            old.region.surface()
        );
    }
}
#[test]
fn concave_and_wrong_rim_refuse() {
    let s = spec();
    let p = source_with_lower(s, 1., 0.98_f64.sqrt(), 7.);
    assert!(matches!(
        fillet_native_circular_meridian_shoulder(&p, s, SHARP, 0.25),
        Err(RotationalShoulderError::NonConvexOrTangent)
    ));
    assert!(matches!(
        fillet_native_circular_meridian_shoulder(&p, s, [1, 2, 3, 4], 0.25),
        Err(RotationalShoulderError::IncompatibleSelectedRim)
    ));
}
