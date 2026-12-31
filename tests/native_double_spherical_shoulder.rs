//! Both original adjacent supports are nonlinear rational spherical charts.
use witness_x::{
    graph_lens::{revolve_native_capped_profile, ProfileRevolveResult, ProfileRevolveSpec},
    nurbs::{Axis, IsoCurve},
    shell_boolean::measure_shell,
    solid_fillet::{fillet_native_double_spherical_shoulder, RotationalShoulderError},
};
const SHARP: [u64; 4] = [5, 6, 7, 8];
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
fn original(
    s: ProfileRevolveSpec,
    mut p: [[f64; 2]; 5],
    mut w: [f64; 5],
    mirror: bool,
) -> ProfileRevolveResult {
    if mirror {
        p.reverse();
        w.reverse();
        for q in &mut p {
            q[1] = -q[1];
        }
    }
    let c = IsoCurve::new(
        Axis::new(2, vec![-2., -2., -2., 1., 1., 5., 5., 5.]).unwrap(),
        p.into_iter()
            .map(|q| {
                let mut x = [0.; 3];
                x[s.axes[0]] = q[0];
                x[s.axes[2]] = q[1];
                x
            })
            .collect(),
        w.to_vec(),
    )
    .unwrap();
    revolve_native_capped_profile(&c, s).unwrap()
}
const P: [[f64; 2]; 5] = [
    [3.2, 0.6],
    [4., 5. / 3.],
    [4., 3.],
    [25. / 7., 25. / 7.],
    [3., 4.],
];
fn weights() -> [f64; 5] {
    [1., 0.9_f64.sqrt(), 1., 0.98_f64.sqrt(), 1.]
}
#[test]
fn actual_two_spherical_originals_and_mirrored_closed_rolling_solid() {
    let rho = 0.25;
    let z = 17.5 / 6.;
    let r = (4.75_f64.powi(2) - z * z).sqrt();
    let l = [4. * r / 3.75, 3. + 4. * (z - 3.) / 3.75];
    let h = [5. * r / 4.75, 5. * z / 4.75];
    let t0 = (z - 3.).atan2(r);
    let t1 = z.atan2(r);
    let dt = (t1 - t0) / 16384.;
    let pi = std::f64::consts::PI;
    let (mut bandv, mut banda) = (0., 0.);
    for i in 0..=16384 {
        let t = t0 + i as f64 * dt;
        let w = if i == 0 || i == 16384 {
            1.
        } else if i % 2 == 0 {
            2.
        } else {
            4.
        };
        let q = r + rho * t.cos();
        bandv += w * pi * q * q * rho * t.cos();
        banda += w * 2. * pi * q * rho;
    }
    let sv = |rr: f64, c: f64, a: f64, b: f64| {
        pi * (rr * rr * (b - a) - ((b - c).powi(3) - (a - c).powi(3)) / 3.)
    };
    let expected_v = sv(4., 3., 0.6, l[1]) + sv(5., 0., h[1], 4.) + bandv * dt / 3.;
    let expected_a = 8. * pi * (l[1] - 0.6)
        + 10. * pi * (4. - h[1])
        + banda * dt / 3.
        + pi * (3.2_f64.powi(2) + 9.);
    for mirror in [false, true] {
        let mut s = spec();
        if mirror {
            s.axes = [2, 0, 1];
        }
        let src = original(s, P, weights(), mirror);
        let saved = src.clone();
        let selected = if mirror { [8, 7, 6, 5] } else { SHARP };
        let f = fillet_native_double_spherical_shoulder(&src, s, selected, rho).unwrap();
        assert_eq!(src, saved);
        assert!(f.matches_source(&src));
        let out = f.shell();
        assert_eq!(
            (
                out.faces().len(),
                out.edges().len(),
                out.vertex_count(),
                out.genus(),
                out.euler_characteristic()
            ),
            (14, 28, 16, 0, 2)
        );
        for old in src.shell().faces() {
            let got = out.faces().iter().find(|x| x.id == old.id).unwrap();
            assert_eq!(got.region.surface(), old.region.surface());
            if old.id <= 2 {
                assert_eq!(got, old);
            }
        }
        for e in src.shell().edges() {
            assert_eq!(
                out.edges().iter().any(|x| x.id == e.id),
                !SHARP.contains(&e.id)
            );
        }
        let c = f.center_meridian();
        assert!((c[0] - r).abs() < 1e-10 && (c[1] - if mirror { -z } else { z }).abs() < 1e-10);
        let contacts = if mirror {
            [[h[0], -h[1]], [l[0], -l[1]]]
        } else {
            [l, h]
        };
        for (a, b) in f.contact_meridians().into_iter().zip(contacts) {
            assert!((a[0] - b[0]).hypot(a[1] - b[1]) < 1e-10);
        }
        let got = measure_shell(out).unwrap();
        assert!(
            (got.volume_mm3 - expected_v).abs() < 1e-5 && (got.area_mm2 - expected_a).abs() < 1e-4
        );
        assert!(
            f.max_whole_seam_mm() <= 1e-7
                && f.max_measured_g1_angle_deg() <= 1e-6
                && f.minimum_projected_normal() > 0.
        );
        // Actual stored rolling sphere envelope over both original supports.
        for i in 0..4 {
            let blend = out
                .faces()
                .iter()
                .find(|x| x.id == 11 + i)
                .unwrap()
                .region
                .surface();
            let old = src
                .shell()
                .faces()
                .iter()
                .find(|x| x.id == 3 + i)
                .unwrap()
                .region
                .surface();
            for a in 0..=12 {
                let u = i as f64 + a as f64 / 12.;
                let q = old.jet_ordered(u, -2., 0).unwrap()[0][0];
                let start_r = q[s.axes[0]].hypot(q[s.axes[1]]);
                let mut center = [0.; 3];
                center[s.axes[0]] = q[s.axes[0]] * r / start_r;
                center[s.axes[1]] = q[s.axes[1]] * r / start_r;
                center[s.axes[2]] = c[1];
                for b in 0..=12 {
                    let jet = blend.jet_ordered(u, b as f64 / 12., 1).unwrap();
                    let q = jet[0][0];
                    let delta: [f64; 3] = std::array::from_fn(|k| q[k] - center[k]);
                    assert!((delta[0].hypot(delta[1]).hypot(delta[2]) - rho).abs() < 1e-9);
                    let rad = q[s.axes[0]].hypot(q[s.axes[1]]);
                    let z = if mirror { -q[s.axes[2]] } else { q[s.axes[2]] };
                    assert!(rad.hypot(z - 3.) <= 4. + 1e-9 && rad.hypot(z) <= 5. + 1e-9);
                    if !mirror && a % 4 == 0 && b % 4 == 0 {
                        println!(
                            "DOUBLE_SPHERE_P {i} {a} {b} {:.17} {:.17} {:.17}",
                            q[0], q[1], q[2]
                        );
                    }
                }
            }
        }
        if !mirror {
            println!(
                "DOUBLE_SPHERE_RESULT {:.17} {:.17}",
                got.volume_mm3, got.area_mm2
            );
        }
    }
}
#[test]
fn noncircular_concentric_collapsed_and_wrong_selection_refuse() {
    let s = spec();
    let src = original(s, P, weights(), false);
    assert!(matches!(
        fillet_native_double_spherical_shoulder(&src, s, SHARP, 4.),
        Err(RotationalShoulderError::InsufficientClearance)
    ));
    assert!(matches!(
        fillet_native_double_spherical_shoulder(&src, s, [1, 2, 3, 4], 0.25),
        Err(RotationalShoulderError::IncompatibleSelectedRim)
    ));
    let mut w = weights();
    w[1] = 0.89_f64.sqrt();
    assert!(matches!(
        fillet_native_double_spherical_shoulder(&original(s, P, w, false), s, SHARP, 0.25),
        Err(RotationalShoulderError::UnsupportedSource)
    ));
    let concentric = [
        [5., 0.],
        [5., 5. / 3.],
        [4., 3.],
        [25. / 7., 25. / 7.],
        [3., 4.],
    ];
    assert!(matches!(
        fillet_native_double_spherical_shoulder(
            &original(s, concentric, weights(), false),
            s,
            SHARP,
            0.25
        ),
        Err(RotationalShoulderError::NonConvexOrTangent)
    ));
}
