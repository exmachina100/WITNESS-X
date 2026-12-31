//! Actual native convex two-span meridian shoulder: both neighbors are
//! original curved rotational supports, not a planar cylinder rim proxy.
use witness_x::{
    graph_lens::{revolve_native_capped_profile, ProfileRevolveResult, ProfileRevolveSpec},
    nurbs::{Axis, IsoCurve},
    shell_boolean::measure_shell,
    solid_fillet::{fillet_native_rotational_shoulder, RotationalShoulderError},
};
const SHARP: [u64; 4] = [5, 6, 7, 8];

fn spec(axes: [usize; 3], center: [f64; 3]) -> ProfileRevolveSpec {
    ProfileRevolveSpec {
        axes,
        base_center_mm: center,
        position_tolerance_mm: 1e-7,
        jet_tolerance: 1e-8,
        normal_tolerance_deg: 1e-6,
        shape_tolerance_per_mm: 1e-6,
    }
}
fn source(p: [[f64; 2]; 3], s: ProfileRevolveSpec) -> ProfileRevolveResult {
    let c = IsoCurve::new(
        Axis::new(1, vec![-2., -2., 1., 5., 5.]).unwrap(),
        p.into_iter()
            .map(|p| {
                let mut x = s.base_center_mm;
                x[s.axes[0]] += p[0];
                x[s.axes[2]] += p[1];
                x
            })
            .collect(),
        vec![1.; 3],
    )
    .unwrap();
    revolve_native_capped_profile(&c, s).unwrap()
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter().zip(b).map(|(a, b)| a * b).sum()
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn world(s: ProfileRevolveSpec, r: f64, z: f64, direction: [f64; 2]) -> [f64; 3] {
    let mut x = s.base_center_mm;
    x[s.axes[0]] += r * direction[0];
    x[s.axes[1]] += r * direction[1];
    x[s.axes[2]] += z;
    x
}

// Independent adaptive-free high-resolution Simpson physical meridian
// integration, not the native surface Green integrator or API certificate.
fn independent_mass(p: [[f64; 2]; 3], r: f64) -> (f64, f64, [f64; 2], [[f64; 2]; 2]) {
    let [a, b, c] = p;
    let m0 = (b[0] - a[0]) / (b[1] - a[1]);
    let m1 = (c[0] - b[0]) / (c[1] - b[1]);
    let t0 = (-m0).atan();
    let t1 = (-m1).atan();
    // Solve intersection of two inward offset lines independently through
    // scalar normal equations, not the operator's normal-sum formula.
    let k0 = b[0] - m0 * b[1] - r * (1. + m0 * m0).sqrt();
    let k1 = b[0] - m1 * b[1] - r * (1. + m1 * m1).sqrt();
    let z = (k1 - k0) / (m0 - m1);
    let rc = k0 + m0 * z;
    let l = [rc + r * t0.cos(), z + r * t0.sin()];
    let h = [rc + r * t1.cos(), z + r * t1.sin()];
    let pi = std::f64::consts::PI;
    let volume_linear = |x: [f64; 2], y: [f64; 2]| {
        pi * (y[1] - x[1]) * (x[0] * x[0] + x[0] * y[0] + y[0] * y[0]) / 3.
    };
    let area_linear =
        |x: [f64; 2], y: [f64; 2]| pi * (x[0] + y[0]) * (y[0] - x[0]).hypot(y[1] - x[1]);
    let n = 16384;
    let d = (t1 - t0) / n as f64;
    let (mut v, mut area) = (0., 0.);
    for i in 0..=n {
        let theta = t0 + i as f64 * d;
        let w = if i == 0 || i == n {
            1.
        } else if i % 2 == 0 {
            2.
        } else {
            4.
        };
        let rho = rc + r * theta.cos();
        v += w * pi * r * rho * rho * theta.cos();
        area += w * 2. * pi * r * rho;
    }
    (
        volume_linear(a, l) + volume_linear(h, c) + v * d / 3.,
        area_linear(a, l) + area_linear(h, c) + area * d / 3. + pi * (a[0] * a[0] + c[0] * c[0]),
        [rc, z],
        [l, h],
    )
}

fn check(case: &str, p: [[f64; 2]; 3], s: ProfileRevolveSpec, r: f64) -> (f64, f64) {
    let original = source(p, s);
    let snapshot = original.clone();
    assert_eq!(
        (
            original.shell().faces().len(),
            original.shell().edges().len(),
            original.shell().vertex_count()
        ),
        (10, 20, 12)
    );
    let selected = if case == "mirror" {
        [8, 7, 6, 5]
    } else {
        SHARP
    };
    let f = fillet_native_rotational_shoulder(&original, s, selected, r).unwrap();
    assert!(f.matches_source(&original));
    assert_eq!(original, snapshot);
    let output = f.shell();
    assert_eq!(
        (
            output.faces().len(),
            output.edges().len(),
            output.vertex_count(),
            output.genus(),
            output.euler_characteristic()
        ),
        (14, 28, 16, 0, 2)
    );
    for old in original.shell().faces() {
        let actual = output.faces().iter().find(|x| x.id == old.id).unwrap();
        assert_eq!(actual.region.surface(), old.region.surface());
        if old.id <= 2 {
            assert_eq!(actual, old);
        }
    }
    for e in original.shell().edges() {
        assert_eq!(
            output.edges().iter().any(|x| x.id == e.id),
            !SHARP.contains(&e.id)
        );
    }
    assert!(output.faces().iter().all(|f| f
        .arcs
        .iter()
        .flat_map(|a| a.vertices)
        .all(|v| !(5..=8).contains(&v))));
    let (volume, area, center, contacts) = independent_mass(p, r);
    let measure = measure_shell(output).unwrap();
    assert!(
        (measure.volume_mm3 - volume).abs() < 1e-5,
        "{case:?} volume {} expected {volume}",
        measure.volume_mm3
    );
    assert!((measure.area_mm2 - area).abs() < 1e-4);
    assert!(f.minimum_projected_normal() > 0.);
    assert!(f.max_whole_seam_mm() <= 1e-7);
    assert!(f.max_measured_g1_angle_deg() <= 1e-6);
    println!(
        "ROT_SHOULDER_PROOF {case} projected_normal_lower {:.17e} original_G1_angle_deg {:.17e}",
        f.minimum_projected_normal(),
        f.max_measured_g1_angle_deg()
    );
    // Independent physical world section, tangent-plane envelope and full
    // contact station checks against the original curved support charts.
    let mut max_radius = 0_f64;
    let mut max_envelope = 0_f64;
    let mut max_normal = 0_f64;
    let mut max_contact = 0_f64;
    for i in 0..4 {
        let l = original
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == 3 + i)
            .unwrap();
        let h = original
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == 7 + i)
            .unwrap();
        let blend = output.faces().iter().find(|f| f.id == 11 + i).unwrap();
        let q = blend.region.surface();
        let (u, v) = q.axes();
        let [ul, uh] = u.domain();
        let [vl, vh] = v.domain();
        for a in 0..=12 {
            let t = ul + (uh - ul) * a as f64 / 12.;
            let old = l
                .region
                .surface()
                .jet_ordered(t, l.region.surface().axes().1.domain()[0], 0)
                .unwrap()[0][0];
            let d = [
                (old[s.axes[0]] - s.base_center_mm[s.axes[0]]) / p[0][0],
                (old[s.axes[1]] - s.base_center_mm[s.axes[1]]) / p[0][0],
            ];
            let c = world(s, center[0], center[1], d);
            let mut tangent = [0.; 3];
            tangent[s.axes[0]] = -d[1];
            tangent[s.axes[1]] = d[0];
            for b in 0..=12 {
                let t2 = vl + (vh - vl) * b as f64 / 12.;
                let jets = q.jet_ordered(t, t2, 1).unwrap();
                let x = jets[0][0];
                let delta = std::array::from_fn(|k| x[k] - c[k]);
                max_radius = max_radius.max((gap(x, c) - r).abs());
                max_envelope = max_envelope.max(dot(delta, tangent).abs());
                let n = cross(jets[1][0], jets[0][1]);
                let radial = cross(n, delta);
                max_normal = max_normal.max(dot(radial, radial).sqrt() / (dot(n, n).sqrt() * r));
                if b == 0 || b == 12 {
                    let j = usize::from(b == 12);
                    let old = if j == 0 { l } else { h };
                    let z0 = p[j][1];
                    let z1 = p[j + 1][1];
                    let [lo, hi] = old.region.surface().axes().1.domain();
                    let v = lo + (hi - lo) * (contacts[j][1] - z0) / (z1 - z0);
                    let y = old.region.surface().jet_ordered(t, v, 1).unwrap();
                    max_contact = max_contact.max(gap(x, y[0][0]));
                    let normal = cross(y[1][0], y[0][1]);
                    let angle = cross(n, normal);
                    max_normal = max_normal
                        .max(dot(angle, angle).sqrt() / (dot(n, n) * dot(normal, normal)).sqrt());
                    assert!(dot(n, normal) > 0.);
                }
                // Interior point satisfies both original convex halfplanes.
                let z = x[s.axes[2]] - s.base_center_mm[s.axes[2]];
                let rho = (x[s.axes[0]] - s.base_center_mm[s.axes[0]])
                    .hypot(x[s.axes[1]] - s.base_center_mm[s.axes[1]]);
                for j in 0..2 {
                    let m = (p[j + 1][0] - p[j][0]) / (p[j + 1][1] - p[j][1]);
                    assert!(rho <= p[j][0] + m * (z - p[j][1]) + 1e-10);
                }
                if a % 4 == 0 && b % 4 == 0 {
                    println!(
                        "ROT_SHOULDER_P {case} {i} {a} {b} {:.17} {:.17} {:.17}",
                        x[0], x[1], x[2]
                    );
                }
            }
        }
    }
    assert!(max_radius < 1e-9 && max_envelope < 1e-9 && max_normal < 1e-9 && max_contact < 1e-9);
    println!("ROT_SHOULDER_RESULT {case} {} {} {} {} {} {} {} {} {} {} {} {} {} {:.17} {:.17} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
        s.axes[0],s.axes[1],s.axes[2],s.base_center_mm[0],s.base_center_mm[1],s.base_center_mm[2],p[0][0],p[0][1],p[1][0],p[1][1],p[2][0],p[2][1],r,measure.volume_mm3,measure.area_mm2,max_radius,max_envelope,max_normal,max_contact,f.max_whole_seam_mm());
    (measure.volume_mm3, measure.area_mm2)
}

#[test]
fn actual_cylinder_cone_mirrored_and_cone_cone_rolling_shoulders() {
    let a = check(
        "cylcone",
        [[6., 0.], [6., 8.], [3., 14.]],
        spec([0, 1, 2], [0., 0., 0.]),
        0.5,
    );
    // Mirror meridian turning law and use translated permuted native axes.
    let b = check(
        "mirror",
        [[3., 0.], [6., 6.], [6., 14.]],
        spec([1, 2, 0], [10., 20., 30.]),
        0.5,
    );
    assert!((a.0 - b.0).abs() < 1e-8 && (a.1 - b.1).abs() < 1e-8);
    check(
        "conecone",
        [[4., 0.], [7., 6.], [5., 14.]],
        spec([2, 1, 0], [-3., 4., 2.]),
        0.6,
    );
}
#[test]
fn invalid_selected_rim_concave_tangent_or_collapsed_refuse() {
    let s = spec([0, 1, 2], [0., 0., 0.]);
    let p = source([[6., 0.], [6., 8.], [3., 14.]], s);
    for selected in [[1, 2, 3, 4], [5, 5, 7, 8]] {
        assert!(matches!(
            fillet_native_rotational_shoulder(&p, s, selected, 0.5),
            Err(RotationalShoulderError::IncompatibleSelectedRim)
        ));
    }
    for bad in [0., -1., 1e-5, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            fillet_native_rotational_shoulder(&p, s, SHARP, bad),
            Err(RotationalShoulderError::InvalidInput)
        ));
    }
    assert!(matches!(
        fillet_native_rotational_shoulder(&p, s, SHARP, 100.),
        Err(RotationalShoulderError::InsufficientClearance)
    ));
    for q in [
        [[6., 0.], [4., 6.], [6., 12.]],
        [[4., 0.], [6., 6.], [8., 12.]],
    ] {
        assert!(matches!(
            fillet_native_rotational_shoulder(&source(q, s), s, SHARP, 0.5),
            Err(RotationalShoulderError::NonConvexOrTangent)
        ));
    }
    let nonlinear = IsoCurve::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        vec![[4., 0., 0.], [6., 0., 5.], [5., 0., 12.]],
        vec![1.; 3],
    )
    .unwrap();
    let nonlinear = revolve_native_capped_profile(&nonlinear, s).unwrap();
    assert!(matches!(
        fillet_native_rotational_shoulder(&nonlinear, s, SHARP, 0.5),
        Err(RotationalShoulderError::UnsupportedSource)
    ));
    let mut altered = p.clone();
    altered.original_profile = source([[6., 0.], [5., 8.], [3., 14.]], s).original_profile;
    assert!(matches!(
        fillet_native_rotational_shoulder(&altered, s, SHARP, 0.5),
        Err(RotationalShoulderError::UnsupportedSource)
    ));
    let mut altered = p.clone();
    altered.face_sources[0].face_id = 999;
    assert!(matches!(
        fillet_native_rotational_shoulder(&altered, s, SHARP, 0.5),
        Err(RotationalShoulderError::UnsupportedSource)
    ));
}
