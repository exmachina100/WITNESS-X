use witness_x::{
    shell_boolean::measure_shell,
    solid_fillet::{OrthogonalBoxSolid, SolidFilletError},
};
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn norm(v: [f64; 3]) -> f64 {
    dot(v, v).sqrt()
}
fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    (0..=1000)
        .map(|i| {
            f(i as f64 / 1000.)
                * if i == 0 || i == 1000 {
                    1.
                } else if i % 2 == 0 {
                    2.
                } else {
                    4.
                }
        })
        .sum::<f64>()
        / 3000.
}
#[test]
fn exact_linear_variable_rolling_sphere_envelope_solid() {
    let box_s = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let before = box_s.shell().clone();
    let edge = box_s.shell().faces()[5].arcs[0].edge_id;
    for (reports, radii) in [[1., 4.], [4., 1.]].into_iter().enumerate() {
        let [r0, r1] = radii;
        let a = (r1 - r0) / 40.;
        let out = box_s
            .fillet_linear_rolling_south_top_edge(edge, radii)
            .unwrap();
        let shell = out.shell();
        assert_eq!(box_s.shell(), &before);
        assert!(out.matches_source(&box_s));
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.faces().len(), 7);
        assert_eq!(shell.euler_characteristic(), 2);
        for f in before.faces() {
            let new = shell.faces().iter().find(|g| g.id == f.id).unwrap();
            assert_eq!(f.region.surface(), new.region.surface());
            if [4, 5].contains(&f.id) {
                assert_eq!(new, f);
            }
        }
        let retained = before
            .edges()
            .iter()
            .filter(|e| shell.edges().iter().any(|n| n.id == e.id))
            .count();
        assert_eq!(retained, 7);
        let band = shell.faces().iter().find(|f| f.id == 7).unwrap();
        let mut radius = 0_f64;
        let mut envelope = 0_f64;
        let mut normal = 0_f64;
        let mut contact = 0_f64;
        let w = (2. * (1. + a * a)).sqrt().recip();
        let m = (1. + a * a).sqrt() * std::f64::consts::FRAC_1_SQRT_2;
        assert!((band.region.surface().weights()[3] - m).abs() < 1e-15);
        for i in 0..=20 {
            let t = i as f64 / 20.;
            let x = 40. * t;
            let rx = r0 + a * x;
            for j in 0..=16 {
                let v = j as f64 / 16.;
                let d = (1. - v).powi(2) + 2. * w * v * (1. - v) + v * v;
                let nx = 2. * w * a * v * (1. - v) / d;
                let xc = x - rx * nx / (1. + a * nx);
                let r = r0 + a * xc;
                let center = [xc, r, 20. - r];
                let jet = band.region.surface().jet_ordered(t, v, 1).unwrap();
                let p = jet[0][0];
                let q = std::array::from_fn(|k| p[k] - center[k]);
                assert!((p[0] - x).abs() < 1e-12);
                radius = radius.max((norm(q) - r).abs());
                envelope = envelope.max((dot(q, [1., a, -a]) + r * a).abs());
                let n = cross(jet[1][0], jet[0][1]);
                normal = normal.max(norm(cross(n, q)) / (norm(n) * norm(q)));
                if j == 0 || j == 16 {
                    let face = if j == 0 { 3 } else { 6 };
                    let uv = if j == 0 {
                        [(20. - rx) / 20., t]
                    } else {
                        [t, rx / 30.]
                    };
                    let actual = shell
                        .faces()
                        .iter()
                        .find(|f| f.id == face)
                        .unwrap()
                        .region
                        .surface()
                        .jet_ordered(uv[0], uv[1], 1)
                        .unwrap();
                    contact = contact.max(norm(std::array::from_fn(|k| p[k] - actual[0][0][k])));
                }
                if reports == 0 {
                    println!("ROLLING_P {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
                }
            }
        }
        // Independent quadrature in actual world cap cross-section conic.
        let fun = |v: f64| {
            let d = 1. + 2. * (m - 1.) * v * (1. - v);
            let dd = 2. * (m - 1.) * (1. - 2. * v);
            let y = v * v / d;
            let z = (1. - v).powi(2) / d;
            let dy = (2. * v * d - v * v * dd) / (d * d);
            let dz = (-2. * (1. - v) * d - (1. - v).powi(2) * dd) / (d * d);
            (
                z * dy,
                (dy * dy + dz * dz + a * a * (z * dy - y * dz).powi(2)).sqrt(),
            )
        };
        let k = simpson(|v| fun(v).0);
        let l = simpson(|v| fun(v).1);
        let expected = 24000. - k * 40. * (r0 * r0 + r0 * r1 + r1 * r1) / 3.;
        let expected_area = 5200. - 40. * (r0 + r1) - k * (r0 * r0 + r1 * r1) + 20. * (r0 + r1) * l;
        let mass = measure_shell(shell).unwrap();
        let gap = shell
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0., f64::max);
        assert!((mass.volume_mm3 - expected).abs() < 1e-6);
        assert!((mass.area_mm2 - expected_area).abs() < 1e-5);
        assert!(
            radius < 1e-12 && envelope < 1e-12 && normal < 1e-12 && contact < 1e-12 && gap <= 1e-7
        );
        eprintln!("linear true envelope {r0}->{r1}: V {:.12} A {:.12}; independent {:.12}/{:.12}, sphere {radius:.3e}, envelope {envelope:.3e}, normal {normal:.3e}, contact {contact:.3e}, seam {gap:.3e}, {}F/{}E/{}V",mass.volume_mm3,mass.area_mm2,expected,expected_area,shell.faces().len(),shell.edges().len(),shell.vertex_count());
        if reports == 0 {
            println!(
                "NATIVE_LINEAR_ROLLING {:.17} {:.17}",
                mass.volume_mm3, mass.area_mm2
            );
        }
    }
    assert!(matches!(
        box_s.fillet_linear_rolling_south_top_edge(edge, [1., 21.]),
        Err(SolidFilletError::InvalidInput)
    ));
}
