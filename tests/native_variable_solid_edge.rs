use std::f64::consts::PI;
use witness_x::{
    shell_boolean::measure_shell,
    solid_fillet::{OrthogonalBoxSolid, SolidFilletError},
};
fn law(t: f64) -> f64 {
    1. + 11. * t - 10. * t * t
}
fn norm(v: [f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn simpson(n: usize, f: impl Fn(f64) -> f64) -> f64 {
    (0..=n)
        .map(|i| {
            f(i as f64 / n as f64)
                * if i == 0 || i == n {
                    1.
                } else if i % 2 == 0 {
                    2.
                } else {
                    4.
                }
        })
        .sum::<f64>()
        / (3. * n as f64)
}
#[test]
fn varying_section_radius_closes_actual_selected_box_edge() {
    let s = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let before = s.shell().clone();
    let top = s.shell().faces().iter().find(|f| f.id == 6).unwrap();
    let selected = top.arcs[0].edge_id;
    let result = s
        .fillet_variable_south_top_edge(selected, [1., 4., 2.])
        .unwrap();
    let shell = result.shell();
    assert!(result.matches_source(&s));
    assert_eq!(s.shell(), &before);
    assert_eq!(shell.faces().len(), 7);
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert!(shell.edges().iter().all(|e| e.id != selected));
    for f in s.shell().faces() {
        let g = shell.faces().iter().find(|g| g.id == f.id).unwrap();
        assert_eq!(g.region.surface(), f.region.surface());
        if [4, 5].contains(&f.id) {
            assert_eq!(f, g);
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
    let mut contact = 0_f64;
    let mut normal = 0_f64;
    for i in 0..=40 {
        let t = i as f64 / 40.;
        let r = law(t);
        for j in 0..=20 {
            let v = j as f64 / 20.;
            let jet = band.region.surface().jet_ordered(t, v, 1).unwrap();
            let p = jet[0][0];
            radius = radius.max(((p[1] - r).hypot(p[2] - (20. - r)) - r).abs());
            assert!((p[0] - 40. * t).abs() < 1e-12);
            if j == 0 || j == 20 {
                let original = if j == 0 { 3 } else { 6 };
                let face = shell.faces().iter().find(|f| f.id == original).unwrap();
                let uv = if j == 0 {
                    [(20. - r) / 20., t]
                } else {
                    [t, r / 30.]
                };
                let q = face.region.surface().jet_ordered(uv[0], uv[1], 1).unwrap();
                contact = contact.max(norm(std::array::from_fn(|k| p[k] - q[0][0][k])));
                let a = cross(jet[1][0], jet[0][1]);
                let b = cross(q[1][0], q[0][1]);
                normal = normal.max(norm(cross(a, b)) / (norm(a) * norm(b)));
            }
        }
    }
    for (t, r) in [(0., 1.), (0.5, 4.), (1., 2.)] {
        let p = band.region.surface().jet_ordered(t, 1., 0).unwrap()[0][0];
        assert!((p[1] - r).abs() < 1e-12);
    }
    let m = measure_shell(shell).unwrap();
    println!(
        "NATIVE_VARIABLE_SOLID {:.17} {:.17}",
        m.volume_mm3, m.area_mm2
    );
    // Exact integral of (1+11t-10t²)²: 32/3.
    let integral_square = 32. / 3.;
    let v = 24000. - (1. - PI / 4.) * 40. * integral_square;
    // Independent Simpson quadrature over physical angle, not native UV.
    let round_area = 40.
        * simpson(400, |t| {
            law(t) * PI / 2.
                * simpson(400, |q| {
                    let theta = q * PI / 2.;
                    let d = (11. - 20. * t) / 40.;
                    (1. + d * d * (theta.sin() + theta.cos() - 1.).powi(2)).sqrt()
                })
        });
    let exact_area =
        5200. - 2. * 40. * (1. + 11. / 2. - 10. / 3.) - (1. - PI / 4.) * 5. + round_area;
    let gap = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    eprintln!("native {:.12} mm3 {:.12} mm2, independent {v:.12}/{exact_area:.12}, radius {radius:.3e}, contact {contact:.3e}, G1 {normal:.3e}, whole seam {gap:.3e}, {}F/{}E/{}V",m.volume_mm3,m.area_mm2,shell.faces().len(),shell.edges().len(),shell.vertex_count());
    assert!((m.volume_mm3 - v).abs() < 1e-6);
    assert!((m.area_mm2 - exact_area).abs() < 1e-5);
    assert!(radius < 1e-12 && contact < 1e-12 && normal < 1e-12 && gap <= 1e-7);
    assert!(matches!(
        s.fillet_variable_south_top_edge(top.arcs[1].edge_id, [1., 4., 2.]),
        Err(SolidFilletError::InvalidInput)
    ));
    assert!(matches!(
        s.fillet_variable_south_top_edge(selected, [1., 15., 2.]),
        Err(SolidFilletError::InvalidInput)
    ));
}
