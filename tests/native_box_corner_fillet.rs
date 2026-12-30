use witness_x::{
    shell_boolean::measure_shell, solid_fillet::OrthogonalBoxSolid, trim::TrimLocation,
};

#[test]
fn all_edges_and_trihedral_corners_round_to_one_valid_solid() {
    let min = [-1.2, 0.6, -0.4];
    let max = [2.8, 3.6, 1.8];
    let radius = 0.31;
    let source = OrthogonalBoxSolid::new(min, max).unwrap();
    let original = source.shell().faces().to_vec();
    let rounded = source.fillet_all_edges(radius).unwrap();
    assert!(rounded.matches_source(&source));
    assert_eq!(source.shell().faces(), original);
    let shell = rounded.shell();
    assert_eq!(shell.faces().len(), 26);
    assert_eq!(shell.edges().len(), 56);
    assert_eq!(shell.vertex_count(), 32);
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    for f in &original {
        let target = &shell.faces()[(f.id - 1) as usize];
        assert_eq!(f.id, target.id);
        assert_eq!(f.region.surface(), target.region.surface());
        assert_eq!(
            target.region.classify([0.01, 0.5]).unwrap(),
            TrimLocation::Outside
        );
        assert_eq!(
            target.region.classify([0.5, 0.5]).unwrap(),
            TrimLocation::Inside
        );
    }
    let pi = std::f64::consts::PI;
    let [a, b, c] = std::array::from_fn(|i| max[i] - min[i] - 2. * radius);
    let volume = a * b * c
        + 2. * radius * (a * b + a * c + b * c)
        + pi * radius * radius * (a + b + c)
        + 4. * pi * radius.powi(3) / 3.;
    let area =
        2. * (a * b + a * c + b * c) + 2. * pi * radius * (a + b + c) + 4. * pi * radius * radius;
    let m = measure_shell(shell).unwrap();
    assert!((m.volume_mm3 - volume).abs() < 1e-6);
    assert!((m.area_mm2 - area).abs() < 1e-6);
    let worst = shell
        .edges()
        .iter()
        .map(|e| {
            assert_eq!(
                e.uses[0].vertices,
                [e.uses[1].vertices[1], e.uses[1].vertices[0]]
            );
            assert!(e.uses[0].vertices.iter().all(|&v| v > 8));
            e.evidence.lift_gap_bound_mm
        })
        .fold(0_f64, f64::max);
    assert!(worst <= 1e-7);
    use std::fmt::Write;
    let mut evidence = String::new();
    writeln!(
        &mut evidence,
        "{} {} {} {} {} {} {radius} {} {}",
        min[0], min[1], min[2], max[0], max[1], max[2], m.volume_mm3, m.area_mm2
    )
    .unwrap();
    let mut max_point_error = 0_f64;
    let mut max_normal_error = 0_f64;
    for face in shell.faces().iter().filter(|f| f.id >= 7) {
        for u in 0..=10 {
            for v in 0..=10 {
                let u = u as f64 / 10.;
                let v = v as f64 / 10.;
                if face.id >= 19 && u * u + v * v > 1. {
                    continue;
                }
                let jet = face.region.surface().jet_ordered(u, v, 1).unwrap();
                let p = jet[0][0];
                if [0., 0.5, 1.].contains(&u) || [0., 0.5, 1.].contains(&v) {
                    writeln!(&mut evidence, "{} {} {}", p[0], p[1], p[2]).unwrap();
                }
                let delta: [f64; 3] =
                    std::array::from_fn(|i| p[i] - p[i].clamp(min[i] + radius, max[i] - radius));
                let dot =
                    |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
                max_point_error = max_point_error.max((dot(delta, delta).sqrt() - radius).abs());
                let a = jet[1][0];
                let b = jet[0][1];
                let n = [
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ];
                let cosine = dot(n, delta) / (dot(n, n).sqrt() * radius);
                let outward = if face.reversed { -cosine } else { cosine };
                max_normal_error = max_normal_error.max((1. - outward).abs());
                assert!(outward > 0.9999999999);
            }
        }
    }
    assert!(max_point_error < 1e-10);
    if let Ok(path) = std::env::var("WX_BOX_FILLET") {
        std::fs::write(path, evidence).unwrap();
    }
    println!("box radius={radius}, volume={}, area={}, whole seam bound={worst:e}, max point error={max_point_error:e}, max normal error={max_normal_error:e}",m.volume_mm3,m.area_mm2);
}

#[test]
fn oversized_or_nonfinite_fillet_is_atomic_refusal() {
    let source = OrthogonalBoxSolid::new([0.; 3], [2., 3., 4.]).unwrap();
    let before = source.shell().faces().to_vec();
    for r in [0., -0.1, 1., 1.2, f64::NAN, f64::INFINITY] {
        assert!(source.fillet_all_edges(r).is_err());
    }
    assert_eq!(source.shell().faces(), before);
    assert!(OrthogonalBoxSolid::new([0.; 3], [0., 3., 4.]).is_err());
}
