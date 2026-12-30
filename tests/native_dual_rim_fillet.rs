use witness_x::{shell_boolean::measure_shell, solid_fillet::CylinderRimSolid, trim::TrimLocation};

#[test]
fn unequal_rims_trim_and_sew_original_solid() {
    let (radius, height, bottom, top) = (3.0_f64, 2.6_f64, 0.21_f64, 0.35_f64);
    let source = CylinderRimSolid::new([1.2, -0.7], -0.4, radius, height, 0.23).unwrap();
    let snapshot = source.shell().faces().to_vec();
    let rounded = source.fillet_rims(bottom, top).unwrap();
    assert!(rounded.matches_source(&source));
    assert_eq!(source.shell().faces(), snapshot);
    let shell = rounded.shell();
    assert_eq!(shell.faces().len(), 14);
    assert_eq!(shell.edges().len(), 28);
    assert_eq!(shell.vertex_count(), 16);
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert!(shell
        .edges()
        .iter()
        .all(|e| !(1..=8).contains(&e.id) && e.evidence.lift_gap_bound_mm <= 1e-7));
    for f in &snapshot {
        let target = shell.faces().iter().find(|other| other.id == f.id).unwrap();
        assert_eq!(target.region.surface(), f.region.surface());
        if f.id <= 4 {
            for v in [bottom / height / 2., 1. - top / height / 2.] {
                assert_eq!(
                    target.region.classify([0.5, v]).unwrap(),
                    TrimLocation::Outside
                );
            }
            assert_eq!(
                target.region.classify([0.5, 0.5]).unwrap(),
                TrimLocation::Inside
            );
        }
    }
    let pi = std::f64::consts::PI;
    let volume_end = |r: f64| {
        let a = radius - r;
        a * a * r + a * pi * r * r / 2. + 2. * r * r * r / 3.
    };
    let area_end = |r: f64| {
        let a = radius - r;
        a * a + 2. * r * (a * pi / 2. + r)
    };
    let volume =
        pi * (radius * radius * (height - bottom - top) + volume_end(bottom) + volume_end(top));
    let area = pi * (2. * radius * (height - bottom - top) + area_end(bottom) + area_end(top));
    let m = measure_shell(shell).unwrap();
    assert!((m.volume_mm3 - volume).abs() < 1e-6);
    assert!((m.area_mm2 - area).abs() < 1e-6);
    println!(
        "dual volume={} area={} max seam={}",
        m.volume_mm3,
        m.area_mm2,
        shell
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0., f64::max)
    );
}
#[test]
fn overlapping_rim_proposals_refused_atomically() {
    let source = CylinderRimSolid::new([0., 0.], 0., 2., 1., 0.).unwrap();
    let snapshot = source.shell().faces().to_vec();
    for (b, t) in [
        (0., 0.2),
        (0.5, 0.5),
        (0.8, 0.4),
        (f64::NAN, 0.2),
        (0.1, -0.1),
    ] {
        assert!(source.fillet_rims(b, t).is_err());
    }
    assert_eq!(source.shell().faces(), snapshot);
}

#[test]
fn matched_operator_native_evidence() {
    use std::fmt::Write;
    let mut out = String::new();
    for (center, z, r, h, phase, bottom, top) in [
        ([1.2, -0.7], -0.4, 3., 2.6, 0.23, 0., 0.35),
        ([-0.5, 1.7], 2., 2.2, 3.7, -0.71, 0., 0.24),
        ([1.2, -0.7], -0.4, 3., 2.6, 0.23, 0.21, 0.35),
    ] {
        let source = CylinderRimSolid::new(center, z, r, h, phase).unwrap();
        let result = if bottom == 0. {
            source.fillet_top(top)
        } else {
            source.fillet_rims(bottom, top)
        }
        .unwrap();
        let m = measure_shell(result.shell()).unwrap();
        writeln!(
            &mut out,
            "CASE {} {} {z} {r} {h} {phase} {bottom} {top} {} {}",
            center[0], center[1], m.volume_mm3, m.area_mm2
        )
        .unwrap();
        for face in result.shell().faces().iter().filter(|f| f.id >= 7) {
            for u in [0., 0.23, 0.5, 0.77, 1.] {
                for v in [0., 0.2, 0.5, 0.8, 1.] {
                    let p = face.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                    let rho = (p[0] - center[0]).hypot(p[1] - center[1]);
                    let is_bottom = bottom > 0. && face.id <= 10;
                    let fr = if is_bottom { bottom } else { top };
                    let cz = if is_bottom { z + fr } else { z + h - fr };
                    assert!(((rho - (r - fr)).hypot(p[2] - cz) - fr).abs() < 1e-10);
                    writeln!(&mut out, "P {} {} {}", p[0], p[1], p[2]).unwrap();
                }
            }
        }
    }
    if let Ok(path) = std::env::var("WX_FILLET_OPERATOR") {
        std::fs::write(path, out).unwrap();
    }
}
