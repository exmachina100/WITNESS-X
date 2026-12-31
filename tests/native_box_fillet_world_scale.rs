use std::f64::consts::PI;
use witness_x::{
    shell_boolean::measure_shell,
    solid_fillet::{OrthogonalBoxSolid, SolidFilletError},
    trim::TrimLocation,
};
fn check_top(case: &str, at: [f64; 3], size: [f64; 3], r: f64) {
    let hi = std::array::from_fn(|i| at[i] + size[i]);
    let source = OrthogonalBoxSolid::new(at, hi).unwrap();
    let before = source.shell().clone();
    let fillet = source.fillet_top_edges([true; 4], r).unwrap();
    let out = fillet.shell();
    assert_eq!(out.genus(), 0);
    assert_eq!(out.euler_characteristic(), 2);
    assert_eq!(out.faces().len(), 10);
    assert!(fillet.matches_source(&source));
    assert_eq!(source.shell(), &before);
    for f in source.shell().faces() {
        let actual = out.faces().iter().find(|p| p.id == f.id).unwrap();
        assert_eq!(actual.region.surface(), f.region.surface());
    }
    assert_eq!(
        out.faces().iter().find(|f| f.id == 5).unwrap(),
        source.shell().faces().iter().find(|f| f.id == 5).unwrap()
    );
    let [a, b, c] = size;
    let expected =
        a * b * c - (1. - PI / 4.) * r * r * 2. * (a + b) + 8. * (5. / 6. - PI / 4.) * r.powi(3);
    let expected_area = a * b + (a - 2. * r) * (b - 2. * r) + 2. * (a + b) * (c - r + r * PI / 2.)
        - 8. * r * r * (PI / 2. - 1.);
    let m = measure_shell(out).unwrap();
    assert!((m.volume_mm3 - expected).abs() < 1e-7 * expected);
    assert!((m.area_mm2 - expected_area).abs() < 1e-7 * expected_area);
    let lift = out
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    assert!(lift <= 1e-7);
    println!(
        "RAW_BOX_TOP {case} {} {} {} {} {} {} {} {:.17} {:.17} {lift:e}",
        at[0], at[1], at[2], a, b, c, r, m.volume_mm3, m.area_mm2
    );
    let repaired = out.edges().iter().find(|e| e.id == 100200).unwrap();
    println!(
        "RAW_BOX_REPAIRED {case} {} {:e} {:e}",
        repaired.id, repaired.evidence.lift_gap_bound_mm, repaired.evidence.max_sample_gap_mm
    );
    for f in out.faces().iter().filter(|f| f.id > 6) {
        for u in [0.25, 0.4, 0.6, 0.75] {
            for v in [0.25, 0.4, 0.6, 0.75] {
                assert_eq!(f.region.classify([u, v]).unwrap(), TrimLocation::Inside);
                let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                println!("RAW_BOX_P {case} {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
            }
        }
    }
    if at != [0.; 3] {
        let local = OrthogonalBoxSolid::new([0.; 3], size)
            .unwrap()
            .fillet_top_edges([true; 4], r)
            .unwrap();
        let lm = measure_shell(local.shell()).unwrap();
        assert!((m.volume_mm3 - lm.volume_mm3).abs() < 1e-9);
        assert!((m.area_mm2 - lm.area_mm2).abs() < 1e-9);
        for (i, shift) in at.iter().enumerate() {
            assert!((m.centroid_mm[i] - lm.centroid_mm[i] - shift).abs() < 1e-9);
        }
    }
}
#[test]
fn translated_top_chain_keeps_original_physical_supports() {
    check_top("translated", [100., 50., 20.], [8., 6., 4.], 1.);
}
#[test]
fn true_part_scale_mid_top_chain_without_normalization() {
    check_top("mid", [0.; 3], [160., 100., 14.], 3.);
}
#[test]
fn true_part_scale_large_top_chain_without_normalization() {
    check_top("large", [0.; 3], [400., 300., 80.], 20.);
}
#[test]
fn true_part_scale_all_twelve_edges_close_exactly() {
    let size = [400., 300., 80.];
    let r = 10.;
    let source = OrthogonalBoxSolid::new([0.; 3], size).unwrap();
    let before = source.shell().clone();
    let out = source.fillet_all_edges(r).unwrap();
    let shell = out.shell();
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert_eq!(shell.faces().len(), 26);
    assert!(out.matches_source(&source));
    assert_eq!(source.shell(), &before);
    for f in source.shell().faces() {
        assert_eq!(
            shell
                .faces()
                .iter()
                .find(|p| p.id == f.id)
                .unwrap()
                .region
                .surface(),
            f.region.surface()
        );
    }
    let [a, b, c] = size.map(|s| s - 2. * r);
    let expected = a * b * c
        + 2. * r * (a * b + a * c + b * c)
        + PI * r * r * (a + b + c)
        + 4. * PI * r.powi(3) / 3.;
    let expected_area = 2. * (a * b + a * c + b * c) + 2. * PI * r * (a + b + c) + 4. * PI * r * r;
    let m = measure_shell(shell).unwrap();
    println!(
        "RAW_BOX_MEASURE_ESTIMATE {:.17}",
        m.volume_estimated_error_mm3
    );
    if let Ok(path) = std::env::var("WX_WORLD_BOX_NETS") {
        use std::fmt::Write as _;
        let mut data = String::from("{\"faces\":[");
        for (i, f) in shell.faces().iter().enumerate() {
            let s = f.region.surface();
            if i > 0 {
                data.push(',');
            }
            assert_eq!(s.axes().0.domain(), [0., 1.]);
            assert_eq!(s.axes().1.domain(), [0., 1.]);
            write!(
                &mut data,
                "{{\"reversed\":{},\"degrees\":[{},{}],\"poles\":{:?},\"weights\":{:?},\"rings\":[",
                f.reversed,
                s.axes().0.degree(),
                s.axes().1.degree(),
                s.poles(),
                s.weights()
            )
            .unwrap();
            for (ri, ring) in f.region.loops().iter().enumerate() {
                if ri > 0 {
                    data.push(',');
                }
                data.push('[');
                for (ci, c) in ring.iter().enumerate() {
                    if ci > 0 {
                        data.push(',');
                    }
                    write!(
                        &mut data,
                        "{{\"poles\":{:?},\"weights\":{:?}}}",
                        c.poles(),
                        c.weights()
                    )
                    .unwrap();
                }
                data.push(']');
            }
            data.push_str("]}");
        }
        data.push_str("]}");
        std::fs::write(&path, data).unwrap();
        match witness_x::step::export_edited_shell(shell) {
            Ok(export) => {
                std::fs::write(format!("{path}.stp"), export.text).unwrap();
                println!("RAW_BOX_EXACT_STEP {:?}", export.max_edge_bound_mm);
            }
            Err(e) => println!("RAW_BOX_EXACT_STEP_REFUSED {e:?}"),
        }
    }
    assert!((m.volume_mm3 - expected).abs() < 1e-5);
    assert!((m.area_mm2 - expected_area).abs() < 1e-4);
    assert_eq!(measure_shell(&shell.clone()).unwrap(), m);
    let lift = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    assert!(lift <= 1e-7);
    println!(
        "RAW_BOX_TWELVE all12 {} {} {} {} {:.17} {:.17} {lift:e}",
        size[0], size[1], size[2], r, m.volume_mm3, m.area_mm2
    );
    let repaired = shell.edges().iter().find(|e| e.id == 103201).unwrap();
    println!(
        "RAW_BOX_REPAIRED all12 {} {:e} {:e}",
        repaired.id, repaired.evidence.lift_gap_bound_mm, repaired.evidence.max_sample_gap_mm
    );
    let mut count = 0;
    for f in shell.faces().iter().filter(|f| f.id > 6) {
        for u in [0.2, 0.4, 0.6, 0.8] {
            for v in [0.2, 0.4, 0.6, 0.8] {
                if f.region.classify([u, v]).unwrap() != TrimLocation::Inside {
                    continue;
                }
                let p = f.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                println!("RAW_BOX_P all12 {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
                count += 1;
            }
        }
    }
    assert!(count >= 250);
}
#[test]
fn oversized_radius_refuses() {
    let source = OrthogonalBoxSolid::new([0.; 3], [400., 300., 80.]).unwrap();
    assert!(matches!(
        source.fillet_all_edges(40.),
        Err(SolidFilletError::InvalidInput)
    ));
}
