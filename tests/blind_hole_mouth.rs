//! Actual native Boolean-result selected-edge fillet.
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    solid_fillet::{fillet_blind_box_pocket_mouth, CylinderRimSolid, OrthogonalBoxSolid},
};
fn source() -> NativeHoledTrimShell {
    let b = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    // Ten mm blind depth; cutter projects five mm beyond the top.
    let h = CylinderRimSolid::new([20., 15.], 10., 5., 15., 0.).unwrap();
    let result = boolean_shells_flush(
        b.shell(),
        h.shell(),
        Difference,
        ShellBooleanOptions::default(),
    )
    .unwrap();
    assert_eq!(result.shells().len(), 1);
    assert!((result.measure().volume_mm3 - (24000. - 250. * std::f64::consts::PI)).abs() < 1e-5);
    result.shells()[0].clone()
}
#[test]
fn actual_blind_rim_round() {
    let source = source();
    let before = source.clone();
    let top = source
        .faces()
        .iter()
        .find(|f| f.region.loops().len() == 2)
        .unwrap();
    let selected: Vec<_> = top.arcs[4..].iter().map(|a| a.edge_id).collect();
    let result = fillet_blind_box_pocket_mouth(&source, &selected, 2.).unwrap();
    let shell = result.shell();
    assert_eq!(source, before);
    assert!(result.matches_source(&source));
    assert_eq!(shell.faces().len(), 15);
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert!(shell.edges().iter().all(|e| !selected.contains(&e.id)));
    for f in source.faces() {
        let n = shell.faces().iter().find(|n| n.id == f.id).unwrap();
        assert_eq!(n.region.surface(), f.region.surface());
        if f.id == top.id {
            assert_eq!(n.region.loops()[0], f.region.loops()[0]);
            assert_eq!(&n.arcs[..4], &f.arcs[..4]);
            assert_eq!(n.region.loops()[1].len(), 4);
        } else if f.region.surface().axes().0.degree() == 1 {
            assert_eq!(n, f);
        } else {
            assert_eq!(n.arcs[0], f.arcs[0]);
            assert_eq!(n.region.loops()[0][0], f.region.loops()[0][0]);
        }
    }
    let pi = std::f64::consts::PI;
    let r = 2.;
    let a = 7.;
    let expected =
        24000. - 250. * pi - pi * ((a * a - 25.) * r - a * pi * r * r / 2. + 2. * r * r * r / 3.);
    let expected_area =
        5200. + 100. * pi - 2. * pi * 5. * r - pi * (a * a - 25.) + 2. * pi * r * (a * pi / 2. - r);
    let m = measure_shell(shell).unwrap();
    println!(
        "NATIVE_MOUTH_AREA_VOLUME {:.17} {:.17}",
        m.volume_mm3, m.area_mm2
    );
    assert!((m.volume_mm3 - expected).abs() < 1e-5);
    assert!((m.area_mm2 - expected_area).abs() < 1e-4);
    let mut max_radius = 0_f64;
    let mut max_normal = 0_f64;
    for f in shell
        .faces()
        .iter()
        .filter(|f| source.faces().iter().all(|a| a.id != f.id))
    {
        let s = f.region.surface();
        for i in 0..=8 {
            for j in 0..=8 {
                let p = s.jet_ordered(i as f64 / 8., j as f64 / 8., 1).unwrap();
                let xyz = p[0][0];
                let rho = (xyz[0] - 20.).hypot(xyz[1] - 15.);
                max_radius = max_radius.max(((rho - 7.).hypot(xyz[2] - 18.) - 2.).abs());
                assert!((5. - 1e-12..=7. + 1e-12).contains(&rho));
                println!("MOUTH_P {:.17} {:.17} {:.17}", xyz[0], xyz[1], xyz[2]);
                if j == 0 || j == 8 {
                    let a = p[1][0];
                    let b = p[0][1];
                    let n = [
                        a[1] * b[2] - a[2] * b[1],
                        a[2] * b[0] - a[0] * b[2],
                        a[0] * b[1] - a[1] * b[0],
                    ];
                    let len = n.iter().map(|v| v * v).sum::<f64>().sqrt();
                    let target = if j == 0 {
                        [(xyz[0] - 20.) / rho, (xyz[1] - 15.) / rho, 0.]
                    } else {
                        [0., 0., -1.]
                    };
                    // Parameter-space normal faces outward before reversed=true.
                    let dot = n.iter().zip(target).map(|(a, b)| a * b).sum::<f64>() / len;
                    max_normal = max_normal.max((1. - dot).abs());
                }
            }
        }
    }
    let max_gap = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    eprintln!("source arcs={} recovered error={:.3e}, radius={max_radius:.3e}, normal={max_normal:.3e}, whole seam={max_gap:.3e}, {}F/{}E/{}V",selected.len(),result.source_rim_error_bound_mm(),shell.faces().len(),shell.edges().len(),shell.vertex_count());
    assert!(result.source_rim_error_bound_mm() <= 1e-6);
    assert!(max_radius < 1e-12 && max_normal < 1e-12 && max_gap <= 1e-7);
    assert!(fillet_blind_box_pocket_mouth(&source, &selected[..selected.len() - 1], 2.).is_err());
    assert!(matches!(
        fillet_blind_box_pocket_mouth(&source, &selected, 10.),
        Err(witness_x::solid_fillet::SolidFilletError::InvalidInput)
    ));
    let mut mixed = selected.clone();
    mixed.push(top.arcs[0].edge_id);
    assert!(matches!(
        fillet_blind_box_pocket_mouth(&source, &mixed, 2.),
        Err(witness_x::solid_fillet::SolidFilletError::InvalidInput)
    ));
}
