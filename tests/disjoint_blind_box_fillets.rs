//! Both disjoint actual fillet chains on the same original Boolean body.
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    solid_fillet::{
        fillet_blind_box_pocket_mouth, fillet_disjoint_blind_box_chains,
        fillet_trimmed_box_top_edges, CylinderRimSolid, OrthogonalBoxSolid, SolidFilletError,
    },
};
fn source() -> NativeHoledTrimShell {
    let b = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let h = CylinderRimSolid::new([20., 15.], 10., 5., 15., 0.).unwrap();
    boolean_shells_flush(
        b.shell(),
        h.shell(),
        Difference,
        ShellBooleanOptions::default(),
    )
    .unwrap()
    .shells()[0]
        .clone()
}
#[test]
fn simultaneous_disjoint_actual_outer_and_mouth() {
    let s = source();
    let original = s.clone();
    let top = s
        .faces()
        .iter()
        .find(|f| f.region.loops().len() == 2)
        .unwrap();
    let outer = [top.arcs[0].edge_id, top.arcs[1].edge_id];
    let rim = top.arcs[4..].iter().map(|a| a.edge_id).collect::<Vec<_>>();
    let result = fillet_disjoint_blind_box_chains(&s, &outer, 2., &rim, 2.).unwrap();
    let shell = result.shell();
    assert!(result.matches_source(&s));
    assert_eq!(s, original);
    assert_eq!(shell.faces().len(), 17);
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert!(outer
        .iter()
        .chain(&rim)
        .all(|id| shell.edges().iter().all(|e| e.id != *id)));
    let exterior = fillet_trimmed_box_top_edges(&s, &outer, 2.).unwrap();
    let mouth = fillet_blind_box_pocket_mouth(&s, &rim, 2.).unwrap();
    for old in s.faces() {
        let new = shell.faces().iter().find(|f| f.id == old.id).unwrap();
        let a = exterior
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == old.id)
            .unwrap();
        let b = mouth
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == old.id)
            .unwrap();
        assert_eq!(new.region.surface(), old.region.surface());
        if old.id == top.id {
            assert_eq!(new.region.loops()[0], a.region.loops()[0]);
            assert_eq!(new.region.loops()[1], b.region.loops()[1]);
            assert_eq!(&new.arcs[..4], &a.arcs[..4]);
        } else if a != old {
            assert_eq!(new, a);
        } else if b != old {
            assert_eq!(new.region, b.region);
            assert_eq!(new.arcs[0], old.arcs[0]);
        } else {
            assert_eq!(new, old);
        }
    }
    for f in exterior
        .shell()
        .faces()
        .iter()
        .filter(|f| s.faces().iter().all(|old| old.id != f.id))
    {
        assert!(shell.faces().contains(f)); // Original exterior blend candidate IDs and geometry.
    }
    for f in mouth
        .shell()
        .faces()
        .iter()
        .filter(|f| s.faces().iter().all(|old| old.id != f.id))
    {
        assert_eq!(
            shell
                .faces()
                .iter()
                .filter(|n| n.region == f.region)
                .count(),
            1
        );
    }
    let m = measure_shell(shell).unwrap();
    let pi = std::f64::consts::PI;
    let base = 24000. - 250. * pi;
    let outer_loss = 70. * 4. * (1. - pi / 4.) - 8. * (5. / 3. - pi / 2.);
    let mouth_loss = pi * ((49. - 25.) * 2. - 7. * pi * 4. / 2. + 16. / 3.);
    let outer_area = 1200. + 38. * 28. + 70. * 18. + pi * 70. - 8. * (pi / 2. - 1.) + 70. * 20.
        - 8. * (1. - pi / 4.)
        + 100. * pi;
    let mouth_area_delta =
        2. * pi * 2. * (7. * pi / 2. - 2.) - 2. * pi * 5. * 2. - pi * (49. - 25.);
    assert!((m.volume_mm3 - (base - outer_loss - mouth_loss)).abs() < 1e-5);
    assert!((m.area_mm2 - (outer_area + mouth_area_delta)).abs() < 1e-4);
    println!(
        "NATIVE_COMBINED_AREA_VOLUME {:.17} {:.17}",
        m.volume_mm3, m.area_mm2
    );
    let mut landmarks = 0;
    for f in shell
        .faces()
        .iter()
        .filter(|f| s.faces().iter().all(|old| old.id != f.id))
    {
        // Evaluate actual surfaces at safe interior chart stations to avoid
        // trimmed-away miter corners of the exterior bands.
        for i in 1..=7 {
            for j in 0..=8 {
                let uv = [i as f64 / 8., j as f64 / 8.];
                if f.region.classify(uv).unwrap() == witness_x::trim::TrimLocation::Outside {
                    continue;
                }
                let p = f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                println!("COMBINED_P {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
                landmarks += 1;
            }
        }
    }
    let gap = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    eprintln!(
        "combined 17F/{}E/{}V, clearance {:.3e} mm, whole seam {:.3e} mm, landmarks {landmarks}",
        shell.edges().len(),
        shell.vertex_count(),
        result.minimum_xy_clearance_mm(),
        gap
    );
    assert!(gap <= 1e-7 && (result.minimum_xy_clearance_mm() - 5.5).abs() < 1e-9);
    // Individually admissible but interacting outer/mouth cuts: south
    // radius 7 and mouth radius 4, expanded mouth reaches y=6.
    assert!(fillet_trimmed_box_top_edges(&s, &outer, 7.).is_ok());
    assert!(fillet_blind_box_pocket_mouth(&s, &rim, 4.).is_ok());
    assert!(matches!(
        fillet_disjoint_blind_box_chains(&s, &outer, 7., &rim, 4.),
        Err(SolidFilletError::InvalidInput)
    ));
    assert_eq!(s, original);
}
