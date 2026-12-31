//! Actual native Boolean-result selected-edge fillet.
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    solid_fillet::{fillet_trimmed_box_top_edges, CylinderRimSolid, OrthogonalBoxSolid},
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
fn select_two_adjacent_outer_edges_preserve_actual_blind_hole() {
    let s = source();
    let original = s.clone();
    let top = s
        .faces()
        .iter()
        .find(|f| f.region.loops().len() == 2)
        .unwrap();
    let selected = [top.arcs[0].edge_id, top.arcs[1].edge_id];
    let result = fillet_trimmed_box_top_edges(&s, &selected, 2.).unwrap();
    assert_eq!(s, original);
    assert!(result.matches_source(&s));
    let shell = result.shell();
    assert_eq!(shell.genus(), 0);
    assert_eq!(shell.euler_characteristic(), 2);
    assert_eq!(shell.faces().len(), s.faces().len() + 2);
    let mut protected = 0;
    assert!(selected
        .iter()
        .all(|id| shell.edges().iter().all(|e| e.id != *id)));
    for face in s.faces() {
        let new = shell.faces().iter().find(|f| f.id == face.id).unwrap();
        assert_eq!(new.region.surface(), face.region.surface());
        if face.id == top.id {
            assert_eq!(new.region.loops()[1], face.region.loops()[1]);
            assert_eq!(&new.arcs[4..], &face.arcs[4..]);
        } else if face
            .region
            .surface()
            .poles()
            .iter()
            .all(|p| p[0] > 5. && p[0] < 35. && p[1] > 5. && p[1] < 25.)
        {
            assert_eq!(new, face);
            protected += 1;
        }
    }
    assert_eq!(protected, 5);
    let pi = std::f64::consts::PI;
    let expected = 24000. - 250. * pi - 70. * 4. * (1. - pi / 4.) + 8. * (5. / 3. - pi / 2.);
    let m = measure_shell(shell).unwrap();
    println!("NATIVE_AREA_VOLUME {:.17} {:.17}", m.volume_mm3, m.area_mm2);
    eprintln!(
        "volume={:.12}, analytic={expected:.12}, error={:.3e}, {}F/{}E/{}V",
        m.volume_mm3,
        (m.volume_mm3 - expected).abs(),
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count()
    );
    assert!((m.volume_mm3 - expected).abs() < 1e-5);
    let expected_area = 1200. + 38. * 28. + 70. * 18. + pi * 70. - 8. * (pi / 2. - 1.) + 70. * 20.
        - 8. * (1. - pi / 4.)
        + 100. * pi;
    assert!((m.area_mm2 - expected_area).abs() < 1e-4);
    let mut max_radius = 0_f64;
    let mut max_tangent = 0_f64;
    let mut bands = 0;
    for f in shell
        .faces()
        .iter()
        .filter(|f| s.faces().iter().all(|old| old.id != f.id))
    {
        bands += 1;
        let surf = f.region.surface();
        let at = surf.jet_ordered(0.5, 0., 1).unwrap();
        let coord = if at[0][0][1].abs() < 1e-10 { 1 } else { 0 };
        let center = if coord == 1 { 2. } else { 38. };
        for j in 0..=20 {
            let p = surf.jet_ordered(0.5, j as f64 / 20., 1).unwrap()[0][0];
            println!("BLEND_P {:.17} {:.17} {:.17}", p[0], p[1], p[2]);
            max_radius = max_radius.max(((p[coord] - center).hypot(p[2] - 18.) - 2.).abs());
        }
        // The normal of the rolling band must align with the original
        // vertical wall at v=0 and with the plane top at v=1.
        for (v, k) in [(0., coord), (1., 2)] {
            let j = surf.jet_ordered(0.5, v, 1).unwrap();
            let a = j[1][0];
            let b = j[0][1];
            let n = [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ];
            let len = n.iter().map(|x| x * x).sum::<f64>().sqrt();
            assert!(len > 0.);
            max_tangent = max_tangent.max(
                (0..3)
                    .filter(|&i| i != k)
                    .map(|i| (n[i] / len).abs())
                    .fold(0., f64::max),
            );
        }
    }
    let old_max = s.edges().iter().map(|e| e.id).max().unwrap();
    let new_gap = shell
        .edges()
        .iter()
        .filter(|e| e.id > old_max)
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    eprintln!("bands={bands}, radius residual {max_radius:.3e}, tangent direction residual {max_tangent:.3e}, new whole lift {new_gap:.3e}");
    assert_eq!(bands, 2);
    assert!(max_radius < 1e-12 && max_tangent < 1e-12 && new_gap <= 1e-7);
    assert!(matches!(
        fillet_trimmed_box_top_edges(&s, &[top.arcs[4].edge_id], 2.),
        Err(witness_x::solid_fillet::SolidFilletError::InvalidInput)
    ));
    assert!(fillet_trimmed_box_top_edges(&s, &selected, 15.).is_err());
}
