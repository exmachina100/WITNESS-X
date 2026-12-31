//! Actual compact Boolean -> all three bounded blind-pocket fillet operators.
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell},
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    solid_fillet::{
        fillet_blind_box_pocket_mouth, fillet_disjoint_blind_box_chains,
        fillet_trimmed_box_top_edges, CylinderRimSolid, OrthogonalBoxSolid,
    },
    trim::FreeTrimRegion,
};

fn source() -> NativeHoledTrimShell {
    let b = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let h = CylinderRimSolid::new([20., 15.], 10., 5., 15., 0.).unwrap();
    let out = boolean_shells_flush(
        b.shell(),
        h.shell(),
        Difference,
        ShellBooleanOptions::default(),
    )
    .unwrap();
    assert_eq!(out.shells().len(), 1);
    let shell = &out.shells()[0];
    assert_eq!(
        (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count()
        ),
        (11, 24, 16)
    );
    shell.clone()
}

#[test]
fn compact_source_and_rotated_top_ring_keep_physical_edge_selection() {
    let s = source();
    let mut faces = s.faces().to_vec();
    let top = faces
        .iter_mut()
        .find(|f| f.region.loops().len() == 2)
        .unwrap();
    assert_eq!(top.region.loops()[1].len(), 4);
    let outer = [top.arcs[0].edge_id, top.arcs[1].edge_id];
    let rim: Vec<_> = top.arcs[4..].iter().map(|a| a.edge_id).collect();
    let mut ring = top.region.loops()[0].clone();
    ring.rotate_left(1);
    top.arcs[..4].rotate_left(1);
    top.region = FreeTrimRegion::new(
        top.region.surface().clone(),
        ring,
        vec![top.region.loops()[1].clone()],
    )
    .unwrap();
    let rotated = sew_closed_native_region_shell(&faces, 1e-6).unwrap();
    let before = rotated.clone();
    let original_outer = fillet_trimmed_box_top_edges(&s, &outer, 2.).unwrap();
    let rotated_outer = fillet_trimmed_box_top_edges(&rotated, &outer, 2.).unwrap();
    let original_mouth = fillet_blind_box_pocket_mouth(&s, &rim, 2.).unwrap();
    let rotated_mouth = fillet_blind_box_pocket_mouth(&rotated, &rim, 2.).unwrap();
    let original_combined = fillet_disjoint_blind_box_chains(&s, &outer, 2., &rim, 2.).unwrap();
    let rotated_combined =
        fillet_disjoint_blind_box_chains(&rotated, &outer, 2., &rim, 2.).unwrap();
    for (a, b) in [
        (original_outer.shell(), rotated_outer.shell()),
        (original_mouth.shell(), rotated_mouth.shell()),
        (original_combined.shell(), rotated_combined.shell()),
    ] {
        assert_eq!(a.genus(), 0);
        assert_eq!(b.genus(), 0);
        assert_eq!(a.faces().len(), b.faces().len());
        assert_eq!(a.edges().len(), b.edges().len());
        for f in b.faces() {
            if let Some(p) = a.faces().iter().find(|p| p.id == f.id) {
                assert_eq!(f.region.surface(), p.region.surface());
            }
        }
        let ma = witness_x::shell_boolean::measure_shell(a).unwrap();
        let mb = witness_x::shell_boolean::measure_shell(b).unwrap();
        assert!((ma.volume_mm3 - mb.volume_mm3).abs() < 1e-8);
        assert!((ma.area_mm2 - mb.area_mm2).abs() < 1e-8);
    }
    let upper = before
        .faces()
        .iter()
        .find(|f| f.region.loops().len() == 2)
        .unwrap();
    let restored = rotated_mouth
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == upper.id)
        .unwrap();
    assert_eq!(&restored.arcs[..4], &upper.arcs[..4]);
    assert_eq!(restored.region.loops()[0], upper.region.loops()[0]);
    assert_eq!(rotated, before);
    assert!(fillet_blind_box_pocket_mouth(&rotated, &rim[..3], 2.).is_err());
    assert!(fillet_trimmed_box_top_edges(&rotated, &rim[..1], 2.).is_err());
}

#[test]
fn original_segmented_blind_rim_and_compact_rim_both_admit_exact_fillet() {
    let b = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let h = CylinderRimSolid::new([20., 15.], 10., 5., 15., 0.).unwrap();
    let legacy = witness_x::shell_boolean::boolean_shells(
        b.shell(),
        h.shell(),
        Difference,
        ShellBooleanOptions::default(),
    )
    .unwrap();
    let legacy = &legacy.shells()[0];
    let compact = source();
    let top = |s: &NativeHoledTrimShell| {
        let f = s
            .faces()
            .iter()
            .find(|f| f.region.loops().len() == 2)
            .unwrap();
        (
            [f.arcs[0].edge_id, f.arcs[1].edge_id],
            f.arcs[4..].iter().map(|a| a.edge_id).collect::<Vec<_>>(),
        )
    };
    let (legacy_outer, legacy_rim) = top(legacy);
    let (compact_outer, compact_rim) = top(&compact);
    assert!(legacy_rim.len() > compact_rim.len());
    let a = fillet_disjoint_blind_box_chains(legacy, &legacy_outer, 2., &legacy_rim, 2.).unwrap();
    let b =
        fillet_disjoint_blind_box_chains(&compact, &compact_outer, 2., &compact_rim, 2.).unwrap();
    assert!(a.matches_source(legacy));
    assert!(b.matches_source(&compact));
    assert_eq!(a.shell().genus(), b.shell().genus());
    let ma = witness_x::shell_boolean::measure_shell(a.shell()).unwrap();
    let mb = witness_x::shell_boolean::measure_shell(b.shell()).unwrap();
    assert!((ma.volume_mm3 - mb.volume_mm3).abs() < 1e-7);
    assert!((ma.area_mm2 - mb.area_mm2).abs() < 1e-7);
}
