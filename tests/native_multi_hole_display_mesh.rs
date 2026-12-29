use std::collections::{BTreeMap, BTreeSet};
use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, offset_cylinder_blind_difference, offset_cylinder_mixed_difference,
        offset_cylinder_multi_mixed_difference, offset_cylinder_through_difference,
        BlindCylinderEdgeSource, BlindCylinderVertexSource, EmbeddedNativeCylinder,
        MultiCylinderDifferenceError, MultiCylinderFaceSource, NativeCylinderSpec,
    },
    display_mesh::{
        mesh_native_holed_shell, DisplayMeshError, DisplayMeshOptions, DisplayVertexSource,
        NativeDisplayMesh,
    },
    mesh_export::{export_native_display_mesh, MeshExportError, MeshExportOptions, MeshFormat},
    sewing::{
        sew_closed_native_mixed_offset_holes_shell,
        sew_closed_native_multi_mixed_offset_holes_shell,
        sew_closed_native_offset_blind_holes_shell, sew_closed_native_offset_circular_holes_shell,
        NativeHoledTrimShell,
    },
    trim::TrimLocation,
};

fn cyl(center: [f64; 2], radius: f64, z: [f64; 2]) -> EmbeddedNativeCylinder {
    build_native_cylinder(
        NativeCylinderSpec {
            center_mm: center,
            radius_mm: radius,
            z_mm: z,
        },
        1e-7,
    )
    .unwrap()
}

fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |m, (x, y)| m.hypot(x - y))
}

fn options() -> DisplayMeshOptions {
    DisplayMeshOptions {
        edge_divisions: 16,
        radial_divisions: 12,
        ..DisplayMeshOptions::default()
    }
}

// Independent reconstruction from the Boolean's original operand faces and
// directed pcurves, not just the display mesh's own reported metrics.
fn audit(
    shell: &NativeHoledTrimShell,
    operands: &[EmbeddedNativeCylinder],
    original_face: impl Fn(u64) -> MultiCylinderFaceSource,
    expected_holed_faces: usize,
    analytic_volume: f64,
) -> NativeDisplayMesh {
    let opts = options();
    let mesh = mesh_native_holed_shell(shell, opts).unwrap();
    assert_eq!(mesh.evidence.hole_faces, expected_holed_faces);
    assert_eq!(mesh.evidence.mesh_euler, shell.euler_characteristic());
    assert_eq!(mesh.evidence.native_faces, shell.faces().len());
    assert_eq!(mesh.evidence.native_edges, shell.edges().len());
    let mut incidence = BTreeMap::<[usize; 2], Vec<(u64, bool)>>::new();
    let mut corner_gap = 0.0_f64;
    let mut edge_gap = 0.0_f64;
    let mut edge_stations = 0;
    let mut cap_faces = BTreeSet::new();
    for tri in &mesh.triangles {
        let native = shell.faces().iter().find(|f| f.id == tri.face_id).unwrap();
        let src = original_face(tri.face_id).original;
        let actual = operands[src.operand_index]
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == src.original_id)
            .unwrap();
        // Retained control net, not a sampled surrogate.
        assert_eq!(actual.region.surface(), native.region.surface());
        let centroid =
            std::array::from_fn(|i| tri.corners.iter().map(|c| c.uv[i]).sum::<f64>() / 3.);
        assert_eq!(
            native.region.classify(centroid).unwrap(),
            TrimLocation::Inside
        );
        if native.region.loops().len() > 1 {
            cap_faces.insert(native.id);
        }
        for c in tri.corners {
            let source_position = actual
                .region
                .surface()
                .jet_ordered(c.uv[0], c.uv[1], 0)
                .unwrap()[0][0];
            corner_gap = corner_gap.max(gap(mesh.vertices[c.vertex].position_mm, source_position));
        }
        for i in 0..3 {
            let a = tri.corners[i].vertex;
            let b = tri.corners[(i + 1) % 3].vertex;
            incidence
                .entry([a.min(b), a.max(b)])
                .or_default()
                .push((tri.face_id, a < b));
        }
    }
    assert_eq!(cap_faces.len(), expected_holed_faces);
    assert!(incidence.values().all(|v| v.len() == 2 && v[0].1 != v[1].1));
    assert_eq!(
        mesh.vertices.len() as isize - incidence.len() as isize + mesh.triangles.len() as isize,
        shell.euler_characteristic()
    );
    for edge in &mesh.edges {
        let source = shell.edges().iter().find(|e| e.id == edge.edge_id).unwrap();
        assert_eq!(edge.samples.len(), opts.edge_divisions + 1);
        for (i, &idx) in edge.samples.iter().enumerate() {
            let source_vertex = match i {
                0 => DisplayVertexSource::NativeVertex(edge.endpoint_ids[0]),
                i if i == opts.edge_divisions => {
                    DisplayVertexSource::NativeVertex(edge.endpoint_ids[1])
                }
                _ => DisplayVertexSource::NativeEdgeSample {
                    edge_id: edge.edge_id,
                    ordinal: i,
                    divisions: opts.edge_divisions,
                },
            };
            assert_eq!(mesh.vertices[idx].source, source_vertex);
            for use_ in source.uses {
                let face = shell.faces().iter().find(|f| f.id == use_.face_id).unwrap();
                let arc = &face.arcs[use_.arc_index];
                let c = face
                    .region
                    .loops()
                    .iter()
                    .flatten()
                    .nth(use_.arc_index)
                    .unwrap();
                let [lo, hi] = c.axis().domain();
                let s = if arc.vertices[0] == edge.endpoint_ids[0] {
                    i
                } else {
                    opts.edge_divisions - i
                };
                let t = lo + (hi - lo) * s as f64 / opts.edge_divisions as f64;
                let uv = c.jet(t).unwrap()[0];
                let p = face.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                edge_gap = edge_gap.max(gap(mesh.vertices[idx].position_mm, p));
                edge_stations += 1;
            }
        }
        for w in edge.samples.windows(2) {
            let owners = &incidence[&[w[0].min(w[1]), w[0].max(w[1])]];
            assert!(edge
                .face_ids
                .iter()
                .all(|id| owners.iter().any(|x| x.0 == *id)));
        }
    }
    assert!(corner_gap <= opts.seam_gap_mm && edge_gap <= opts.seam_gap_mm);
    assert!(mesh.evidence.max_shared_gap_mm <= opts.seam_gap_mm);
    assert!(mesh.evidence.max_boundary_chord_sample_mm <= opts.sampled_deviation_mm);
    assert!(mesh.evidence.max_surface_triangle_sample_mm <= opts.sampled_deviation_mm);
    for format in [MeshFormat::Obj, MeshFormat::ThreeMf, MeshFormat::StlBinary] {
        let x = export_native_display_mesh(&mesh, format, MeshExportOptions::default()).unwrap();
        assert_eq!(
            x.evidence.euler_characteristic,
            shell.euler_characteristic()
        );
        let relative = (x.evidence.signed_mesh_volume_mm3 / analytic_volume - 1.).abs();
        assert!(
            relative < 0.005,
            "{format:?}: mesh volume relative error {relative:e}"
        );
        assert_eq!(x.evidence.vertices, mesh.vertices.len());
        assert_eq!(x.evidence.triangles, mesh.triangles.len());
        match format {
            MeshFormat::Obj => {
                let text = std::str::from_utf8(&x.bytes).unwrap();
                assert!(x.evidence.native_id_groups);
                assert_eq!(
                    text.lines().filter(|l| l.starts_with("v ")).count(),
                    mesh.vertices.len()
                );
                assert_eq!(
                    text.lines().filter(|l| l.starts_with("f ")).count(),
                    mesh.triangles.len()
                );
                assert_eq!(
                    text.lines().filter(|l| l.starts_with("l ")).count(),
                    mesh.edges.len()
                );
            }
            MeshFormat::ThreeMf => {
                assert_eq!(&x.bytes[..4], b"PK\x03\x04");
            }
            MeshFormat::StlBinary => {
                assert_eq!(x.bytes.len(), 84 + 50 * mesh.triangles.len());
                assert!(x.evidence.max_serialization_position_gap_mm <= 1e-5);
            }
        }
        println!(
            "{format:?}: vertices={} triangles={} Euler={} volume_relative_error={relative:e} quantization={:e}",
            x.evidence.vertices,
            x.evidence.triangles,
            x.evidence.euler_characteristic,
            x.evidence.max_serialization_position_gap_mm
        );
    }
    println!(
        "native faces={} edges={} edge stations={edge_stations} triangle corners={} boundary_gap={edge_gap:e} source_gap={corner_gap:e} chord={:e} surface={:e}",
        shell.faces().len(), shell.edges().len(), mesh.triangles.len() * 3,
        mesh.evidence.max_boundary_chord_sample_mm, mesh.evidence.max_surface_triangle_sample_mm
    );
    mesh
}

#[test]
fn two_blind_cavities_are_watertight_and_preserve_actual_original_trim_sources() {
    let target = cyl([0., 0.], 5., [0., 4.]);
    let tools = [cyl([1.5, 0.], 1., [1., 7.]), cyl([-2., 1.], 0.75, [3., 5.])];
    let d = offset_cylinder_blind_difference(&target, &tools, 1e-7).unwrap();
    let operands = [target, tools[0].clone(), tools[1].clone()];
    let exact_volume = std::f64::consts::PI * (100. - 3. - 0.75_f64.powi(2));
    let mut mesh = audit(
        d.shell(),
        &operands,
        |id| d.original_face(id).unwrap(),
        1,
        exact_volume,
    );
    // Never silently repair a broken consumer topology.
    mesh.triangles.pop();
    assert_eq!(
        export_native_display_mesh(&mesh, MeshFormat::Obj, MeshExportOptions::default()),
        Err(MeshExportError::InvalidTopology)
    );
}
#[test]
fn two_offset_through_holes_keep_genus_two_and_both_native_cap_rings() {
    let target = cyl([0., 0.], 5., [0., 4.]);
    let tools = [cyl([1.5, 0.], 1., [0., 4.]), cyl([-2., 1.], 0.75, [0., 4.])];
    let d = offset_cylinder_through_difference(&target, &tools, 1e-7).unwrap();
    let operands = [target, tools[0].clone(), tools[1].clone()];
    let exact_volume = std::f64::consts::PI * (25. - 1. - 0.75_f64.powi(2)) * 4.;
    assert_eq!(d.shell().euler_characteristic(), -2);
    audit(
        d.shell(),
        &operands,
        |id| d.original_face(id).unwrap(),
        2,
        exact_volume,
    );
    // Below actual circular chord error, preserve the typed tolerance refusal.
    let err = mesh_native_holed_shell(
        d.shell(),
        DisplayMeshOptions {
            edge_divisions: 4,
            radial_divisions: 2,
            sampled_deviation_mm: 1e-10,
            ..options()
        },
    )
    .unwrap_err();
    assert!(matches!(err, DisplayMeshError::Tolerance { .. }), "{err:?}");
}

#[test]
fn mixed_through_and_blind_cavity_native_genus_one_supports_exact_source_mesh() {
    let target = cyl([0., 0.], 5., [0., 4.]);
    let through = cyl([1.5, 0.], 1., [0., 4.]);
    let blind = cyl([-2., 1.], 0.75, [3., 5.]);
    let d = offset_cylinder_mixed_difference(&target, &through, &blind, 1e-7).unwrap();
    assert!(d.enclosure_verified());
    assert_eq!(d.native_blind_cut_parameter(), 0.5);
    let shell = d.shell();
    assert!(!shell.enclosure_verified()); // abstract sewing is not the embedding proof
    assert_eq!(
        (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            shell.euler_characteristic(),
            shell.genus()
        ),
        (15, 36, 24, 0, 1)
    );
    let face = |id| shell.faces().iter().find(|f| f.id == id).unwrap();
    assert_eq!(face(5).region.loops().len(), 2);
    assert_eq!(face(6).region.loops().len(), 3);
    for (id, z) in [(5, 0.), (6, 4.), (2005, 3.)] {
        assert!(face(id).region.surface().poles().iter().all(|p| p[2] == z));
    }
    assert_eq!(
        face(5).region.classify([1.5, 0.]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(
        face(5).region.classify([-2., 1.]).unwrap(),
        TrimLocation::Inside
    );
    assert_eq!(
        face(6).region.classify([1.5, 0.]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(
        face(6).region.classify([-2., 1.]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(d.original_face(2005).unwrap().original.operand_index, 2);
    assert_eq!(d.original_face(2005).unwrap().original.original_id, 5);
    assert!(!d.original_face(2005).unwrap().retrimmed);
    assert!(d.original_face(2005).unwrap().reversed_from_source);
    assert!(!face(2005).reversed);
    assert!(!shell
        .faces()
        .iter()
        .any(|f| [1005, 1006, 2006].contains(&f.id)));
    for i in 1..=4 {
        let t = d.original_face(1000 + i).unwrap();
        let b = d.original_face(2000 + i).unwrap();
        assert_eq!(t.original.operand_index, 1);
        assert_eq!(b.original.operand_index, 2);
        assert_eq!(t.original.original_id, i);
        assert_eq!(b.original.original_id, i);
        assert!(!t.retrimmed && t.reversed_from_source);
        assert!(b.retrimmed && b.reversed_from_source);
        assert_eq!(
            face(1000 + i).region.classify([0.5, 0.75]).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(
            face(2000 + i).region.classify([0.5, 0.75]).unwrap(),
            TrimLocation::Outside
        );
        assert_eq!(
            face(2000 + i)
                .region
                .surface()
                .jet_ordered(0.5, 0.5, 0)
                .unwrap()[0][0][2],
            4.
        );
    }
    for j in 0..4 {
        assert!(
            matches!(d.edge_source(1020 + j), Some(BlindCylinderEdgeSource::Original { original, retained_height_fraction: None }) if original.operand_index == 1 && original.original_id == 20+j)
        );
        assert!(
            matches!(d.edge_source(2020 + j), Some(BlindCylinderEdgeSource::Section { original_side, native_v }) if original_side.operand_index == 2 && original_side.original_id == 1+j && native_v == 0.5)
        );
        assert!(
            matches!(d.edge_source(2030 + j), Some(BlindCylinderEdgeSource::Original { original, retained_height_fraction: Some([0., 0.5]) }) if original.operand_index == 2 && original.original_id == 30+j)
        );
        assert!(
            matches!(d.vertex_source(2200 + j), Some(BlindCylinderVertexSource::Section { original_vertical_edge, native_v }) if original_vertical_edge.operand_index == 2 && original_vertical_edge.original_id == 30+j && native_v == 0.5)
        );
    }
    let analytic_volume = std::f64::consts::PI * (100. - 4. - 0.75_f64.powi(2));
    assert!(
        d.volume_bounds_mm3()[0] <= analytic_volume && d.volume_bounds_mm3()[1] >= analytic_volume
    );
    let operands = [target.clone(), through.clone(), blind.clone()];
    audit(
        shell,
        &operands,
        |id| d.original_face(id).unwrap(),
        2,
        analytic_volume,
    );

    // Old equal-cap and blind-only admission policies remain strict.
    assert!(sew_closed_native_offset_circular_holes_shell(shell.faces(), 1e-7).is_err());
    assert!(sew_closed_native_offset_blind_holes_shell(shell.faces(), 1e-7).is_err());
    let mut damaged = shell.faces().to_vec();
    damaged.iter_mut().find(|f| f.id == 5).unwrap().reversed = false;
    assert!(sew_closed_native_mixed_offset_holes_shell(&damaged, 1e-7).is_err());
    assert!(matches!(
        offset_cylinder_mixed_difference(&target, &through, &through, 1e-7),
        Err(MultiCylinderDifferenceError::SeparationUnproved { .. })
    ));
    assert!(matches!(
        offset_cylinder_mixed_difference(&target, &blind, &through, 1e-7),
        Err(MultiCylinderDifferenceError::HeightMismatch)
    ));
}

#[test]
fn four_original_mixed_tools_unequal_radii_and_depths_preserve_closed_native_mesh() {
    let target = cyl([0., 0.], 8., [0., 4.]);
    let through = [
        cyl([-3., -2.], 1., [0., 4.]),
        cyl([3., -2.], 0.75, [0., 4.]),
    ];
    let blind = [cyl([-3., 2.], 1.25, [1., 7.]), cyl([3., 2.], 0.5, [3., 7.])];
    let d = offset_cylinder_multi_mixed_difference(&target, &through, &blind, 1e-7).unwrap();
    assert!(d.enclosure_verified() && !d.shell().enclosure_verified());
    assert_eq!(d.native_blind_cut_parameters(), [0.5, 0.25]);
    let shell = d.shell();
    assert_eq!(
        (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            shell.euler_characteristic(),
            shell.genus()
        ),
        (24, 60, 40, -2, 2)
    );
    let face = |id| shell.faces().iter().find(|f| f.id == id).unwrap();
    assert_eq!(face(5).region.loops().len(), 3);
    assert_eq!(face(6).region.loops().len(), 5);
    for (tool, c) in through.iter().enumerate() {
        let off = 1000 * (tool + 1) as u64;
        assert_eq!(
            face(5).region.classify(c.spec().center_mm).unwrap(),
            TrimLocation::Outside
        );
        assert_eq!(
            face(6).region.classify(c.spec().center_mm).unwrap(),
            TrimLocation::Outside
        );
        for i in 1..=4 {
            let src = d.original_face(off + i).unwrap();
            assert_eq!(
                (src.original.operand_index, src.original.original_id),
                (tool + 1, i)
            );
            assert!(!src.retrimmed && src.reversed_from_source);
            assert_eq!(
                face(off + i).region.classify([0.37, 0.73]).unwrap(),
                TrimLocation::Inside
            );
        }
        for j in 0..4 {
            assert!(
                matches!(d.edge_source(off+20+j), Some(BlindCylinderEdgeSource::Original { original, retained_height_fraction: None }) if original.operand_index==tool+1 && original.original_id==20+j)
            );
        }
        assert!(!shell
            .faces()
            .iter()
            .any(|f| [off + 5, off + 6].contains(&f.id)));
    }
    for (i, c) in blind.iter().enumerate() {
        let operand = 3 + i;
        let off = 1000 * operand as u64;
        let q = d.native_blind_cut_parameters()[i];
        assert_eq!(
            face(5).region.classify(c.spec().center_mm).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(
            face(6).region.classify(c.spec().center_mm).unwrap(),
            TrimLocation::Outside
        );
        assert_eq!(
            d.original_face(off + 5).unwrap().original.operand_index,
            operand
        );
        assert!(!face(off + 5).reversed);
        assert!(face(off + 5)
            .region
            .surface()
            .poles()
            .iter()
            .all(|p| p[2] == c.spec().z_mm[0]));
        assert!(!shell.faces().iter().any(|f| f.id == off + 6));
        for j in 1..=4 {
            let src = d.original_face(off + j).unwrap();
            assert_eq!(
                (src.original.operand_index, src.original.original_id),
                (operand, j)
            );
            assert!(src.retrimmed && src.reversed_from_source);
            assert_eq!(
                face(off + j).region.classify([0.37, q * 0.5]).unwrap(),
                TrimLocation::Inside
            );
            assert_eq!(
                face(off + j)
                    .region
                    .classify([0.37, (1. + q) / 2.])
                    .unwrap(),
                TrimLocation::Outside
            );
            let section = face(off + j)
                .region
                .surface()
                .jet_ordered(0.37, q, 0)
                .unwrap()[0][0];
            assert!((section[2] - 4.).abs() < 1e-12);
        }
        for j in 0..4 {
            assert!(
                matches!(d.edge_source(off+20+j), Some(BlindCylinderEdgeSource::Section { original_side,native_v }) if original_side.operand_index==operand && original_side.original_id==1+j && native_v==q)
            );
            assert!(
                matches!(d.edge_source(off+30+j), Some(BlindCylinderEdgeSource::Original { original, retained_height_fraction: Some([0.,end]) }) if original.operand_index==operand && original.original_id==30+j && end==q)
            );
            assert!(
                matches!(d.vertex_source(off+200+j), Some(BlindCylinderVertexSource::Section { original_vertical_edge, native_v }) if original_vertical_edge.operand_index==operand && original_vertical_edge.original_id==30+j && native_v==q)
            );
        }
    }
    let volume = std::f64::consts::PI * (256. - 4. - 2.25 - 4.6875 - 0.25);
    assert!(d.volume_bounds_mm3()[0] <= volume && d.volume_bounds_mm3()[1] >= volume);
    let operands = [
        target.clone(),
        through[0].clone(),
        through[1].clone(),
        blind[0].clone(),
        blind[1].clone(),
    ];
    audit(
        shell,
        &operands,
        |id| d.original_face(id).unwrap(),
        2,
        volume,
    );

    // Unchanged old cap-count restrictions and strict joint separation.
    assert!(sew_closed_native_mixed_offset_holes_shell(shell.faces(), 1e-7).is_err());
    assert!(sew_closed_native_offset_circular_holes_shell(shell.faces(), 1e-7).is_err());
    assert!(sew_closed_native_offset_blind_holes_shell(shell.faces(), 1e-7).is_err());
    let mut damaged = shell.faces().to_vec();
    damaged.iter_mut().find(|f| f.id == 5).unwrap().reversed = false;
    assert!(sew_closed_native_multi_mixed_offset_holes_shell(&damaged, 1e-7).is_err());
    let overlapping = [cyl([-3., -2.], 0.5, [1., 7.]), blind[1].clone()];
    assert!(matches!(
        offset_cylinder_multi_mixed_difference(&target, &through, &overlapping, 1e-7),
        Err(MultiCylinderDifferenceError::SeparationUnproved { .. })
    ));
    assert!(matches!(
        offset_cylinder_multi_mixed_difference(&target, &through[..1], &blind[..1], 1e-7),
        Err(MultiCylinderDifferenceError::UnsupportedToolCount)
    ));

    // Distinct allowed three-tool arrangements retain the correct lower
    // through sets and upper-all cap topology.
    let d = offset_cylinder_multi_mixed_difference(&target, &through, &blind[..1], 1e-7).unwrap();
    assert_eq!(
        (
            d.shell().faces().len(),
            d.shell().edges().len(),
            d.shell().vertex_count(),
            d.shell().genus(),
            d.shell().euler_characteristic()
        ),
        (19, 48, 32, 2, -2)
    );
    let d = offset_cylinder_multi_mixed_difference(&target, &through[..1], &blind, 1e-7).unwrap();
    assert_eq!(
        (
            d.shell().faces().len(),
            d.shell().edges().len(),
            d.shell().vertex_count(),
            d.shell().genus(),
            d.shell().euler_characteristic()
        ),
        (20, 48, 32, 1, 0)
    );
}
