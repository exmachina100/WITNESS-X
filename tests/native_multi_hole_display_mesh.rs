use std::collections::{BTreeMap, BTreeSet};
use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, offset_cylinder_blind_difference,
        offset_cylinder_through_difference, EmbeddedNativeCylinder, MultiCylinderFaceSource,
        NativeCylinderSpec,
    },
    display_mesh::{
        mesh_native_holed_shell, DisplayMeshError, DisplayMeshOptions, DisplayVertexSource,
        NativeDisplayMesh,
    },
    mesh_export::{export_native_display_mesh, MeshExportError, MeshExportOptions, MeshFormat},
    sewing::NativeHoledTrimShell,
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
        if native.region.loops().len() > 2 {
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
