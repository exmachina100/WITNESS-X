//! Disposable native-to-browser filled mesh preview. No existing app pin.
use std::{env, fmt::Write, fs, path::Path};
use witness_x::{
    display_mesh::{mesh_native_holed_shell, DisplayMeshOptions, NativeDisplayMesh},
    graph_lens::{
        build_graph_slab, graph_slab_ellipse_boolean, EmbeddedGraphSlab, GraphEllipseSpec,
        GraphLensBooleanOp,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
};
fn fixture(reversed: bool) -> (EmbeddedGraphSlab, EmbeddedGraphSlab, GraphEllipseSpec) {
    let axes = if reversed { [1, 0, 2] } else { [0, 1, 2] };
    let spec = GraphEllipseSpec {
        center: [0., 0.],
        radii: [1., 0.5],
        height_scale_mm: 0.125,
    };
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [-2., 0., 2.];
    let xx = [4., -4., 4.];
    let make = |b: bool| {
        let poles = (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let mut p = [0.; 3];
                    p[axes[0]] = x[i];
                    p[axes[1]] = x[j];
                    p[axes[2]] = xx[i] / 8. + xx[j] / 8. + x[i] * x[j] / 16.;
                    if b {
                        p[axes[2]] -= 0.125 * (xx[i] + 4. * xx[j] - 1.);
                    }
                    p
                })
            })
            .collect();
        let s = Surface::new(axis.clone(), axis.clone(), poles, vec![1.; 9]).unwrap();
        if reversed {
            reparameterize(
                &s,
                &UvAffineMap::new([[0., 1.]; 2], [[2., 6.], [-4., 4.]], false, [true, false])
                    .unwrap(),
            )
            .unwrap()
        } else {
            s
        }
    };
    let a = make(false);
    let b = make(true);
    let lower = a
        .poles()
        .iter()
        .map(|&p| {
            let mut q = p;
            q[2] = -8.;
            q
        })
        .collect();
    let low = Surface::new(a.axes().0.clone(), a.axes().1.clone(), lower, vec![1.; 9]).unwrap();
    (
        build_graph_slab(&low, &a, axes, 1e-8).unwrap(),
        build_graph_slab(&low, &b, axes, 1e-8).unwrap(),
        spec,
    )
}
fn options() -> DisplayMeshOptions {
    DisplayMeshOptions {
        edge_divisions: 12,
        radial_divisions: 12,
        sampled_deviation_mm: 0.12,
        seam_gap_mm: 1e-8,
    }
}
fn fixture_mesh(reversed: bool) -> NativeDisplayMesh {
    let (a, b, spec) = fixture(reversed);
    let solid = graph_slab_ellipse_boolean(&a, &b, GraphLensBooleanOp::Union, spec, 1e-6).unwrap();
    mesh_native_holed_shell(solid.shell(), options()).unwrap()
}
fn payload(mesh: &NativeDisplayMesh) -> String {
    let mut json = String::from("{\"vertices\":[");
    for (i, v) in mesh.vertices.iter().enumerate() {
        if i != 0 {
            json.push(',');
        }
        let [x, y, z] = v.position_mm;
        write!(json, "[{x:.17e},{y:.17e},{z:.17e}]").unwrap();
    }
    json.push_str("],\"triangles\":[");
    for (i, t) in mesh.triangles.iter().enumerate() {
        if i != 0 {
            json.push(',');
        }
        let [a, b, c] = t.corners.map(|c| c.vertex);
        write!(json, "[{},[{a},{b},{c}]]", t.face_id).unwrap();
    }
    json.push_str("],\"edges\":[");
    for (i, e) in mesh.edges.iter().enumerate() {
        if i != 0 {
            json.push(',');
        }
        write!(json, "[{},", e.edge_id).unwrap();
        write!(json, "{:?}]", e.samples).unwrap();
    }
    json.push_str("]}");
    json
}
fn render(mesh: &NativeDisplayMesh, path: &Path) {
    let json = payload(mesh);
    let template = include_str!("wx_native_display_preview.html");
    fs::write(path, template.replace("/*NATIVE_MESH_JSON*/null", &json)).unwrap();
}
fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    if args.len() != 2 || args[0] != "--out" {
        eprintln!("Usage: wx_native_display_mesh --out preview.html");
        std::process::exit(2);
    }
    let mesh = fixture_mesh(false);
    render(&mesh, Path::new(&args[1]));
    println!("native display vertices={} triangles={} edges={} hole_faces={} sampled_surface_gap={:.12e} sampled_chord_gap={:.12e} shared_gap={:.12e}",
        mesh.vertices.len(),mesh.triangles.len(),mesh.edges.len(),mesh.evidence.hole_faces,mesh.evidence.max_surface_triangle_sample_mm,mesh.evidence.max_boundary_chord_sample_mm,mesh.evidence.max_shared_gap_mm);
}
#[cfg(test)]
mod tests {
    use super::*;
    use witness_x::display_mesh::{DisplayMeshError, DisplayVertexSource};
    use witness_x::trim::TrimLocation;
    #[test]
    fn native_trimmed_annulus_filled_and_shared_edge_identity() {
        for reversed in [false, true] {
            let (a, b, spec) = fixture(reversed);
            let solid =
                graph_slab_ellipse_boolean(&a, &b, GraphLensBooleanOp::Union, spec, 1e-6).unwrap();
            let shell = solid.shell();
            let mesh = mesh_native_holed_shell(shell, options()).unwrap();
            assert_eq!(
                (
                    mesh.evidence.native_faces,
                    mesh.evidence.native_edges,
                    mesh.evidence.native_vertices,
                    mesh.evidence.mesh_euler,
                    mesh.evidence.hole_faces
                ),
                (7, 16, 12, 2, 1)
            );
            assert_eq!(mesh.edges.len(), 16);
            assert!(mesh.triangles.len() > 1000);
            let mut max_lift = 0.0_f64;
            for t in &mesh.triangles {
                let f = shell.faces().iter().find(|f| f.id == t.face_id).unwrap();
                let center =
                    std::array::from_fn(|k| t.corners.iter().map(|c| c.uv[k]).sum::<f64>() / 3.);
                assert_eq!(f.region.classify(center).unwrap(), TrimLocation::Inside);
                for c in t.corners {
                    let source = f.region.surface().jet_ordered(c.uv[0], c.uv[1], 0).unwrap()[0][0];
                    let p = mesh.vertices[c.vertex].position_mm;
                    max_lift = max_lift.max(
                        (source[0] - p[0])
                            .hypot(source[1] - p[1])
                            .hypot(source[2] - p[2]),
                    );
                    let n = c.normal;
                    assert!((n[0].hypot(n[1]).hypot(n[2]) - 1.).abs() < 1e-12);
                }
            }
            assert!(max_lift <= 1e-8);
            for e in &mesh.edges {
                let original = shell.edges().iter().find(|s| s.id == e.edge_id).unwrap();
                assert_eq!(e.face_ids, original.uses.map(|u| u.face_id));
                assert_eq!(e.samples.len(), options().edge_divisions + 1);
                for (k, &idx) in e.samples.iter().enumerate() {
                    let expected = if k == 0 {
                        DisplayVertexSource::NativeVertex(e.endpoint_ids[0])
                    } else if k == options().edge_divisions {
                        DisplayVertexSource::NativeVertex(e.endpoint_ids[1])
                    } else {
                        DisplayVertexSource::NativeEdgeSample {
                            edge_id: e.edge_id,
                            ordinal: k,
                            divisions: options().edge_divisions,
                        }
                    };
                    assert_eq!(mesh.vertices[idx].source, expected);
                }
            }
            let annulus = shell
                .faces()
                .iter()
                .find(|f| f.region.loops().len() == 2)
                .unwrap();
            let center = [
                annulus.region.surface().axes().0.domain(),
                annulus.region.surface().axes().1.domain(),
            ]
            .map(|[lo, hi]| (lo + hi) * 0.5);
            // No annulus triangle contains the actual hole center.
            for t in mesh.triangles.iter().filter(|t| t.face_id == annulus.id) {
                let [a, b, c] = t.corners.map(|c| c.uv);
                let cross = |u: [f64; 2], v: [f64; 2]| {
                    (v[0] - u[0]) * (center[1] - u[1]) - (v[1] - u[1]) * (center[0] - u[0])
                };
                let s = [cross(a, b), cross(b, c), cross(c, a)];
                assert!(!(s.iter().all(|v| *v >= 0.) || s.iter().all(|v| *v <= 0.)));
            }
            assert_eq!(mesh, mesh_native_holed_shell(shell, options()).unwrap());
            let mut too_strict = options();
            too_strict.sampled_deviation_mm = 1e-12;
            assert!(matches!(
                mesh_native_holed_shell(shell, too_strict),
                Err(DisplayMeshError::Tolerance { .. })
            ));
            println!("reversed={reversed} vertices={} triangle_count={} max_lift={max_lift:.12e} surface_sample={:.12e} chord_sample={:.12e}",mesh.vertices.len(),mesh.triangles.len(),mesh.evidence.max_surface_triangle_sample_mm,mesh.evidence.max_boundary_chord_sample_mm);
        }
    }
    #[test]
    fn actual_native_disk_shell_and_invalid_options() {
        let (a, _, _) = fixture(false);
        let mesh = witness_x::display_mesh::mesh_native_shell(a.shell(), options()).unwrap();
        assert_eq!(
            (
                mesh.evidence.native_faces,
                mesh.evidence.hole_faces,
                mesh.evidence.mesh_euler
            ),
            (6, 0, 2)
        );
        let mut invalid = options();
        invalid.edge_divisions = 0;
        assert_eq!(
            witness_x::display_mesh::mesh_native_shell(a.shell(), invalid),
            Err(DisplayMeshError::InvalidOptions)
        );
    }
}
