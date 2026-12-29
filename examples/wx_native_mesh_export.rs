//! Disposable actual native curved mesh export. No existing app pin.
use std::{env, fmt::Write, fs, path::Path};
use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, offset_cylinder_blind_difference, offset_cylinder_mixed_difference,
        offset_cylinder_multi_mixed_difference, offset_cylinder_through_difference,
        NativeCylinderSpec,
    },
    display_mesh::{mesh_native_holed_shell, DisplayMeshOptions, NativeDisplayMesh},
    graph_lens::{
        build_graph_slab, graph_slab_ellipse_boolean, EmbeddedGraphSlab, GraphEllipseSpec,
        GraphLensBooleanOp,
    },
    mesh_export::{export_native_display_mesh, MeshExportOptions, MeshFormat},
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
fn native_reference(mesh: &NativeDisplayMesh) -> String {
    let mut json = String::from("{\"vertices\":[");
    for (i, v) in mesh.vertices.iter().enumerate() {
        if i > 0 {
            json.push(',');
        }
        let [x, y, z] = v.position_mm;
        write!(json, "[{x:.17e},{y:.17e},{z:.17e}]").unwrap();
    }
    json.push_str("],\"triangles\":[");
    for (i, t) in mesh.triangles.iter().enumerate() {
        if i > 0 {
            json.push(',');
        }
        let [a, b, c] = t.corners.map(|c| c.vertex);
        write!(json, "[{},[{a},{b},{c}]]", t.face_id).unwrap();
    }
    json.push_str("],\"edges\":[");
    for (i, e) in mesh.edges.iter().enumerate() {
        if i > 0 {
            json.push(',');
        }
        write!(json, "[{}, {:?}]", e.edge_id, e.samples).unwrap();
    }
    json.push_str("]}");
    json
}
fn multi_hole_fixture(blind: bool) -> NativeDisplayMesh {
    let cylinder = |center_mm, radius_mm, z_mm| {
        build_native_cylinder(
            NativeCylinderSpec {
                center_mm,
                radius_mm,
                z_mm,
            },
            1e-7,
        )
        .unwrap()
    };
    let target = cylinder([0., 0.], 5., [0., 4.]);
    let first_z = if blind { [1., 7.] } else { [0., 4.] };
    let second_z = if blind { [3., 5.] } else { [0., 4.] };
    let tools = [
        cylinder([1.5, 0.], 1., first_z),
        cylinder([-2., 1.], 0.75, second_z),
    ];
    let options = DisplayMeshOptions {
        edge_divisions: 16,
        radial_divisions: 12,
        ..DisplayMeshOptions::default()
    };
    if blind {
        let solid = offset_cylinder_blind_difference(&target, &tools, 1e-7).unwrap();
        mesh_native_holed_shell(solid.shell(), options).unwrap()
    } else {
        let solid = offset_cylinder_through_difference(&target, &tools, 1e-7).unwrap();
        mesh_native_holed_shell(solid.shell(), options).unwrap()
    }
}
fn mixed_cavity_fixture() -> NativeDisplayMesh {
    let cylinder = |center_mm, radius_mm, z_mm| {
        build_native_cylinder(
            NativeCylinderSpec {
                center_mm,
                radius_mm,
                z_mm,
            },
            1e-7,
        )
        .unwrap()
    };
    let target = cylinder([0., 0.], 5., [0., 4.]);
    let through = cylinder([1.5, 0.], 1., [0., 4.]);
    let blind = cylinder([-2., 1.], 0.75, [3., 5.]);
    let solid = offset_cylinder_mixed_difference(&target, &through, &blind, 1e-7).unwrap();
    mesh_native_holed_shell(
        solid.shell(),
        DisplayMeshOptions {
            edge_divisions: 16,
            radial_divisions: 12,
            ..DisplayMeshOptions::default()
        },
    )
    .unwrap()
}
fn multi_mixed_cavity_fixture() -> NativeDisplayMesh {
    let cylinder = |center_mm, radius_mm, z_mm| {
        build_native_cylinder(
            NativeCylinderSpec {
                center_mm,
                radius_mm,
                z_mm,
            },
            1e-7,
        )
        .unwrap()
    };
    let target = cylinder([0., 0.], 8., [0., 4.]);
    let through = [
        cylinder([-3., -2.], 1., [0., 4.]),
        cylinder([3., -2.], 0.75, [0., 4.]),
    ];
    let blind = [
        cylinder([-3., 2.], 1.25, [1., 7.]),
        cylinder([3., 2.], 0.5, [3., 7.]),
    ];
    let solid = offset_cylinder_multi_mixed_difference(&target, &through, &blind, 1e-7).unwrap();
    mesh_native_holed_shell(
        solid.shell(),
        DisplayMeshOptions {
            edge_divisions: 16,
            radial_divisions: 12,
            ..DisplayMeshOptions::default()
        },
    )
    .unwrap()
}
fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    if !matches!(args.as_slice(), [flag, _] if flag == "--out")
        && !matches!(args.as_slice(), [flag, _, profile, name]
            if flag == "--out" && profile == "--profile"
                && matches!(name.as_str(), "blind-two" | "through-two" | "mixed-cavity" | "multi-mixed-cavity"))
    {
        eprintln!("Usage: wx_native_mesh_export --out directory [--profile blind-two|through-two|mixed-cavity|multi-mixed-cavity]");
        std::process::exit(2);
    }
    let dir = Path::new(&args[1]);
    fs::create_dir_all(dir).unwrap();
    let mesh = match args.get(3).map(String::as_str) {
        Some("blind-two") => multi_hole_fixture(true),
        Some("through-two") => multi_hole_fixture(false),
        Some("mixed-cavity") => mixed_cavity_fixture(),
        Some("multi-mixed-cavity") => multi_mixed_cavity_fixture(),
        _ => fixture_mesh(false),
    };
    fs::write(dir.join("native-reference.json"), native_reference(&mesh)).unwrap();
    for (fmt, name) in [
        (MeshFormat::StlBinary, "native.stl"),
        (MeshFormat::Obj, "native.obj"),
        (MeshFormat::ThreeMf, "native.3mf"),
    ] {
        let result = export_native_display_mesh(&mesh, fmt, MeshExportOptions::default()).unwrap();
        fs::write(dir.join(name), &result.bytes).unwrap();
        println!("{fmt:?} bytes={} vertices={} triangles={} euler={} volume={:.12e} quantization={:.12e}",result.bytes.len(),result.evidence.vertices,result.evidence.triangles,result.evidence.euler_characteristic,result.evidence.signed_mesh_volume_mm3,result.evidence.max_serialization_position_gap_mm);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use witness_x::mesh_export::MeshExportError;
    #[test]
    fn actual_native_curved_annulus_three_mesh_formats() {
        for rev in [false, true] {
            let mesh = fixture_mesh(rev);
            for fmt in [MeshFormat::StlBinary, MeshFormat::Obj, MeshFormat::ThreeMf] {
                let a =
                    export_native_display_mesh(&mesh, fmt, MeshExportOptions::default()).unwrap();
                assert_eq!(
                    a,
                    export_native_display_mesh(&mesh, fmt, MeshExportOptions::default()).unwrap()
                );
                assert_eq!(
                    (
                        a.evidence.vertices,
                        a.evidence.triangles,
                        a.evidence.euler_characteristic
                    ),
                    (mesh.vertices.len(), mesh.triangles.len(), 2)
                );
                assert!(a.evidence.signed_mesh_volume_mm3 > 0.);
                assert_eq!(a.evidence.native_id_groups, fmt == MeshFormat::Obj);
                match fmt {
                    MeshFormat::StlBinary => {
                        assert_eq!(a.bytes.len(), 84 + 50 * mesh.triangles.len());
                        assert_eq!(
                            u32::from_le_bytes(a.bytes[80..84].try_into().unwrap()) as usize,
                            mesh.triangles.len()
                        );
                        assert!(a.evidence.max_serialization_position_gap_mm <= 1e-5);
                    }
                    MeshFormat::Obj => {
                        let s = std::str::from_utf8(&a.bytes).unwrap();
                        assert_eq!(
                            s.lines().filter(|l| l.starts_with("f ")).count(),
                            mesh.triangles.len()
                        );
                        assert_eq!(
                            s.lines().filter(|l| l.starts_with("l ")).count(),
                            mesh.edges.len()
                        );
                    }
                    MeshFormat::ThreeMf => {
                        assert_eq!(&a.bytes[..4], b"PK\x03\x04");
                        assert_eq!(
                            &a.bytes[a.bytes.len() - 22..a.bytes.len() - 18],
                            b"PK\x05\x06"
                        );
                    }
                }
                println!(
                    "reversed={rev} format={fmt:?} bytes={} mesh_volume={:.12e} gap={:.12e}",
                    a.bytes.len(),
                    a.evidence.signed_mesh_volume_mm3,
                    a.evidence.max_serialization_position_gap_mm
                );
            }
        }
    }
    #[test]
    fn bad_incidence_quantization_and_orientation_refuse() {
        let mesh = fixture_mesh(false);
        let mut open = mesh.clone();
        open.triangles.pop();
        assert_eq!(
            export_native_display_mesh(&open, MeshFormat::ThreeMf, MeshExportOptions::default()),
            Err(MeshExportError::InvalidTopology)
        );
        let mut flipped = mesh.clone();
        flipped.triangles[0].corners.swap(1, 2);
        assert!(export_native_display_mesh(
            &flipped,
            MeshFormat::Obj,
            MeshExportOptions::default()
        )
        .is_err());
        let strict = MeshExportOptions {
            stl_quantization_mm: 1e-15,
        };
        assert!(matches!(
            export_native_display_mesh(&mesh, MeshFormat::StlBinary, strict),
            Err(MeshExportError::Quantization { .. })
        ));
        let mut invalid = mesh.clone();
        invalid.vertices[0].position_mm[0] = f64::NAN;
        assert_eq!(
            export_native_display_mesh(
                &invalid,
                MeshFormat::StlBinary,
                MeshExportOptions::default()
            ),
            Err(MeshExportError::InvalidInput)
        );
    }
}
