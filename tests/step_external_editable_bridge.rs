//! Test-first additive bridge from admitted external CAD analytic B-rep solids
//! (tilted convex planar polyhedra and periodic right circular cylinders) to
//! real editable `NativeHoledTrimShell`s with explicit deterministic provenance,
//! exact analytic support verification, downstream native `SolidShellDocument`
//! Booleans, `export_edited_shell` round-trips, and typed refusal of unsupported
//! families.

use std::fs;
use witness_x::brep_boolean::NativeBooleanOperation;
use witness_x::nurbs::{Axis, Surface};
use witness_x::sewing::{
    sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace,
};
use witness_x::shell_boolean::{measure_shell, ShellBooleanOptions, SolidShellDocument};
use witness_x::step::{
    export_edited_shell, ExternalAnalyticFaceSupport, ExternalAnalyticSolidKind,
    ExternalEdgeProvenance, ExternalEditableBridgeError, ExternalFaceProvenance,
    ExternalVertexProvenance, Placement, StepFile,
};
use witness_x::trim::{FreeTrimRegion, UvCurve};

fn load_fixture(name: &str) -> String {
    let path = format!(
        "{}/fixtures/external_analytic/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("failed to read {path}: {e}"))
}

fn close_rel(a: f64, b: f64, tol: f64) {
    let scale = a.abs().max(b.abs()).max(1.0);
    assert!(
        (a - b).abs() <= tol * scale,
        "mismatch: got {a:.12}, expected {b:.12} (diff {:.3e})",
        (a - b).abs()
    );
}

fn close_pt(a: [f64; 3], b: [f64; 3], tol: f64) {
    for k in 0..3 {
        assert!(
            (a[k] - b[k]).abs() <= tol,
            "point[{k}] mismatch: got {:.12}, expected {:.12}",
            a[k],
            b[k]
        );
    }
}

/// Build an exact tilted planar box `NativeHoledTrimShell` in the given frame
/// covering local `[x0, x1] x [y0, y1] x [z0, z1]` to serve as an independent
/// downstream Boolean cutting tool.
fn oriented_tool_box(
    frame: &Placement,
    x: [f64; 2],
    y: [f64; 2],
    z: [f64; 2],
) -> NativeHoledTrimShell {
    let pts = [
        frame.transform([x[0], y[0], z[0]]).unwrap(),
        frame.transform([x[1], y[0], z[0]]).unwrap(),
        frame.transform([x[1], y[1], z[0]]).unwrap(),
        frame.transform([x[0], y[1], z[0]]).unwrap(),
        frame.transform([x[0], y[0], z[1]]).unwrap(),
        frame.transform([x[1], y[0], z[1]]).unwrap(),
        frame.transform([x[1], y[1], z[1]]).unwrap(),
        frame.transform([x[0], y[1], z[1]]).unwrap(),
    ];
    let ax = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let uv_seg =
        |a: [f64; 2], b: [f64; 2]| UvCurve::new(ax.clone(), vec![a, b], vec![1.0, 1.0]).unwrap();
    let quad = |id: u64, c: [usize; 4], arcs: [(u64, [u64; 2]); 4]| {
        let s = Surface::new(
            ax.clone(),
            ax.clone(),
            vec![pts[c[0]], pts[c[1]], pts[c[3]], pts[c[2]]],
            vec![1.0; 4],
        )
        .unwrap();
        let loop_uv = vec![
            uv_seg([0.0, 0.0], [1.0, 0.0]),
            uv_seg([1.0, 0.0], [1.0, 1.0]),
            uv_seg([1.0, 1.0], [0.0, 1.0]),
            uv_seg([0.0, 1.0], [0.0, 0.0]),
        ];
        NativeSewFace {
            id,
            region: FreeTrimRegion::new(s, loop_uv, vec![]).unwrap(),
            reversed: false,
            arcs: arcs
                .into_iter()
                .map(|(edge_id, vertices)| NativeSewArc { edge_id, vertices })
                .collect(),
        }
    };
    let faces = vec![
        quad(
            1,
            [0, 3, 2, 1],
            [(4, [1, 4]), (3, [4, 3]), (2, [3, 2]), (1, [2, 1])],
        ),
        quad(
            2,
            [4, 5, 6, 7],
            [(5, [5, 6]), (6, [6, 7]), (7, [7, 8]), (8, [8, 5])],
        ),
        quad(
            3,
            [0, 1, 5, 4],
            [(1, [1, 2]), (10, [2, 6]), (5, [6, 5]), (9, [5, 1])],
        ),
        quad(
            4,
            [1, 2, 6, 5],
            [(2, [2, 3]), (11, [3, 7]), (6, [7, 6]), (10, [6, 2])],
        ),
        quad(
            5,
            [2, 3, 7, 6],
            [(3, [3, 4]), (12, [4, 8]), (7, [8, 7]), (11, [7, 3])],
        ),
        quad(
            6,
            [3, 0, 4, 7],
            [(4, [4, 1]), (9, [1, 5]), (8, [5, 8]), (12, [8, 4])],
        ),
    ];
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}

#[test]
fn external_tilted_ap214_box_to_editable_shell_and_downstream_boolean() {
    let text = load_fixture("occt_box_ap214_mm.stp");
    let file = StepFile::parse(&text).unwrap();
    let analytic = file.external_analytic_solid(312).unwrap();
    let bridged = file.external_analytic_editable_shell(312).unwrap();

    // Closed sewn topology and exact 1-to-1 provenance.
    assert_eq!(bridged.shell.faces().len(), 6);
    assert_eq!(bridged.shell.edges().len(), 12);
    assert_eq!(bridged.shell.vertex_count(), 8);
    assert_eq!(bridged.shell.genus(), 0);
    assert!(bridged.max_support_deviation_mm <= 1e-11);

    assert_eq!(bridged.provenance.source_solid_id, 312);
    assert_eq!(
        bridged.provenance.source_kind,
        ExternalAnalyticSolidKind::ConvexPlanar
    );
    assert_eq!(bridged.provenance.face_sources.len(), 6);
    assert_eq!(bridged.provenance.edge_sources.len(), 12);
    assert_eq!(bridged.provenance.vertex_sources.len(), 8);
    for f in analytic.faces() {
        let mapped = bridged.provenance.native_faces_for_source_face(f.id);
        assert_eq!(mapped, vec![f.id]);
        assert_eq!(
            bridged.provenance.face_sources[&f.id],
            ExternalFaceProvenance::Exact(f.id)
        );
    }
    assert!(bridged
        .provenance
        .edge_sources
        .values()
        .all(|p| matches!(p, ExternalEdgeProvenance::Exact(_))));
    assert!(bridged
        .provenance
        .vertex_sources
        .values()
        .all(|p| matches!(p, ExternalVertexProvenance::Exact(_))));

    // Exact analytic mass agreement.
    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, analytic.report().volume_mm3, 1e-9);
    close_rel(m.area_mm2, analytic.report().area_mm2, 1e-9);
    close_pt(m.centroid_mm, analytic.report().centroid_mm, 1e-8);

    // Real downstream native Boolean: cut a 30x30x70 mm through-bore centered in the tilted box.
    let ExternalAnalyticFaceSupport::Plane(bottom_frame) = analytic.faces()[0].support else {
        panic!("expected bottom plane");
    };
    let tool = oriented_tool_box(&bottom_frame, [45.0, 75.0], [25.0, 55.0], [-10.0, 60.0]);
    let mut doc = SolidShellDocument::new(bridged.shell.clone()).unwrap();
    let proposal = doc
        .preview(
            &tool,
            NativeBooleanOperation::Difference,
            ShellBooleanOptions::default(),
        )
        .unwrap();
    doc.commit(proposal).unwrap();
    let edited_shell = &doc.solid().shells()[0];
    assert_eq!(edited_shell.genus(), 1);
    let m_bool = measure_shell(edited_shell).unwrap();
    close_rel(m_bool.volume_mm3, 480_000.0 - 30.0 * 30.0 * 50.0, 1e-6);

    // Real edited STEP export + re-read round-trip.
    let exported = export_edited_shell(edited_shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread.genus(), 1);
    let m_re = measure_shell(&reread).unwrap();
    close_rel(m_re.volume_mm3, m_bool.volume_mm3, 1e-9);
}

#[test]
fn external_ap242_inch_box_to_editable_shell_preserves_mm_mass_and_identity() {
    let text = load_fixture("occt_box_ap242_inch.stp");
    let file = StepFile::parse(&text).unwrap();
    let analytic = file.external_analytic_solid(315).unwrap();
    let bridged = file.external_analytic_editable_shell(315).unwrap();

    assert_eq!(bridged.shell.faces().len(), 6);
    assert_eq!(bridged.shell.edges().len(), 12);
    assert_eq!(bridged.shell.vertex_count(), 8);
    assert!(bridged.max_support_deviation_mm <= 1e-11);

    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, analytic.report().volume_mm3, 1e-9);
    close_rel(m.area_mm2, analytic.report().area_mm2, 1e-9);
    close_pt(m.centroid_mm, analytic.report().centroid_mm, 1e-8);

    let exported = export_edited_shell(&bridged.shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    let m_re = measure_shell(&reread).unwrap();
    close_rel(m_re.volume_mm3, m.volume_mm3, 1e-9);
}

#[test]
fn external_tilted_periodic_cylinder_to_editable_rational_shell_and_boolean() {
    let text = load_fixture("occt_cylinder_ap214_mm.stp");
    let file = StepFile::parse(&text).unwrap();
    let analytic = file.external_analytic_solid(87).unwrap();
    let bridged = file.external_analytic_editable_shell(87).unwrap();

    // Exact 8-octant rational cylinder + 2 circular caps = 10F / 24E / 16V, genus 0.
    assert_eq!(bridged.shell.faces().len(), 10);
    assert_eq!(bridged.shell.edges().len(), 24);
    assert_eq!(bridged.shell.vertex_count(), 16);
    assert_eq!(bridged.shell.genus(), 0);
    assert!(bridged.max_support_deviation_mm <= 1e-11);

    // Explicit deterministic many-to-one split provenance.
    let cyl_src_face = analytic
        .faces()
        .iter()
        .find(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cylinder { .. }))
        .unwrap();
    let cyl_mapped = bridged
        .provenance
        .native_faces_for_source_face(cyl_src_face.id);
    assert_eq!(cyl_mapped.len(), 8);
    for &nfid in &cyl_mapped {
        assert!(matches!(
            bridged.provenance.face_sources[&nfid],
            ExternalFaceProvenance::ChartSplit {
                source_face_id,
                chart_count: 8,
                ..
            } if source_face_id == cyl_src_face.id
        ));
    }
    let exact_face_count = bridged
        .provenance
        .face_sources
        .values()
        .filter(|p| matches!(p, ExternalFaceProvenance::Exact(_)))
        .count();
    assert_eq!(exact_face_count, 2);

    let split_edge_count = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| matches!(p, ExternalEdgeProvenance::SplitFromEdge { .. }))
        .count();
    let exact_edge_count = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| matches!(p, ExternalEdgeProvenance::Exact(_)))
        .count();
    let chart_seam_count = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| matches!(p, ExternalEdgeProvenance::ChartSplitOnFace { .. }))
        .count();
    assert_eq!(split_edge_count, 16);
    assert_eq!(exact_edge_count, 1);
    assert_eq!(chart_seam_count, 7);

    let exact_v_count = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::Exact(_)))
        .count();
    let split_v_count = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::ChartSplitOnEdge { .. }))
        .count();
    assert_eq!(exact_v_count, 2);
    assert_eq!(split_v_count, 14);

    // Exact analytic mass agreement (no polygon approximation!).
    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, analytic.report().volume_mm3, 1e-8);
    close_rel(m.area_mm2, analytic.report().area_mm2, 1e-8);
    close_pt(m.centroid_mm, analytic.report().centroid_mm, 1e-7);

    // Real downstream native Boolean: cut a 20x20x110 mm coaxial square through-bore.
    let ExternalAnalyticFaceSupport::Cylinder { placement, .. } = cyl_src_face.support else {
        panic!("expected cylinder support");
    };
    let tool = oriented_tool_box(&placement, [-10.0, 10.0], [-10.0, 10.0], [-10.0, 100.0]);
    let mut doc = SolidShellDocument::new(bridged.shell.clone()).unwrap();
    let proposal = doc
        .preview(
            &tool,
            NativeBooleanOperation::Difference,
            ShellBooleanOptions::default(),
        )
        .unwrap();
    doc.commit(proposal).unwrap();
    let edited_shell = &doc.solid().shells()[0];
    assert_eq!(edited_shell.genus(), 1);
    let m_bool = measure_shell(edited_shell).unwrap();
    let expected_vol = analytic.report().volume_mm3 - 20.0 * 20.0 * 90.0;
    close_rel(m_bool.volume_mm3, expected_vol, 1e-6);

    // Real edited STEP export + re-read round-trip.
    let exported = export_edited_shell(edited_shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread.genus(), 1);
    let m_re = measure_shell(&reread).unwrap();
    close_rel(m_re.volume_mm3, m_bool.volume_mm3, 1e-8);
}

#[test]
fn unsupported_cone_families_return_typed_refusal() {
    let frustum_text = load_fixture("occt_cone_frustum_ap242_mm.stp");
    let frustum_file = StepFile::parse(&frustum_text).unwrap();
    assert_eq!(
        frustum_file
            .external_analytic_editable_shell(64)
            .unwrap_err(),
        ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::ConeFrustum)
    );

    let apex_text = load_fixture("occt_cone_apex_ap242_mm.stp");
    let apex_file = StepFile::parse(&apex_text).unwrap();
    assert_eq!(
        apex_file.external_analytic_editable_shell(35).unwrap_err(),
        ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::PointedCone)
    );
}
