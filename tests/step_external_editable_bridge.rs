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
fn external_tilted_cone_frustum_to_editable_rational_shell_and_boolean() {
    let text = load_fixture("occt_cone_frustum_ap242_mm.stp");
    let file = StepFile::parse(&text).unwrap();
    let analytic = file.external_analytic_solid(64).unwrap();
    let bridged = file.external_analytic_editable_shell(64).unwrap();

    // Exact 8-octant rational ruled frustum + 2 circular caps = 10F / 24E / 16V, genus 0.
    assert_eq!(bridged.shell.faces().len(), 10);
    assert_eq!(bridged.shell.edges().len(), 24);
    assert_eq!(bridged.shell.vertex_count(), 16);
    assert_eq!(bridged.shell.genus(), 0);
    assert!(bridged.max_support_deviation_mm <= 1e-11);

    // Explicit deterministic many-to-one split provenance.
    let cone_src_face = analytic
        .faces()
        .iter()
        .find(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cone { .. }))
        .unwrap();
    let cone_mapped = bridged
        .provenance
        .native_faces_for_source_face(cone_src_face.id);
    assert_eq!(cone_mapped.len(), 8);
    for &nfid in &cone_mapped {
        assert!(matches!(
            bridged.provenance.face_sources[&nfid],
            ExternalFaceProvenance::ChartSplit {
                source_face_id,
                chart_count: 8,
                ..
            } if source_face_id == cone_src_face.id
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

    // Independently verify exact conical surface & outward unit normal on every octant face.
    let ExternalAnalyticFaceSupport::Cone {
        placement,
        radius_mm: r0_mm,
        semi_angle_rad,
    } = cone_src_face.support
    else {
        panic!("expected cone support");
    };
    let slope = semi_angle_rad.tan();
    let (sa, ca) = semi_angle_rad.sin_cos();
    for face in bridged.shell.faces() {
        if !cone_mapped.contains(&face.id) {
            continue;
        }
        assert!(!face.reversed);
        let surf = face.region.surface();
        let (u_ax, v_ax) = surf.axes();
        let [u0, u1] = u_ax.domain();
        let [v0, v1] = v_ax.domain();
        for iu in 0..=4 {
            let u = u0 + (u1 - u0) * (iu as f64 / 4.0);
            for iv in 0..=4 {
                let v = v0 + (v1 - v0) * (iv as f64 / 4.0);
                let jet = surf.jet_ordered(u, v, 1).unwrap();
                let p = jet[0][0];
                let d = [
                    p[0] - placement.origin[0],
                    p[1] - placement.origin[1],
                    p[2] - placement.origin[2],
                ];
                let lx = d[0] * placement.x[0] + d[1] * placement.x[1] + d[2] * placement.x[2];
                let ly = d[0] * placement.y[0] + d[1] * placement.y[1] + d[2] * placement.y[2];
                let lz = d[0] * placement.z[0] + d[1] * placement.z[1] + d[2] * placement.z[2];
                let r = lx.hypot(ly);
                let r_expected = r0_mm + lz * slope;
                assert!(
                    (r - r_expected).abs() <= 1e-11,
                    "cone radial deviation {:.3e} at u={u}, v={v}",
                    (r - r_expected).abs()
                );
                // Outward normal check: cross(du, dv) normalized == analytic cone outward normal.
                let du = jet[1][0];
                let dv = jet[0][1];
                let n = [
                    du[1] * dv[2] - du[2] * dv[1],
                    du[2] * dv[0] - du[0] * dv[2],
                    du[0] * dv[1] - du[1] * dv[0],
                ];
                let n_len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                let nu = [n[0] / n_len, n[1] / n_len, n[2] / n_len];
                let nx_l = nu[0] * placement.x[0] + nu[1] * placement.x[1] + nu[2] * placement.x[2];
                let ny_l = nu[0] * placement.y[0] + nu[1] * placement.y[1] + nu[2] * placement.y[2];
                let nz_l = nu[0] * placement.z[0] + nu[1] * placement.z[1] + nu[2] * placement.z[2];
                let expected_n = [(lx / r) * ca, (ly / r) * ca, -sa];
                let dot_n = nx_l * expected_n[0] + ny_l * expected_n[1] + nz_l * expected_n[2];
                assert!(
                    dot_n >= 1.0 - 1e-11,
                    "cone normal mismatch dot={dot_n:.15} at u={u}, v={v}"
                );
            }
        }
    }

    // Exact analytic mass, area, and centroid agreement (no polygon approximation).
    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, analytic.report().volume_mm3, 1e-8);
    close_rel(m.area_mm2, analytic.report().area_mm2, 1e-8);
    close_pt(m.centroid_mm, analytic.report().centroid_mm, 1e-7);

    // Real downstream native Boolean: cut a 12x12x95 mm coaxial square through-bore
    // (half-diagonal 6*sqrt(2) ~= 8.485 mm < r_bot = 15 mm).
    let tool = oriented_tool_box(&placement, [-6.0, 6.0], [-6.0, 6.0], [-10.0, 85.0]);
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
    let expected_vol = analytic.report().volume_mm3 - 12.0 * 12.0 * 75.0;
    close_rel(m_bool.volume_mm3, expected_vol, 1e-6);

    // Real edited STEP export + re-read round-trip without relaxing tolerance.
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
fn external_tilted_offset_seam_cone_frustum_in_inches_roundtrip() {
    // Independently authored external-style AP242 inch frustum with arbitrary tilted placement,
    // non-zero z0 = 0.5 in, z1 = 2.5 in, r_at(0) = 0.6 in, semi_angle = atan(0.25),
    // and non-zero seam azimuth theta = 0.7 rad.
    let inch = 25.4_f64;
    let origin = [1.2_f64, -0.8, 0.4];
    let z_raw = [0.3_f64, 0.4, 0.8660254037844386];
    let z_len = (z_raw[0] * z_raw[0] + z_raw[1] * z_raw[1] + z_raw[2] * z_raw[2]).sqrt();
    let z_dir = [z_raw[0] / z_len, z_raw[1] / z_len, z_raw[2] / z_len];
    let ref_v = [1.0_f64, 0.0, 0.0];
    let dot_rz = ref_v[0] * z_dir[0] + ref_v[1] * z_dir[1] + ref_v[2] * z_dir[2];
    let x_raw = [
        ref_v[0] - dot_rz * z_dir[0],
        ref_v[1] - dot_rz * z_dir[1],
        ref_v[2] - dot_rz * z_dir[2],
    ];
    let x_len = (x_raw[0] * x_raw[0] + x_raw[1] * x_raw[1] + x_raw[2] * x_raw[2]).sqrt();
    let x_dir = [x_raw[0] / x_len, x_raw[1] / x_len, x_raw[2] / x_len];
    let y_dir = [
        z_dir[1] * x_dir[2] - z_dir[2] * x_dir[1],
        z_dir[2] * x_dir[0] - z_dir[0] * x_dir[2],
        z_dir[0] * x_dir[1] - z_dir[1] * x_dir[0],
    ];
    let to_world = |lx: f64, ly: f64, lz: f64| -> [f64; 3] {
        [
            origin[0] + lx * x_dir[0] + ly * y_dir[0] + lz * z_dir[0],
            origin[1] + lx * x_dir[1] + ly * y_dir[1] + lz * z_dir[1],
            origin[2] + lx * x_dir[2] + ly * y_dir[2] + lz * z_dir[2],
        ]
    };
    let r0 = 0.6_f64;
    let alpha = 0.25_f64.atan();
    let z0 = 0.5_f64;
    let z1 = 2.5_f64;
    let r_bot = r0 + z0 * alpha.tan();
    let r_top = r0 + z1 * alpha.tan();
    let theta = 0.7_f64;
    let (st, ct) = theta.sin_cos();
    let p_bot = to_world(r_bot * ct, r_bot * st, z0);
    let p_top = to_world(r_top * ct, r_top * st, z1);
    let c_bot = to_world(0.0, 0.0, z0);
    let c_top = to_world(0.0, 0.0, z1);
    let seam_raw = [
        p_top[0] - p_bot[0],
        p_top[1] - p_bot[1],
        p_top[2] - p_bot[2],
    ];
    let slant =
        (seam_raw[0] * seam_raw[0] + seam_raw[1] * seam_raw[1] + seam_raw[2] * seam_raw[2]).sqrt();
    let seam_dir = [
        seam_raw[0] / slant,
        seam_raw[1] / slant,
        seam_raw[2] / slant,
    ];
    // Circle placement x-axis aligned to seam azimuth so CIRCLE start point == p_bot / p_top.
    let cx_dir = [
        ct * x_dir[0] + st * y_dir[0],
        ct * x_dir[1] + st * y_dir[1],
        ct * x_dir[2] + st * y_dir[2],
    ];
    let tau = std::f64::consts::TAU;
    let step = format!(
        "ISO-10303-21;\n\
HEADER;\n\
FILE_DESCRIPTION(('Synthetic external tilted inch cone frustum'),'2;1');\n\
FILE_NAME('tilted_inch_frustum.stp','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n\
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\n\
ENDSEC;\n\
DATA;\n\
#1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#2=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
#3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
#4=( CONVERSION_BASED_UNIT('INCH',#3) LENGTH_UNIT() NAMED_UNIT(#2) );\n\
#5=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
#6=( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );\n\
#7=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#4,'distance_accuracy_value','confusion accuracy');\n\
#8=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#7)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#4,#5,#6)) REPRESENTATION_CONTEXT('Context #1','3D Context') );\n\
#9=( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') );\n\
#10=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#11=VERTEX_POINT('',#10);\n\
#12=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#13=VERTEX_POINT('',#12);\n\
#14=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#15=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#16=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#17=AXIS2_PLACEMENT_3D('',#14,#15,#16);\n\
#18=CONICAL_SURFACE('',#17,{:.17e},{:.17e});\n\
#19=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#20=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#21=AXIS2_PLACEMENT_3D('',#19,#15,#20);\n\
#22=PLANE('',#21);\n\
#23=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#24=AXIS2_PLACEMENT_3D('',#23,#15,#20);\n\
#25=PLANE('',#24);\n\
#26=CIRCLE('',#21,{:.17e});\n\
#27=EDGE_CURVE('',#11,#11,#26,.T.);\n\
#28=CIRCLE('',#24,{:.17e});\n\
#29=EDGE_CURVE('',#13,#13,#28,.T.);\n\
#30=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#31=VECTOR('',#30,1.);\n\
#32=LINE('',#10,#31);\n\
#33=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#34=DIRECTION('',(0.,1.));\n\
#35=VECTOR('',#34,{:.17e});\n\
#36=LINE('',#33,#35);\n\
#37=DEFINITIONAL_REPRESENTATION('',(#36),#9);\n\
#38=PCURVE('',#18,#37);\n\
#39=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#40=LINE('',#39,#35);\n\
#41=DEFINITIONAL_REPRESENTATION('',(#40),#9);\n\
#42=PCURVE('',#18,#41);\n\
#43=SEAM_CURVE('',#32,(#38,#42),.CURVE_3D.);\n\
#44=EDGE_CURVE('',#11,#13,#43,.T.);\n\
#45=ORIENTED_EDGE('',*,*,#27,.T.);\n\
#46=ORIENTED_EDGE('',*,*,#44,.T.);\n\
#47=ORIENTED_EDGE('',*,*,#29,.F.);\n\
#48=ORIENTED_EDGE('',*,*,#44,.F.);\n\
#49=EDGE_LOOP('',(#45,#46,#47,#48));\n\
#50=FACE_OUTER_BOUND('',#49,.T.);\n\
#51=ADVANCED_FACE('',(#50),#18,.T.);\n\
#52=ORIENTED_EDGE('',*,*,#27,.F.);\n\
#53=EDGE_LOOP('',(#52));\n\
#54=FACE_OUTER_BOUND('',#53,.T.);\n\
#55=ADVANCED_FACE('',(#54),#22,.F.);\n\
#56=ORIENTED_EDGE('',*,*,#29,.T.);\n\
#57=EDGE_LOOP('',(#56));\n\
#58=FACE_OUTER_BOUND('',#57,.T.);\n\
#59=ADVANCED_FACE('',(#58),#25,.T.);\n\
#60=CLOSED_SHELL('',(#51,#55,#59));\n\
#61=MANIFOLD_SOLID_BREP('TiltedInchFrustum',#60);\n\
ENDSEC;\n\
END-ISO-10303-21;\n",
        p_bot[0], p_bot[1], p_bot[2],
        p_top[0], p_top[1], p_top[2],
        origin[0], origin[1], origin[2],
        z_dir[0], z_dir[1], z_dir[2],
        x_dir[0], x_dir[1], x_dir[2],
        r0, alpha,
        c_bot[0], c_bot[1], c_bot[2],
        cx_dir[0], cx_dir[1], cx_dir[2],
        c_top[0], c_top[1], c_top[2],
        r_bot,
        r_top,
        seam_dir[0], seam_dir[1], seam_dir[2],
        theta, z0, slant,
        theta + tau, z0,
    );

    let file = StepFile::parse(&step).unwrap();
    let analytic = file.external_analytic_solid(61).unwrap();
    let bridged = file.external_analytic_editable_shell(61).unwrap();

    assert_eq!(bridged.shell.faces().len(), 10);
    assert_eq!(bridged.shell.edges().len(), 24);
    assert_eq!(bridged.shell.vertex_count(), 16);
    assert_eq!(bridged.shell.genus(), 0);
    assert!(bridged.max_support_deviation_mm <= 1e-11);
    assert_eq!(
        bridged.provenance.edge_sources[&44],
        ExternalEdgeProvenance::Exact(44)
    );
    assert_eq!(
        bridged.provenance.vertex_sources[&11],
        ExternalVertexProvenance::Exact(11)
    );
    assert_eq!(
        bridged.provenance.vertex_sources[&13],
        ExternalVertexProvenance::Exact(13)
    );

    let r_bot_mm = r_bot * inch;
    let r_top_mm = r_top * inch;
    let h_mm = (z1 - z0) * inch;
    let expected_vol = (std::f64::consts::PI * h_mm / 3.0)
        * (r_bot_mm * r_bot_mm + r_bot_mm * r_top_mm + r_top_mm * r_top_mm);
    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, expected_vol, 1e-8);
    close_rel(m.volume_mm3, analytic.report().volume_mm3, 1e-8);
    close_rel(m.area_mm2, analytic.report().area_mm2, 1e-8);

    // Native STEP export + re-read round-trip in mm without relaxing tolerance.
    let exported = export_edited_shell(&bridged.shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    let m_re = measure_shell(&reread).unwrap();
    close_rel(m_re.volume_mm3, m.volume_mm3, 1e-8);
}

#[test]
fn pointed_cone_returns_typed_refusal() {
    let apex_text = load_fixture("occt_cone_apex_ap242_mm.stp");
    let apex_file = StepFile::parse(&apex_text).unwrap();
    assert_eq!(
        apex_file.external_analytic_editable_shell(35).unwrap_err(),
        ExternalEditableBridgeError::UnsupportedSolidKind(ExternalAnalyticSolidKind::PointedCone)
    );
}
