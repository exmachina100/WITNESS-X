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

#[test]
fn cylinder_generated_ids_near_u64_limit_refuse_without_wrap_or_panic() {
    let text = load_fixture("occt_cylinder_ap214_mm.stp");
    // Replace the actual seam EDGE_CURVE entity and its references, without
    // touching #700 or unrelated numeric literals.
    let mut mutated = String::new();
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        mutated.push(c);
        if c == '#' {
            let mut digits = String::new();
            while chars.peek().is_some_and(|x| x.is_ascii_digit()) {
                digits.push(chars.next().unwrap());
            }
            if digits == "70" {
                mutated.push_str(&u64::MAX.to_string());
            } else {
                mutated.push_str(&digits);
            }
        }
    }
    let file = StepFile::parse(&mutated).unwrap();
    let analytic = file.external_analytic_solid(87).unwrap();
    let result = analytic.to_editable_native_shell();
    assert_eq!(
        result.unwrap_err(),
        ExternalEditableBridgeError::Geometry(witness_x::Error::InvalidInput),
        "identity exhaustion must refuse before sewing or wrapping"
    );
}

fn actual_solid_id(text: &str) -> u64 {
    text.lines()
        .find_map(|line| {
            let (id, entity) = line.trim().split_once('=')?;
            entity
                .trim_start()
                .starts_with("MANIFOLD_SOLID_BREP")
                .then(|| id.trim().trim_start_matches('#').parse().unwrap())
        })
        .unwrap()
}

fn validate_actual_identity(
    file: &StepFile,
    analytic: &witness_x::step::ExternalAnalyticSolid,
    b: &witness_x::step::ExternalEditableSolid,
) {
    use std::collections::BTreeSet;
    use witness_x::step::Value;
    let p = &b.provenance;
    assert_eq!(
        p.face_sources.keys().copied().collect::<BTreeSet<_>>(),
        b.shell.faces().iter().map(|f| f.id).collect()
    );
    assert_eq!(
        p.edge_sources.keys().copied().collect::<BTreeSet<_>>(),
        b.shell.edges().iter().map(|e| e.id).collect()
    );
    let verts = b
        .shell
        .faces()
        .iter()
        .flat_map(|f| f.arcs.iter().flat_map(|a| a.vertices))
        .collect::<BTreeSet<_>>();
    assert_eq!(
        p.vertex_sources.keys().copied().collect::<BTreeSet<_>>(),
        verts
    );
    let source_face_ids = analytic
        .faces()
        .iter()
        .map(|f| f.id)
        .collect::<BTreeSet<_>>();
    let mut source_edge_ids = BTreeSet::new();
    let mut source_vertex_ids = BTreeSet::new();
    for faceid in &source_face_ids {
        let args = file
            .entity(*faceid)
            .unwrap()
            .component("ADVANCED_FACE")
            .unwrap()
            .to_vec();
        let Value::List(bounds) = &args[1] else {
            panic!("bounds")
        };
        for bound in bounds {
            let Value::Ref(bound_id) = bound else {
                panic!("bound id")
            };
            let bound = file.entity(*bound_id).unwrap();
            let args = bound
                .component("FACE_OUTER_BOUND")
                .or_else(|| bound.component("FACE_BOUND"))
                .unwrap();
            let Value::Ref(loopid) = args[1] else {
                panic!("loop id")
            };
            let args = file.entity(loopid).unwrap().component("EDGE_LOOP").unwrap();
            let Value::List(uses) = &args[1] else {
                panic!("edge uses")
            };
            for u in uses {
                let Value::Ref(id) = u else { panic!("use id") };
                let args = file
                    .entity(*id)
                    .unwrap()
                    .component("ORIENTED_EDGE")
                    .unwrap();
                let Value::Ref(eid) = args[3] else {
                    panic!("edge id")
                };
                source_edge_ids.insert(eid);
                let args = file.entity(eid).unwrap().component("EDGE_CURVE").unwrap();
                for v in &args[1..3] {
                    let Value::Ref(id) = v else {
                        panic!("vertex id")
                    };
                    source_vertex_ids.insert(*id);
                }
            }
        }
    }
    assert_eq!(source_edge_ids.len(), analytic.report().edge_count);
    assert_eq!(source_vertex_ids.len(), analytic.report().vertex_count);
    for e in p.edge_sources.values() {
        match *e {
            ExternalEdgeProvenance::Exact(id)
            | ExternalEdgeProvenance::SplitFromEdge {
                source_edge_id: id, ..
            } => assert!(source_edge_ids.contains(&id)),
            ExternalEdgeProvenance::ChartSplitOnFace { source_face_id, .. } => {
                assert!(source_face_ids.contains(&source_face_id))
            }
        }
    }
    for v in p.vertex_sources.values() {
        match *v {
            ExternalVertexProvenance::Exact(id) => assert!(source_vertex_ids.contains(&id)),
            ExternalVertexProvenance::ChartSplitOnEdge { source_edge_id, .. } => {
                assert!(source_edge_ids.contains(&source_edge_id))
            }
        }
    }
    for id in &source_edge_ids {
        let mapped = p.native_edges_for_source_edge(*id);
        assert!(!mapped.is_empty());
        if mapped.len() > 1 {
            let segments = mapped
                .iter()
                .map(|id| match p.edge_sources[id] {
                    ExternalEdgeProvenance::SplitFromEdge {
                        segment_index,
                        segment_count,
                        ..
                    } => {
                        assert_eq!(segment_count as usize, mapped.len());
                        segment_index
                    }
                    _ => panic!("split missing source"),
                })
                .collect::<BTreeSet<_>>();
            assert_eq!(segments, (0..mapped.len() as u8).collect());
        }
    }
    // Exact source vertex identity must also map to its original geometric
    // location, converted using the admitted physical unit scale.
    for (&nid, prov) in &p.vertex_sources {
        let ExternalVertexProvenance::Exact(source) = *prov else {
            continue;
        };
        let args = file
            .entity(source)
            .unwrap()
            .component("VERTEX_POINT")
            .unwrap();
        let Value::Ref(pid) = args[1] else {
            panic!("point id")
        };
        let args = file
            .entity(pid)
            .unwrap()
            .component("CARTESIAN_POINT")
            .unwrap();
        let Value::List(coords) = &args[1] else {
            panic!("coordinates")
        };
        let world: [f64; 3] = std::array::from_fn(|k| match coords[k] {
            Value::Real(x) => x * analytic.report().length_scale_mm,
            Value::Integer(x) => x as f64 * analytic.report().length_scale_mm,
            _ => panic!("point number"),
        });
        for face in b.shell.faces() {
            for (i, arc) in face.arcs.iter().enumerate() {
                for (side, id) in arc.vertices.iter().enumerate() {
                    if *id != nid {
                        continue;
                    }
                    let (r, j) = b.shell.ring_arc(face.id, i).unwrap();
                    let pcurve = &face.region.loops()[r][j];
                    let q = pcurve
                        .lifted_jet(face.region.surface(), pcurve.axis().domain()[side])
                        .unwrap()[0];
                    close_pt(q, world, 1e-6);
                }
            }
        }
    }
    let mut max_seam: f64 = 0.;
    for edge in b.shell.edges() {
        assert!(edge.evidence.lift_gap_bound_mm <= 1e-6);
        let lift = |u: &witness_x::sewing::NativeSewUse, t: f64| {
            let f = b.shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
            let (ring, arc) = b.shell.ring_arc(u.face_id, u.arc_index).unwrap();
            let arc = &f.region.loops()[ring][arc];
            let [lo, hi] = arc.axis().domain();
            arc.lifted_jet(f.region.surface(), lo + (hi - lo) * t)
                .unwrap()[0]
        };
        let a = &edge.uses[0];
        let q = &edge.uses[1];
        let aligned = |u: &witness_x::sewing::NativeSewUse| {
            let f = b.shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
            f.arcs[u.arc_index].vertices[0] == a.vertices[0]
        };
        for i in 0..=256 {
            let t = i as f64 / 256.;
            let p = lift(a, if aligned(a) { t } else { 1. - t });
            let r = lift(q, if aligned(q) { t } else { 1. - t });
            let gap = (0..3).map(|k| (p[k] - r[k]).powi(2)).sum::<f64>().sqrt();
            max_seam = max_seam.max(gap);
            assert!(gap <= edge.evidence.lift_gap_bound_mm + 1e-12)
        }
    }
    println!(
        "actual identity and whole seam: edges={} max_sample={max_seam:.17e}",
        b.shell.edges().len()
    );
}

#[test]
fn actual_occt_editable_bridge_corpus() {
    // The independent Python oracle writes genuinely generated STEP files;
    // source-only fixtures are never silently used as actual OCCT evidence.
    let Ok(dir) = std::env::var("WX_EDITABLE_OCCT_INPUT") else {
        eprintln!("actual OCCT corpus not requested");
        return;
    };
    let out = std::env::var("WX_EDITABLE_OCCT_OUTPUT").unwrap();
    fs::create_dir_all(&out).unwrap();
    for name in [
        "box_ap214_mm",
        "box_ap242_inch",
        "cylinder_ap214_mm",
        "cylinder_ap242_inch",
    ] {
        let text = fs::read_to_string(format!("{dir}/{name}.step")).unwrap();
        let file = StepFile::parse(&text).unwrap();
        let id = actual_solid_id(&text);
        let analytic = file.external_analytic_solid(id).unwrap();
        let b = file.external_analytic_editable_shell(id).unwrap();
        validate_actual_identity(&file, &analytic, &b);
        if name == "cylinder_ap214_mm" {
            let corrupted = text.replace(
                "#68 = DIRECTION('',(0.,1.));",
                "#68 = DIRECTION('',(5.E-10,1.));",
            );
            assert_ne!(text, corrupted);
            assert!(StepFile::parse(&corrupted)
                .unwrap()
                .external_analytic_editable_shell(id)
                .is_err());
        }
        let native = export_edited_shell(&b.shell).unwrap();
        fs::write(format!("{out}/{name}-bridge.step"), &native.text).unwrap();
        let reread = StepFile::parse(&native.text)
            .unwrap()
            .edited_native_shell(native.solid_id)
            .unwrap();
        assert_eq!(reread.genus(), 0);
        let (frame, x, y, z) = if name.starts_with("cylinder") {
            let ExternalAnalyticFaceSupport::Cylinder { placement, .. } = analytic
                .faces()
                .iter()
                .find(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cylinder { .. }))
                .unwrap()
                .support
            else {
                panic!()
            };
            (placement, [-10., 10.], [-10., 10.], [-10., 110.])
        } else {
            // Choose the outward reversed bottom plane of the generated
            // box and cut through its full height, using interior UV range.
            let face = analytic
                .faces()
                .iter()
                .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Plane(_)))
                .max_by(|a, b| a.area_mm2.total_cmp(&b.area_mm2))
                .unwrap();
            let ExternalAnalyticFaceSupport::Plane(frame) = face.support else {
                panic!()
            };
            let c = analytic.report().centroid_mm;
            let d: [f64; 3] = std::array::from_fn(|k| c[k] - frame.origin[k]);
            let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| a[k] * b[k]).sum::<f64>();
            let u = dot(d, frame.x);
            let v = dot(d, frame.y);
            let w = dot(d, frame.z);
            (
                frame,
                [u - 10., u + 10.],
                [v - 10., v + 10.],
                [w - 150., w + 150.],
            )
        };
        let tool = oriented_tool_box(&frame, x, y, z);
        let tool_export = export_edited_shell(&tool).unwrap();
        fs::write(format!("{out}/{name}-tool.step"), &tool_export.text).unwrap();
        let mut doc = SolidShellDocument::new(b.shell.clone()).unwrap();
        let proposal = doc
            .preview(
                &tool,
                NativeBooleanOperation::Difference,
                ShellBooleanOptions::default(),
            )
            .unwrap();
        doc.commit(proposal).unwrap();
        assert_eq!(doc.solid().shells().len(), 1);
        let edited = &doc.solid().shells()[0];
        assert_eq!(edited.genus(), 1);
        let exported = export_edited_shell(edited).unwrap();
        fs::write(format!("{out}/{name}-cut.step"), &exported.text).unwrap();
        let again = StepFile::parse(&exported.text)
            .unwrap()
            .edited_native_shell(exported.solid_id)
            .unwrap();
        assert_eq!(again.genus(), 1);
        let m = measure_shell(edited).unwrap();
        let q = measure_shell(&again).unwrap();
        close_rel(m.volume_mm3, q.volume_mm3, 1e-9);
        close_rel(m.area_mm2, q.area_mm2, 1e-9);
        close_pt(m.centroid_mm, q.centroid_mm, 1e-7);
        println!(
            "actual {name} native bridge/cut volume: {:.17e} {:.17e}",
            b.volume_mm3, m.volume_mm3
        );
    }
    for (name, kind) in [
        (
            "cone_frustum_ap242_mm",
            ExternalAnalyticSolidKind::ConeFrustum,
        ),
        ("cone_apex_ap242_mm", ExternalAnalyticSolidKind::PointedCone),
    ] {
        let text = fs::read_to_string(format!("{dir}/{name}.step")).unwrap();
        let file = StepFile::parse(&text).unwrap();
        let id = actual_solid_id(&text);
        assert_eq!(
            file.external_analytic_editable_shell(id).unwrap_err(),
            ExternalEditableBridgeError::UnsupportedSolidKind(kind)
        );
    }
}
