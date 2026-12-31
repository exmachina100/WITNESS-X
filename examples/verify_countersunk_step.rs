//! Native Witness X verification CLI for external OCCT/XDE countersunk STEP solids.
//!
//! Usage:
//!   cargo run --example verify_countersunk_step -- <input.stp> [--export-dir <dir>]
//!
//! Prints a single-line JSON report with status ("admitted" or "rejected"), exact
//! analytic and editable mass/topology/provenance metrics, and optional paths to
//! Witness X's analytic AP242 and editable native STEP re-exports for independent
//! OCCT readback.

use std::env;
use std::fs;
use std::path::PathBuf;
use witness_x::shell_boolean::measure_shell;
use witness_x::step::{
    export_edited_shell, export_external_analytic_solid, ExternalEdgeProvenance,
    ExternalFaceProvenance, ExternalVertexProvenance, StepFile,
};

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '"' => out.push_str("\\\""),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

fn emit_rejected(stage: &str, err: &str) {
    println!(
        "{{\"status\":\"rejected\",\"stage\":\"{}\",\"error\":\"{}\"}}",
        json_escape(stage),
        json_escape(err)
    );
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("Usage: verify_countersunk_step <input.stp> [--export-dir <dir>]");
        std::process::exit(2);
    }
    let step_path = PathBuf::from(&args[0]);
    let mut export_dir: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--export-dir" && i + 1 < args.len() {
            export_dir = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            eprintln!("Unknown argument: {}", args[i]);
            std::process::exit(2);
        }
    }

    let text = match fs::read_to_string(&step_path) {
        Ok(t) => t,
        Err(e) => {
            emit_rejected("read_file", &e.to_string());
            return;
        }
    };
    let file = match StepFile::parse(&text) {
        Ok(f) => f,
        Err(e) => {
            emit_rejected("parse", &format!("{e:?}"));
            return;
        }
    };
    let Some(&solid_id) = file.solid_ids().first() else {
        emit_rejected("solid_ids", "no MANIFOLD_SOLID_BREP found");
        return;
    };
    let solid = match file.external_analytic_solid(solid_id) {
        Ok(s) => s,
        Err(e) => {
            emit_rejected("external_analytic_solid", &format!("{e:?}"));
            return;
        }
    };
    let bridged = match solid.to_editable_native_shell() {
        Ok(b) => b,
        Err(e) => {
            emit_rejected("to_editable_native_shell", &format!("{e:?}"));
            return;
        }
    };
    let m = match measure_shell(&bridged.shell) {
        Ok(m) => m,
        Err(e) => {
            emit_rejected("measure_shell", &format!("{e:?}"));
            return;
        }
    };
    let analytic_step = match export_external_analytic_solid(&solid) {
        Ok(t) => t,
        Err(e) => {
            emit_rejected("export_external_analytic_solid", &format!("{e:?}"));
            return;
        }
    };
    let edited_step = match export_edited_shell(&bridged.shell) {
        Ok(e) => e,
        Err(e) => {
            emit_rejected("export_edited_shell", &format!("{e:?}"));
            return;
        }
    };
    let reread_edited = match StepFile::parse(&edited_step.text)
        .and_then(|f| f.edited_native_shell(edited_step.solid_id))
    {
        Ok(sh) => sh,
        Err(e) => {
            emit_rejected("edited_native_shell_readback", &format!("{e:?}"));
            return;
        }
    };
    let m_reread = match measure_shell(&reread_edited) {
        Ok(m) => m,
        Err(e) => {
            emit_rejected("measure_reread_edited", &format!("{e:?}"));
            return;
        }
    };

    let (analytic_path_str, edited_path_str) = if let Some(dir) = export_dir {
        if let Err(e) = fs::create_dir_all(&dir) {
            emit_rejected("create_export_dir", &e.to_string());
            return;
        }
        let ap = dir.join("analytic_reexport.stp");
        let ep = dir.join("edited_reexport.stp");
        if let Err(e) = fs::write(&ap, &analytic_step) {
            emit_rejected("write_analytic_reexport", &e.to_string());
            return;
        }
        if let Err(e) = fs::write(&ep, &edited_step.text) {
            emit_rejected("write_edited_reexport", &e.to_string());
            return;
        }
        (ap.display().to_string(), ep.display().to_string())
    } else {
        (String::new(), String::new())
    };

    let r = solid.report();
    let exact_faces = bridged
        .provenance
        .face_sources
        .values()
        .filter(|p| matches!(p, ExternalFaceProvenance::Exact(_)))
        .count();
    let split_faces = bridged
        .provenance
        .face_sources
        .values()
        .filter(|p| matches!(p, ExternalFaceProvenance::ChartSplit { .. }))
        .count();
    let exact_edges = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| matches!(p, ExternalEdgeProvenance::Exact(_)))
        .count();
    let exact_verts = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::Exact(_)))
        .count();

    println!(
        "{{\"status\":\"admitted\",\"kind\":\"{:?}\",\"solid_id\":{},\"length_scale_mm\":{:.15},\
         \"face_count\":{},\"edge_count\":{},\"vertex_count\":{},\"euler_characteristic\":{},\
         \"volume_mm3\":{:.15},\"area_mm2\":{:.15},\"centroid_mm\":[{:.15},{:.15},{:.15}],\
         \"max_boundary_gap_mm\":{:.15},\"validated_pcurve_count\":{},\
         \"editable_face_count\":{},\"editable_genus\":{},\"editable_volume_mm3\":{:.15},\
         \"editable_area_mm2\":{:.15},\"editable_centroid_mm\":[{:.15},{:.15},{:.15}],\
         \"max_support_deviation_mm\":{:.15},\"exact_face_provenance\":{},\
         \"chart_split_face_provenance\":{},\"exact_edge_provenance\":{},\
         \"exact_vertex_provenance\":{},\"edited_roundtrip_volume_mm3\":{:.15},\
         \"analytic_reexport_path\":\"{}\",\"edited_reexport_path\":\"{}\"}}",
        r.kind,
        r.solid_id,
        r.length_scale_mm,
        r.face_count,
        r.edge_count,
        r.vertex_count,
        r.euler_characteristic,
        r.volume_mm3,
        r.area_mm2,
        r.centroid_mm[0],
        r.centroid_mm[1],
        r.centroid_mm[2],
        r.max_boundary_gap_mm,
        r.validated_pcurve_count,
        bridged.shell.faces().len(),
        bridged.shell.genus(),
        m.volume_mm3,
        m.area_mm2,
        m.centroid_mm[0],
        m.centroid_mm[1],
        m.centroid_mm[2],
        bridged.max_support_deviation_mm,
        exact_faces,
        split_faces,
        exact_edges,
        exact_verts,
        m_reread.volume_mm3,
        json_escape(&analytic_path_str),
        json_escape(&edited_path_str),
    );
}
