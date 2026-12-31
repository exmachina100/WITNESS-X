//! Native Witness X verification CLI for genuine OCCT cylindrical through-hole
//! plate/prism STEP files (`ExternalAnalyticSolidKind::PlanarCylHoledPrism`).
//!
//! Usage:
//!   verify_cyl_through_hole_plate <input.step> [--reexport-analytic <out.step>] [--reexport-edited <out.step>]

use std::env;
use std::fs;
use std::process::ExitCode;
use witness_x::shell_boolean::measure_shell;
use witness_x::step::{
    export_edited_shell, export_external_analytic_solid, ExternalAnalyticSolidKind,
    ExternalEdgeProvenance, ExternalFaceProvenance, ExternalVertexProvenance, StepFile,
};

fn main() -> ExitCode {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!(
            "usage: verify_cyl_through_hole_plate <input.step> [--reexport-analytic <out.step>] [--reexport-edited <out.step>]"
        );
        return ExitCode::from(2);
    }
    let input_path = &args[1];
    let mut analytic_out: Option<String> = None;
    let mut edited_out: Option<String> = None;
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--reexport-analytic" if i + 1 < args.len() => {
                analytic_out = Some(args[i + 1].clone());
                i += 2;
            }
            "--reexport-edited" if i + 1 < args.len() => {
                edited_out = Some(args[i + 1].clone());
                i += 2;
            }
            other => {
                eprintln!("unknown argument: {other}");
                return ExitCode::from(2);
            }
        }
    }

    let text = match fs::read_to_string(input_path) {
        Ok(s) => s,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"io:{e}\"}}");
            return ExitCode::from(1);
        }
    };
    let file = match StepFile::parse(&text) {
        Ok(f) => f,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"parse:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    let Some(&solid_id) = file.solid_ids().first() else {
        println!("{{\"admitted\":false,\"error\":\"no_solid\"}}");
        return ExitCode::from(1);
    };
    let solid = match file.external_analytic_solid(solid_id) {
        Ok(s) => s,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"admit:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    let r = solid.report();
    if r.kind != ExternalAnalyticSolidKind::PlanarCylHoledPrism {
        println!(
            "{{\"admitted\":false,\"error\":\"unexpected_kind:{:?}\"}}",
            r.kind
        );
        return ExitCode::from(1);
    }

    let analytic_step = match export_external_analytic_solid(&solid) {
        Ok(s) => s,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"analytic_reexport:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    if let Some(ref p) = analytic_out {
        if let Err(e) = fs::write(p, &analytic_step) {
            println!("{{\"admitted\":false,\"error\":\"write_analytic:{e}\"}}");
            return ExitCode::from(1);
        }
    }

    let bridged = match solid.to_editable_native_shell() {
        Ok(b) => b,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"bridge:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    let m = match measure_shell(&bridged.shell) {
        Ok(m) => m,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"measure:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    let exported_ed = match export_edited_shell(&bridged.shell) {
        Ok(ex) => ex,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"export_edited:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    let reread_ed = match StepFile::parse(&exported_ed.text)
        .and_then(|f| f.edited_native_shell(exported_ed.solid_id))
    {
        Ok(sh) => sh,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"reread_edited:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    let m_reread = match measure_shell(&reread_ed) {
        Ok(m) => m,
        Err(e) => {
            println!("{{\"admitted\":false,\"error\":\"measure_reread:{e:?}\"}}");
            return ExitCode::from(1);
        }
    };
    if let Some(ref p) = edited_out {
        if let Err(e) = fs::write(p, &exported_ed.text) {
            println!("{{\"admitted\":false,\"error\":\"write_edited:{e}\"}}");
            return ExitCode::from(1);
        }
    }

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
    let exact_vertices = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::Exact(_)))
        .count();

    println!(
        "{{\
\"admitted\":true,\
\"kind\":\"PlanarCylHoledPrism\",\
\"solid_id\":{},\
\"length_scale_mm\":{:.17e},\
\"face_count\":{},\
\"edge_count\":{},\
\"vertex_count\":{},\
\"euler_characteristic\":{},\
\"validated_pcurve_count\":{},\
\"max_boundary_gap_mm\":{:.17e},\
\"volume_mm3\":{:.17e},\
\"area_mm2\":{:.17e},\
\"centroid_mm\":[{:.17e},{:.17e},{:.17e}],\
\"native_face_count\":{},\
\"native_edge_count\":{},\
\"native_vertex_count\":{},\
\"native_genus\":{},\
\"native_volume_mm3\":{:.17e},\
\"native_area_mm2\":{:.17e},\
\"native_centroid_mm\":[{:.17e},{:.17e},{:.17e}],\
\"native_max_support_deviation_mm\":{:.17e},\
\"reread_edited_volume_mm3\":{:.17e},\
\"reread_edited_genus\":{},\
\"provenance\":{{\"exact_faces\":{},\"split_faces\":{},\"exact_edges\":{},\"exact_vertices\":{}}}\
}}",
        r.solid_id,
        r.length_scale_mm,
        r.face_count,
        r.edge_count,
        r.vertex_count,
        r.euler_characteristic,
        r.validated_pcurve_count,
        r.max_boundary_gap_mm,
        r.volume_mm3,
        r.area_mm2,
        r.centroid_mm[0],
        r.centroid_mm[1],
        r.centroid_mm[2],
        bridged.shell.faces().len(),
        bridged.shell.edges().len(),
        bridged.shell.vertex_count(),
        bridged.shell.genus(),
        m.volume_mm3,
        m.area_mm2,
        m.centroid_mm[0],
        m.centroid_mm[1],
        m.centroid_mm[2],
        bridged.max_support_deviation_mm,
        m_reread.volume_mm3,
        reread_ed.genus(),
        exact_faces,
        split_faces,
        exact_edges,
        exact_vertices,
    );
    ExitCode::SUCCESS
}
