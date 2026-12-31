//! Test-first external CAD AP214/AP242 straight-edged planar B-reps with
//! non-convex faces and multiple inner loops (extruded concave L-bracket,
//! 2-hole genus-2 plate, inch rectangular through-hole solid), adversarial
//! loop/winding/topology rejections, deterministic AP242 re-export, exact
//! 1-to-1 editable `NativeHoledTrimShell` bridge, `export_edited_shell`
//! round-trip, and downstream native `SolidShellDocument` Boolean.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use witness_x::brep_boolean::NativeBooleanOperation;
use witness_x::nurbs::{Axis, Surface};
use witness_x::sewing::{
    sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace,
};
use witness_x::shell_boolean::{measure_shell, ShellBooleanOptions, SolidShellDocument};
use witness_x::step::{
    export_edited_shell, export_external_analytic_solid, ExternalAnalyticSolidKind,
    ExternalEdgeProvenance, ExternalFaceProvenance, ExternalSolidLocation,
    ExternalVertexProvenance, Placement, StepFile,
};
use witness_x::trim::{FreeTrimRegion, UvCurve};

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
            "coord {k} mismatch: got {:.12}, expected {:.12}",
            a[k],
            b[k]
        );
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let l = norm(a);
    [a[0] / l, a[1] / l, a[2] / l]
}

fn tilted_frame(origin: [f64; 3], z_raw: [f64; 3], ref_x: [f64; 3]) -> Placement {
    let z = unit(z_raw);
    let d = dot(ref_x, z);
    let x = unit([
        ref_x[0] - d * z[0],
        ref_x[1] - d * z[1],
        ref_x[2] - d * z[2],
    ]);
    let y = cross(z, x);
    Placement { origin, x, y, z }
}

/// Independently synthesize an external-style AP214/AP242 STEP file for a
/// prismatic straight-edged solid extruded along `z in [0, height]` from a
/// 2D outer polygon (CCW) and `0..N` 2D hole polygons (CW in top view),
/// placed in an arbitrary tilted frame with mm or inch units.
struct PrismOpts {
    schema: &'static str,
    inches: bool,
    frame: Placement,
    height: f64,
    outer_2d: Vec<[f64; 2]>,
    holes_2d: Vec<Vec<[f64; 2]>>,
    invert_shell: bool,
    flip_first_hole_winding: bool,
    duplicate_outer_bound: bool,
    displace_top_vertex_z: f64,
}

fn build_extruded_planar_step(o: &PrismOpts) -> (String, u64) {
    let to_w = |p2: [f64; 2], z: f64| -> [f64; 3] {
        [
            o.frame.origin[0] + p2[0] * o.frame.x[0] + p2[1] * o.frame.y[0] + z * o.frame.z[0],
            o.frame.origin[1] + p2[0] * o.frame.x[1] + p2[1] * o.frame.y[1] + z * o.frame.z[1],
            o.frame.origin[2] + p2[0] * o.frame.x[2] + p2[1] * o.frame.y[2] + z * o.frame.z[2],
        ]
    };

    struct StepGen {
        next_id: u64,
        body: String,
    }
    impl StepGen {
        fn add(&mut self, s: String) -> u64 {
            let id = self.next_id;
            self.next_id += 1;
            let _ = writeln!(self.body, "#{id}={s};");
            id
        }
        fn get_edge(
            &mut self,
            edge_map: &mut BTreeMap<(usize, usize), u64>,
            pts_3d: &[[f64; 3]],
            v_ids: &[u64],
            a: usize,
            b: usize,
        ) -> (u64, bool) {
            let key = (a.min(b), a.max(b));
            if let Some(&eid) = edge_map.get(&key) {
                (eid, a < b)
            } else {
                let pa = pts_3d[key.0];
                let pb = pts_3d[key.1];
                let d = unit(sub(pb, pa));
                let op = self.add(format!(
                    "CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}))",
                    pa[0], pa[1], pa[2]
                ));
                let dp = self.add(format!(
                    "DIRECTION('',({:.17e},{:.17e},{:.17e}))",
                    d[0], d[1], d[2]
                ));
                let vp = self.add(format!("VECTOR('',#{dp},1.)"));
                let lp = self.add(format!("LINE('',#{op},#{vp})"));
                let eid = self.add(format!(
                    "EDGE_CURVE('',#{},#{},#{lp},.T.)",
                    v_ids[key.0], v_ids[key.1]
                ));
                edge_map.insert(key, eid);
                (eid, a < b)
            }
        }
        #[allow(clippy::too_many_arguments)]
        fn add_plane_face(
            &mut self,
            edge_map: &mut BTreeMap<(usize, usize), u64>,
            pts_3d: &[[f64; 3]],
            v_ids: &[u64],
            plane_origin: [f64; 3],
            plane_z: [f64; 3],
            plane_x: [f64; 3],
            same_sense: bool,
            loops: Vec<(bool, Vec<usize>)>,
        ) -> u64 {
            let po = self.add(format!(
                "CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}))",
                plane_origin[0], plane_origin[1], plane_origin[2]
            ));
            let pz = self.add(format!(
                "DIRECTION('',({:.17e},{:.17e},{:.17e}))",
                plane_z[0], plane_z[1], plane_z[2]
            ));
            let px = self.add(format!(
                "DIRECTION('',({:.17e},{:.17e},{:.17e}))",
                plane_x[0], plane_x[1], plane_x[2]
            ));
            let ax = self.add(format!("AXIS2_PLACEMENT_3D('',#{po},#{pz},#{px})"));
            let pl = self.add(format!("PLANE('',#{ax})"));
            let mut b_ids = Vec::new();
            for (is_outer, verts) in loops {
                let mut oes = Vec::new();
                for i in 0..verts.len() {
                    let a = verts[i];
                    let b = verts[(i + 1) % verts.len()];
                    let (eid, fwd) = self.get_edge(edge_map, pts_3d, v_ids, a, b);
                    let fstr = if fwd { ".T." } else { ".F." };
                    oes.push(self.add(format!("ORIENTED_EDGE('',*,*,#{eid},{fstr})")));
                }
                let el_list = oes
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let el = self.add(format!("EDGE_LOOP('',({el_list}))"));
                let kind = if is_outer {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                };
                b_ids.push(self.add(format!("{kind}('',#{el},.T.)")));
            }
            let blist = b_ids
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",");
            let ss = if same_sense { ".T." } else { ".F." };
            self.add(format!("ADVANCED_FACE('',({blist}),#{pl},{ss})"))
        }
    }

    let mut g = StepGen {
        next_id: 10,
        body: String::new(),
    };

    // Collect all loops (0 = outer, 1.. = holes) as bottom + top vertex indices.
    let mut all_loops_2d = Vec::with_capacity(1 + o.holes_2d.len());
    all_loops_2d.push(o.outer_2d.clone());
    for h in &o.holes_2d {
        all_loops_2d.push(h.clone());
    }

    let mut pts_3d: Vec<[f64; 3]> = Vec::new();
    let mut v_ids: Vec<u64> = Vec::new();
    let mut bot_loops: Vec<Vec<usize>> = Vec::new();
    let mut top_loops: Vec<Vec<usize>> = Vec::new();
    for (li, lp) in all_loops_2d.iter().enumerate() {
        let mut bl = Vec::with_capacity(lp.len());
        let mut tl = Vec::with_capacity(lp.len());
        for (vi, &p2) in lp.iter().enumerate() {
            let pb = to_w(p2, 0.0);
            let mut pt = to_w(p2, o.height);
            if li == 0 && vi == 0 && o.displace_top_vertex_z != 0.0 {
                for k in 0..3 {
                    pt[k] += o.displace_top_vertex_z * o.frame.z[k];
                }
            }
            let bi = pts_3d.len();
            pts_3d.push(pb);
            let pid = g.add(format!(
                "CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}))",
                pb[0], pb[1], pb[2]
            ));
            v_ids.push(g.add(format!("VERTEX_POINT('',#{pid})")));
            bl.push(bi);

            let ti = pts_3d.len();
            pts_3d.push(pt);
            let pid2 = g.add(format!(
                "CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}))",
                pt[0], pt[1], pt[2]
            ));
            v_ids.push(g.add(format!("VERTEX_POINT('',#{pid2})")));
            tl.push(ti);
        }
        bot_loops.push(bl);
        top_loops.push(tl);
    }

    let mut edge_map: BTreeMap<(usize, usize), u64> = BTreeMap::new();
    let mut face_ids = Vec::new();

    // Bottom face (z = 0, outward normal = -frame.z, plane z = +frame.z, same_sense = .F.).
    let mut bot_face_loops = Vec::new();
    for (li, bl) in bot_loops.iter().enumerate() {
        let mut v = bl.clone();
        v.reverse();
        if o.invert_shell {
            v.reverse();
        }
        bot_face_loops.push((li == 0, v));
    }
    face_ids.push(g.add_plane_face(
        &mut edge_map,
        &pts_3d,
        &v_ids,
        o.frame.origin,
        o.frame.z,
        o.frame.x,
        o.invert_shell,
        bot_face_loops,
    ));

    // Top face (z = height, outward normal = +frame.z, same_sense = .T.).
    let top_origin = to_w([0.0, 0.0], o.height);
    let mut top_face_loops = Vec::new();
    for (li, tl) in top_loops.iter().enumerate() {
        let mut v = tl.clone();
        if li == 1 && o.flip_first_hole_winding {
            v.reverse();
        }
        if o.invert_shell {
            v.reverse();
        }
        let is_outer = li == 0 || (li == 1 && o.duplicate_outer_bound);
        top_face_loops.push((is_outer, v));
    }
    face_ids.push(g.add_plane_face(
        &mut edge_map,
        &pts_3d,
        &v_ids,
        top_origin,
        o.frame.z,
        o.frame.x,
        !o.invert_shell,
        top_face_loops,
    ));

    // Side wall quads for outer loop and every hole loop.
    for (li, bl) in bot_loops.iter().enumerate() {
        let tl = &top_loops[li];
        let n = bl.len();
        for i in 0..n {
            let j = (i + 1) % n;
            let (b0, b1, t1, t0) = (bl[i], bl[j], tl[j], tl[i]);
            let p0 = pts_3d[b0];
            let p1 = pts_3d[b1];
            let px = unit(sub(p1, p0));
            let pz = unit(cross(px, o.frame.z));
            let mut quad = vec![b0, b1, t1, t0];
            if o.invert_shell {
                quad.reverse();
            }
            face_ids.push(g.add_plane_face(
                &mut edge_map,
                &pts_3d,
                &v_ids,
                p0,
                pz,
                px,
                !o.invert_shell,
                vec![(true, quad)],
            ));
        }
    }

    let flist = face_ids
        .iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    let sh = g.add(format!("CLOSED_SHELL('',({flist}))"));
    let solid_id = g.add(format!("MANIFOLD_SOLID_BREP('PlanarSolid',#{sh})"));
    let body = g.body;

    let unit_block = if o.inches {
        "#1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#2=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
#3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
#4=( CONVERSION_BASED_UNIT('INCH',#3) LENGTH_UNIT() NAMED_UNIT(#2) );\n\
#5=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
#6=( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );\n\
#7=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#4,'distance_accuracy_value','confusion accuracy');\n\
#8=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#7)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#4,#5,#6)) REPRESENTATION_CONTEXT('Context #1','3D Context') );\n"
    } else {
        "#1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#5=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
#6=( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );\n\
#7=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#1,'distance_accuracy_value','confusion accuracy');\n\
#8=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#7)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#5,#6)) REPRESENTATION_CONTEXT('Context #1','3D Context') );\n"
    };

    let text = format!(
        "ISO-10303-21;\n\
HEADER;\n\
FILE_DESCRIPTION(('Synthetic external nonconvex/holed planar solid'),'2;1');\n\
FILE_NAME('external_holed_planar.stp','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n\
FILE_SCHEMA(('{}'));\n\
ENDSEC;\n\
DATA;\n\
{unit_block}\
{body}\
ENDSEC;\n\
END-ISO-10303-21;\n",
        o.schema
    );
    (text, solid_id)
}

fn oriented_tool_box(
    p: &Placement,
    x_span: [f64; 2],
    y_span: [f64; 2],
    z_span: [f64; 2],
) -> NativeHoledTrimShell {
    let corners = [
        [x_span[0], y_span[0], z_span[0]],
        [x_span[1], y_span[0], z_span[0]],
        [x_span[1], y_span[1], z_span[0]],
        [x_span[0], y_span[1], z_span[0]],
        [x_span[0], y_span[0], z_span[1]],
        [x_span[1], y_span[0], z_span[1]],
        [x_span[1], y_span[1], z_span[1]],
        [x_span[0], y_span[1], z_span[1]],
    ];
    let w: [[f64; 3]; 8] = std::array::from_fn(|i| p.transform(corners[i]).unwrap());
    let quads: [(u64, [usize; 4]); 6] = [
        (9001, [0, 3, 2, 1]),
        (9002, [4, 5, 6, 7]),
        (9003, [0, 1, 5, 4]),
        (9004, [1, 2, 6, 5]),
        (9005, [2, 3, 7, 6]),
        (9006, [3, 0, 4, 7]),
    ];
    let mut edge_ids = BTreeMap::new();
    let mut next_edge = 9100u64;
    let mut get_edge = |a: usize, b: usize| -> u64 {
        let key = (a.min(b), a.max(b));
        *edge_ids.entry(key).or_insert_with(|| {
            let id = next_edge;
            next_edge += 1;
            id
        })
    };
    let ax = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let uv =
        |a: [f64; 2], b: [f64; 2]| UvCurve::new(ax.clone(), vec![a, b], vec![1.0, 1.0]).unwrap();
    let loop_uv = vec![
        uv([0.0, 0.0], [1.0, 0.0]),
        uv([1.0, 0.0], [1.0, 1.0]),
        uv([1.0, 1.0], [0.0, 1.0]),
        uv([0.0, 1.0], [0.0, 0.0]),
    ];
    let mut sew_faces = Vec::with_capacity(6);
    for (fid, q) in quads {
        let surf = Surface::new(
            ax.clone(),
            ax.clone(),
            vec![w[q[0]], w[q[1]], w[q[3]], w[q[2]]],
            vec![1.0; 4],
        )
        .unwrap();
        let region = FreeTrimRegion::new(surf, loop_uv.clone(), vec![]).unwrap();
        let arcs = (0..4)
            .map(|i| {
                let a = q[i];
                let b = q[(i + 1) % 4];
                NativeSewArc {
                    edge_id: get_edge(a, b),
                    vertices: [9200 + a as u64, 9200 + b as u64],
                }
            })
            .collect();
        sew_faces.push(NativeSewFace {
            id: fid,
            region,
            reversed: false,
            arcs,
        });
    }
    sew_closed_native_region_shell(&sew_faces, 1e-6).unwrap()
}

#[test]
fn external_tilted_concave_l_bracket_admission_editable_bridge_and_boolean() {
    let frame = tilted_frame([15.0, -20.0, 10.0], [0.3, -0.4, 0.86], [0.9, 0.2, -0.1]);
    // Non-convex L-profile: 80x60 mm minus 45x35 mm upper-right notch, height = 25 mm.
    let outer_2d = vec![
        [0.0, 0.0],
        [80.0, 0.0],
        [80.0, 25.0],
        [35.0, 25.0],
        [35.0, 60.0],
        [0.0, 60.0],
    ];
    let (step, solid_id) = build_extruded_planar_step(&PrismOpts {
        schema: "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
        inches: false,
        frame,
        height: 25.0,
        outer_2d,
        holes_2d: vec![],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::GeneralPlanar);
    assert_eq!(r.face_count, 8);
    assert_eq!(r.edge_count, 18);
    assert_eq!(r.vertex_count, 12);
    assert_eq!(r.euler_characteristic, 2);
    assert!(r.max_boundary_gap_mm <= 1e-11);

    let area_2d = 80.0 * 60.0 - 45.0 * 35.0; // 3225 mm^2
    let perim = 80.0 + 25.0 + 45.0 + 35.0 + 35.0 + 60.0; // 280 mm
    let expected_vol = area_2d * 25.0; // 80625 mm^3
    let expected_area = 2.0 * area_2d + perim * 25.0; // 13450 mm^2
    close_rel(r.volume_mm3, expected_vol, 1e-11);
    close_rel(r.area_mm2, expected_area, 1e-11);

    // Point inside the concave notch MUST classify Outside (no accidental convex hull!).
    let notch_pt = frame.transform([60.0, 45.0, 12.5]).unwrap();
    assert_eq!(
        solid.classify(notch_pt).unwrap(),
        ExternalSolidLocation::Outside
    );
    let inside_pt = frame.transform([15.0, 40.0, 12.5]).unwrap();
    assert_eq!(
        solid.classify(inside_pt).unwrap(),
        ExternalSolidLocation::Inside
    );
    let bnd_pt = frame.transform([35.0, 40.0, 12.5]).unwrap();
    assert_eq!(
        solid.classify(bnd_pt).unwrap(),
        ExternalSolidLocation::Boundary
    );

    // Deterministic AP242 re-export + re-read round-trip.
    let exp1 = export_external_analytic_solid(&solid).unwrap();
    let exp2 = export_external_analytic_solid(&solid).unwrap();
    assert_eq!(exp1, exp2);
    let re_file = StepFile::parse(&exp1).unwrap();
    let reread = re_file
        .external_analytic_solid(re_file.solid_ids()[0])
        .unwrap();
    assert_eq!(
        reread.report().kind,
        ExternalAnalyticSolidKind::GeneralPlanar
    );
    close_rel(reread.report().volume_mm3, expected_vol, 1e-11);

    // Exact 1-to-1 editable native B-rep conversion.
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    assert_eq!(bridged.shell.faces().len(), 8);
    assert_eq!(bridged.shell.edges().len(), 18);
    assert_eq!(bridged.shell.vertex_count(), 12);
    assert_eq!(bridged.shell.genus(), 0);
    assert!(bridged.max_support_deviation_mm <= 1e-11);
    assert!(bridged
        .provenance
        .face_sources
        .values()
        .all(|p| matches!(p, ExternalFaceProvenance::Exact(_))));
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

    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, expected_vol, 1e-9);
    close_rel(m.area_mm2, expected_area, 1e-9);
    close_pt(m.centroid_mm, r.centroid_mm, 1e-8);

    // Downstream native Boolean: cut a 12x12 mm rectangular through-hole in the L-bracket leg.
    let tool = oriented_tool_box(&frame, [10.0, 22.0], [10.0, 22.0], [-5.0, 30.0]);
    let mut doc = SolidShellDocument::new(bridged.shell.clone()).unwrap();
    let prop = doc
        .preview(
            &tool,
            NativeBooleanOperation::Difference,
            ShellBooleanOptions::default(),
        )
        .unwrap();
    doc.commit(prop).unwrap();
    let edited = &doc.solid().shells()[0];
    assert_eq!(edited.genus(), 1);
    let m_bool = measure_shell(edited).unwrap();
    close_rel(m_bool.volume_mm3, expected_vol - 12.0 * 12.0 * 25.0, 1e-7);

    let exported = export_edited_shell(edited).unwrap();
    let reread_ed = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread_ed.genus(), 1);
    close_rel(
        measure_shell(&reread_ed).unwrap().volume_mm3,
        m_bool.volume_mm3,
        1e-8,
    );
}

#[test]
fn external_tilted_two_hole_genus2_plate_preserves_all_loops_and_ids() {
    let frame = tilted_frame([-25.0, 18.0, -8.0], [-0.25, 0.55, 0.80], [0.85, 0.35, 0.1]);
    // 100x60x18 mm plate with TWO rectangular through-holes (20x20 and 15x25 mm), genus 2.
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];
    // Holes are CW in top (+Z) view!
    let hole1 = vec![[15.0, 20.0], [15.0, 40.0], [35.0, 40.0], [35.0, 20.0]];
    let hole2 = vec![[60.0, 15.0], [60.0, 40.0], [75.0, 40.0], [75.0, 15.0]];
    let (step, solid_id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 18.0,
        outer_2d,
        holes_2d: vec![hole1, hole2],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::GeneralPlanar);
    assert_eq!(r.face_count, 14);
    assert_eq!(r.edge_count, 36);
    assert_eq!(r.vertex_count, 24);
    assert_eq!(r.euler_characteristic, -2); // genus 2 -> chi = 2 - 2*2 = -2

    let area_2d = 100.0 * 60.0 - 20.0 * 20.0 - 15.0 * 25.0; // 5225 mm^2
    let expected_vol = area_2d * 18.0; // 94050 mm^3
    let expected_area = 2.0 * area_2d + (320.0 + 80.0 + 80.0) * 18.0;
    close_rel(r.volume_mm3, expected_vol, 1e-11);
    close_rel(r.area_mm2, expected_area, 1e-11);

    // Points inside BOTH holes MUST classify Outside (no hole removal!).
    assert_eq!(
        solid
            .classify(frame.transform([25.0, 30.0, 9.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid
            .classify(frame.transform([67.5, 27.5, 9.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid
            .classify(frame.transform([48.0, 30.0, 9.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Inside
    );

    // Exact 1-to-1 editable native B-rep conversion preserving genus 2 and both inner loops.
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    assert_eq!(bridged.shell.faces().len(), 14);
    assert_eq!(bridged.shell.edges().len(), 36);
    assert_eq!(bridged.shell.vertex_count(), 24);
    assert_eq!(bridged.shell.genus(), 2);
    let multi_hole_faces = bridged
        .shell
        .faces()
        .iter()
        .filter(|f| f.region.loops().len() == 3)
        .count();
    assert_eq!(multi_hole_faces, 2);

    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, expected_vol, 1e-9);
    close_rel(m.area_mm2, expected_area, 1e-9);
    close_pt(m.centroid_mm, r.centroid_mm, 1e-8);

    // Native STEP export + re-read round-trip preserving genus 2 without relaxing tolerance.
    let exported = export_edited_shell(&bridged.shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread.genus(), 2);
    close_rel(
        measure_shell(&reread).unwrap().volume_mm3,
        expected_vol,
        1e-8,
    );
}

#[test]
fn external_tilted_inch_through_hole_solid_converts_exact_mm() {
    let frame = tilted_frame([0.5, 1.0, -0.5], [0.2, 0.3, 0.93], [0.9, -0.1, 0.2]);
    let outer_2d = vec![[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]];
    let hole = vec![[0.75, 0.5], [0.75, 1.5], [2.25, 1.5], [2.25, 0.5]];
    let (step, solid_id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: true,
        frame,
        height: 1.0,
        outer_2d,
        holes_2d: vec![hole],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    let inch = 25.4_f64;
    let expected_vol = (3.0 * 2.0 - 1.5 * 1.0) * 1.0 * inch.powi(3);
    assert_eq!(solid.report().euler_characteristic, 0);
    assert_eq!(bridged.shell.genus(), 1);
    close_rel(solid.report().volume_mm3, expected_vol, 1e-11);
    close_rel(
        measure_shell(&bridged.shell).unwrap().volume_mm3,
        expected_vol,
        1e-9,
    );
}

#[test]
fn adversarial_malformed_holed_and_nonconvex_planar_cases_are_rejected() {
    let frame = tilted_frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let base_outer = vec![[0.0, 0.0], [80.0, 0.0], [80.0, 60.0], [0.0, 60.0]];
    let base_hole = vec![[20.0, 20.0], [20.0, 40.0], [40.0, 40.0], [40.0, 20.0]];

    // 1. Hole with wrong (CCW) winding on top face
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: base_outer.clone(),
        holes_2d: vec![base_hole.clone()],
        invert_shell: false,
        flip_first_hole_winding: true,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 2. Hole lying outside the outer loop
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: base_outer.clone(),
        holes_2d: vec![vec![
            [90.0, 10.0],
            [90.0, 30.0],
            [110.0, 30.0],
            [110.0, 10.0],
        ]],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 3. Two overlapping/intersecting holes
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: base_outer.clone(),
        holes_2d: vec![
            base_hole.clone(),
            vec![[30.0, 25.0], [30.0, 45.0], [50.0, 45.0], [50.0, 25.0]],
        ],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 4. Hole touching outer boundary along an edge
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: base_outer.clone(),
        holes_2d: vec![vec![[0.0, 20.0], [0.0, 40.0], [20.0, 40.0], [20.0, 20.0]]],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 5. Self-intersecting (bowtie) outer loop
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: vec![[0.0, 0.0], [50.0, 50.0], [50.0, 0.0], [0.0, 50.0]],
        holes_2d: vec![],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 6. Non-coplanar vertex on top face
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: base_outer.clone(),
        holes_2d: vec![base_hole.clone()],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.5,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 7. Inverted shell (negative volume)
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: base_outer.clone(),
        holes_2d: vec![base_hole.clone()],
        invert_shell: true,
        flip_first_hole_winding: false,
        duplicate_outer_bound: false,
        displace_top_vertex_z: 0.0,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 8. Duplicate FACE_OUTER_BOUND on top face
    let (s, id) = build_extruded_planar_step(&PrismOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 15.0,
        outer_2d: base_outer,
        holes_2d: vec![base_hole],
        invert_shell: false,
        flip_first_hole_winding: false,
        duplicate_outer_bound: true,
        displace_top_vertex_z: 0.0,
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());
}
