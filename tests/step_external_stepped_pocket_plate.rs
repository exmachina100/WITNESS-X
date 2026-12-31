//! Test-first external CAD AP214/AP242 mixed analytic plates/prisms with blind
//! cylindrical flat-bottom pockets and through counterbored/stepped coaxial
//! holes (top-entry and bottom-entry, mm & inch tilted placements), adversarial
//! invalid cavities, deterministic AP242 re-export, exact editable native B-rep
//! conversion preserving original face/edge/vertex provenance and certified
//! rational cylindrical octants, `export_edited_shell` round-trip, and
//! downstream native `SolidShellDocument` Boolean.

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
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

#[derive(Clone)]
struct BlindPocketSpec {
    center_2d: [f64; 2],
    radius: f64,
    depth: f64,
    from_top: bool,
    seam_azimuth: f64,
    flip_floor_normal: bool,
    tilt_axis_x: f64,
}

#[derive(Clone)]
struct CounterboreSpec {
    center_2d: [f64; 2],
    pilot_offset_2d: [f64; 2],
    r_bore: f64,
    r_pilot: f64,
    bore_depth: f64,
    from_top: bool,
    bore_seam_az: f64,
    pilot_seam_az: f64,
    use_bore_seam_curve: bool,
}

struct SteppedPlateOpts {
    schema: &'static str,
    inches: bool,
    frame: Placement,
    height: f64,
    outer_2d: Vec<[f64; 2]>,
    pockets: Vec<BlindPocketSpec>,
    counterbores: Vec<CounterboreSpec>,
}

fn build_stepped_plate_step(o: &SteppedPlateOpts) -> (String, u64) {
    let to_w = |p2: [f64; 2], z: f64| -> [f64; 3] {
        [
            o.frame.origin[0] + p2[0] * o.frame.x[0] + p2[1] * o.frame.y[0] + z * o.frame.z[0],
            o.frame.origin[1] + p2[0] * o.frame.x[1] + p2[1] * o.frame.y[1] + z * o.frame.z[1],
            o.frame.origin[2] + p2[0] * o.frame.x[2] + p2[1] * o.frame.y[2] + z * o.frame.z[2],
        ]
    };

    struct Gen {
        next_id: u64,
        body: String,
    }
    impl Gen {
        fn add(&mut self, s: String) -> u64 {
            let id = self.next_id;
            self.next_id += 1;
            let _ = writeln!(self.body, "#{id}={s};");
            id
        }
        fn pt3(&mut self, p: [f64; 3]) -> u64 {
            self.add(format!(
                "CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}))",
                p[0], p[1], p[2]
            ))
        }
        fn dir3(&mut self, d: [f64; 3]) -> u64 {
            let u = unit(d);
            self.add(format!(
                "DIRECTION('',({:.17e},{:.17e},{:.17e}))",
                u[0], u[1], u[2]
            ))
        }
        fn ax3(&mut self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> u64 {
            let po = self.pt3(o);
            let dz = self.dir3(z);
            let dx = self.dir3(x);
            self.add(format!("AXIS2_PLACEMENT_3D('',#{po},#{dz},#{dx})"))
        }
        fn add_pc(&mut self, surf: u64, ctx2: u64, u0: f64, v0: f64, du: f64, dv: f64) -> u64 {
            let p2 = self.add(format!("CARTESIAN_POINT('',({:.17e},{:.17e}))", u0, v0));
            let d2 = self.add(format!("DIRECTION('',({:.17e},{:.17e}))", du, dv));
            let vec2 = self.add(format!("VECTOR('',#{d2},1.)"));
            let l2 = self.add(format!("LINE('',#{p2},#{vec2})"));
            let dr = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
            self.add(format!("PCURVE('',#{surf},#{dr})"))
        }
        #[allow(clippy::too_many_arguments)]
        fn add_cyl_section(
            &mut self,
            ctx2: u64,
            frame: &Placement,
            center_2d: [f64; 2],
            z_lo: f64,
            z_hi: f64,
            radius: f64,
            seam_az: f64,
            tilt_x: f64,
            use_seam_curve: bool,
        ) -> (u64, u64, u64) {
            let cyl_origin: [f64; 3] = std::array::from_fn(|k| {
                frame.origin[k]
                    + center_2d[0] * frame.x[k]
                    + center_2d[1] * frame.y[k]
                    + z_lo * frame.z[k]
            });
            let cyl_z = unit([
                frame.z[0] + tilt_x * frame.x[0],
                frame.z[1] + tilt_x * frame.x[1],
                frame.z[2] + tilt_x * frame.x[2],
            ]);
            let d_xz = dot(frame.x, cyl_z);
            let cyl_x = unit([
                frame.x[0] - d_xz * cyl_z[0],
                frame.x[1] - d_xz * cyl_z[1],
                frame.x[2] - d_xz * cyl_z[2],
            ]);
            let cyl_y = cross(cyl_z, cyl_x);
            let h = z_hi - z_lo;
            let cyl_ax = self.ax3(cyl_origin, cyl_z, cyl_x);
            let cyl_s = self.add(format!("CYLINDRICAL_SURFACE('',#{cyl_ax},{:.17e})", radius));

            let (sth, cth) = seam_az.sin_cos();
            let e_r: [f64; 3] = std::array::from_fn(|k| cth * cyl_x[k] + sth * cyl_y[k]);
            let p_lo: [f64; 3] = std::array::from_fn(|k| cyl_origin[k] + radius * e_r[k]);
            let c_hi: [f64; 3] = std::array::from_fn(|k| cyl_origin[k] + h * cyl_z[k]);
            let p_hi: [f64; 3] = std::array::from_fn(|k| c_hi[k] + radius * e_r[k]);

            let plid = self.pt3(p_lo);
            let vlo = self.add(format!("VERTEX_POINT('',#{plid})"));
            let phid = self.pt3(p_hi);
            let vhi = self.add(format!("VERTEX_POINT('',#{phid})"));

            let c_lo_ax = self.ax3(cyl_origin, cyl_z, e_r);
            let c_lo = self.add(format!("CIRCLE('',#{c_lo_ax},{:.17e})", radius));
            let c_hi_ax = self.ax3(c_hi, cyl_z, e_r);
            let c_hi_e = self.add(format!("CIRCLE('',#{c_hi_ax},{:.17e})", radius));

            let pc_lo = self.add_pc(cyl_s, ctx2, seam_az, 0.0, 1.0, 0.0);
            let pc_hi = self.add_pc(cyl_s, ctx2, seam_az, h, 1.0, 0.0);
            let sc_lo = self.add(format!("SURFACE_CURVE('',#{c_lo},(#{pc_lo}),.CURVE_3D.)"));
            let e_lo = self.add(format!("EDGE_CURVE('',#{vlo},#{vlo},#{sc_lo},.T.)"));
            let sc_hi = self.add(format!("SURFACE_CURVE('',#{c_hi_e},(#{pc_hi}),.CURVE_3D.)"));
            let e_hi = self.add(format!("EDGE_CURVE('',#{vhi},#{vhi},#{sc_hi},.T.)"));

            let l_o = self.pt3(p_lo);
            let l_d = self.dir3(cyl_z);
            let l_v = self.add(format!("VECTOR('',#{l_d},1.)"));
            let l_s = self.add(format!("LINE('',#{l_o},#{l_v})"));
            let e_seam = if use_seam_curve {
                let pc_s0 = self.add_pc(cyl_s, ctx2, seam_az, 0.0, 0.0, 1.0);
                let pc_s1 = self.add_pc(cyl_s, ctx2, seam_az + TAU, 0.0, 0.0, 1.0);
                let sc_s = self.add(format!(
                    "SEAM_CURVE('',#{l_s},(#{pc_s0},#{pc_s1}),.CURVE_3D.)"
                ));
                self.add(format!("EDGE_CURVE('',#{vlo},#{vhi},#{sc_s},.T.)"))
            } else {
                self.add(format!("EDGE_CURVE('',#{vlo},#{vhi},#{l_s},.T.)"))
            };

            let o1 = self.add(format!("ORIENTED_EDGE('',*,*,#{e_lo},.F.)"));
            let o2 = self.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.T.)"));
            let o3 = self.add(format!("ORIENTED_EDGE('',*,*,#{e_hi},.T.)"));
            let o4 = self.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.F.)"));
            let el = self.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
            let fb = self.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
            let face_id = self.add(format!("ADVANCED_FACE('',(#{fb}),#{cyl_s},.F.)"));
            (face_id, e_lo, e_hi)
        }
        fn get_line_edge(
            &mut self,
            edge_map: &mut BTreeMap<(usize, usize), u64>,
            pts: &[[f64; 3]],
            v_ids: &[u64],
            a: usize,
            b: usize,
        ) -> (u64, bool) {
            let key = (a.min(b), a.max(b));
            if let Some(&eid) = edge_map.get(&key) {
                (eid, a < b)
            } else {
                let op = self.pt3(pts[key.0]);
                let dp = self.dir3(sub(pts[key.1], pts[key.0]));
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
    }

    let mut g = Gen {
        next_id: 10,
        body: String::new(),
    };
    let ctx2 = g.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"
            .to_string(),
    );

    let m = o.outer_2d.len();
    let mut pts = Vec::with_capacity(2 * m);
    let mut v_ids = Vec::with_capacity(2 * m);
    let mut bot_outer = Vec::with_capacity(m);
    let mut top_outer = Vec::with_capacity(m);
    for &p2 in &o.outer_2d {
        let bi = pts.len();
        let pb = to_w(p2, 0.0);
        pts.push(pb);
        let pbid = g.pt3(pb);
        v_ids.push(g.add(format!("VERTEX_POINT('',#{pbid})")));
        bot_outer.push(bi);

        let ti = pts.len();
        let pt = to_w(p2, o.height);
        pts.push(pt);
        let ptid = g.pt3(pt);
        v_ids.push(g.add(format!("VERTEX_POINT('',#{ptid})")));
        top_outer.push(ti);
    }

    let mut face_ids = Vec::new();
    let mut bot_cap_holes = Vec::new();
    let mut top_cap_holes = Vec::new();

    // Blind cylindrical flat-bottom pockets.
    for p in &o.pockets {
        let (z_lo, z_hi, z_floor) = if p.from_top {
            (o.height - p.depth, o.height, o.height - p.depth)
        } else {
            (0.0, p.depth, p.depth)
        };
        let (cyl_f, e_lo, e_hi) = g.add_cyl_section(
            ctx2,
            &o.frame,
            p.center_2d,
            z_lo,
            z_hi,
            p.radius,
            p.seam_azimuth,
            p.tilt_axis_x,
            true,
        );
        face_ids.push(cyl_f);

        let floor_origin = to_w([0.0, 0.0], z_floor);
        let floor_ax = g.ax3(floor_origin, o.frame.z, o.frame.x);
        let floor_pl = g.add(format!("PLANE('',#{floor_ax})"));
        if p.from_top {
            // Top-entry: entry edge is e_hi on top cap; floor edge is e_lo (CCW around +Z = .T.).
            top_cap_holes.push(e_hi);
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{e_lo},.T.)"));
            let el = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            let fb = g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
            let ss = if p.flip_floor_normal { ".F." } else { ".T." };
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{floor_pl},{ss})")));
        } else {
            // Bottom-entry: entry edge is e_lo on bottom cap; floor edge is e_hi (CW around +Z = .F., outward -Z).
            bot_cap_holes.push(e_lo);
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{e_hi},.F.)"));
            let el = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            let fb = g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
            let ss = if p.flip_floor_normal { ".T." } else { ".F." };
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{floor_pl},{ss})")));
        }
    }

    // Through counterbored / stepped coaxial holes.
    for cb in &o.counterbores {
        let pilot_center = [
            cb.center_2d[0] + cb.pilot_offset_2d[0],
            cb.center_2d[1] + cb.pilot_offset_2d[1],
        ];
        if cb.from_top {
            let z_step = o.height - cb.bore_depth;
            let (bore_f, e_step_bore, e_top) = g.add_cyl_section(
                ctx2,
                &o.frame,
                cb.center_2d,
                z_step,
                o.height,
                cb.r_bore,
                cb.bore_seam_az,
                0.0,
                cb.use_bore_seam_curve,
            );
            let (pilot_f, e_bot, e_step_pilot) = g.add_cyl_section(
                ctx2,
                &o.frame,
                pilot_center,
                0.0,
                z_step,
                cb.r_pilot,
                cb.pilot_seam_az,
                0.0,
                true,
            );
            face_ids.push(bore_f);
            face_ids.push(pilot_f);
            top_cap_holes.push(e_top);
            bot_cap_holes.push(e_bot);

            // Annular shoulder at z_step, outward normal +Z: outer e_step_bore (.T.), inner e_step_pilot (.F.).
            let sh_ax = g.ax3(to_w([0.0, 0.0], z_step), o.frame.z, o.frame.x);
            let sh_pl = g.add(format!("PLANE('',#{sh_ax})"));
            let oe_o = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_bore},.T.)"));
            let el_o = g.add(format!("EDGE_LOOP('',(#{oe_o}))"));
            let fb_o = g.add(format!("FACE_OUTER_BOUND('',#{el_o},.T.)"));
            let oe_i = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_pilot},.F.)"));
            let el_i = g.add(format!("EDGE_LOOP('',(#{oe_i}))"));
            let fb_i = g.add(format!("FACE_BOUND('',#{el_i},.T.)"));
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb_o},#{fb_i}),#{sh_pl},.T.)")));
        } else {
            let z_step = cb.bore_depth;
            let (bore_f, e_bot, e_step_bore) = g.add_cyl_section(
                ctx2,
                &o.frame,
                cb.center_2d,
                0.0,
                z_step,
                cb.r_bore,
                cb.bore_seam_az,
                0.0,
                cb.use_bore_seam_curve,
            );
            let (pilot_f, e_step_pilot, e_top) = g.add_cyl_section(
                ctx2,
                &o.frame,
                pilot_center,
                z_step,
                o.height,
                cb.r_pilot,
                cb.pilot_seam_az,
                0.0,
                true,
            );
            face_ids.push(bore_f);
            face_ids.push(pilot_f);
            bot_cap_holes.push(e_bot);
            top_cap_holes.push(e_top);

            // Annular shoulder at z_step, outward normal -Z: outer e_step_bore (.F.), inner e_step_pilot (.T.).
            let sh_ax = g.ax3(to_w([0.0, 0.0], z_step), o.frame.z, o.frame.x);
            let sh_pl = g.add(format!("PLANE('',#{sh_ax})"));
            let oe_o = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_bore},.F.)"));
            let el_o = g.add(format!("EDGE_LOOP('',(#{oe_o}))"));
            let fb_o = g.add(format!("FACE_OUTER_BOUND('',#{el_o},.T.)"));
            let oe_i = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_pilot},.T.)"));
            let el_i = g.add(format!("EDGE_LOOP('',(#{oe_i}))"));
            let fb_i = g.add(format!("FACE_BOUND('',#{el_i},.T.)"));
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb_o},#{fb_i}),#{sh_pl},.F.)")));
        }
    }

    let mut edge_map = BTreeMap::new();

    // Bottom cap (outward -Z, same_sense = .F.)
    {
        let pl_ax = g.ax3(o.frame.origin, o.frame.z, o.frame.x);
        let pl = g.add(format!("PLANE('',#{pl_ax})"));
        let mut rev_bot = bot_outer.clone();
        rev_bot.reverse();
        let mut oes = Vec::with_capacity(m);
        for i in 0..m {
            let (eid, fwd) = g.get_line_edge(
                &mut edge_map,
                &pts,
                &v_ids,
                rev_bot[i],
                rev_bot[(i + 1) % m],
            );
            let fstr = if fwd { ".T." } else { ".F." };
            oes.push(g.add(format!("ORIENTED_EDGE('',*,*,#{eid},{fstr})")));
        }
        let el_s = oes
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let el = g.add(format!("EDGE_LOOP('',({el_s}))"));
        let mut bounds = vec![g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"))];
        for &eb in &bot_cap_holes {
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{eb},.T.)"));
            let hel = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            bounds.push(g.add(format!("FACE_BOUND('',#{hel},.T.)")));
        }
        let blist = bounds
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        face_ids.push(g.add(format!("ADVANCED_FACE('',({blist}),#{pl},.F.)")));
    }

    // Top cap (outward +Z, same_sense = .T.)
    {
        let pl_ax = g.ax3(to_w([0.0, 0.0], o.height), o.frame.z, o.frame.x);
        let pl = g.add(format!("PLANE('',#{pl_ax})"));
        let mut oes = Vec::with_capacity(m);
        for i in 0..m {
            let (eid, fwd) = g.get_line_edge(
                &mut edge_map,
                &pts,
                &v_ids,
                top_outer[i],
                top_outer[(i + 1) % m],
            );
            let fstr = if fwd { ".T." } else { ".F." };
            oes.push(g.add(format!("ORIENTED_EDGE('',*,*,#{eid},{fstr})")));
        }
        let el_s = oes
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let el = g.add(format!("EDGE_LOOP('',({el_s}))"));
        let mut bounds = vec![g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"))];
        for &et in &top_cap_holes {
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{et},.F.)"));
            let hel = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            bounds.push(g.add(format!("FACE_BOUND('',#{hel},.T.)")));
        }
        let blist = bounds
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        face_ids.push(g.add(format!("ADVANCED_FACE('',({blist}),#{pl},.T.)")));
    }

    // Side walls
    for i in 0..m {
        let j = (i + 1) % m;
        let quad = [bot_outer[i], bot_outer[j], top_outer[j], top_outer[i]];
        let px = unit(sub(pts[quad[1]], pts[quad[0]]));
        let pz = unit(cross(px, o.frame.z));
        let pl_ax = g.ax3(pts[quad[0]], pz, px);
        let pl = g.add(format!("PLANE('',#{pl_ax})"));
        let mut oes = Vec::with_capacity(4);
        for k in 0..4 {
            let (eid, fwd) =
                g.get_line_edge(&mut edge_map, &pts, &v_ids, quad[k], quad[(k + 1) % 4]);
            let fstr = if fwd { ".T." } else { ".F." };
            oes.push(g.add(format!("ORIENTED_EDGE('',*,*,#{eid},{fstr})")));
        }
        let el_s = oes
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let el = g.add(format!("EDGE_LOOP('',({el_s}))"));
        let fb = g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
        face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{pl},.T.)")));
    }

    let flist = face_ids
        .iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    let sh = g.add(format!("CLOSED_SHELL('',({flist}))"));
    let solid_id = g.add(format!("MANIFOLD_SOLID_BREP('SteppedPocketPlate',#{sh})"));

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
FILE_DESCRIPTION(('Synthetic external stepped/blind-pocket plate'),'2;1');\n\
FILE_NAME('external_stepped_pocket_plate.stp','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n\
FILE_SCHEMA(('{}'));\n\
ENDSEC;\n\
DATA;\n\
{unit_block}\
{}\
ENDSEC;\n\
END-ISO-10303-21;\n",
        o.schema, g.body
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
fn external_tilted_ap214_mm_blind_pocket_and_counterbore_editable_and_boolean() {
    let frame = tilted_frame([15.0, -25.0, 10.0], [0.3, -0.4, 0.86], [0.9, 0.25, -0.1]);
    let outer_2d = vec![[0.0, 0.0], [110.0, 0.0], [110.0, 70.0], [0.0, 70.0]];
    let (step, solid_id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
        inches: false,
        frame,
        height: 24.0,
        outer_2d,
        pockets: vec![BlindPocketSpec {
            center_2d: [32.0, 35.0],
            radius: 14.0,
            depth: 12.0,
            from_top: true,
            seam_azimuth: 0.4,
            flip_floor_normal: false,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![CounterboreSpec {
            center_2d: [78.0, 35.0],
            pilot_offset_2d: [0.0, 0.0],
            r_bore: 12.0,
            r_pilot: 6.0,
            bore_depth: 8.0,
            from_top: true,
            bore_seam_az: 0.7,
            pilot_seam_az: -0.3,
            use_bore_seam_curve: true,
        }],
    });

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::PlanarSteppedPocketPrism);
    assert_eq!(r.face_count, 11); // 6 outer + 1 pocket cyl + 1 pocket floor + 2 cb cyls + 1 shoulder
    assert_eq!(r.euler_characteristic, 0); // 1 blind pocket (g=0) + 1 through counterbore (g=1) -> chi = 0

    let v_box = 110.0 * 70.0 * 24.0;
    let v_pocket = PI * 14.0_f64.powi(2) * 12.0;
    let v_bore = PI * 12.0_f64.powi(2) * 8.0;
    let v_pilot = PI * 6.0_f64.powi(2) * 16.0;
    let expected_vol = v_box - v_pocket - v_bore - v_pilot;
    let expected_area = 2.0 * (110.0 * 70.0 - PI * 36.0)
        + 360.0 * 24.0
        + TAU * 14.0 * 12.0
        + TAU * 12.0 * 8.0
        + TAU * 6.0 * 16.0;
    close_rel(r.volume_mm3, expected_vol, 1e-11);
    close_rel(r.area_mm2, expected_area, 1e-11);

    // Exact classification across blind pocket air, solid floor below pocket, shoulder, and pilot hole.
    assert_eq!(
        solid
            .classify(frame.transform([32.0, 35.0, 18.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid
            .classify(frame.transform([32.0, 35.0, 12.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Boundary
    );
    assert_eq!(
        solid
            .classify(frame.transform([32.0, 35.0, 6.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Inside
    );
    assert_eq!(
        solid
            .classify(frame.transform([78.0, 35.0, 20.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid
            .classify(frame.transform([87.0, 35.0, 16.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Boundary
    );
    assert_eq!(
        solid
            .classify(frame.transform([78.0, 35.0, 8.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );

    // Deterministic AP242 analytic re-export & re-read round-trip.
    let exp1 = export_external_analytic_solid(&solid).unwrap();
    let exp2 = export_external_analytic_solid(&solid).unwrap();
    assert_eq!(exp1, exp2);
    let re_file = StepFile::parse(&exp1).unwrap();
    let reread = re_file
        .external_analytic_solid(re_file.solid_ids()[0])
        .unwrap();
    assert_eq!(
        reread.report().kind,
        ExternalAnalyticSolidKind::PlanarSteppedPocketPrism
    );
    close_rel(reread.report().volume_mm3, expected_vol, 1e-11);
    close_pt(reread.report().centroid_mm, r.centroid_mm, 1e-9);

    // Exact editable native B-rep conversion: 8 planar faces (Exact) + 24 cylinder octants = 32 faces, genus 1.
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    assert_eq!(bridged.shell.faces().len(), 32);
    assert_eq!(bridged.shell.genus(), 1);
    assert!(bridged.max_support_deviation_mm <= 1e-11);
    assert_eq!(
        bridged
            .provenance
            .face_sources
            .values()
            .filter(|p| matches!(p, ExternalFaceProvenance::Exact(_)))
            .count(),
        8
    );
    assert_eq!(
        bridged
            .provenance
            .face_sources
            .values()
            .filter(|p| matches!(p, ExternalFaceProvenance::ChartSplit { chart_count: 8, .. }))
            .count(),
        24
    );
    assert_eq!(
        bridged
            .provenance
            .edge_sources
            .values()
            .filter(|p| matches!(p, ExternalEdgeProvenance::Exact(_)))
            .count(),
        15 // 12 outer straight + 3 original cylinder seam edges
    );
    assert_eq!(
        bridged
            .provenance
            .vertex_sources
            .values()
            .filter(|p| matches!(p, ExternalVertexProvenance::Exact(_)))
            .count(),
        14 // 8 outer vertices + 6 original cylinder seam vertices
    );

    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, expected_vol, 1e-8);
    close_rel(m.area_mm2, expected_area, 1e-8);
    close_pt(m.centroid_mm, r.centroid_mm, 1e-7);

    // Native STEP export + re-read round-trip without relaxing tolerance.
    let exported = export_edited_shell(&bridged.shell).unwrap();
    let reread_ed = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread_ed.genus(), 1);
    close_rel(
        measure_shell(&reread_ed).unwrap().volume_mm3,
        expected_vol,
        1e-8,
    );

    // Downstream native Boolean: cut a clean 10x10 mm corner notch off (x >= 100, y >= 60).
    let tool = oriented_tool_box(&frame, [100.0, 120.0], [60.0, 80.0], [-5.0, 30.0]);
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
    close_rel(
        measure_shell(edited).unwrap().volume_mm3,
        expected_vol - 10.0 * 10.0 * 24.0,
        1e-6,
    );
}

#[test]
fn external_tilted_ap242_inch_bottom_entry_pocket_and_counterbore_roundtrip() {
    let frame = tilted_frame([-0.5, 0.8, 0.3], [-0.2, 0.45, 0.87], [0.85, 0.2, 0.1]);
    let outer_2d = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 2.5], [0.0, 2.5]];
    let (step, solid_id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: true,
        frame,
        height: 1.0,
        outer_2d,
        pockets: vec![BlindPocketSpec {
            center_2d: [1.1, 1.25],
            radius: 0.45,
            depth: 0.4,
            from_top: false,
            seam_azimuth: -0.5,
            flip_floor_normal: false,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![CounterboreSpec {
            center_2d: [2.9, 1.25],
            pilot_offset_2d: [0.0, 0.0],
            r_bore: 0.5,
            r_pilot: 0.25,
            bore_depth: 0.35,
            from_top: false,
            bore_seam_az: 0.2,
            pilot_seam_az: 1.0,
            use_bore_seam_curve: true,
        }],
    });

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    let inch = 25.4_f64;
    let v_in3 = 4.0 * 2.5 * 1.0
        - PI * 0.45_f64.powi(2) * 0.4
        - PI * 0.5_f64.powi(2) * 0.35
        - PI * 0.25_f64.powi(2) * 0.65;
    let expected_vol = v_in3 * inch.powi(3);
    assert_eq!(bridged.shell.genus(), 1);
    close_rel(solid.report().volume_mm3, expected_vol, 1e-11);
    close_rel(
        measure_shell(&bridged.shell).unwrap().volume_mm3,
        expected_vol,
        1e-8,
    );

    let exported = export_edited_shell(&bridged.shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread.genus(), 1);
    close_rel(
        measure_shell(&reread).unwrap().volume_mm3,
        expected_vol,
        1e-8,
    );
}

#[test]
fn adversarial_invalid_blind_pocket_and_counterbore_cases_are_rejected() {
    let frame = tilted_frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];

    // 1. Blind pocket depth == plate thickness (zero bottom wall clearance)
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![BlindPocketSpec {
            center_2d: [50.0, 30.0],
            radius: 10.0,
            depth: 20.0,
            from_top: true,
            seam_azimuth: 0.0,
            flip_floor_normal: false,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 2. Blind pocket with flipped floor normal
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![BlindPocketSpec {
            center_2d: [50.0, 30.0],
            radius: 10.0,
            depth: 10.0,
            from_top: true,
            seam_azimuth: 0.0,
            flip_floor_normal: true,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 3. Counterbore with invalid radii (r_bore <= r_pilot)
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![],
        counterbores: vec![CounterboreSpec {
            center_2d: [50.0, 30.0],
            pilot_offset_2d: [0.0, 0.0],
            r_bore: 8.0,
            r_pilot: 10.0,
            bore_depth: 8.0,
            from_top: true,
            bore_seam_az: 0.0,
            pilot_seam_az: 0.0,
            use_bore_seam_curve: true,
        }],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 4. Non-coaxial counterbore (pilot center shifted 2 mm from bore center)
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![],
        counterbores: vec![CounterboreSpec {
            center_2d: [50.0, 30.0],
            pilot_offset_2d: [2.0, 0.0],
            r_bore: 12.0,
            r_pilot: 6.0,
            bore_depth: 8.0,
            from_top: true,
            bore_seam_az: 0.0,
            pilot_seam_az: 0.0,
            use_bore_seam_curve: true,
        }],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 5. Intersecting blind pocket and counterbore (dist = 18 < 10 + 12)
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![BlindPocketSpec {
            center_2d: [35.0, 30.0],
            radius: 10.0,
            depth: 10.0,
            from_top: true,
            seam_azimuth: 0.0,
            flip_floor_normal: false,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![CounterboreSpec {
            center_2d: [53.0, 30.0],
            pilot_offset_2d: [0.0, 0.0],
            r_bore: 12.0,
            r_pilot: 6.0,
            bore_depth: 8.0,
            from_top: true,
            bore_seam_az: 0.0,
            pilot_seam_az: 0.0,
            use_bore_seam_curve: true,
        }],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 6. Tangential blind pocket and counterbore (dist = 22 == 10 + 12)
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![BlindPocketSpec {
            center_2d: [35.0, 30.0],
            radius: 10.0,
            depth: 10.0,
            from_top: true,
            seam_azimuth: 0.0,
            flip_floor_normal: false,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![CounterboreSpec {
            center_2d: [57.0, 30.0],
            pilot_offset_2d: [0.0, 0.0],
            r_bore: 12.0,
            r_pilot: 6.0,
            bore_depth: 8.0,
            from_top: true,
            bore_seam_az: 0.0,
            pilot_seam_az: 0.0,
            use_bore_seam_curve: true,
        }],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 7. Blind pocket tangent to outer boundary (center x=10, r=10 touches x=0)
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![BlindPocketSpec {
            center_2d: [10.0, 30.0],
            radius: 10.0,
            depth: 10.0,
            from_top: true,
            seam_azimuth: 0.0,
            flip_floor_normal: false,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 8. Oblique / non-parallel blind pocket axis
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![BlindPocketSpec {
            center_2d: [50.0, 30.0],
            radius: 10.0,
            depth: 10.0,
            from_top: true,
            seam_azimuth: 0.0,
            flip_floor_normal: false,
            tilt_axis_x: 0.15,
        }],
        counterbores: vec![],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 9. Missing SEAM_CURVE on counterbore cylinder
    let (s, id) = build_stepped_plate_step(&SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d,
        pockets: vec![],
        counterbores: vec![CounterboreSpec {
            center_2d: [50.0, 30.0],
            pilot_offset_2d: [0.0, 0.0],
            r_bore: 12.0,
            r_pilot: 6.0,
            bore_depth: 8.0,
            from_top: true,
            bore_seam_az: 0.0,
            pilot_seam_az: 0.0,
            use_bore_seam_curve: false,
        }],
    });
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());
}
