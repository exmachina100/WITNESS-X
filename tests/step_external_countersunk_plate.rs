//! Test-first suite for bounded external mixed analytic plates/prisms with
//! coaxial conical countersink openings transitioning to cylindrical through bores.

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
use witness_x::Point;

fn norm(v: Point) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn close_rel(a: f64, b: f64, tol: f64) {
    assert!(
        (a - b).abs() <= tol * b.abs().max(1.0),
        "expected {b}, got {a} (diff = {})",
        (a - b).abs()
    );
}

fn close_pt(a: Point, b: Point, tol: f64) {
    let d = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    assert!(d <= tol, "expected {b:?}, got {a:?} (dist = {d})");
}

fn unit(v: Point) -> Point {
    let n = norm(v);
    [v[0] / n, v[1] / n, v[2] / n]
}

fn tilted_frame(origin: Point, z_raw: Point, x_hint: Point) -> Placement {
    let z = unit(z_raw);
    let proj = x_hint[0] * z[0] + x_hint[1] * z[1] + x_hint[2] * z[2];
    let x = unit([
        x_hint[0] - proj * z[0],
        x_hint[1] - proj * z[1],
        x_hint[2] - proj * z[2],
    ]);
    let y = cross(z, x);
    Placement { origin, x, y, z }
}

fn fmt_real(x: f64) -> String {
    let x = if x == 0.0 { 0.0 } else { x };
    let s = format!("{x:.15}");
    let s = s.trim_end_matches('0');
    if s.ends_with('.') {
        format!("{s}0")
    } else {
        s.to_string()
    }
}

struct StepGen {
    body: String,
    next: u64,
}

impl StepGen {
    fn new() -> Self {
        Self {
            body: String::new(),
            next: 10,
        }
    }
    fn add(&mut self, s: String) -> u64 {
        self.next += 1;
        let id = self.next;
        let _ = writeln!(self.body, "#{id}={s};");
        id
    }
    fn pt(&mut self, p: Point) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            fmt_real(p[0]),
            fmt_real(p[1]),
            fmt_real(p[2])
        ))
    }
    fn dir(&mut self, d: Point) -> u64 {
        let u = unit(d);
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            fmt_real(u[0]),
            fmt_real(u[1]),
            fmt_real(u[2])
        ))
    }
    fn axis2(&mut self, p: &Placement) -> u64 {
        let o = self.pt(p.origin);
        let z = self.dir(p.z);
        let x = self.dir(p.x);
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn line3(&mut self, a: Point, b: Point) -> u64 {
        let o = self.pt(a);
        let d = self.dir([b[0] - a[0], b[1] - a[1], b[2] - a[2]]);
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        self.add(format!("LINE('',#{o},#{v})"))
    }
}

#[derive(Clone)]
struct CountersinkSpec {
    center_2d: [f64; 2],
    pilot_offset_2d: [f64; 2],
    r_outer: f64,
    r_pilot: f64,
    cs_depth: f64,
    from_top: bool,
    seam_az: f64,
    cone_same_sense: bool,
    use_cone_seam_curve: bool,
    cone_radius_bias: f64,
    cone_pcurve_v_bias: f64,
    tilt_axis_x: f64,
}

struct CountersunkPlateOpts<'a> {
    schema: &'a str,
    inches: bool,
    frame: Placement,
    height: f64,
    outer_2d: Vec<[f64; 2]>,
    holes: Vec<CountersinkSpec>,
}

fn build_countersunk_plate_step(opts: &CountersunkPlateOpts<'_>) -> (String, u64) {
    let mut g = StepGen::new();
    let units = if opts.inches {
        "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
         #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
         #3=(CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#4));\n\
         #4=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
         #5=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
         #6=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n\
         #7=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#3,#5,#6)) REPRESENTATION_CONTEXT('',''));\n"
    } else {
        "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
         #5=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
         #6=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n\
         #7=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#5,#6)) REPRESENTATION_CONTEXT('',''));\n"
    };
    let ctx2 = g.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"
            .to_string(),
    );

    let m = opts.outer_2d.len();
    let mut bot_vp = Vec::with_capacity(m);
    let mut top_vp = Vec::with_capacity(m);
    let mut bot_pts = Vec::with_capacity(m);
    let mut top_pts = Vec::with_capacity(m);
    for &[x, y] in &opts.outer_2d {
        let pb = opts.frame.transform([x, y, 0.0]).unwrap();
        let pt = opts.frame.transform([x, y, opts.height]).unwrap();
        bot_pts.push(pb);
        top_pts.push(pt);
        let pbid = g.pt(pb);
        bot_vp.push(g.add(format!("VERTEX_POINT('',#{pbid})")));
        let ptid = g.pt(pt);
        top_vp.push(g.add(format!("VERTEX_POINT('',#{ptid})")));
    }

    let mut bot_e = Vec::with_capacity(m);
    let mut top_e = Vec::with_capacity(m);
    let mut vert_e = Vec::with_capacity(m);
    for i in 0..m {
        let j = (i + 1) % m;
        let lb = g.line3(bot_pts[i], bot_pts[j]);
        bot_e.push(g.add(format!(
            "EDGE_CURVE('',#{},#{},#{lb},.T.)",
            bot_vp[i], bot_vp[j]
        )));
        let lt = g.line3(top_pts[i], top_pts[j]);
        top_e.push(g.add(format!(
            "EDGE_CURVE('',#{},#{},#{lt},.T.)",
            top_vp[i], top_vp[j]
        )));
        let lv = g.line3(bot_pts[i], top_pts[i]);
        vert_e.push(g.add(format!(
            "EDGE_CURVE('',#{},#{},#{lv},.T.)",
            bot_vp[i], top_vp[i]
        )));
    }

    let mut face_ids = Vec::new();
    let mut bot_hole_edges = Vec::new();
    let mut top_hole_edges = Vec::new();

    for h in &opts.holes {
        let z_step = if h.from_top {
            opts.height - h.cs_depth
        } else {
            h.cs_depth
        };
        let half_angle = ((h.r_outer - h.r_pilot).abs() / h.cs_depth).atan();
        let (sa, ca) = (h.tilt_axis_x.sin(), h.tilt_axis_x.cos());
        let hole_z: Point = std::array::from_fn(|k| ca * opts.frame.z[k] + sa * opts.frame.x[k]);
        let hole_x: Point = std::array::from_fn(|k| ca * opts.frame.x[k] - sa * opts.frame.z[k]);
        let hole_y = cross(hole_z, hole_x);
        let h_frame = Placement {
            origin: opts.frame.origin,
            x: hole_x,
            y: hole_y,
            z: hole_z,
        };

        let (sth, cth) = h.seam_az.sin_cos();
        let e_r: Point = std::array::from_fn(|k| cth * h_frame.x[k] + sth * h_frame.y[k]);

        let [cx, cy] = h.center_2d;
        let [px, py] = [cx + h.pilot_offset_2d[0], cy + h.pilot_offset_2d[1]];

        // Build conical surface frame: cone.z points from small radius (r_pilot) toward large radius (r_outer).
        let cone_origin = opts.frame.transform([cx, cy, z_step]).unwrap();
        let cone_pl = if h.from_top {
            Placement {
                origin: cone_origin,
                x: h_frame.x,
                y: h_frame.y,
                z: h_frame.z,
            }
        } else {
            Placement {
                origin: cone_origin,
                x: h_frame.x,
                y: [-h_frame.y[0], -h_frame.y[1], -h_frame.y[2]],
                z: [-h_frame.z[0], -h_frame.z[1], -h_frame.z[2]],
            }
        };
        let cone_ax = g.axis2(&cone_pl);
        let cone_s = g.add(format!(
            "CONICAL_SURFACE('',#{cone_ax},{},{})",
            fmt_real(h.r_pilot + h.cone_radius_bias),
            fmt_real(half_angle)
        ));

        let (z_p0, z_p1) = if h.from_top {
            (0.0, z_step)
        } else {
            (z_step, opts.height)
        };
        let cyl_origin = opts.frame.transform([px, py, z_p0]).unwrap();
        let cyl_pl = Placement {
            origin: cyl_origin,
            x: h_frame.x,
            y: h_frame.y,
            z: h_frame.z,
        };
        let cyl_ax = g.axis2(&cyl_pl);
        let cyl_s = g.add(format!(
            "CYLINDRICAL_SURFACE('',#{cyl_ax},{})",
            fmt_real(h.r_pilot)
        ));

        let add_pc = |g: &mut StepGen, surf_id: u64, u0: f64, v0: f64, du: f64, dv: f64| -> u64 {
            let p2 = g.add(format!(
                "CARTESIAN_POINT('',({},{}))",
                fmt_real(u0),
                fmt_real(v0)
            ));
            let d2 = g.add(format!("DIRECTION('',({},{}))", fmt_real(du), fmt_real(dv)));
            let vec2 = g.add(format!("VECTOR('',#{d2},1.)"));
            let l2 = g.add(format!("LINE('',#{p2},#{vec2})"));
            let dr = g.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
            g.add(format!("PCURVE('',#{surf_id},#{dr})"))
        };

        let z_entry = if h.from_top { opts.height } else { 0.0 };
        let z_exit = if h.from_top { 0.0 } else { opts.height };

        let p_entry = opts
            .frame
            .transform([cx + h.r_outer * cth, cy + h.r_outer * sth, z_entry])
            .unwrap();
        let p_trans = opts
            .frame
            .transform([cx + h.r_pilot * cth, cy + h.r_pilot * sth, z_step])
            .unwrap();
        let p_exit = opts
            .frame
            .transform([px + h.r_pilot * cth, py + h.r_pilot * sth, z_exit])
            .unwrap();

        let v_entry = {
            let pid = g.pt(p_entry);
            g.add(format!("VERTEX_POINT('',#{pid})"))
        };
        let v_trans = {
            let pid = g.pt(p_trans);
            g.add(format!("VERTEX_POINT('',#{pid})"))
        };
        let v_exit = {
            let pid = g.pt(p_exit);
            g.add(format!("VERTEX_POINT('',#{pid})"))
        };

        let mk_circle = |g: &mut StepGen, origin: Point, r: f64| -> u64 {
            let pl = Placement {
                origin,
                x: e_r,
                y: cross(h_frame.z, e_r),
                z: h_frame.z,
            };
            let ax = g.axis2(&pl);
            g.add(format!("CIRCLE('',#{ax},{})", fmt_real(r)))
        };

        let c_entry = mk_circle(
            &mut g,
            opts.frame.transform([cx, cy, z_entry]).unwrap(),
            h.r_outer,
        );
        let c_trans = mk_circle(
            &mut g,
            opts.frame.transform([cx, cy, z_step]).unwrap(),
            h.r_pilot,
        );
        let c_exit = mk_circle(
            &mut g,
            opts.frame.transform([px, py, z_exit]).unwrap(),
            h.r_pilot,
        );

        let cone_u = if h.from_top { h.seam_az } else { -h.seam_az };
        let cone_v_entry = h.cs_depth / half_angle.cos() + h.cone_pcurve_v_bias;
        let pc_cone_entry = add_pc(&mut g, cone_s, cone_u, cone_v_entry, 1.0, 0.0);
        let pc_cone_trans = add_pc(&mut g, cone_s, cone_u, 0.0, 1.0, 0.0);
        let pc_cone_s0 = add_pc(&mut g, cone_s, cone_u, 0.0, 0.0, 1.0);
        let pc_cone_s1 = add_pc(&mut g, cone_s, cone_u + TAU, 0.0, 0.0, 1.0);

        let dz_p = z_p1 - z_p0;
        let (v_cyl_trans, v_cyl_exit) = if h.from_top { (dz_p, 0.0) } else { (0.0, dz_p) };
        let pc_cyl_trans = add_pc(&mut g, cyl_s, h.seam_az, v_cyl_trans, 1.0, 0.0);
        let pc_cyl_exit = add_pc(&mut g, cyl_s, h.seam_az, v_cyl_exit, 1.0, 0.0);
        let pc_cyl_s0 = add_pc(&mut g, cyl_s, h.seam_az, 0.0, 0.0, 1.0);
        let pc_cyl_s1 = add_pc(&mut g, cyl_s, h.seam_az + TAU, 0.0, 0.0, 1.0);

        let sc_entry = g.add(format!(
            "SURFACE_CURVE('',#{c_entry},(#{pc_cone_entry}),.CURVE_3D.)"
        ));
        let e_entry = g.add(format!(
            "EDGE_CURVE('',#{v_entry},#{v_entry},#{sc_entry},.T.)"
        ));
        let sc_trans = g.add(format!(
            "SURFACE_CURVE('',#{c_trans},(#{pc_cone_trans},#{pc_cyl_trans}),.CURVE_3D.)"
        ));
        let e_trans = g.add(format!(
            "EDGE_CURVE('',#{v_trans},#{v_trans},#{sc_trans},.T.)"
        ));
        let sc_exit = g.add(format!(
            "SURFACE_CURVE('',#{c_exit},(#{pc_cyl_exit}),.CURVE_3D.)"
        ));
        let e_exit = g.add(format!("EDGE_CURVE('',#{v_exit},#{v_exit},#{sc_exit},.T.)"));

        let (vc_lo, vc_hi, pc_lo, pc_hi) = if h.from_top {
            (v_trans, v_entry, p_trans, p_entry)
        } else {
            (v_entry, v_trans, p_entry, p_trans)
        };
        let l_cone_seam = g.line3(pc_lo, pc_hi);
        let cone_seam_geom = if h.use_cone_seam_curve {
            g.add(format!(
                "SEAM_CURVE('',#{l_cone_seam},(#{pc_cone_s0},#{pc_cone_s1}),.CURVE_3D.)"
            ))
        } else {
            l_cone_seam
        };
        let e_cone_seam = g.add(format!(
            "EDGE_CURVE('',#{vc_lo},#{vc_hi},#{cone_seam_geom},.T.)"
        ));

        let (vp_lo, vp_hi, pp_lo, pp_hi) = if h.from_top {
            (v_exit, v_trans, p_exit, p_trans)
        } else {
            (v_trans, v_exit, p_trans, p_exit)
        };
        let l_cyl_seam = g.line3(pp_lo, pp_hi);
        let cyl_seam_geom = g.add(format!(
            "SEAM_CURVE('',#{l_cyl_seam},(#{pc_cyl_s0},#{pc_cyl_s1}),.CURVE_3D.)"
        ));
        let e_cyl_seam = g.add(format!(
            "EDGE_CURVE('',#{vp_lo},#{vp_hi},#{cyl_seam_geom},.T.)"
        ));

        let (ec_bot, ec_top) = if h.from_top {
            (e_trans, e_entry)
        } else {
            (e_entry, e_trans)
        };
        let (ep_bot, ep_top) = if h.from_top {
            (e_exit, e_trans)
        } else {
            (e_trans, e_exit)
        };

        // Cone face (internal: bottom circle .F., top circle .T.)
        let co1 = g.add(format!("ORIENTED_EDGE('',*,*,#{ec_bot},.F.)"));
        let co2 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_cone_seam},.T.)"));
        let co3 = g.add(format!("ORIENTED_EDGE('',*,*,#{ec_top},.T.)"));
        let co4 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_cone_seam},.F.)"));
        let cel = g.add(format!("EDGE_LOOP('',(#{co1},#{co2},#{co3},#{co4}))"));
        let cfb = g.add(format!("FACE_OUTER_BOUND('',#{cel},.T.)"));
        let c_ss = if h.cone_same_sense { ".T." } else { ".F." };
        face_ids.push(g.add(format!("ADVANCED_FACE('',(#{cfb}),#{cone_s},{c_ss})")));

        // Pilot cylinder face (internal: bottom circle .F., top circle .T.)
        let po1 = g.add(format!("ORIENTED_EDGE('',*,*,#{ep_bot},.F.)"));
        let po2 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_cyl_seam},.T.)"));
        let po3 = g.add(format!("ORIENTED_EDGE('',*,*,#{ep_top},.T.)"));
        let po4 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_cyl_seam},.F.)"));
        let pel = g.add(format!("EDGE_LOOP('',(#{po1},#{po2},#{po3},#{po4}))"));
        let pfb = g.add(format!("FACE_OUTER_BOUND('',#{pel},.T.)"));
        face_ids.push(g.add(format!("ADVANCED_FACE('',(#{pfb}),#{cyl_s},.F.)")));

        if h.from_top {
            top_hole_edges.push(e_entry);
            bot_hole_edges.push(e_exit);
        } else {
            bot_hole_edges.push(e_entry);
            top_hole_edges.push(e_exit);
        }
    }

    // Bottom cap (normal = -frame.z -> same_sense = .F.)
    {
        let ax = g.axis2(&opts.frame);
        let pl = g.add(format!("PLANE('',#{ax})"));
        let mut oes = Vec::with_capacity(m);
        for i in (0..m).rev() {
            oes.push(g.add(format!("ORIENTED_EDGE('',*,*,#{},.F.)", bot_e[i])));
        }
        let s = oes
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let oel = g.add(format!("EDGE_LOOP('',({s}))"));
        let mut bounds = vec![g.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"))];
        for &eb in &bot_hole_edges {
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{eb},.T.)"));
            let hel = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            bounds.push(g.add(format!("FACE_BOUND('',#{hel},.T.)")));
        }
        let bl = bounds
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        face_ids.push(g.add(format!("ADVANCED_FACE('',({bl}),#{pl},.F.)")));
    }

    // Top cap (normal = +frame.z -> same_sense = .T.)
    {
        let top_pl = Placement {
            origin: opts.frame.transform([0.0, 0.0, opts.height]).unwrap(),
            ..opts.frame
        };
        let ax = g.axis2(&top_pl);
        let pl = g.add(format!("PLANE('',#{ax})"));
        let mut oes = Vec::with_capacity(m);
        for &e in &top_e {
            oes.push(g.add(format!("ORIENTED_EDGE('',*,*,#{e},.T.)")));
        }
        let s = oes
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let oel = g.add(format!("EDGE_LOOP('',({s}))"));
        let mut bounds = vec![g.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"))];
        for &et in &top_hole_edges {
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{et},.F.)"));
            let hel = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            bounds.push(g.add(format!("FACE_BOUND('',#{hel},.T.)")));
        }
        let bl = bounds
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        face_ids.push(g.add(format!("ADVANCED_FACE('',({bl}),#{pl},.T.)")));
    }

    // M straight planar side walls.
    for i in 0..m {
        let j = (i + 1) % m;
        let p0 = bot_pts[i];
        let p1 = bot_pts[j];
        let ex = unit([p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]]);
        let ez = unit(cross(ex, opts.frame.z));
        let ey = cross(ez, ex);
        let wpl = Placement {
            origin: p0,
            x: ex,
            y: ey,
            z: ez,
        };
        let ax = g.axis2(&wpl);
        let pl = g.add(format!("PLANE('',#{ax})"));
        let o1 = g.add(format!("ORIENTED_EDGE('',*,*,#{},.T.)", bot_e[i]));
        let o2 = g.add(format!("ORIENTED_EDGE('',*,*,#{},.T.)", vert_e[j]));
        let o3 = g.add(format!("ORIENTED_EDGE('',*,*,#{},.F.)", top_e[i]));
        let o4 = g.add(format!("ORIENTED_EDGE('',*,*,#{},.F.)", vert_e[i]));
        let el = g.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
        let fb = g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
        face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{pl},.T.)")));
    }

    let fl = face_ids
        .iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    let sh = g.add(format!("CLOSED_SHELL('',({fl}))"));
    let solid_id = g.add(format!("MANIFOLD_SOLID_BREP('CountersunkPlate',#{sh})"));
    let _ = g.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#7)"
    ));

    let step = format!(
        "ISO-10303-21;\nHEADER;\n\
         FILE_DESCRIPTION(('Synthetic external countersunk plate'),'2;1');\n\
         FILE_NAME('countersunk_plate.stp','2026-12-30T00:00:00',(''),(''),'External','External','');\n\
         FILE_SCHEMA(('{}'));\n\
         ENDSEC;\nDATA;\n{units}{}ENDSEC;\nEND-ISO-10303-21;\n",
        opts.schema, g.body
    );
    (step, solid_id)
}

fn oriented_tool_box(
    frame: &Placement,
    xr: [f64; 2],
    yr: [f64; 2],
    zr: [f64; 2],
) -> NativeHoledTrimShell {
    let corners = [
        [xr[0], yr[0], zr[0]],
        [xr[1], yr[0], zr[0]],
        [xr[1], yr[1], zr[0]],
        [xr[0], yr[1], zr[0]],
        [xr[0], yr[0], zr[1]],
        [xr[1], yr[0], zr[1]],
        [xr[1], yr[1], zr[1]],
        [xr[0], yr[1], zr[1]],
    ];
    let w: Vec<Point> = corners
        .iter()
        .map(|&c| frame.transform(c).unwrap())
        .collect();
    let quads = [
        ([0usize, 3, 2, 1], 9101u64),
        ([4, 5, 6, 7], 9102),
        ([0, 1, 5, 4], 9103),
        ([2, 3, 7, 6], 9104),
        ([1, 2, 6, 5], 9105),
        ([3, 0, 4, 7], 9106),
    ];
    let ax = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let uv =
        |a: [f64; 2], b: [f64; 2]| UvCurve::new(ax.clone(), vec![a, b], vec![1.0, 1.0]).unwrap();
    let loop_uv = vec![
        uv([0.0, 0.0], [1.0, 0.0]),
        uv([1.0, 0.0], [1.0, 1.0]),
        uv([1.0, 1.0], [0.0, 1.0]),
        uv([0.0, 1.0], [0.0, 0.0]),
    ];
    let mut edge_map = std::collections::BTreeMap::new();
    let mut next_e = 9300u64;
    let mut get_edge = |a: usize, b: usize| -> u64 {
        let key = (a.min(b), a.max(b));
        *edge_map.entry(key).or_insert_with(|| {
            next_e += 1;
            next_e
        })
    };
    let mut sew_faces = Vec::new();
    for (q, fid) in quads {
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
fn external_tilted_ap214_mm_countersunk_plate_editable_and_boolean() {
    let frame = tilted_frame([12.0, -18.0, 8.0], [0.25, -0.35, 0.9], [0.92, 0.2, -0.1]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];
    let (step, solid_id) = build_countersunk_plate_step(&CountersunkPlateOpts {
        schema: "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
        inches: false,
        frame,
        height: 20.0,
        outer_2d,
        holes: vec![
            CountersinkSpec {
                center_2d: [28.0, 30.0],
                pilot_offset_2d: [0.0, 0.0],
                r_outer: 10.0,
                r_pilot: 5.0,
                cs_depth: 5.0,
                from_top: true,
                seam_az: 0.35,
                cone_same_sense: false,
                use_cone_seam_curve: true,
                cone_radius_bias: 0.0,
                cone_pcurve_v_bias: 0.0,
                tilt_axis_x: 0.0,
            },
            CountersinkSpec {
                center_2d: [68.0, 30.0],
                pilot_offset_2d: [0.0, 0.0],
                r_outer: 9.0,
                r_pilot: 4.0,
                cs_depth: 5.0,
                from_top: false,
                seam_az: -0.6,
                cone_same_sense: false,
                use_cone_seam_curve: true,
                cone_radius_bias: 0.0,
                cone_pcurve_v_bias: 0.0,
                tilt_axis_x: 0.0,
            },
        ],
    });

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::PlanarCountersunkPrism);
    assert_eq!(r.face_count, 10); // 6 outer + 2 cones + 2 pilot cylinders
    assert_eq!(r.vertex_count, 14); // 8 outer + 6 seam vertices
    assert_eq!(r.edge_count, 22); // 12 outer + 6 circles + 4 seams
    assert_eq!(r.euler_characteristic, -2); // genus = 2

    let v_box = 100.0 * 60.0 * 20.0;
    let v_cs1 = (PI * 5.0 / 3.0) * (25.0 + 50.0 + 100.0) + PI * 25.0 * 15.0;
    let v_cs2 = (PI * 5.0 / 3.0) * (16.0 + 36.0 + 81.0) + PI * 16.0 * 15.0;
    let expected_vol = v_box - v_cs1 - v_cs2;
    let a_caps = (6000.0 - PI * 100.0 - PI * 16.0) + (6000.0 - PI * 25.0 - PI * 81.0);
    let a_walls = 320.0 * 20.0;
    let a_cs1 = PI * 15.0 * 5.0_f64.hypot(5.0) + TAU * 5.0 * 15.0;
    let a_cs2 = PI * 13.0 * 5.0_f64.hypot(5.0) + TAU * 4.0 * 15.0;
    let expected_area = a_caps + a_walls + a_cs1 + a_cs2;
    close_rel(r.volume_mm3, expected_vol, 1e-11);
    close_rel(r.area_mm2, expected_area, 1e-11);

    // Exact classification across countersink air, conical wall, pilot bore, and solid metal.
    assert_eq!(
        solid
            .classify(frame.transform([34.0, 30.0, 18.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside // inside top-entry cone (r=6 < r(18)=8)
    );
    assert_eq!(
        solid
            .classify(frame.transform([35.5, 30.0, 17.5]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Boundary // on top-entry cone wall (r=7.5 == 5 + 2.5)
    );
    assert_eq!(
        solid
            .classify(frame.transform([36.5, 30.0, 16.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Inside // solid metal outside cone (r=8.5 > r(16)=6)
    );
    assert_eq!(
        solid
            .classify(frame.transform([28.0, 30.0, 8.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside // inside pilot through bore
    );
    assert_eq!(
        solid
            .classify(frame.transform([74.5, 30.0, 2.5]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Boundary // on bottom-entry cone wall (r=6.5 == 4 + 2.5)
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
        ExternalAnalyticSolidKind::PlanarCountersunkPrism
    );
    close_rel(reread.report().volume_mm3, expected_vol, 1e-11);
    close_pt(reread.report().centroid_mm, r.centroid_mm, 1e-9);

    // Exact editable native B-rep conversion: 6 planar Exact + 32 ChartSplit octants = 38 faces, genus 2.
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    assert_eq!(bridged.shell.faces().len(), 38);
    assert_eq!(bridged.shell.genus(), 2);
    assert!(bridged.max_support_deviation_mm <= 1e-11);
    assert_eq!(
        bridged
            .provenance
            .face_sources
            .values()
            .filter(|p| matches!(p, ExternalFaceProvenance::Exact(_)))
            .count(),
        6
    );
    assert_eq!(
        bridged
            .provenance
            .face_sources
            .values()
            .filter(|p| matches!(p, ExternalFaceProvenance::ChartSplit { chart_count: 8, .. }))
            .count(),
        32
    );
    assert_eq!(
        bridged
            .provenance
            .edge_sources
            .values()
            .filter(|p| matches!(p, ExternalEdgeProvenance::Exact(_)))
            .count(),
        16 // 12 outer straight + 4 original seam edges
    );
    assert_eq!(
        bridged
            .provenance
            .vertex_sources
            .values()
            .filter(|p| matches!(p, ExternalVertexProvenance::Exact(_)))
            .count(),
        14 // 8 outer + 6 original seam vertices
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
    assert_eq!(reread_ed.genus(), 2);
    close_rel(
        measure_shell(&reread_ed).unwrap().volume_mm3,
        expected_vol,
        1e-8,
    );

    // Downstream native Boolean: cut a clean 10x10 mm corner notch off (x >= 90, y >= 50).
    let tool = oriented_tool_box(&frame, [90.0, 110.0], [50.0, 70.0], [-5.0, 25.0]);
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
    assert_eq!(edited.genus(), 2);
    close_rel(
        measure_shell(edited).unwrap().volume_mm3,
        expected_vol - 10.0 * 10.0 * 20.0,
        1e-6,
    );
}

#[test]
fn external_tilted_ap242_inch_countersunk_plate_roundtrip() {
    let frame = tilted_frame([-0.4, 0.7, 0.2], [-0.25, 0.4, 0.88], [0.85, 0.2, 0.1]);
    let outer_2d = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 2.5], [0.0, 2.5]];
    let (step, solid_id) = build_countersunk_plate_step(&CountersunkPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: true,
        frame,
        height: 1.0,
        outer_2d,
        holes: vec![CountersinkSpec {
            center_2d: [2.0, 1.25],
            pilot_offset_2d: [0.0, 0.0],
            r_outer: 0.45,
            r_pilot: 0.25,
            cs_depth: 0.35,
            from_top: true,
            seam_az: 0.5,
            cone_same_sense: false,
            use_cone_seam_curve: true,
            cone_radius_bias: 0.0,
            cone_pcurve_v_bias: 0.0,
            tilt_axis_x: 0.0,
        }],
    });

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    let inch = 25.4_f64;
    let v_in3 = 4.0 * 2.5 * 1.0
        - (PI * 0.35 / 3.0) * (0.25 * 0.25 + 0.25 * 0.45 + 0.45 * 0.45)
        - PI * 0.25 * 0.25 * 0.65;
    let expected_vol_mm3 = v_in3 * inch.powi(3);
    close_rel(solid.report().volume_mm3, expected_vol_mm3, 1e-11);
    close_rel(bridged.volume_mm3, expected_vol_mm3, 1e-8);
    assert_eq!(bridged.shell.faces().len(), 22);
    assert_eq!(bridged.shell.genus(), 1);
    assert!(bridged.max_support_deviation_mm <= 1e-10);

    let exported = export_edited_shell(&bridged.shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread.genus(), 1);
    close_rel(
        measure_shell(&reread).unwrap().volume_mm3,
        expected_vol_mm3,
        1e-8,
    );
}

#[test]
fn adversarial_invalid_countersunk_plate_cases_are_rejected() {
    let frame = tilted_frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outer_2d = vec![[0.0, 0.0], [80.0, 0.0], [80.0, 50.0], [0.0, 50.0]];
    let base_cs = CountersinkSpec {
        center_2d: [40.0, 25.0],
        pilot_offset_2d: [0.0, 0.0],
        r_outer: 10.0,
        r_pilot: 5.0,
        cs_depth: 5.0,
        from_top: true,
        seam_az: 0.2,
        cone_same_sense: false,
        use_cone_seam_curve: true,
        cone_radius_bias: 0.0,
        cone_pcurve_v_bias: 0.0,
        tilt_axis_x: 0.0,
    };

    // 1. Tangent countersunk holes (d == r_outer_1 + r_outer_2).
    {
        let mut h1 = base_cs.clone();
        h1.center_2d = [30.0, 25.0];
        let mut h2 = base_cs.clone();
        h2.center_2d = [50.0, 25.0];
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h1, h2],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 2. Countersink outer circle tangent to outer plate boundary.
    {
        let mut h = base_cs.clone();
        h.center_2d = [10.0, 25.0];
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 3. Wrong CONICAL_SURFACE radius inconsistent with transition/entry circles.
    {
        let mut h = base_cs.clone();
        h.cone_radius_bias = 0.5;
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 4. Non-coaxial cone and pilot cylinder.
    {
        let mut h = base_cs.clone();
        h.pilot_offset_2d = [0.5, 0.0];
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 5. Oblique / tilted countersink axis.
    {
        let mut h = base_cs.clone();
        h.tilt_axis_x = 0.15;
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 6. Missing SEAM_CURVE on conical wall (plain LINE instead).
    {
        let mut h = base_cs.clone();
        h.use_cone_seam_curve = false;
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 7. Corrupted cone PCURVE v-coordinate.
    {
        let mut h = base_cs.clone();
        h.cone_pcurve_v_bias = 0.25;
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 8. Inverted cone same_sense = .T. (outward instead of inward).
    {
        let mut h = base_cs.clone();
        h.cone_same_sense = true;
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }

    // 9. Inverted radii (r_outer < r_pilot).
    {
        let mut h = base_cs.clone();
        h.r_outer = 4.0;
        h.r_pilot = 6.0;
        let (step, sid) = build_countersunk_plate_step(&CountersunkPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            holes: vec![h],
        });
        assert!(StepFile::parse(&step)
            .unwrap()
            .external_analytic_solid(sid)
            .is_err());
    }
}

#[test]
fn adversarial_c48_physical_tilt_seam_drift_pcurve_and_id_safeguards() {
    let frame = tilted_frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outer_2d = vec![[0.0, 0.0], [300.0, 0.0], [300.0, 300.0], [0.0, 300.0]];
    let big_spec = CountersinkSpec {
        center_2d: [150.0, 150.0],
        pilot_offset_2d: [0.0, 0.0],
        r_outer: 100.0,
        r_pilot: 60.0,
        cs_depth: 30.0,
        from_top: true,
        seam_az: 0.0, // seam diameter lies along +X axis
        cone_same_sense: false,
        use_cone_seam_curve: true,
        cone_radius_bias: 0.0,
        cone_pcurve_v_bias: 0.0,
        tilt_axis_x: 0.0,
    };
    let (base_step, solid_id) = build_countersunk_plate_step(&CountersunkPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 60.0,
        outer_2d: outer_2d.clone(),
        holes: vec![big_spec],
    });
    // Sanity check: the unperturbed R=100mm countersunk plate IS admitted cleanly.
    let base_parsed = StepFile::parse(&base_step).unwrap();
    let base_solid = base_parsed.external_analytic_solid(solid_id).unwrap();
    assert_eq!(
        base_solid.report().kind,
        ExternalAnalyticSolidKind::PlanarCountersunkPrism
    );

    // 1. Circle rotated by 4.4e-5 rad about its seam diameter (+X), preserving the seam
    //    endpoint bitwise while dot(cp.z, frame.z) = cos(4.4e-5) > 1 - 1e-9, yet opposite
    //    point lifts by ~0.0044 mm > 1e-6 mm -> MUST be rejected by aligned_normal_gap.
    {
        let theta = 4.4e-5_f64;
        let (st, ct) = theta.sin_cos();
        // Find the CIRCLE of radius 100.0 and tilt its AXIS2_PLACEMENT_3D z-direction about +X.
        let mut tilted = base_step.clone();
        let circle_line = base_step
            .lines()
            .find(|l| l.contains("CIRCLE('',#") && l.contains(",100.0)"))
            .expect("missing r=100 circle");
        let ax_ref = circle_line
            .split('#')
            .nth(2)
            .unwrap()
            .split(',')
            .next()
            .unwrap();
        let ax_line = base_step
            .lines()
            .find(|l| l.starts_with(&format!("#{ax_ref}=AXIS2_PLACEMENT_3D(")))
            .expect("missing circle axis2");
        let z_ref = ax_line
            .split('#')
            .nth(3)
            .unwrap()
            .split(',')
            .next()
            .unwrap();
        let z_line = base_step
            .lines()
            .find(|l| l.starts_with(&format!("#{z_ref}=DIRECTION(")))
            .expect("missing circle z dir");
        let new_z_line = format!(
            "#{z_ref}=DIRECTION('',(0.0,{},{}));",
            fmt_real(-st),
            fmt_real(ct)
        );
        tilted = tilted.replace(z_line, &new_z_line);
        assert!(
            StepFile::parse(&tilted)
                .unwrap()
                .external_analytic_solid(solid_id)
                .is_err(),
            "R=100mm circle rotated 4.4e-5 rad about seam diameter must be rejected"
        );
    }

    // 2. Part-scale seam drift: cone seam PCURVE slope dir[0] = 5e-10 < ANGLE_TOL (1e-9),
    //    yet across cs_depth = 30 mm at R = 100 mm, physical drift = 1.5e-6 mm > 1e-6 mm.
    {
        let drifted = base_step.replacen(
            "DIRECTION('',(0.0,1.0));",
            "DIRECTION('',(0.0000000005,1.0));",
            1,
        );
        assert_ne!(drifted, base_step);
        assert!(
            StepFile::parse(&drifted)
                .unwrap()
                .external_analytic_solid(solid_id)
                .is_err(),
            "part-scale seam drift (dir[0]=5e-10 at R=100mm, h=30mm) must be rejected"
        );
    }

    // 3. Inconsistent ring axial/slant PCURVE convention on cone:
    //    shift CONICAL_SURFACE origin down 10 mm along -Z (so z_cone_trans = 10, z_cone_entry = 40,
    //    r0 = r_pilot - 10 * tan(alpha)), set trans ring PCURVE to axial v = 10.0 and entry ring
    //    PCURVE to slant v = 40.0 / cos(alpha) -> mixed convention MUST be rejected.
    {
        let half_angle = ((100.0_f64 - 60.0) / 30.0).atan();
        let cos_a = half_angle.cos();
        let tan_a = half_angle.tan();
        let r0_shifted = 60.0 - 10.0 * tan_a;
        let mut mixed = base_step.clone();
        // Shift cone origin z from 30.0 to 20.0 and radius from 60.0 to r0_shifted.
        let cone_line = base_step
            .lines()
            .find(|l| l.contains("CONICAL_SURFACE("))
            .expect("missing cone");
        let cone_ax_ref = cone_line
            .split('#')
            .nth(2)
            .unwrap()
            .split(',')
            .next()
            .unwrap();
        let cone_ax_line = base_step
            .lines()
            .find(|l| l.starts_with(&format!("#{cone_ax_ref}=AXIS2_PLACEMENT_3D(")))
            .expect("missing cone axis2");
        let cone_pt_ref = cone_ax_line
            .split('#')
            .nth(2)
            .unwrap()
            .split(',')
            .next()
            .unwrap();
        let cone_pt_line = base_step
            .lines()
            .find(|l| l.starts_with(&format!("#{cone_pt_ref}=CARTESIAN_POINT(")))
            .expect("missing cone origin");
        mixed = mixed.replace(
            cone_pt_line,
            &format!("#{cone_pt_ref}=CARTESIAN_POINT('',(150.0,150.0,20.0));"),
        );
        mixed = mixed.replace(
            cone_line,
            &cone_line.replace(",60.0,", &format!(",{},", fmt_real(r0_shifted))),
        );
        // Set entry ring PCURVE to slant (40 / cos_a) and transition ring PCURVE to axial (10.0).
        let slant_old = format!("CARTESIAN_POINT('',(0.0,{}));", fmt_real(30.0 / cos_a));
        let slant_new = format!("CARTESIAN_POINT('',(0.0,{}));", fmt_real(40.0 / cos_a));
        assert!(mixed.contains(&slant_old));
        mixed = mixed.replacen(&slant_old, &slant_new, 1);
        // The second 2D point (0.0, 0.0) is pc_cone_trans -> set it to axial 10.0.
        mixed = mixed.replacen(
            "CARTESIAN_POINT('',(0.0,0.0));",
            "CARTESIAN_POINT('',(0.0,10.0));",
            1,
        );
        assert!(
            StepFile::parse(&mixed)
                .unwrap()
                .external_analytic_solid(solid_id)
                .is_err(),
            "mixed axial/slant cone ring PCURVE convention must be rejected"
        );
    }

    // 4. Malformed representation context (ADVANCED_BREP_SHAPE_REPRESENTATION without unit context).
    {
        let bad_ctx = base_step.replace("GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#5,#6)) ", "");
        assert_ne!(bad_ctx, base_step);
        assert!(
            StepFile::parse(&bad_ctx)
                .unwrap()
                .external_analytic_solid(solid_id)
                .is_err(),
            "malformed representation unit context must be rejected"
        );
    }

    // 5. PCURVE_S2 count mismatch (1-pcurve SURFACE_CURVE claiming .PCURVE_S2.).
    {
        let bad_s2 = base_step.replacen(".CURVE_3D.)", ".PCURVE_S2.)", 1);
        assert_ne!(bad_s2, base_step);
        assert!(
            StepFile::parse(&bad_s2)
                .unwrap()
                .external_analytic_solid(solid_id)
                .is_err(),
            "1-pcurve SURFACE_CURVE with .PCURVE_S2. must be rejected"
        );
    }

    // 6. Wrong-surface PCURVE association (PCURVE referencing an unrelated side-wall PLANE).
    {
        let cone_id = base_step
            .lines()
            .find(|l| l.contains("CONICAL_SURFACE("))
            .unwrap()
            .split('=')
            .next()
            .unwrap();
        let last_plane_id = base_step
            .lines()
            .rev()
            .find(|l| l.contains("=PLANE("))
            .unwrap()
            .split('=')
            .next()
            .unwrap();
        let bad_assoc = base_step.replacen(
            &format!("PCURVE('',{cone_id},"),
            &format!("PCURVE('',{last_plane_id},"),
            1,
        );
        assert_ne!(bad_assoc, base_step);
        assert!(
            StepFile::parse(&bad_assoc)
                .unwrap()
                .external_analytic_solid(solid_id)
                .is_err(),
            "PCURVE referencing unrelated face surface must be rejected"
        );
    }

    // 7. Checked u64 ID allocation: u64::MAX source ID must cleanly return Err (no wrap/panic).
    {
        let bot_cap_line = base_step
            .lines()
            .find(|l| l.contains("ADVANCED_FACE(") && l.ends_with(",.F.);"))
            .expect("missing face");
        let old_id = bot_cap_line.split('=').next().unwrap(); // e.g. "#52"
        let max_id = format!("#{}", u64::MAX);
        let overflow_step = base_step
            .replace(&format!("{old_id}="), &format!("{max_id}="))
            .replace(&format!("{old_id},"), &format!("{max_id},"))
            .replace(&format!("{old_id})"), &format!("{max_id})"));
        let parsed = StepFile::parse(&overflow_step).unwrap();
        let admitted = parsed.external_analytic_solid(solid_id).unwrap();
        assert!(
            admitted.to_editable_native_shell().is_err(),
            "u64::MAX source ID must trigger checked ID overflow error instead of wrapping"
        );
    }
}
