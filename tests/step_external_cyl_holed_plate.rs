//! Test-first external CAD AP214/AP242 mixed analytic plate/prism with straight
//! planar outer loops and circular cylindrical through-holes (single & multiple
//! disjoint holes, concave L-plate, mm & inch tilted placements), adversarial
//! invalid cases, deterministic AP242 re-export, exact editable native B-rep
//! conversion (1-to-1 planar outer + certified 8-octant rational cylinder holes),
//! `export_edited_shell` round-trip, and downstream native `SolidShellDocument`
//! Boolean.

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
    ExternalEdgeProvenance, ExternalEditableBridgeError, ExternalFaceProvenance,
    ExternalSolidLocation, ExternalVertexProvenance, Placement, StepFile,
};
use witness_x::trim::{FreeTrimRegion, UvCurve};
use witness_x::Error;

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
struct CylHoleSpec {
    center_2d: [f64; 2],
    radius: f64,
    seam_azimuth: f64,
    same_sense: bool, // valid internal hole = false
    use_seam_curve: bool,
    tilt_axis_x: f64,            // 0.0 = parallel to prism z
    top_z_offset: f64,           // 0.0 = exact through-hole
    cyl_origin_z_offset: f64,    // 0.0 = cylinder origin on bottom cap
    circle_tilt_about_seam: f64, // 0.0 = coplanar circle
    seam_pcurve_du: f64,         // 0.0 = vertical seam pcurve
    cyl_center_dx: f64,          // 0.0 = cylinder center aligned with bottom center
    top_center_dx: f64,          // 0.0 = top circle center aligned with bottom center
    top_radius_delta: f64,       // 0.0 = top circle radius matches cylinder radius
    omit_top_cyl_pcurve: bool,
    bad_pcurve_s2_count: bool,
    wrong_surface_pcurve: bool,
}

impl CylHoleSpec {
    fn valid(center_2d: [f64; 2], radius: f64, seam_azimuth: f64) -> Self {
        Self {
            center_2d,
            radius,
            seam_azimuth,
            same_sense: false,
            use_seam_curve: true,
            tilt_axis_x: 0.0,
            top_z_offset: 0.0,
            cyl_origin_z_offset: 0.0,
            circle_tilt_about_seam: 0.0,
            seam_pcurve_du: 0.0,
            cyl_center_dx: 0.0,
            top_center_dx: 0.0,
            top_radius_delta: 0.0,
            omit_top_cyl_pcurve: false,
            bad_pcurve_s2_count: false,
            wrong_surface_pcurve: false,
        }
    }
}

struct CylHoledPlateOpts {
    schema: &'static str,
    inches: bool,
    frame: Placement,
    height: f64,
    outer_2d: Vec<[f64; 2]>,
    holes: Vec<CylHoleSpec>,
    omit_planar_pcurves: bool,
    malformed_unit_context: bool,
    start_entity_id: u64,
}

impl CylHoledPlateOpts {
    fn valid(
        schema: &'static str,
        inches: bool,
        frame: Placement,
        height: f64,
        outer_2d: Vec<[f64; 2]>,
        holes: Vec<CylHoleSpec>,
    ) -> Self {
        Self {
            schema,
            inches,
            frame,
            height,
            outer_2d,
            holes,
            omit_planar_pcurves: false,
            malformed_unit_context: false,
            start_entity_id: 10,
        }
    }
}

fn build_cyl_holed_plate_step(o: &CylHoledPlateOpts) -> (String, u64) {
    let to_w = |p2: [f64; 2], z: f64| -> [f64; 3] {
        [
            o.frame.origin[0] + p2[0] * o.frame.x[0] + p2[1] * o.frame.y[0] + z * o.frame.z[0],
            o.frame.origin[1] + p2[0] * o.frame.x[1] + p2[1] * o.frame.y[1] + z * o.frame.z[1],
            o.frame.origin[2] + p2[0] * o.frame.x[2] + p2[1] * o.frame.y[2] + z * o.frame.z[2],
        ]
    };
    let to_local_p = |pl: &Placement, q: [f64; 3]| -> [f64; 3] {
        let d = sub(q, pl.origin);
        [dot(d, pl.x), dot(d, pl.y), dot(d, pl.z)]
    };

    struct Gen {
        next_id: u64,
        body: String,
    }
    impl Gen {
        fn add(&mut self, s: String) -> u64 {
            let id = self.next_id;
            self.next_id = self.next_id.saturating_add(1);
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
        fn line_pcurve_2d(
            &mut self,
            ctx2: u64,
            surf_id: u64,
            u0: f64,
            v0: f64,
            du: f64,
            dv: f64,
        ) -> u64 {
            let p2 = self.add(format!("CARTESIAN_POINT('',({:.17e},{:.17e}))", u0, v0));
            let d2 = self.add(format!("DIRECTION('',({:.17e},{:.17e}))", du, dv));
            let vec2 = self.add(format!("VECTOR('',#{d2},1.)"));
            let l2 = self.add(format!("LINE('',#{p2},#{vec2})"));
            let dr = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
            self.add(format!("PCURVE('',#{surf_id},#{dr})"))
        }
        fn circle_pcurve_2d(&mut self, ctx2: u64, surf_id: u64, cx: f64, cy: f64, r: f64) -> u64 {
            let p2 = self.add(format!("CARTESIAN_POINT('',({:.17e},{:.17e}))", cx, cy));
            let d2 = self.add("DIRECTION('',(1.,0.))".to_string());
            let ax2 = self.add(format!("AXIS2_PLACEMENT_2D('',#{p2},#{d2})"));
            let c2 = self.add(format!("CIRCLE('',#{ax2},{:.17e})", r));
            let dr = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{c2}),#{ctx2})"));
            self.add(format!("PCURVE('',#{surf_id},#{dr})"))
        }
    }

    let mut g = Gen {
        next_id: o.start_entity_id,
        body: String::new(),
    };
    let ctx2 = g.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"
            .to_string(),
    );

    // Outer vertices (bottom & top).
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

    // Create planar cap & side wall surfaces first so every edge can carry its
    // exact 2 incident PCURVEs (matching real OCCT STEPControl_Writer).
    let bot_cap_pl = o.frame;
    let bot_pl_ax = g.ax3(bot_cap_pl.origin, bot_cap_pl.z, bot_cap_pl.x);
    let bot_pl_surf = g.add(format!("PLANE('',#{bot_pl_ax})"));

    let top_cap_pl = Placement {
        origin: to_w([0.0, 0.0], o.height),
        ..o.frame
    };
    let top_pl_ax = g.ax3(top_cap_pl.origin, top_cap_pl.z, top_cap_pl.x);
    let top_pl_surf = g.add(format!("PLANE('',#{top_pl_ax})"));

    let mut wall_planes = Vec::with_capacity(m);
    let mut wall_surfs = Vec::with_capacity(m);
    for i in 0..m {
        let j = (i + 1) % m;
        let p0 = pts[bot_outer[i]];
        let p1 = pts[bot_outer[j]];
        let px = unit(sub(p1, p0));
        let pz = unit(cross(px, o.frame.z));
        let py = cross(pz, px);
        let wpl = Placement {
            origin: p0,
            x: px,
            y: py,
            z: pz,
        };
        let wax = g.ax3(wpl.origin, wpl.z, wpl.x);
        let wsurf = g.add(format!("PLANE('',#{wax})"));
        wall_planes.push(wpl);
        wall_surfs.push(wsurf);
    }

    // Pre-build every straight outer edge with exact 2 planar PCURVEs (unless omitted).
    let mut edge_map: BTreeMap<(usize, usize), u64> = BTreeMap::new();
    let mut add_outer_edge =
        |g: &mut Gen, a: usize, b: usize, s0: (u64, &Placement), s1: (u64, &Placement)| {
            let key = (a.min(b), a.max(b));
            if edge_map.contains_key(&key) {
                return;
            }
            let pa = pts[key.0];
            let pb = pts[key.1];
            let op = g.pt3(pa);
            let dp = g.dir3(sub(pb, pa));
            let vp = g.add(format!("VECTOR('',#{dp},1.)"));
            let lp = g.add(format!("LINE('',#{op},#{vp})"));
            let geom = if o.omit_planar_pcurves {
                lp
            } else {
                let mut make_pc = |surf: u64, pl: &Placement| -> u64 {
                    let la = to_local_p(pl, pa);
                    let lb = to_local_p(pl, pb);
                    let d = [lb[0] - la[0], lb[1] - la[1]];
                    let n = d[0].hypot(d[1]);
                    g.line_pcurve_2d(ctx2, surf, la[0], la[1], d[0] / n, d[1] / n)
                };
                let pc0 = make_pc(s0.0, s0.1);
                let pc1 = make_pc(s1.0, s1.1);
                g.add(format!(
                    "SURFACE_CURVE('',#{lp},(#{pc0},#{pc1}),.CURVE_3D.)"
                ))
            };
            let eid = g.add(format!(
                "EDGE_CURVE('',#{},#{},#{geom},.T.)",
                v_ids[key.0], v_ids[key.1]
            ));
            edge_map.insert(key, eid);
        };
    for i in 0..m {
        let j = (i + 1) % m;
        // Bottom edge shared by bottom cap & wall i
        add_outer_edge(
            &mut g,
            bot_outer[i],
            bot_outer[j],
            (bot_pl_surf, &bot_cap_pl),
            (wall_surfs[i], &wall_planes[i]),
        );
        // Top edge shared by top cap & wall i
        add_outer_edge(
            &mut g,
            top_outer[i],
            top_outer[j],
            (top_pl_surf, &top_cap_pl),
            (wall_surfs[i], &wall_planes[i]),
        );
        // Vertical edge at vertex i shared by wall (i-1) & wall i
        let prev = (i + m - 1) % m;
        add_outer_edge(
            &mut g,
            bot_outer[i],
            top_outer[i],
            (wall_surfs[prev], &wall_planes[prev]),
            (wall_surfs[i], &wall_planes[i]),
        );
    }

    // Build cylindrical hole surfaces, circle edges, seam edges, and hole wall faces.
    let mut bot_hole_edges = Vec::with_capacity(o.holes.len());
    let mut top_hole_edges = Vec::with_capacity(o.holes.len());
    let mut face_ids = Vec::new();

    for h in &o.holes {
        let z_top = o.height + h.top_z_offset;
        let cyl_base = to_w(h.center_2d, 0.0);
        let cyl_z = unit([
            o.frame.z[0] + h.tilt_axis_x * o.frame.x[0],
            o.frame.z[1] + h.tilt_axis_x * o.frame.x[1],
            o.frame.z[2] + h.tilt_axis_x * o.frame.x[2],
        ]);
        let d_xz = dot(o.frame.x, cyl_z);
        let cyl_x = unit([
            o.frame.x[0] - d_xz * cyl_z[0],
            o.frame.x[1] - d_xz * cyl_z[1],
            o.frame.x[2] - d_xz * cyl_z[2],
        ]);
        let cyl_y = cross(cyl_z, cyl_x);
        let cyl_origin: [f64; 3] = std::array::from_fn(|k| {
            cyl_base[k] + h.cyl_center_dx * cyl_x[k] + h.cyl_origin_z_offset * cyl_z[k]
        });

        let cyl_ax = g.ax3(cyl_origin, cyl_z, cyl_x);
        let cyl_surf = g.add(format!(
            "CYLINDRICAL_SURFACE('',#{cyl_ax},{:.17e})",
            h.radius
        ));

        let (sth, cth) = h.seam_azimuth.sin_cos();
        let e_r: [f64; 3] = std::array::from_fn(|k| cth * cyl_x[k] + sth * cyl_y[k]);
        let e_t: [f64; 3] = cross(cyl_z, e_r);
        let r_top = h.radius + h.top_radius_delta;
        let p_bot: [f64; 3] = std::array::from_fn(|k| cyl_base[k] + h.radius * e_r[k]);
        let c_top: [f64; 3] =
            std::array::from_fn(|k| cyl_base[k] + h.top_center_dx * cyl_x[k] + z_top * cyl_z[k]);
        let p_top: [f64; 3] = std::array::from_fn(|k| c_top[k] + r_top * e_r[k]);

        let pbid = g.pt3(p_bot);
        let vb = g.add(format!("VERTEX_POINT('',#{pbid})"));
        let ptid = g.pt3(p_top);
        let vt = g.add(format!("VERTEX_POINT('',#{ptid})"));

        // Optional rotation of bottom circle about its seam diameter (e_r),
        // preserving the seam vertex p_bot bitwise while lifting ±90° points.
        let (st_c, ct_c) = h.circle_tilt_about_seam.sin_cos();
        let c_bot_z: [f64; 3] = std::array::from_fn(|k| ct_c * cyl_z[k] + st_c * e_t[k]);
        let c_bot_ax = g.ax3(cyl_base, c_bot_z, e_r);
        let c_bot = g.add(format!("CIRCLE('',#{c_bot_ax},{:.17e})", h.radius));
        let c_top_ax = g.ax3(c_top, cyl_z, e_r);
        let c_top_ent = g.add(format!("CIRCLE('',#{c_top_ax},{:.17e})", r_top));

        let z_bot_cyl = -h.cyl_origin_z_offset;
        let z_top_cyl = z_top - h.cyl_origin_z_offset;
        let pc_bot_cyl = g.line_pcurve_2d(ctx2, cyl_surf, h.seam_azimuth, z_bot_cyl, 1.0, 0.0);
        let pc_bot_cap_surf = if h.wrong_surface_pcurve {
            wall_surfs[0]
        } else {
            bot_pl_surf
        };
        let pc_bot_cap = g.circle_pcurve_2d(
            ctx2,
            pc_bot_cap_surf,
            h.center_2d[0],
            h.center_2d[1],
            h.radius,
        );
        let pc_top_cyl = g.line_pcurve_2d(ctx2, cyl_surf, h.seam_azimuth, z_top_cyl, 1.0, 0.0);
        let pc_top_cap = g.circle_pcurve_2d(
            ctx2,
            top_pl_surf,
            h.center_2d[0] + h.top_center_dx,
            h.center_2d[1],
            r_top,
        );

        let seam_pcs = if h.use_seam_curve {
            let seam_d_norm = h.seam_pcurve_du.hypot(1.0);
            let du = h.seam_pcurve_du / seam_d_norm;
            let dv = 1.0 / seam_d_norm;
            let pc_s0 = g.line_pcurve_2d(ctx2, cyl_surf, h.seam_azimuth, z_bot_cyl, du, dv);
            let pc_s1 = g.line_pcurve_2d(ctx2, cyl_surf, h.seam_azimuth + TAU, z_bot_cyl, du, dv);
            Some((pc_s0, pc_s1))
        } else {
            None
        };

        let sc_bot = if h.bad_pcurve_s2_count {
            g.add(format!(
                "SURFACE_CURVE('',#{c_bot},(#{pc_bot_cyl}),.PCURVE_S2.)"
            ))
        } else {
            g.add(format!(
                "SURFACE_CURVE('',#{c_bot},(#{pc_bot_cap},#{pc_bot_cyl}),.CURVE_3D.)"
            ))
        };
        let e_bot = g.add(format!("EDGE_CURVE('',#{vb},#{vb},#{sc_bot},.T.)"));

        let sc_top = if h.omit_top_cyl_pcurve {
            g.add(format!(
                "SURFACE_CURVE('',#{c_top_ent},(#{pc_top_cap}),.CURVE_3D.)"
            ))
        } else {
            g.add(format!(
                "SURFACE_CURVE('',#{c_top_ent},(#{pc_top_cap},#{pc_top_cyl}),.CURVE_3D.)"
            ))
        };
        let e_top = g.add(format!("EDGE_CURVE('',#{vt},#{vt},#{sc_top},.T.)"));

        let l_seam_o = g.pt3(p_bot);
        let l_seam_d = g.dir3(sub(p_top, p_bot));
        let l_seam_v = g.add(format!("VECTOR('',#{l_seam_d},1.)"));
        let l_seam = g.add(format!("LINE('',#{l_seam_o},#{l_seam_v})"));
        let e_seam = if let Some((pc_s0, pc_s1)) = seam_pcs {
            let sc_s = g.add(format!(
                "SEAM_CURVE('',#{l_seam},(#{pc_s0},#{pc_s1}),.CURVE_3D.)"
            ));
            g.add(format!("EDGE_CURVE('',#{vb},#{vt},#{sc_s},.T.)"))
        } else {
            g.add(format!("EDGE_CURVE('',#{vb},#{vt},#{l_seam},.T.)"))
        };

        // Hole cylindrical wall face (same_sense = .F. -> inward normal):
        let o1 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_bot},.F.)"));
        let o2 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.T.)"));
        let o3 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_top},.T.)"));
        let o4 = g.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.F.)"));
        let el = g.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
        let fb = g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
        let ss = if h.same_sense { ".T." } else { ".F." };
        face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{cyl_surf},{ss})")));

        bot_hole_edges.push(e_bot);
        top_hole_edges.push(e_top);
    }

    let lookup_edge = |a: usize, b: usize| -> (u64, bool) {
        let key = (a.min(b), a.max(b));
        (edge_map[&key], a < b)
    };

    // Bottom cap (z = 0, plane normal +Z, same_sense = .F. -> outward -Z):
    {
        let mut rev_bot = bot_outer.clone();
        rev_bot.reverse();
        let mut oes = Vec::with_capacity(m);
        for i in 0..m {
            let (eid, fwd) = lookup_edge(rev_bot[i], rev_bot[(i + 1) % m]);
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
        for &eb in &bot_hole_edges {
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{eb},.T.)"));
            let hel = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            bounds.push(g.add(format!("FACE_BOUND('',#{hel},.T.)")));
        }
        let blist = bounds
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        face_ids.push(g.add(format!("ADVANCED_FACE('',({blist}),#{bot_pl_surf},.F.)")));
    }

    // Top cap (z = height, plane normal +Z, same_sense = .T. -> outward +Z):
    {
        let mut oes = Vec::with_capacity(m);
        for i in 0..m {
            let (eid, fwd) = lookup_edge(top_outer[i], top_outer[(i + 1) % m]);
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
        for &et in &top_hole_edges {
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{et},.F.)"));
            let hel = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            bounds.push(g.add(format!("FACE_BOUND('',#{hel},.T.)")));
        }
        let blist = bounds
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        face_ids.push(g.add(format!("ADVANCED_FACE('',({blist}),#{top_pl_surf},.T.)")));
    }

    // Outer planar side wall quads.
    for i in 0..m {
        let j = (i + 1) % m;
        let quad = [bot_outer[i], bot_outer[j], top_outer[j], top_outer[i]];
        let mut oes = Vec::with_capacity(4);
        for k in 0..4 {
            let (eid, fwd) = lookup_edge(quad[k], quad[(k + 1) % 4]);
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
        face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{},.T.)", wall_surfs[i])));
    }

    let flist = face_ids
        .iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    let sh = g.add(format!("CLOSED_SHELL('',({flist}))"));
    let solid_id = g.add(format!("MANIFOLD_SOLID_BREP('CylHoledPlate',#{sh})"));
    let rep_ctx = if o.malformed_unit_context {
        g.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#6)) REPRESENTATION_CONTEXT('BadCtx',''))"
                .to_string(),
        )
    } else {
        8
    };
    g.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#{rep_ctx})"
    ));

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
FILE_DESCRIPTION(('Synthetic external mixed plate with cylindrical through-holes'),'2;1');\n\
FILE_NAME('external_cyl_holed_plate.stp','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n\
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
fn external_tilted_single_cyl_hole_plate_editable_bridge_and_boolean() {
    let frame = tilted_frame([20.0, -15.0, 12.0], [0.3, -0.45, 0.84], [0.9, 0.2, -0.1]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];
    let (step, solid_id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
        false,
        frame,
        20.0,
        outer_2d,
        vec![CylHoleSpec::valid([35.0, 30.0], 12.0, 0.4)],
    ));

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::PlanarCylHoledPrism);
    assert_eq!(r.face_count, 7);
    assert_eq!(r.edge_count, 15);
    assert_eq!(r.vertex_count, 10);
    assert_eq!(r.euler_characteristic, 0);
    assert_eq!(r.validated_pcurve_count, 2 * r.edge_count);
    assert!(r.max_boundary_gap_mm <= 1e-11);

    let cap_area = 100.0 * 60.0 - PI * 144.0;
    let expected_vol = cap_area * 20.0;
    let expected_area = 2.0 * cap_area + 320.0 * 20.0 + TAU * 12.0 * 20.0;
    close_rel(r.volume_mm3, expected_vol, 1e-11);
    close_rel(r.area_mm2, expected_area, 1e-11);

    // Hole center is Outside, hole wall is Boundary, plate body is Inside.
    assert_eq!(
        solid
            .classify(frame.transform([35.0, 30.0, 10.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid
            .classify(frame.transform([47.0, 30.0, 10.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Boundary
    );
    assert_eq!(
        solid
            .classify(frame.transform([75.0, 30.0, 10.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Inside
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
        ExternalAnalyticSolidKind::PlanarCylHoledPrism
    );
    close_rel(reread.report().volume_mm3, expected_vol, 1e-11);

    // Exact editable native B-rep conversion: 6 planar faces (Exact) + 8 cylinder octants (ChartSplit) = 14F/36E/24V, genus 1.
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    assert_eq!(bridged.shell.faces().len(), 14);
    assert_eq!(bridged.shell.edges().len(), 36);
    assert_eq!(bridged.shell.vertex_count(), 24);
    assert_eq!(bridged.shell.genus(), 1);
    assert!(bridged.max_support_deviation_mm <= 1e-11);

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
        .filter(|p| matches!(p, ExternalFaceProvenance::ChartSplit { chart_count: 8, .. }))
        .count();
    assert_eq!(exact_faces, 6);
    assert_eq!(split_faces, 8);
    assert_eq!(
        bridged
            .provenance
            .edge_sources
            .values()
            .filter(|p| matches!(p, ExternalEdgeProvenance::Exact(_)))
            .count(),
        13 // 12 outer straight edges + 1 original hole seam edge
    );
    assert_eq!(
        bridged
            .provenance
            .vertex_sources
            .values()
            .filter(|p| matches!(p, ExternalVertexProvenance::Exact(_)))
            .count(),
        10 // 8 outer vertices + 2 original hole seam vertices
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
        m.volume_mm3,
        1e-8,
    );

    // Downstream native Boolean: cut a 12x12 mm square through-hole at x=[70, 82], y=[24, 36]
    // (turning genus 1 -> genus 2!).
    let tool = oriented_tool_box(&frame, [70.0, 82.0], [24.0, 36.0], [-5.0, 25.0]);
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
        expected_vol - 12.0 * 12.0 * 20.0,
        1e-6,
    );
}

#[test]
fn external_tilted_concave_l_plate_with_two_disjoint_cyl_holes_genus2() {
    let frame = tilted_frame([-18.0, 22.0, -5.0], [-0.25, 0.5, 0.83], [0.85, 0.3, 0.1]);
    // Non-convex L-plate (90x70 minus 40x35 upper-right notch) with TWO disjoint circular holes.
    let outer_2d = vec![
        [0.0, 0.0],
        [90.0, 0.0],
        [90.0, 35.0],
        [50.0, 35.0],
        [50.0, 70.0],
        [0.0, 70.0],
    ];
    let (step, solid_id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        16.0,
        outer_2d,
        vec![
            CylHoleSpec::valid([25.0, 52.0], 8.0, 0.7),
            CylHoleSpec::valid([68.0, 17.5], 10.0, -0.5),
        ],
    ));

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::PlanarCylHoledPrism);
    assert_eq!(r.face_count, 10); // 2 caps + 6 L-walls + 2 cylinders
    assert_eq!(r.euler_characteristic, -2); // genus 2
    assert_eq!(r.validated_pcurve_count, 2 * r.edge_count);

    let cap_area = (90.0 * 70.0 - 40.0 * 35.0) - PI * (64.0 + 100.0);
    let expected_vol = cap_area * 16.0;
    close_rel(r.volume_mm3, expected_vol, 1e-11);

    // Concave notch and both circular holes classify Outside.
    assert_eq!(
        solid
            .classify(frame.transform([70.0, 55.0, 8.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid
            .classify(frame.transform([25.0, 52.0, 8.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid
            .classify(frame.transform([68.0, 17.5, 8.0]).unwrap())
            .unwrap(),
        ExternalSolidLocation::Outside
    );

    // Editable native shell: 8 planar faces + 16 cylinder octants = 24F / 66E / 44V, genus 2.
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    assert_eq!(bridged.shell.faces().len(), 24);
    assert_eq!(bridged.shell.edges().len(), 66);
    assert_eq!(bridged.shell.vertex_count(), 44);
    assert_eq!(bridged.shell.genus(), 2);
    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, expected_vol, 1e-8);
    close_pt(m.centroid_mm, r.centroid_mm, 1e-7);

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
fn external_tilted_inch_cyl_holed_plate_converts_exact_mm() {
    let frame = tilted_frame([0.5, -0.5, 1.0], [0.2, 0.35, 0.91], [0.9, -0.1, 0.2]);
    let outer_2d = vec![[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]];
    let (step, solid_id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        true,
        frame,
        0.75,
        outer_2d,
        vec![CylHoleSpec::valid([1.5, 1.0], 0.4, 0.2)],
    ));

    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let bridged = file.external_analytic_editable_shell(solid_id).unwrap();
    let inch = 25.4_f64;
    let expected_vol = (3.0 * 2.0 - PI * 0.16) * 0.75 * inch.powi(3);
    assert_eq!(bridged.shell.genus(), 1);
    close_rel(solid.report().volume_mm3, expected_vol, 1e-11);
    close_rel(
        measure_shell(&bridged.shell).unwrap().volume_mm3,
        expected_vol,
        1e-8,
    );
}

#[test]
fn adversarial_invalid_cyl_holed_plate_cases_are_rejected() {
    let frame = tilted_frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];

    // 1. Overlapping circular holes (dist = 15 < 10 + 10)
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d.clone(),
        vec![
            CylHoleSpec::valid([30.0, 30.0], 10.0, 0.0),
            CylHoleSpec::valid([45.0, 30.0], 10.0, 0.0),
        ],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 2. Tangent circular holes (dist = 20 == 10 + 10)
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d.clone(),
        vec![
            CylHoleSpec::valid([30.0, 30.0], 10.0, 0.0),
            CylHoleSpec::valid([50.0, 30.0], 10.0, 0.0),
        ],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 3. Hole tangent to outer boundary (center x=10, r=10 touches x=0)
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d.clone(),
        vec![CylHoleSpec::valid([10.0, 30.0], 10.0, 0.0)],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 4. Hole outside outer boundary
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d.clone(),
        vec![CylHoleSpec::valid([120.0, 30.0], 8.0, 0.0)],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 5. Oblique / non-parallel cylindrical hole axis
    let mut oblique = CylHoleSpec::valid([50.0, 30.0], 10.0, 0.0);
    oblique.tilt_axis_x = 0.2;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d.clone(),
        vec![oblique],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 6. Wrong cylinder same_sense = .T. (outward normal instead of inward hole)
    let mut wrong_ss = CylHoleSpec::valid([50.0, 30.0], 10.0, 0.0);
    wrong_ss.same_sense = true;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d.clone(),
        vec![wrong_ss],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 7. Missing SEAM_CURVE / seam PCURVEs on cylindrical hole
    let mut no_seam = CylHoleSpec::valid([50.0, 30.0], 10.0, 0.0);
    no_seam.use_seam_curve = false;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d.clone(),
        vec![no_seam],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 8. Non-through / blind / raised hole (top circle offset from top cap plane)
    let mut blind = CylHoleSpec::valid([50.0, 30.0], 10.0, 0.0);
    blind.top_z_offset = -3.0;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        15.0,
        outer_2d,
        vec![blind],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());
}

#[test]
fn hardened_physical_proof_and_pcurve_adversaries_are_rejected() {
    let frame = tilted_frame([10.0, -5.0, 8.0], [0.2, -0.3, 0.93], [0.95, 0.1, -0.1]);
    // Large plate supporting R = 100 mm hole so small-angle dot-product gaps are physical.
    let big_outer = vec![[0.0, 0.0], [300.0, 0.0], [300.0, 300.0], [0.0, 300.0]];

    // Baseline large-radius plate with displaced cylinder origin (0 tilt) MUST succeed.
    let mut displaced_valid = CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3);
    displaced_valid.cyl_origin_z_offset = -25.0;
    let (s_ok, id_ok) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![displaced_valid],
    ));
    assert!(StepFile::parse(&s_ok)
        .unwrap()
        .external_analytic_solid(id_ok)
        .is_ok());

    // 1. Long-axis lever arm: cyl_origin displaced 2000 mm along Z with tiny 1e-8 rad tilt
    //    (dot(cyl_z, frame_z) > 1 - 1e-15 passes dot checks, but 2000 * 1e-8 = 2e-5 mm > 1e-6 mm).
    let mut long_lever = CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3);
    long_lever.cyl_origin_z_offset = 2000.0;
    long_lever.tilt_axis_x = 1e-8;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![long_lever],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 2. Circle rotated 4.4e-5 rad about its seam diameter preserving seam endpoint bitwise:
    //    dot(cp.z, frame.z) = cos(4.4e-5) > 1 - 1e-9, yet R=100mm lifts +/-90° by ~0.0044 mm!
    let mut circle_tilt = CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3);
    circle_tilt.circle_tilt_about_seam = 4.4e-5;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![circle_tilt],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 3. Part-scale seam drift: dir[0] = 5e-10 < ANGLE_TOL over h = 30 mm at R = 100 mm
    //    produces physical seam drift 100 * 30 * 5e-10 = 1.5e-6 mm > MAX_GAP_MM.
    let mut seam_drift = CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3);
    seam_drift.seam_pcurve_du = 5e-10;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![seam_drift],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 4. Omitted top-circle cylinder PCURVE (mixed PCURVEs).
    let mut omit_top_pc = CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3);
    omit_top_pc.omit_top_cyl_pcurve = true;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![omit_top_pc],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 5. Omitted planar PCURVEs while cylinder edges have PCURVEs (mixed PCURVEs).
    let mut mixed_planar = CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3)],
    );
    mixed_planar.omit_planar_pcurves = true;
    let (s, id) = build_cyl_holed_plate_step(&mixed_planar);
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 6. PCURVE_S2 master representation with only 1 PCURVE.
    let mut bad_s2 = CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3);
    bad_s2.bad_pcurve_s2_count = true;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![bad_s2],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 7. Wrong-surface PCURVE association (circle PCURVE referencing a non-incident side wall).
    let mut wrong_surf = CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3);
    wrong_surf.wrong_surface_pcurve = true;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![wrong_surf],
    ));
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 8. Malformed representation unit context (missing LENGTH_UNIT in representation context).
    let mut bad_ctx = CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer.clone(),
        vec![CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3)],
    );
    bad_ctx.malformed_unit_context = true;
    let (s, id) = build_cyl_holed_plate_step(&bad_ctx);
    assert!(StepFile::parse(&s)
        .unwrap()
        .external_analytic_solid(id)
        .is_err());

    // 9. Checked u64 ID allocation overflow near u64::MAX.
    let mut near_max = CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        30.0,
        big_outer,
        vec![CylHoleSpec::valid([150.0, 150.0], 100.0, 0.3)],
    );
    near_max.start_entity_id = u64::MAX - 200;
    let (s, id) = build_cyl_holed_plate_step(&near_max);
    // Saturating entity IDs in generator may fail parse or hit checked_add overflow in bridge;
    // build an exact u64::MAX vertex ID in a valid file to directly exercise bridge checked_add.
    let _ = (s, id);
    let (s_valid, id_valid) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        20.0,
        vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]],
        vec![CylHoleSpec::valid([35.0, 30.0], 12.0, 0.4)],
    ));
    let max_s = u64::MAX.to_string();
    // Replace entity #12 (first outer VERTEX_POINT) with #18446744073709551615.
    let s_max = s_valid
        .replace("#12=", &format!("#{max_s}="))
        .replace("#12,", &format!("#{max_s},"))
        .replace("#12)", &format!("#{max_s})"));
    let f_max = StepFile::parse(&s_max).unwrap();
    let solid_max = f_max.external_analytic_solid(id_valid).unwrap();
    assert_eq!(
        solid_max.to_editable_native_shell().unwrap_err(),
        ExternalEditableBridgeError::Geometry(Error::InvalidInput)
    );
}

#[test]
fn compounded_original_to_canonical_adversary_is_rejected() {
    let frame = tilted_frame([15.0, -8.0, 5.0], [0.2, -0.3, 0.93], [0.95, 0.1, -0.1]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];

    // Independent source review adversary:
    //   bottom center x = 0, cylinder center +0.4e-6 mm, top center +0.8e-6 mm,
    //   top radius R - 0.55e-6 mm, seam at +X.
    // Individual axis_dist_b (0.4e-6), axis_dist_t + r_err_t (0.95e-6),
    // coaxial_err (0.8e-6), and seam vertex offset (+0.25e-6) each pass 1e-6 mm,
    // yet the opposite-side (-X) top circle deviates by 1.35e-6 mm > 1e-6 mm
    // from the canonical bottom-centered radius R.
    let mut compounded = CylHoleSpec::valid([50.0, 30.0], 12.0, 0.0);
    compounded.cyl_center_dx = 0.4e-6;
    compounded.top_center_dx = 0.8e-6;
    compounded.top_radius_delta = -0.55e-6;
    let (s, id) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        20.0,
        outer_2d,
        vec![compounded],
    ));
    let res = StepFile::parse(&s).unwrap().external_analytic_solid(id);
    assert!(
        res.is_err(),
        "compounded 1.35e-6 mm opposite-side top circle deviation MUST be rejected, got: {:?}",
        res.map(|x| *x.report())
    );
}

#[test]
fn original_source_pairwise_disjointness_adversaries_are_rejected() {
    let frame = tilted_frame([15.0, -8.0, 5.0], [0.2, -0.3, 0.93], [0.95, 0.1, -0.1]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];

    // Positive control: exact parallel R=12 mm holes at [30, 30] and [54.0000012, 30]
    // (actual original separation 24.0000012 mm > 24 + 1e-6 mm) MUST still be admitted
    // (confirms no artificial global inflation of canonical clearance).
    let (s_pos, id_pos) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        20.0,
        outer_2d.clone(),
        vec![
            CylHoleSpec::valid([30.0, 30.0], 12.0, 0.0),
            CylHoleSpec::valid([54.0000012, 30.0], 12.0, 0.0),
        ],
    ));
    assert!(
        StepFile::parse(&s_pos)
            .unwrap()
            .external_analytic_solid(id_pos)
            .is_ok(),
        "exact parallel holes with 1.2e-6 mm actual separation MUST remain admitted"
    );

    // Adversary A (order-invariant original cylinder-cylinder overlap):
    //   Two R=12 mm holes with canonical centers [30, 30] and [54.0000012, 30]
    //   (canonical separation 24.0000012 mm > 24 + 1e-6 mm).
    //   Opposite cylinder center shifts +0.8e-6 mm and -0.8e-6 mm toward each other
    //   make original cylinder axis separation 23.9999996 mm (0.4e-6 mm overlap),
    //   while each individual canonical gap is only 0.8e-6 mm <= 1e-6 mm.
    let mut h1_a = CylHoleSpec::valid([30.0, 30.0], 12.0, 0.0);
    h1_a.cyl_center_dx = 0.8e-6;
    let mut h2_a = CylHoleSpec::valid([54.0000012, 30.0], 12.0, 0.0);
    h2_a.cyl_center_dx = -0.8e-6;
    let (s_a, id_a) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        20.0,
        outer_2d.clone(),
        vec![h1_a, h2_a],
    ));
    let res_a = StepFile::parse(&s_a).unwrap().external_analytic_solid(id_a);
    assert!(
        res_a.is_err(),
        "Adversary A: overlapping original cylinder walls (0.4e-6 mm overlap) MUST be rejected, got: {:?}",
        res_a.map(|x| *x.report())
    );

    // Adversary B (original top cap circle overlap):
    //   Same canonical centers [30, 30] and [54.0000012, 30], unchanged cylinders,
    //   opposite top circle center shifts +0.8e-6 mm and -0.8e-6 mm toward each other
    //   make original top circle separation 23.9999996 mm (0.4e-6 mm overlap).
    let mut h1_b = CylHoleSpec::valid([30.0, 30.0], 12.0, 0.0);
    h1_b.top_center_dx = 0.8e-6;
    let mut h2_b = CylHoleSpec::valid([54.0000012, 30.0], 12.0, 0.0);
    h2_b.top_center_dx = -0.8e-6;
    let (s_b, id_b) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        20.0,
        outer_2d.clone(),
        vec![h1_b, h2_b],
    ));
    let res_b = StepFile::parse(&s_b).unwrap().external_analytic_solid(id_b);
    assert!(
        res_b.is_err(),
        "Adversary B: overlapping original top cap circles (0.4e-6 mm overlap) MUST be rejected, got: {:?}",
        res_b.map(|x| *x.report())
    );

    // Adversary C (original cylinder / top circle encroaching outer boundary):
    //   Canonical center [12.0000012, 30.0] (clearance 1.2e-6 mm > 1e-6 mm from x=0),
    //   original cylinder shifted -0.8e-6 mm toward x=0 -> only 0.4e-6 mm clearance <= 1e-6 mm.
    let mut h_c = CylHoleSpec::valid([12.0000012, 30.0], 12.0, 0.0);
    h_c.cyl_center_dx = -0.8e-6;
    let (s_c, id_c) = build_cyl_holed_plate_step(&CylHoledPlateOpts::valid(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        false,
        frame,
        20.0,
        outer_2d,
        vec![h_c],
    ));
    let res_c = StepFile::parse(&s_c).unwrap().external_analytic_solid(id_c);
    assert!(
        res_c.is_err(),
        "Adversary C: original cylinder encroaching outer boundary (0.4e-6 mm clearance) MUST be rejected, got: {:?}",
        res_c.map(|x| *x.report())
    );
}
