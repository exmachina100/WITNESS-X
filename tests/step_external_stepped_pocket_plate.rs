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

#[derive(Default, Clone)]
struct SteppedAdversaryHooks {
    cyl_origin_z_offset: f64,
    cyl_center_dx: f64,
    hi_center_dx: f64,
    hi_radius_delta: f64,
    circle_tilt_about_seam: f64,
    seam_pcurve_du: f64,
    omit_hi_cyl_pcurve: bool,
    omit_planar_pcurves: bool,
    bad_pcurve_s2_count: bool,
    wrong_surface_pcurve: bool,
    malformed_unit_context: bool,
    per_pocket_cyl_dx: Vec<f64>,
    per_pocket_hi_dx: Vec<f64>,
    per_pocket_floor_dz: Vec<f64>,
    per_pocket_floor_tilt_x: Vec<f64>,
}

fn build_stepped_plate_step(o: &SteppedPlateOpts) -> (String, u64) {
    build_stepped_plate_step_with_hooks(o, &SteppedAdversaryHooks::default())
}

fn build_stepped_plate_step_with_hooks(
    o: &SteppedPlateOpts,
    hk: &SteppedAdversaryHooks,
) -> (String, u64) {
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
        fn add_circle_pc(&mut self, surf: u64, ctx2: u64, cx: f64, cy: f64, r: f64) -> u64 {
            let p2 = self.add(format!("CARTESIAN_POINT('',({:.17e},{:.17e}))", cx, cy));
            let d2 = self.add("DIRECTION('',(1.,0.))".to_string());
            let ax2 = self.add(format!("AXIS2_PLACEMENT_2D('',#{p2},#{d2})"));
            let c2 = self.add(format!("CIRCLE('',#{ax2},{:.17e})", r));
            let dr = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{c2}),#{ctx2})"));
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
            lo_plane_surf: u64,
            hi_plane_surf: u64,
            hk: &SteppedAdversaryHooks,
            wrong_surf_id: u64,
        ) -> (u64, u64, u64) {
            let cyl_base: [f64; 3] = std::array::from_fn(|k| {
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
            let cyl_origin: [f64; 3] = std::array::from_fn(|k| {
                cyl_base[k] + hk.cyl_center_dx * cyl_x[k] + hk.cyl_origin_z_offset * cyl_z[k]
            });
            let cyl_ax = self.ax3(cyl_origin, cyl_z, cyl_x);
            let cyl_s = self.add(format!("CYLINDRICAL_SURFACE('',#{cyl_ax},{:.17e})", radius));

            let (sth, cth) = seam_az.sin_cos();
            let e_r: [f64; 3] = std::array::from_fn(|k| cth * cyl_x[k] + sth * cyl_y[k]);
            let e_t: [f64; 3] = cross(cyl_z, e_r);
            let r_hi = radius + hk.hi_radius_delta;
            let p_lo: [f64; 3] = std::array::from_fn(|k| cyl_base[k] + radius * e_r[k]);
            let c_hi: [f64; 3] =
                std::array::from_fn(|k| cyl_base[k] + hk.hi_center_dx * cyl_x[k] + h * cyl_z[k]);
            let p_hi: [f64; 3] = std::array::from_fn(|k| c_hi[k] + r_hi * e_r[k]);

            let plid = self.pt3(p_lo);
            let vlo = self.add(format!("VERTEX_POINT('',#{plid})"));
            let phid = self.pt3(p_hi);
            let vhi = self.add(format!("VERTEX_POINT('',#{phid})"));

            let (st_c, ct_c) = hk.circle_tilt_about_seam.sin_cos();
            let c_lo_z: [f64; 3] = std::array::from_fn(|k| ct_c * cyl_z[k] + st_c * e_t[k]);
            let c_lo_ax = self.ax3(cyl_base, c_lo_z, e_r);
            let c_lo = self.add(format!("CIRCLE('',#{c_lo_ax},{:.17e})", radius));
            let c_hi_ax = self.ax3(c_hi, cyl_z, e_r);
            let c_hi_e = self.add(format!("CIRCLE('',#{c_hi_ax},{:.17e})", r_hi));

            let z_lo_cyl = -hk.cyl_origin_z_offset;
            let z_hi_cyl = h - hk.cyl_origin_z_offset;
            let pc_lo_cyl = self.add_pc(cyl_s, ctx2, seam_az, z_lo_cyl, 1.0, 0.0);
            let pc_lo_pl_surf = if hk.wrong_surface_pcurve {
                wrong_surf_id
            } else {
                lo_plane_surf
            };
            let pc_lo_pl =
                self.add_circle_pc(pc_lo_pl_surf, ctx2, center_2d[0], center_2d[1], radius);
            let pc_hi_cyl = self.add_pc(cyl_s, ctx2, seam_az, z_hi_cyl, 1.0, 0.0);
            let pc_hi_pl = self.add_circle_pc(
                hi_plane_surf,
                ctx2,
                center_2d[0] + hk.hi_center_dx,
                center_2d[1],
                r_hi,
            );

            let sc_lo = if hk.bad_pcurve_s2_count {
                self.add(format!(
                    "SURFACE_CURVE('',#{c_lo},(#{pc_lo_cyl}),.PCURVE_S2.)"
                ))
            } else {
                self.add(format!(
                    "SURFACE_CURVE('',#{c_lo},(#{pc_lo_pl},#{pc_lo_cyl}),.CURVE_3D.)"
                ))
            };
            let e_lo = self.add(format!("EDGE_CURVE('',#{vlo},#{vlo},#{sc_lo},.T.)"));
            let sc_hi = if hk.omit_hi_cyl_pcurve {
                self.add(format!(
                    "SURFACE_CURVE('',#{c_hi_e},(#{pc_hi_pl}),.CURVE_3D.)"
                ))
            } else {
                self.add(format!(
                    "SURFACE_CURVE('',#{c_hi_e},(#{pc_hi_pl},#{pc_hi_cyl}),.CURVE_3D.)"
                ))
            };
            let e_hi = self.add(format!("EDGE_CURVE('',#{vhi},#{vhi},#{sc_hi},.T.)"));

            let l_o = self.pt3(p_lo);
            let l_d = self.dir3(sub(p_hi, p_lo));
            let l_v = self.add(format!("VECTOR('',#{l_d},1.)"));
            let l_s = self.add(format!("LINE('',#{l_o},#{l_v})"));
            let e_seam = if use_seam_curve {
                let sn = hk.seam_pcurve_du.hypot(1.0);
                let du = hk.seam_pcurve_du / sn;
                let dv = 1.0 / sn;
                let pc_s0 = self.add_pc(cyl_s, ctx2, seam_az, z_lo_cyl, du, dv);
                let pc_s1 = self.add_pc(cyl_s, ctx2, seam_az + TAU, z_lo_cyl, du, dv);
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

    // Create cap & side wall PLANEs first so every edge carries exact 2 PCURVEs.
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
            let geom = if hk.omit_planar_pcurves {
                lp
            } else {
                let mut make_pc = |surf: u64, pl: &Placement| -> u64 {
                    let la = to_local_p(pl, pa);
                    let lb = to_local_p(pl, pb);
                    let d = [lb[0] - la[0], lb[1] - la[1]];
                    let n = d[0].hypot(d[1]);
                    g.add_pc(surf, ctx2, la[0], la[1], d[0] / n, d[1] / n)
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
        add_outer_edge(
            &mut g,
            bot_outer[i],
            bot_outer[j],
            (bot_pl_surf, &bot_cap_pl),
            (wall_surfs[i], &wall_planes[i]),
        );
        add_outer_edge(
            &mut g,
            top_outer[i],
            top_outer[j],
            (top_pl_surf, &top_cap_pl),
            (wall_surfs[i], &wall_planes[i]),
        );
        let prev = (i + m - 1) % m;
        add_outer_edge(
            &mut g,
            bot_outer[i],
            top_outer[i],
            (wall_surfs[prev], &wall_planes[prev]),
            (wall_surfs[i], &wall_planes[i]),
        );
    }

    let mut face_ids = Vec::new();
    let mut bot_cap_holes = Vec::new();
    let mut top_cap_holes = Vec::new();

    // Blind cylindrical flat-bottom pockets.
    for (pi, p) in o.pockets.iter().enumerate() {
        let mut p_hk = hk.clone();
        if let Some(&dx) = hk.per_pocket_cyl_dx.get(pi) {
            p_hk.cyl_center_dx = dx;
        }
        if let Some(&dx) = hk.per_pocket_hi_dx.get(pi) {
            p_hk.hi_center_dx = dx;
        }
        let (z_lo, z_hi, z_floor) = if p.from_top {
            (o.height - p.depth, o.height, o.height - p.depth)
        } else {
            (0.0, p.depth, p.depth)
        };
        let fl_dz = hk.per_pocket_floor_dz.get(pi).copied().unwrap_or(0.0);
        let fl_tilt = hk.per_pocket_floor_tilt_x.get(pi).copied().unwrap_or(0.0);
        let fl_z = unit([
            o.frame.z[0] + fl_tilt * o.frame.x[0],
            o.frame.z[1] + fl_tilt * o.frame.x[1],
            o.frame.z[2] + fl_tilt * o.frame.x[2],
        ]);
        let d_fx = dot(o.frame.x, fl_z);
        let fl_x = unit([
            o.frame.x[0] - d_fx * fl_z[0],
            o.frame.x[1] - d_fx * fl_z[1],
            o.frame.x[2] - d_fx * fl_z[2],
        ]);
        // Anchor the floor plane so that at p.center_2d its frame.z equals z_floor + fl_dz.
        let fl_z_at_origin = z_floor + fl_dz + p.center_2d[0] * fl_tilt;
        let floor_origin = to_w([0.0, 0.0], fl_z_at_origin);
        let floor_ax = g.ax3(floor_origin, fl_z, fl_x);
        let floor_pl = g.add(format!("PLANE('',#{floor_ax})"));

        let (lo_pl, hi_pl) = if p.from_top {
            (floor_pl, top_pl_surf)
        } else {
            (bot_pl_surf, floor_pl)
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
            lo_pl,
            hi_pl,
            &p_hk,
            wall_surfs[0],
        );
        face_ids.push(cyl_f);

        if p.from_top {
            top_cap_holes.push(e_hi);
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{e_lo},.T.)"));
            let el = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            let fb = g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
            let ss = if p.flip_floor_normal { ".F." } else { ".T." };
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{floor_pl},{ss})")));
        } else {
            bot_cap_holes.push(e_lo);
            let oe = g.add(format!("ORIENTED_EDGE('',*,*,#{e_hi},.F.)"));
            let el = g.add(format!("EDGE_LOOP('',(#{oe}))"));
            let fb = g.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
            let ss = if p.flip_floor_normal { ".T." } else { ".F." };
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb}),#{floor_pl},{ss})")));
        }
    }

    // Through counterbored / stepped coaxial holes.
    let clean_hk = SteppedAdversaryHooks::default();
    for cb in &o.counterbores {
        let pilot_center = [
            cb.center_2d[0] + cb.pilot_offset_2d[0],
            cb.center_2d[1] + cb.pilot_offset_2d[1],
        ];
        if cb.from_top {
            let z_step = o.height - cb.bore_depth;
            let sh_ax = g.ax3(to_w([0.0, 0.0], z_step), o.frame.z, o.frame.x);
            let sh_pl = g.add(format!("PLANE('',#{sh_ax})"));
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
                sh_pl,
                top_pl_surf,
                &clean_hk,
                wall_surfs[0],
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
                bot_pl_surf,
                sh_pl,
                hk,
                wall_surfs[0],
            );
            face_ids.push(bore_f);
            face_ids.push(pilot_f);
            top_cap_holes.push(e_top);
            bot_cap_holes.push(e_bot);

            let oe_o = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_bore},.T.)"));
            let el_o = g.add(format!("EDGE_LOOP('',(#{oe_o}))"));
            let fb_o = g.add(format!("FACE_OUTER_BOUND('',#{el_o},.T.)"));
            let oe_i = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_pilot},.F.)"));
            let el_i = g.add(format!("EDGE_LOOP('',(#{oe_i}))"));
            let fb_i = g.add(format!("FACE_BOUND('',#{el_i},.T.)"));
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb_o},#{fb_i}),#{sh_pl},.T.)")));
        } else {
            let z_step = cb.bore_depth;
            let sh_ax = g.ax3(to_w([0.0, 0.0], z_step), o.frame.z, o.frame.x);
            let sh_pl = g.add(format!("PLANE('',#{sh_ax})"));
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
                bot_pl_surf,
                sh_pl,
                &clean_hk,
                wall_surfs[0],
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
                sh_pl,
                top_pl_surf,
                hk,
                wall_surfs[0],
            );
            face_ids.push(bore_f);
            face_ids.push(pilot_f);
            bot_cap_holes.push(e_bot);
            top_cap_holes.push(e_top);

            let oe_o = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_bore},.F.)"));
            let el_o = g.add(format!("EDGE_LOOP('',(#{oe_o}))"));
            let fb_o = g.add(format!("FACE_OUTER_BOUND('',#{el_o},.T.)"));
            let oe_i = g.add(format!("ORIENTED_EDGE('',*,*,#{e_step_pilot},.T.)"));
            let el_i = g.add(format!("EDGE_LOOP('',(#{oe_i}))"));
            let fb_i = g.add(format!("FACE_BOUND('',#{el_i},.T.)"));
            face_ids.push(g.add(format!("ADVANCED_FACE('',(#{fb_o},#{fb_i}),#{sh_pl},.F.)")));
        }
    }

    let lookup_edge = |a: usize, b: usize| -> (u64, bool) {
        let key = (a.min(b), a.max(b));
        (edge_map[&key], a < b)
    };

    // Bottom cap (outward -Z, same_sense = .F.)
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
        face_ids.push(g.add(format!("ADVANCED_FACE('',({blist}),#{bot_pl_surf},.F.)")));
    }

    // Top cap (outward +Z, same_sense = .T.)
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
        face_ids.push(g.add(format!("ADVANCED_FACE('',({blist}),#{top_pl_surf},.T.)")));
    }

    // Side walls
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
    let solid_id = g.add(format!("MANIFOLD_SOLID_BREP('SteppedPocketPlate',#{sh})"));
    let rep_ctx = if hk.malformed_unit_context {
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

#[test]
fn hardened_physical_proof_compounded_and_pcurve_adversaries_are_rejected() {
    let frame = tilted_frame([10.0, -5.0, 2.0], [0.2, -0.3, 0.93], [0.95, 0.1, -0.2]);
    let large_outer = vec![[0.0, 0.0], [300.0, 0.0], [300.0, 300.0], [0.0, 300.0]];
    let large_pocket_opts = || SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 40.0,
        outer_2d: large_outer.clone(),
        pockets: vec![BlindPocketSpec {
            center_2d: [150.0, 150.0],
            radius: 100.0,
            depth: 25.0,
            from_top: true,
            seam_azimuth: 0.0,
            flip_floor_normal: false,
            tilt_axis_x: 0.0,
        }],
        counterbores: vec![],
    };

    // 0. Baseline: R = 100 mm pocket with displaced cylinder origin (z_offset = -25 mm, 0 tilt) MUST succeed.
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                cyl_origin_z_offset: -25.0,
                ..Default::default()
            },
        );
        let file = StepFile::parse(&s).unwrap();
        let solid = file.external_analytic_solid(id).unwrap();
        assert_eq!(
            solid.report().kind,
            ExternalAnalyticSolidKind::PlanarSteppedPocketPrism
        );
        let bridged = file.external_analytic_editable_shell(id).unwrap();
        assert!(bridged.max_support_deviation_mm <= 1e-10);
    }

    // 1. Compounded 1.35e-6 mm opposite-side deviation on pocket circle (each individual residual <= 1e-6 mm).
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                cyl_center_dx: 0.4e-6,
                hi_center_dx: 0.8e-6,
                hi_radius_delta: -0.55e-6,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 2. Compounded cross-stage counterbore offset (pilot center +0.6e-6 mm, pilot radius -0.55e-6 mm -> 1.15e-6 mm).
    {
        let opts = SteppedPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 30.0,
            outer_2d: large_outer.clone(),
            pockets: vec![],
            counterbores: vec![CounterboreSpec {
                center_2d: [150.0, 150.0],
                pilot_offset_2d: [0.6e-6, 0.0],
                r_bore: 30.0,
                r_pilot: 15.0,
                bore_depth: 10.0,
                from_top: true,
                bore_seam_az: 0.0,
                pilot_seam_az: 0.0,
                use_bore_seam_curve: true,
            }],
        };
        let (s, id) = build_stepped_plate_step_with_hooks(
            &opts,
            &SteppedAdversaryHooks {
                hi_radius_delta: -0.55e-6,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 3. Long-axis lever arm: cyl origin displaced 2000 mm with 1e-8 rad tilt -> 2e-5 mm drift.
    {
        let mut opts = large_pocket_opts();
        opts.pockets[0].tilt_axis_x = 1e-8;
        let (s, id) = build_stepped_plate_step_with_hooks(
            &opts,
            &SteppedAdversaryHooks {
                cyl_origin_z_offset: 2000.0,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 4. R = 100 mm circle rotated 4.4e-5 rad about seam diameter (preserves seam vertex bitwise, ~0.0044 mm opposite-side tilt).
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                circle_tilt_about_seam: 4.4e-5,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 5. Part-scale seam PCURVE drift: du = 5e-10 rad/mm over 25 mm depth at R = 100 mm -> 1.25e-6 mm drift.
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                seam_pcurve_du: 5e-10,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 6. Omitted cylinder PCURVE on top circle (mixed/partial PCURVEs).
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                omit_hi_cyl_pcurve: true,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 7. Omitted planar PCURVEs (cylinder has PCURVEs, planar edges omit PCURVEs).
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                omit_planar_pcurves: true,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 8. .PCURVE_S2. count mismatch (only 1 PCURVE instead of 2).
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                bad_pcurve_s2_count: true,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 9. Wrong-surface PCURVE reference.
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                wrong_surface_pcurve: true,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 10. Malformed representation unit context (missing length unit).
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &large_pocket_opts(),
            &SteppedAdversaryHooks {
                malformed_unit_context: true,
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 11. Checked u64 ID allocation overflow in to_editable_native_shell().
    {
        let (s, id) = build_stepped_plate_step(&large_pocket_opts());
        let max_id = u64::MAX;
        let s_max = s
            .replace(&format!("#{id}="), &format!("#{max_id}="))
            .replace(&format!("(#{id})"), &format!("(#{max_id})"));
        let file = StepFile::parse(&s_max).unwrap();
        let solid = file.external_analytic_solid(max_id).unwrap();
        let err = solid.to_editable_native_shell().unwrap_err();
        assert!(matches!(
            err,
            ExternalEditableBridgeError::Geometry(Error::InvalidInput)
        ));
    }
}

#[test]
fn original_source_pairwise_disjointness_adversaries_are_rejected() {
    let frame = tilted_frame([15.0, -8.0, 5.0], [0.2, -0.3, 0.93], [0.95, 0.1, -0.1]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];

    let two_pockets = || SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![
            BlindPocketSpec {
                center_2d: [30.0, 30.0],
                radius: 12.0,
                depth: 10.0,
                from_top: true,
                seam_azimuth: 0.0,
                flip_floor_normal: false,
                tilt_axis_x: 0.0,
            },
            BlindPocketSpec {
                center_2d: [54.0000012, 30.0],
                radius: 12.0,
                depth: 10.0,
                from_top: true,
                seam_azimuth: 0.0,
                flip_floor_normal: false,
                tilt_axis_x: 0.0,
            },
        ],
        counterbores: vec![],
    };

    // Positive control: exact parallel R=12 mm blind pockets separated by 24.0000012 mm
    // (1.2e-6 mm actual clearance > 1e-6 mm) MUST remain admitted.
    {
        let (s, id) = build_stepped_plate_step(&two_pockets());
        assert!(
            StepFile::parse(&s)
                .unwrap()
                .external_analytic_solid(id)
                .is_ok(),
            "exact parallel pockets with 1.2e-6 mm actual separation MUST remain admitted"
        );
    }

    // Adversary A (order-invariant original cylinder-cylinder overlap):
    //   Opposite cylinder shifts +0.8e-6 and -0.8e-6 mm -> 0.4e-6 mm wall overlap.
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &two_pockets(),
            &SteppedAdversaryHooks {
                per_pocket_cyl_dx: vec![0.8e-6, -0.8e-6],
                ..Default::default()
            },
        );
        let res = StepFile::parse(&s).unwrap().external_analytic_solid(id);
        assert!(
            res.is_err(),
            "Adversary A: overlapping original pocket cylinder walls (0.4e-6 mm overlap) MUST be rejected, got: {:?}",
            res.map(|x| *x.report())
        );
    }

    // Adversary B (original top opening circle overlap):
    //   Opposite top circle shifts +0.8e-6 and -0.8e-6 mm -> 0.4e-6 mm ring overlap.
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &two_pockets(),
            &SteppedAdversaryHooks {
                per_pocket_hi_dx: vec![0.8e-6, -0.8e-6],
                ..Default::default()
            },
        );
        let res = StepFile::parse(&s).unwrap().external_analytic_solid(id);
        assert!(
            res.is_err(),
            "Adversary B: overlapping original pocket top cap circles (0.4e-6 mm overlap) MUST be rejected, got: {:?}",
            res.map(|x| *x.report())
        );
    }

    // Adversary C (original pocket cylinder encroaching outer boundary):
    //   Canonical center [12.0000012, 30.0] (1.2e-6 mm clearance from x=0),
    //   original cylinder shifted -0.8e-6 mm toward x=0 -> 0.4e-6 mm clearance <= 1e-6 mm.
    {
        let opts = SteppedPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d,
            pockets: vec![BlindPocketSpec {
                center_2d: [12.0000012, 30.0],
                radius: 12.0,
                depth: 10.0,
                from_top: true,
                seam_azimuth: 0.0,
                flip_floor_normal: false,
                tilt_axis_x: 0.0,
            }],
            counterbores: vec![],
        };
        let (s, id) = build_stepped_plate_step_with_hooks(
            &opts,
            &SteppedAdversaryHooks {
                cyl_center_dx: -0.8e-6,
                ..Default::default()
            },
        );
        let res = StepFile::parse(&s).unwrap().external_analytic_solid(id);
        assert!(
            res.is_err(),
            "Adversary C: original pocket cylinder encroaching outer boundary (0.4e-6 mm clearance) MUST be rejected, got: {:?}",
            res.map(|x| *x.report())
        );
    }
}

#[test]
fn opposite_face_blind_pockets_3d_axial_disjointness_and_adversaries() {
    let frame = tilted_frame([12.0, -7.0, 4.0], [0.25, -0.35, 0.90], [0.92, 0.15, -0.15]);
    let outer_2d = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];

    // 1. Positive: Coaxial opposite-face blind pockets (100% XY overlap, 7 mm solid web in Z).
    //    Verifies admission, exact volume/area/centroid, classification of web & cavities,
    //    AP242 analytic re-export, editable NURBS bridge, and export_edited_shell round-trip.
    {
        let opts = SteppedPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            pockets: vec![
                BlindPocketSpec {
                    center_2d: [50.0, 30.0],
                    radius: 14.0,
                    depth: 7.0,
                    from_top: true,
                    seam_azimuth: 0.3,
                    flip_floor_normal: false,
                    tilt_axis_x: 0.0,
                },
                BlindPocketSpec {
                    center_2d: [50.0, 30.0],
                    radius: 12.0,
                    depth: 6.0,
                    from_top: false,
                    seam_azimuth: -0.5,
                    flip_floor_normal: false,
                    tilt_axis_x: 0.0,
                },
            ],
            counterbores: vec![],
        };
        let (s, id) = build_stepped_plate_step(&opts);
        let file = StepFile::parse(&s).unwrap();
        let solid = file.external_analytic_solid(id).unwrap();
        let r = solid.report();
        assert_eq!(r.kind, ExternalAnalyticSolidKind::PlanarSteppedPocketPrism);
        assert_eq!(r.face_count, 10); // 6 outer + 2*(cyl + floor)
        assert_eq!(r.euler_characteristic, 2); // genus 0
        let v_exp = 100.0 * 60.0 * 20.0 - PI * 14.0_f64.powi(2) * 7.0 - PI * 12.0_f64.powi(2) * 6.0;
        let a_exp = 2.0 * (100.0 * 60.0) + 320.0 * 20.0 + TAU * 14.0 * 7.0 + TAU * 12.0 * 6.0;
        close_rel(r.volume_mm3, v_exp, 1e-11);
        close_rel(r.area_mm2, a_exp, 1e-11);

        // Classify top pocket air, solid web between floors, and bottom pocket air.
        assert_eq!(
            solid
                .classify(frame.transform([50.0, 30.0, 16.0]).unwrap())
                .unwrap(),
            ExternalSolidLocation::Outside
        );
        assert_eq!(
            solid
                .classify(frame.transform([50.0, 30.0, 9.5]).unwrap())
                .unwrap(),
            ExternalSolidLocation::Inside
        );
        assert_eq!(
            solid
                .classify(frame.transform([50.0, 30.0, 3.0]).unwrap())
                .unwrap(),
            ExternalSolidLocation::Outside
        );

        let bridged = file.external_analytic_editable_shell(id).unwrap();
        assert_eq!(bridged.shell.genus(), 0);
        assert!(bridged.max_support_deviation_mm <= 1e-10);
        close_rel(
            measure_shell(&bridged.shell).unwrap().volume_mm3,
            v_exp,
            1e-8,
        );
        let exported = export_edited_shell(&bridged.shell).unwrap();
        let reread = StepFile::parse(&exported.text)
            .unwrap()
            .edited_native_shell(exported.solid_id)
            .unwrap();
        assert_eq!(reread.genus(), 0);
        close_rel(measure_shell(&reread).unwrap().volume_mm3, v_exp, 1e-8);
    }

    // 2. Positive narrow Z-clearance control: coaxial opposite-face blind pockets with
    //    exact 1.2e-6 mm solid web (height 20.0, depths 10.0 - 0.6e-6 each, zero shift/tilt).
    let narrow_z_opts = || SteppedPlateOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: false,
        frame,
        height: 20.0,
        outer_2d: outer_2d.clone(),
        pockets: vec![
            BlindPocketSpec {
                center_2d: [50.0, 30.0],
                radius: 12.0,
                depth: 10.0 - 0.6e-6,
                from_top: true,
                seam_azimuth: 0.0,
                flip_floor_normal: false,
                tilt_axis_x: 0.0,
            },
            BlindPocketSpec {
                center_2d: [50.0, 30.0],
                radius: 12.0,
                depth: 10.0 - 0.6e-6,
                from_top: false,
                seam_azimuth: 0.0,
                flip_floor_normal: false,
                tilt_axis_x: 0.0,
            },
        ],
        counterbores: vec![],
    };
    {
        let (s, id) = build_stepped_plate_step(&narrow_z_opts());
        assert!(
            StepFile::parse(&s)
                .unwrap()
                .external_analytic_solid(id)
                .is_ok(),
            "exact opposite-face pockets with 1.2e-6 mm Z clearance MUST be admitted"
        );
    }

    // 3. Adversary Z1: touching floors (0 mm web -> depth 10 + depth 10 == height 20).
    {
        let mut opts = narrow_z_opts();
        opts.pockets[0].depth = 10.0;
        opts.pockets[1].depth = 10.0;
        let (s, id) = build_stepped_plate_step(&opts);
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 4. Adversary Z2: overlapping in Z (depth 11 + depth 11 > height 20).
    {
        let mut opts = narrow_z_opts();
        opts.pockets[0].depth = 11.0;
        opts.pockets[1].depth = 11.0;
        let (s, id) = build_stepped_plate_step(&opts);
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 5. Adversary Z3: ±0.8e-6 mm original floor-plane Z shifts on narrow 1.2e-6 mm web ->
    //    actual floor planes overlap by 0.4e-6 mm while each plane is within 1e-6 mm of its circle.
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &narrow_z_opts(),
            &SteppedAdversaryHooks {
                per_pocket_floor_dz: vec![-0.8e-6, 0.8e-6],
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 6. Adversary Z4: opposite floor-plane tilts (±6.7e-8 rad over R=12 mm -> ±0.804e-6 mm at edge)
    //    on narrow 1.2e-6 mm web -> tilted floor planes overlap by ~0.4e-6 mm at perimeter.
    {
        let (s, id) = build_stepped_plate_step_with_hooks(
            &narrow_z_opts(),
            &SteppedAdversaryHooks {
                per_pocket_floor_tilt_x: vec![6.7e-8, -6.7e-8],
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 7. Adversary Z5: same-face XY-overlapping blind pockets MUST still be rejected.
    {
        let opts = SteppedPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d: outer_2d.clone(),
            pockets: vec![
                BlindPocketSpec {
                    center_2d: [42.0, 30.0],
                    radius: 12.0,
                    depth: 6.0,
                    from_top: true,
                    seam_azimuth: 0.0,
                    flip_floor_normal: false,
                    tilt_axis_x: 0.0,
                },
                BlindPocketSpec {
                    center_2d: [56.0, 30.0],
                    radius: 12.0,
                    depth: 6.0,
                    from_top: true,
                    seam_azimuth: 0.0,
                    flip_floor_normal: false,
                    tilt_axis_x: 0.0,
                },
            ],
            counterbores: vec![],
        };
        let (s, id) = build_stepped_plate_step(&opts);
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }

    // 8. Adversary Z6: opposite-face Z-overlapping blind pockets with XY canonical gap 1.2e-6 mm
    //    and ±0.8e-6 mm original cylinder shifts -> fails 3D Z-certificate AND fails 2D XY guard.
    {
        let opts = SteppedPlateOpts {
            schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            inches: false,
            frame,
            height: 20.0,
            outer_2d,
            pockets: vec![
                BlindPocketSpec {
                    center_2d: [30.0, 30.0],
                    radius: 12.0,
                    depth: 12.0,
                    from_top: true,
                    seam_azimuth: 0.0,
                    flip_floor_normal: false,
                    tilt_axis_x: 0.0,
                },
                BlindPocketSpec {
                    center_2d: [54.0000012, 30.0],
                    radius: 12.0,
                    depth: 12.0,
                    from_top: false,
                    seam_azimuth: 0.0,
                    flip_floor_normal: false,
                    tilt_axis_x: 0.0,
                },
            ],
            counterbores: vec![],
        };
        let (s, id) = build_stepped_plate_step_with_hooks(
            &opts,
            &SteppedAdversaryHooks {
                per_pocket_cyl_dx: vec![0.8e-6, -0.8e-6],
                ..Default::default()
            },
        );
        assert!(StepFile::parse(&s)
            .unwrap()
            .external_analytic_solid(id)
            .is_err());
    }
}
