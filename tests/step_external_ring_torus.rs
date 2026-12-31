//! Test-first external CAD AP214/AP242 regular ring torus admission,
//! adversarial seam/pcurve/non-ring topology rejection, deterministic analytic
//! re-export, exact canonical editable `NativeHoledTrimShell` bridge,
//! `export_edited_shell` round-trip, and downstream native `SolidShellDocument`
//! Boolean verification.

use std::f64::consts::{PI, TAU};
use witness_x::brep_boolean::NativeBooleanOperation;
use witness_x::nurbs::{Axis, Surface};
use witness_x::sewing::{
    sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace,
};
use witness_x::shell_boolean::{measure_shell, ShellBooleanOptions, SolidShellDocument};
use witness_x::step::{
    export_edited_shell, export_external_analytic_solid, ExternalAnalyticFaceSupport,
    ExternalAnalyticSolidKind, ExternalEdgeProvenance, ExternalFaceProvenance,
    ExternalSolidLocation, ExternalVertexProvenance, Placement, StepFile,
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

struct TorusStepOpts {
    schema: &'static str,
    inches: bool,
    origin: [f64; 3],
    z_raw: [f64; 3],
    ref_x: [f64; 3],
    major_r: f64,
    minor_r: f64,
    u0: f64,
    v0: f64,
    same_sense: bool,
    loop_order: &'static str,
    use_seam_curve: bool,
    include_second_major_pcurve: bool,
    major_v_period: f64,
}

impl Default for TorusStepOpts {
    fn default() -> Self {
        Self {
            schema: "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
            inches: false,
            origin: [18.0, -14.0, 22.0],
            z_raw: [0.35, -0.45, 0.82],
            ref_x: [0.9, 0.25, -0.1],
            major_r: 40.0,
            minor_r: 12.0,
            u0: 0.5,
            v0: -0.35,
            same_sense: true,
            loop_order: "ccw",
            use_seam_curve: true,
            include_second_major_pcurve: true,
            major_v_period: TAU,
        }
    }
}

/// Independently synthesize an external CAD (OCCT/AP214/AP242-style) closed
/// periodic ring torus STEP file with explicit `TOROIDAL_SURFACE`, two
/// `SEAM_CURVE` `CIRCLE` edges, 4 `PCURVE`s, and arbitrary tilted placement.
fn build_external_torus_step(o: &TorusStepOpts) -> (String, Placement) {
    let f = tilted_frame(o.origin, o.z_raw, o.ref_x);
    let to_w = |lx: f64, ly: f64, lz: f64| -> [f64; 3] {
        [
            f.origin[0] + lx * f.x[0] + ly * f.y[0] + lz * f.z[0],
            f.origin[1] + lx * f.x[1] + ly * f.y[1] + lz * f.z[1],
            f.origin[2] + lx * f.x[2] + ly * f.y[2] + lz * f.z[2],
        ]
    };
    let (su, cu) = o.u0.sin_cos();
    let (sv, cv) = o.v0.sin_cos();
    let r_maj_circle = o.major_r + o.minor_r * cv;
    let v_pt = to_w(r_maj_circle * cu, r_maj_circle * su, o.minor_r * sv);

    // Major seam circle (constant v = v0): center on z-axis at z = minor_r * sin(v0),
    // axis = +f.z, ref_dir = e_r(u0).
    let e_r: [f64; 3] = std::array::from_fn(|k| cu * f.x[k] + su * f.y[k]);
    let maj_center = to_w(0.0, 0.0, o.minor_r * sv);

    // Minor seam circle (constant u = u0): center on spine at (R*cos(u0), R*sin(u0), 0),
    // axis = e_r x f.z (right-hand normal so angle increases from e_r toward +f.z),
    // ref_dir = (cos(v0)*e_r + sin(v0)*f.z) so angle 0 starts directly at v_pt.
    let min_center = to_w(o.major_r * cu, o.major_r * su, 0.0);
    let min_axis = cross(e_r, f.z);
    let min_ref: [f64; 3] = std::array::from_fn(|k| cv * e_r[k] + sv * f.z[k]);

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

    let maj_pcurve_list = if o.include_second_major_pcurve {
        "(#34,#39)"
    } else {
        "(#34)"
    };
    let (maj_edge_geom, min_edge_geom) = if o.use_seam_curve {
        (
            format!("#40=SEAM_CURVE('',#24,{maj_pcurve_list},.CURVE_3D.);\n#41=EDGE_CURVE('',#11,#11,#40,.T.);"),
            "#52=SEAM_CURVE('',#29,(#46,#51),.CURVE_3D.);\n#53=EDGE_CURVE('',#11,#11,#52,.T.);"
                .to_string(),
        )
    } else {
        (
            "#41=EDGE_CURVE('',#11,#11,#24,.T.);".to_string(),
            "#53=EDGE_CURVE('',#11,#11,#29,.T.);".to_string(),
        )
    };

    let loop_block = match o.loop_order {
        "ccw" => {
            "#54=ORIENTED_EDGE('',*,*,#41,.T.);\n\
#55=ORIENTED_EDGE('',*,*,#53,.T.);\n\
#56=ORIENTED_EDGE('',*,*,#41,.F.);\n\
#57=ORIENTED_EDGE('',*,*,#53,.F.);\n"
        }
        "cw" => {
            "#54=ORIENTED_EDGE('',*,*,#41,.T.);\n\
#55=ORIENTED_EDGE('',*,*,#53,.F.);\n\
#56=ORIENTED_EDGE('',*,*,#41,.F.);\n\
#57=ORIENTED_EDGE('',*,*,#53,.T.);\n"
        }
        "non_alternating" => {
            "#54=ORIENTED_EDGE('',*,*,#41,.T.);\n\
#55=ORIENTED_EDGE('',*,*,#41,.F.);\n\
#56=ORIENTED_EDGE('',*,*,#53,.T.);\n\
#57=ORIENTED_EDGE('',*,*,#53,.F.);\n"
        }
        other => panic!("unknown loop_order {other}"),
    };
    let ss = if o.same_sense { ".T." } else { ".F." };

    let text = format!(
        "ISO-10303-21;\n\
HEADER;\n\
FILE_DESCRIPTION(('Synthetic external tilted ring torus'),'2;1');\n\
FILE_NAME('external_ring_torus.stp','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n\
FILE_SCHEMA(('{}'));\n\
ENDSEC;\n\
DATA;\n\
{}\
#9=( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') );\n\
#10=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#11=VERTEX_POINT('',#10);\n\
#12=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#13=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#14=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#15=AXIS2_PLACEMENT_3D('',#12,#13,#14);\n\
#16=TOROIDAL_SURFACE('',#15,{:.17e},{:.17e});\n\
#20=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#21=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#22=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#23=AXIS2_PLACEMENT_3D('',#20,#21,#22);\n\
#24=CIRCLE('',#23,{:.17e});\n\
#25=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#26=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#27=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#28=AXIS2_PLACEMENT_3D('',#25,#26,#27);\n\
#29=CIRCLE('',#28,{:.17e});\n\
#30=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#31=DIRECTION('',(1.,0.));\n\
#32=VECTOR('',#31,1.);\n\
#33=LINE('',#30,#32);\n\
#34=PCURVE('',#16,#35);\n\
#35=DEFINITIONAL_REPRESENTATION('',(#33),#9);\n\
#36=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#37=LINE('',#36,#32);\n\
#38=DEFINITIONAL_REPRESENTATION('',(#37),#9);\n\
#39=PCURVE('',#16,#38);\n\
{}\n\
#42=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#43=DIRECTION('',(0.,1.));\n\
#44=VECTOR('',#43,1.);\n\
#45=LINE('',#42,#44);\n\
#46=PCURVE('',#16,#47);\n\
#47=DEFINITIONAL_REPRESENTATION('',(#45),#9);\n\
#48=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#49=LINE('',#48,#44);\n\
#50=DEFINITIONAL_REPRESENTATION('',(#49),#9);\n\
#51=PCURVE('',#16,#50);\n\
{}\n\
{}\
#58=EDGE_LOOP('',(#54,#55,#56,#57));\n\
#59=FACE_OUTER_BOUND('',#58,.T.);\n\
#60=ADVANCED_FACE('',(#59),#16,{});\n\
#61=CLOSED_SHELL('',(#60));\n\
#62=MANIFOLD_SOLID_BREP('RingTorus',#61);\n\
ENDSEC;\n\
END-ISO-10303-21;\n",
        o.schema,
        unit_block,
        v_pt[0], v_pt[1], v_pt[2],
        f.origin[0], f.origin[1], f.origin[2],
        f.z[0], f.z[1], f.z[2],
        f.x[0], f.x[1], f.x[2],
        o.major_r, o.minor_r,
        maj_center[0], maj_center[1], maj_center[2],
        f.z[0], f.z[1], f.z[2],
        e_r[0], e_r[1], e_r[2],
        r_maj_circle,
        min_center[0], min_center[1], min_center[2],
        min_axis[0], min_axis[1], min_axis[2],
        min_ref[0], min_ref[1], min_ref[2],
        o.minor_r,
        o.u0, o.v0,
        o.u0, o.v0 + o.major_v_period,
        maj_edge_geom,
        o.u0, o.v0,
        o.u0 + TAU, o.v0,
        min_edge_geom,
        loop_block,
        ss,
    );
    (text, f)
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
    let mut edge_ids = std::collections::BTreeMap::new();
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
fn external_tilted_ap214_mm_ring_torus_admission_and_analytic_roundtrip() {
    let opts = TorusStepOpts::default();
    let (step, frame) = build_external_torus_step(&opts);
    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(62).unwrap();
    let r = solid.report();

    assert_eq!(r.kind, ExternalAnalyticSolidKind::RingTorus);
    assert_eq!(r.vertex_count, 1);
    assert_eq!(r.edge_count, 2);
    assert_eq!(r.face_count, 1);
    assert_eq!(r.euler_characteristic, 0);
    assert_eq!(r.validated_pcurve_count, 4);
    assert!(r.max_boundary_gap_mm <= 1e-11);

    let expected_vol = 2.0 * PI * PI * opts.major_r * opts.minor_r * opts.minor_r;
    let expected_area = 4.0 * PI * PI * opts.major_r * opts.minor_r;
    close_rel(r.volume_mm3, expected_vol, 1e-12);
    close_rel(r.area_mm2, expected_area, 1e-12);
    close_pt(r.centroid_mm, frame.origin, 1e-11);

    // Exact point-in-solid classification: center hole is Outside, spine is Inside, tube surface is Boundary.
    assert_eq!(
        solid.classify(frame.origin).unwrap(),
        ExternalSolidLocation::Outside
    );
    let spine_pt = frame.transform([opts.major_r, 0.0, 0.0]).unwrap();
    assert_eq!(
        solid.classify(spine_pt).unwrap(),
        ExternalSolidLocation::Inside
    );
    let bnd_pt = frame
        .transform([opts.major_r + opts.minor_r, 0.0, 0.0])
        .unwrap();
    assert_eq!(
        solid.classify(bnd_pt).unwrap(),
        ExternalSolidLocation::Boundary
    );
    let far_pt = frame
        .transform([opts.major_r + opts.minor_r + 1.0, 0.0, 0.0])
        .unwrap();
    assert_eq!(
        solid.classify(far_pt).unwrap(),
        ExternalSolidLocation::Outside
    );

    // Deterministic AP242 analytic re-export and re-read round-trip.
    let exported1 = export_external_analytic_solid(&solid).unwrap();
    let exported2 = export_external_analytic_solid(&solid).unwrap();
    assert_eq!(exported1, exported2);
    let reread_file = StepFile::parse(&exported1).unwrap();
    let reread = reread_file
        .external_analytic_solid(reread_file.solid_ids()[0])
        .unwrap();
    assert_eq!(reread.report().kind, ExternalAnalyticSolidKind::RingTorus);
    close_rel(reread.report().volume_mm3, r.volume_mm3, 1e-12);
    close_rel(reread.report().area_mm2, r.area_mm2, 1e-12);
    close_pt(reread.report().centroid_mm, r.centroid_mm, 1e-11);
}

#[test]
fn external_tilted_ap242_inch_ring_torus_converts_exact_mm() {
    let opts = TorusStepOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: true,
        origin: [0.5, 1.25, -0.75],
        z_raw: [-0.2, 0.7, 0.68],
        ref_x: [0.8, 0.1, 0.4],
        major_r: 1.5,
        minor_r: 0.45,
        u0: -1.1,
        v0: 0.8,
        ..Default::default()
    };
    let (step, _) = build_external_torus_step(&opts);
    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(62).unwrap();
    let r = solid.report();

    let inch = 25.4_f64;
    let r_maj = opts.major_r * inch;
    let r_min = opts.minor_r * inch;
    close_rel(r.length_scale_mm, inch, 1e-12);
    close_rel(r.volume_mm3, 2.0 * PI * PI * r_maj * r_min * r_min, 1e-12);
    close_rel(r.area_mm2, 4.0 * PI * PI * r_maj * r_min, 1e-12);
    close_pt(
        r.centroid_mm,
        [
            opts.origin[0] * inch,
            opts.origin[1] * inch,
            opts.origin[2] * inch,
        ],
        1e-10,
    );
}

#[test]
fn adversarial_non_ring_and_corrupted_torus_topologies_are_rejected() {
    // 1. Horn torus (R == r)
    let (horn, _) = build_external_torus_step(&TorusStepOpts {
        major_r: 20.0,
        minor_r: 20.0,
        ..Default::default()
    });
    assert!(StepFile::parse(&horn)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());

    // 2. Spindle torus (R < r)
    let (spindle, _) = build_external_torus_step(&TorusStepOpts {
        major_r: 15.0,
        minor_r: 20.0,
        ..Default::default()
    });
    assert!(StepFile::parse(&spindle)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());

    // 3. Missing second PCURVE on major seam
    let (missing_pc, _) = build_external_torus_step(&TorusStepOpts {
        include_second_major_pcurve: false,
        ..Default::default()
    });
    assert!(StepFile::parse(&missing_pc)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());

    // 4. Missing SEAM_CURVE wrapper
    let (no_seam, _) = build_external_torus_step(&TorusStepOpts {
        use_seam_curve: false,
        ..Default::default()
    });
    assert!(StepFile::parse(&no_seam)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());

    // 5. Non-alternating edge loop [A+, A-, B+, B-] (not torus topology)
    let (non_alt, _) = build_external_torus_step(&TorusStepOpts {
        loop_order: "non_alternating",
        ..Default::default()
    });
    assert!(StepFile::parse(&non_alt)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());

    // 6. Inverted CW UV winding
    let (cw, _) = build_external_torus_step(&TorusStepOpts {
        loop_order: "cw",
        ..Default::default()
    });
    assert!(StepFile::parse(&cw)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());

    // 7. Wrong periodic seam spacing (not 2*pi)
    let (bad_period, _) = build_external_torus_step(&TorusStepOpts {
        major_v_period: PI,
        ..Default::default()
    });
    assert!(StepFile::parse(&bad_period)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());

    // 8. Reversed ADVANCED_FACE same_sense
    let (rev_ss, _) = build_external_torus_step(&TorusStepOpts {
        same_sense: false,
        ..Default::default()
    });
    assert!(StepFile::parse(&rev_ss)
        .unwrap()
        .external_analytic_solid(62)
        .is_err());
}

#[test]
fn external_tilted_ring_torus_to_editable_rational_shell_roundtrip_and_boolean() {
    let opts = TorusStepOpts::default();
    let (step, _) = build_external_torus_step(&opts);
    let file = StepFile::parse(&step).unwrap();
    let analytic = file.external_analytic_solid(62).unwrap();
    let bridged = file.external_analytic_editable_shell(62).unwrap();

    // 8x8 exact rational biquadratic torus grid: 64F / 128E / 64V, Euler = 0, genus = 1.
    assert_eq!(bridged.shell.faces().len(), 64);
    assert_eq!(bridged.shell.edges().len(), 128);
    assert_eq!(bridged.shell.vertex_count(), 64);
    assert_eq!(bridged.shell.genus(), 1);
    assert!(bridged.max_support_deviation_mm <= 1e-11);

    // Explicit deterministic provenance: all 64 faces map to source face #60.
    let torus_src_face = &analytic.faces()[0];
    assert_eq!(
        bridged
            .provenance
            .native_faces_for_source_face(torus_src_face.id)
            .len(),
        64
    );
    assert!(bridged.provenance.face_sources.values().all(|p| matches!(
        p,
        ExternalFaceProvenance::ChartSplit {
            source_face_id,
            chart_count: 64,
            ..
        } if *source_face_id == torus_src_face.id
    )));
    let split_edge_count = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| matches!(p, ExternalEdgeProvenance::SplitFromEdge { .. }))
        .count();
    let interior_edge_count = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| matches!(p, ExternalEdgeProvenance::ChartSplitOnFace { .. }))
        .count();
    assert_eq!(split_edge_count, 16);
    assert_eq!(interior_edge_count, 112);

    let exact_v = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::Exact(11)))
        .count();
    let edge_v = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::ChartSplitOnEdge { .. }))
        .count();
    let face_v = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::ChartSplitOnFace { .. }))
        .count();
    assert_eq!(exact_v, 1);
    assert_eq!(edge_v, 14);
    assert_eq!(face_v, 49);

    // Independently verify exact torus surface & outward unit normal on every patch.
    let ExternalAnalyticFaceSupport::Torus {
        placement,
        major_radius_mm: r_maj,
        minor_radius_mm: r_min,
    } = torus_src_face.support
    else {
        panic!("expected torus support");
    };
    for face in bridged.shell.faces() {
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
                let lx = dot(d, placement.x);
                let ly = dot(d, placement.y);
                let lz = dot(d, placement.z);
                let rho = lx.hypot(ly);
                let tube_err = ((rho - r_maj).hypot(lz) - r_min).abs();
                assert!(
                    tube_err <= 1e-11,
                    "torus surface deviation {tube_err:.3e} at u={u}, v={v}"
                );
                let nu = unit(cross(jet[1][0], jet[0][1]));
                let n_local = [
                    dot(nu, placement.x),
                    dot(nu, placement.y),
                    dot(nu, placement.z),
                ];
                let expected_n = unit([(rho - r_maj) * (lx / rho), (rho - r_maj) * (ly / rho), lz]);
                assert!(
                    dot(n_local, expected_n) >= 1.0 - 1e-11,
                    "torus outward normal mismatch: dot={:.15}",
                    dot(n_local, expected_n)
                );
            }
        }
    }

    // Exact physical volume, surface area, and centroid agreement.
    let m = measure_shell(&bridged.shell).unwrap();
    close_rel(m.volume_mm3, analytic.report().volume_mm3, 1e-7);
    close_rel(m.area_mm2, analytic.report().area_mm2, 1e-7);
    close_pt(m.centroid_mm, analytic.report().centroid_mm, 1e-6);

    // Native STEP export + re-read round-trip without relaxing tolerance.
    let exported = export_edited_shell(&bridged.shell).unwrap();
    let reread = StepFile::parse(&exported.text)
        .unwrap()
        .edited_native_shell(exported.solid_id)
        .unwrap();
    assert_eq!(reread.genus(), 1);
    let m_re = measure_shell(&reread).unwrap();
    close_rel(m_re.volume_mm3, m.volume_mm3, 1e-8);

    // Real downstream native Boolean: cut a clean outer-rim flat notch on the +X
    // equator of the tilted ring torus (r_outer = 52 mm, cut plane at x = 46 mm).
    let tool = oriented_tool_box(&placement, [46.0, 60.0], [-14.0, 14.0], [-16.0, 16.0]);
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
    assert!(m_bool.volume_mm3 > 0.9 * m.volume_mm3 && m_bool.volume_mm3 < m.volume_mm3);
}

#[test]
fn torus_generated_ids_refuse_before_arithmetic_exhaustion() {
    let (source, _) = build_external_torus_step(&TorusStepOpts::default());
    let mut mutated = String::new();
    let mut chars = source.chars().peekable();
    while let Some(c) = chars.next() {
        mutated.push(c);
        if c == '#' {
            let mut digits = String::new();
            while chars.peek().is_some_and(|x| x.is_ascii_digit()) {
                digits.push(chars.next().unwrap())
            }
            if digits == "11" {
                mutated.push_str(&u64::MAX.to_string())
            } else {
                mutated.push_str(&digits)
            }
        }
    }
    let f = StepFile::parse(&mutated).unwrap();
    let a = f.external_analytic_solid(62).unwrap();
    assert_eq!(
        a.to_editable_native_shell().unwrap_err(),
        witness_x::step::ExternalEditableBridgeError::Geometry(witness_x::Error::InvalidInput)
    );
}

fn actual_torus_identity(
    file: &StepFile,
    a: &witness_x::step::ExternalAnalyticSolid,
    b: &witness_x::step::ExternalEditableSolid,
) {
    use std::collections::BTreeSet;
    use witness_x::step::Value;
    let source_face = a.faces()[0].id;
    let p = &b.provenance;
    assert_eq!(p.source_solid_id, a.report().solid_id);
    assert_eq!(p.source_shell_id, a.report().shell_id);
    let face_ids = p.native_faces_for_source_face(source_face);
    assert_eq!(face_ids.len(), 64);
    let charts = face_ids
        .iter()
        .map(|id| match p.face_sources[id] {
            ExternalFaceProvenance::ChartSplit {
                source_face_id,
                chart_index,
                chart_count,
            } => {
                assert_eq!(source_face_id, source_face);
                assert_eq!(chart_count, 64);
                chart_index
            }
            _ => panic!("chart provenance"),
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(charts, (0..64u8).collect());
    assert_eq!(
        p.face_sources.keys().copied().collect::<BTreeSet<_>>(),
        b.shell.faces().iter().map(|f| f.id).collect()
    );
    let fa = file
        .entity(source_face)
        .unwrap()
        .component("ADVANCED_FACE")
        .unwrap();
    let Value::List(bounds) = &fa[1] else {
        panic!("bounds")
    };
    assert_eq!(bounds.len(), 1);
    let Value::Ref(bid) = bounds[0] else {
        panic!("bound")
    };
    let bound = file.entity(bid).unwrap();
    let ba = bound
        .component("FACE_BOUND")
        .or_else(|| bound.component("FACE_OUTER_BOUND"))
        .unwrap();
    let Value::Ref(lid) = ba[1] else {
        panic!("loop")
    };
    let la = file.entity(lid).unwrap().component("EDGE_LOOP").unwrap();
    let Value::List(uses) = &la[1] else {
        panic!("uses")
    };
    assert_eq!(uses.len(), 4);
    let mut source_edges = BTreeSet::new();
    let mut source_vertices = BTreeSet::new();
    for u in uses {
        let Value::Ref(uid) = u else { panic!("use") };
        let ua = file
            .entity(*uid)
            .unwrap()
            .component("ORIENTED_EDGE")
            .unwrap();
        let Value::Ref(eid) = ua[3] else {
            panic!("edge")
        };
        source_edges.insert(eid);
        let ea = file.entity(eid).unwrap().component("EDGE_CURVE").unwrap();
        for v in &ea[1..3] {
            let Value::Ref(id) = v else { panic!("vertex") };
            source_vertices.insert(*id);
        }
    }
    assert_eq!(source_edges.len(), 2);
    assert_eq!(source_vertices.len(), 1);
    for source in &source_edges {
        let mapped = p.native_edges_for_source_edge(*source);
        assert_eq!(mapped.len(), 8);
        let indices = mapped
            .iter()
            .map(|id| match p.edge_sources[id] {
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id,
                    segment_index,
                    segment_count,
                } => {
                    assert_eq!(source_edge_id, *source);
                    assert_eq!(segment_count, 8);
                    segment_index
                }
                _ => panic!("source seam split"),
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(indices, (0..8u8).collect());
    }
    let interior_edges = p
        .edge_sources
        .values()
        .filter_map(|e| match *e {
            ExternalEdgeProvenance::ChartSplitOnFace {
                source_face_id,
                seam_index,
            } => {
                assert_eq!(source_face_id, source_face);
                Some(seam_index)
            }
            _ => None,
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(interior_edges, (0..112u8).collect());
    assert_eq!(
        p.edge_sources.keys().copied().collect::<BTreeSet<_>>(),
        b.shell.edges().iter().map(|e| e.id).collect()
    );
    let interior_vertices = p
        .vertex_sources
        .values()
        .filter_map(|v| match *v {
            ExternalVertexProvenance::ChartSplitOnFace {
                source_face_id,
                split_index,
            } => {
                assert_eq!(source_face_id, source_face);
                Some(split_index)
            }
            ExternalVertexProvenance::ChartSplitOnEdge { source_edge_id, .. } => {
                assert!(source_edges.contains(&source_edge_id));
                None
            }
            ExternalVertexProvenance::Exact(id) => {
                assert!(source_vertices.contains(&id));
                None
            }
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(interior_vertices, (0..49u8).collect());
    let native_vertices = b
        .shell
        .faces()
        .iter()
        .flat_map(|f| f.arcs.iter().flat_map(|a| a.vertices))
        .collect::<BTreeSet<_>>();
    assert_eq!(
        p.vertex_sources.keys().copied().collect::<BTreeSet<_>>(),
        native_vertices
    );
    let source_vertex = *source_vertices.first().unwrap();
    assert_eq!(
        p.vertex_sources[&source_vertex],
        ExternalVertexProvenance::Exact(source_vertex)
    );
    let va = file
        .entity(source_vertex)
        .unwrap()
        .component("VERTEX_POINT")
        .unwrap();
    let Value::Ref(pid) = va[1] else {
        panic!("point")
    };
    let pa = file
        .entity(pid)
        .unwrap()
        .component("CARTESIAN_POINT")
        .unwrap();
    let Value::List(coords) = &pa[1] else {
        panic!("coordinates")
    };
    let world: [f64; 3] = std::array::from_fn(|k| match coords[k] {
        Value::Real(x) => x * a.report().length_scale_mm,
        Value::Integer(x) => x as f64 * a.report().length_scale_mm,
        _ => panic!("coordinate"),
    });
    for f in b.shell.faces() {
        for (i, arc) in f.arcs.iter().enumerate() {
            for (side, &id) in arc.vertices.iter().enumerate() {
                if id == source_vertex {
                    let (r, j) = b.shell.ring_arc(f.id, i).unwrap();
                    let pc = &f.region.loops()[r][j];
                    close_pt(
                        pc.lifted_jet(f.region.surface(), pc.axis().domain()[side])
                            .unwrap()[0],
                        world,
                        1e-6,
                    );
                }
            }
        }
    }
    let mut max_sample = 0.0_f64;
    for e in b.shell.edges() {
        assert!(e.evidence.lift_gap_bound_mm <= 1e-6);
        let a = &e.uses[0];
        let z = &e.uses[1];
        let lift = |u: &witness_x::sewing::NativeSewUse, t: f64| {
            let f = b.shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
            let (r, j) = b.shell.ring_arc(u.face_id, u.arc_index).unwrap();
            let pc = &f.region.loops()[r][j];
            let [lo, hi] = pc.axis().domain();
            let t = if f.arcs[u.arc_index].vertices[0] == a.vertices[0] {
                t
            } else {
                1. - t
            };
            pc.lifted_jet(f.region.surface(), lo + (hi - lo) * t)
                .unwrap()[0]
        };
        for j in 0..=128 {
            let t = j as f64 / 128.;
            let p = lift(a, t);
            let q = lift(z, t);
            let d = (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt();
            max_sample = max_sample.max(d);
            assert!(d <= e.evidence.lift_gap_bound_mm + 1e-12);
        }
    }
    println!(
        "actual torus 128 whole-pair edges; max sample={max_sample:.17e}, support bound={:.17e}",
        b.max_support_deviation_mm
    );
}

#[test]
fn actual_occt_ring_torus_mm_inch_bridge_and_notch() {
    use std::fs;
    let Ok(dir) = std::env::var("WX_RING_TORUS_OCCT_INPUT") else {
        eprintln!("actual OCCT torus corpus not requested");
        return;
    };
    let out = std::env::var("WX_RING_TORUS_OCCT_OUTPUT").unwrap();
    fs::create_dir_all(&out).unwrap();
    for name in ["torus_ap214_mm", "torus_ap242_inch"] {
        let text = fs::read_to_string(format!("{dir}/{name}.step")).unwrap();
        let file = StepFile::parse(&text).unwrap();
        let id = file.solid_ids()[0];
        let analytic = file.external_analytic_solid(id).unwrap();
        let b = file.external_analytic_editable_shell(id).unwrap();
        actual_torus_identity(&file, &analytic, &b);
        assert_eq!(
            (
                b.shell.faces().len(),
                b.shell.edges().len(),
                b.shell.vertex_count(),
                b.shell.genus()
            ),
            (64, 128, 64, 1)
        );
        fs::write(
            format!("{out}/{name}-analytic.step"),
            export_external_analytic_solid(&analytic).unwrap(),
        )
        .unwrap();
        let exported = export_edited_shell(&b.shell).unwrap();
        fs::write(format!("{out}/{name}-bridge.step"), &exported.text).unwrap();
        let read = StepFile::parse(&exported.text)
            .unwrap()
            .edited_native_shell(exported.solid_id)
            .unwrap();
        assert_eq!(read.genus(), 1);
        let ExternalAnalyticFaceSupport::Torus {
            placement,
            major_radius_mm: major,
            minor_radius_mm: minor,
        } = analytic.faces()[0].support
        else {
            panic!()
        };
        let tool = oriented_tool_box(
            &placement,
            [major + 0.5 * minor, major + minor + 8.],
            [-1.2 * minor, 1.2 * minor],
            [-1.35 * minor, 1.35 * minor],
        );
        let tool_out = export_edited_shell(&tool).unwrap();
        fs::write(format!("{out}/{name}-tool.step"), tool_out.text).unwrap();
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
        let m = measure_shell(edited).unwrap();
        assert!(m.volume_mm3 < b.volume_mm3 && m.volume_mm3 > 0.9 * b.volume_mm3);
        // The edited export is explicitly distinct from native editing.
        // Do not alter the existing exporter or tolerance to admit it.
        match export_edited_shell(edited) {
            Ok(e) => {
                fs::write(format!("{out}/{name}-cut.step"), &e.text).unwrap();
                let q = StepFile::parse(&e.text)
                    .unwrap()
                    .edited_native_shell(e.solid_id)
                    .unwrap();
                assert_eq!(q.genus(), 1);
                let mr = measure_shell(&q).unwrap();
                close_rel(mr.volume_mm3, m.volume_mm3, 1e-8);
            }
            Err(error) => {
                fs::write(
                    format!("{out}/{name}-cut-native.txt"),
                    format!(
                        "{:.17e} {:.17e} {:.17e} {:.17e} {:.17e}\n{error:?}\n",
                        m.volume_mm3,
                        m.area_mm2,
                        m.centroid_mm[0],
                        m.centroid_mm[1],
                        m.centroid_mm[2]
                    ),
                )
                .unwrap();
                println!("actual {name} strict edited export refused: {error:?}");
            }
        }
        println!(
            "actual {name} bridge/notch volume {:.17e} {:.17e}",
            b.volume_mm3, m.volume_mm3
        );
    }
    // Large genuine source exposes dimensionless-small but physical-large
    // UV seam drift and barely tilted seam circle plane.
    let source = fs::read_to_string(format!("{dir}/torus_large_ap242_mm.step")).unwrap();
    let file = StepFile::parse(&source).unwrap();
    let id = file.solid_ids()[0];
    let a = file.external_analytic_solid(id).unwrap();
    let ExternalAnalyticFaceSupport::Torus { placement, .. } = a.faces()[0].support else {
        panic!()
    };
    let reject = |q: String| {
        assert_ne!(source, q);
        assert!(StepFile::parse(&q)
            .unwrap()
            .external_analytic_solid(id)
            .is_err())
    };
    reject(source.replace(
        "#62 = DIRECTION('',(0.,1.));",
        "#62 = DIRECTION('',(5.E-10,1.));",
    ));
    let tilted: [f64; 3] = std::array::from_fn(|k| placement.z[k] + 1e-8 * placement.y[k]);
    let a = source.find("#28 = DIRECTION(").unwrap();
    let z = a + source[a..].find(';').unwrap() + 1;
    let mut q = source.clone();
    q.replace_range(
        a..z,
        &format!(
            "#28 = DIRECTION('',({:.17e},{:.17e},{:.17e}));",
            tilted[0], tilted[1], tilted[2]
        ),
    );
    reject(q);
    reject(source.replace(
        "TOROIDAL_SURFACE('',#32,400.,100.)",
        "TOROIDAL_SURFACE('',#32,100.,100.)",
    ));
    reject(source.replace(
        "TOROIDAL_SURFACE('',#32,400.,100.)",
        "TOROIDAL_SURFACE('',#32,80.,100.)",
    ));
    reject(source.replace("SI_UNIT($,.RADIAN.)", "SI_UNIT($,.DEGREE.)"));
    reject(source.replace(
        "ADVANCED_FACE('',(#18),#31,.T.)",
        "ADVANCED_FACE('',(#18),#31,.F.)",
    ));
}
