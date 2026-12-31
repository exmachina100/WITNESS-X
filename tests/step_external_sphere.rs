//! Test-first external CAD AP214/AP242 spherical solid admission (both 4-edge
//! OCCT `DEGENERATE_PCURVE` pole layout and 2-edge meridian seam layout),
//! adversarial seam/pcurve/loop/pole rejections, deterministic AP242 analytic
//! re-export, exact regular 18-face stereographic+zone editable
//! `NativeHoledTrimShell` bridge with proven non-singular Jacobian at both
//! poles, `export_edited_shell` round-trip, and downstream native
//! `SolidShellDocument` Boolean verification.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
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

struct SphereStepOpts {
    schema: &'static str,
    inches: bool,
    origin: [f64; 3],
    z_raw: [f64; 3],
    ref_x: [f64; 3],
    radius: f64,
    u0: f64,
    same_sense: bool,
    include_degen_poles: bool,
    use_seam_curve: bool,
    include_second_seam_pcurve: bool,
    seam_u_period: f64,
    south_pole_offset: [f64; 3],
    south_degen_v: f64,
    corrupt_south_degen_end: bool,
}

impl Default for SphereStepOpts {
    fn default() -> Self {
        Self {
            schema: "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
            inches: false,
            origin: [-12.0, 24.0, 15.0],
            z_raw: [0.4, -0.35, 0.84],
            ref_x: [0.85, 0.3, -0.2],
            radius: 30.0,
            u0: 0.65,
            same_sense: true,
            include_degen_poles: true,
            use_seam_curve: true,
            include_second_seam_pcurve: true,
            seam_u_period: TAU,
            south_pole_offset: [0.0, 0.0, 0.0],
            south_degen_v: -FRAC_PI_2,
            corrupt_south_degen_end: false,
        }
    }
}

/// Independently synthesize an external CAD (OCCT/AP214/AP242-style) closed
/// sphere STEP file with `SPHERICAL_SURFACE`, meridian `SEAM_CURVE` `CIRCLE`,
/// 2 vertical `PCURVE`s, optional `DEGENERATE_PCURVE` pole edges, and tilted
/// placement.
fn build_external_sphere_step(o: &SphereStepOpts) -> (String, Placement) {
    let f = tilted_frame(o.origin, o.z_raw, o.ref_x);
    let to_w = |lx: f64, ly: f64, lz: f64| -> [f64; 3] {
        [
            f.origin[0] + lx * f.x[0] + ly * f.y[0] + lz * f.z[0],
            f.origin[1] + lx * f.x[1] + ly * f.y[1] + lz * f.z[1],
            f.origin[2] + lx * f.x[2] + ly * f.y[2] + lz * f.z[2],
        ]
    };
    let v_south_raw = to_w(0.0, 0.0, -o.radius);
    let v_south = [
        v_south_raw[0] + o.south_pole_offset[0],
        v_south_raw[1] + o.south_pole_offset[1],
        v_south_raw[2] + o.south_pole_offset[2],
    ];
    let v_north = to_w(0.0, 0.0, o.radius);

    let (su, cu) = o.u0.sin_cos();
    let e_r: [f64; 3] = std::array::from_fn(|k| cu * f.x[k] + su * f.y[k]);
    // Meridian circle axis = e_r x f.z so angle runs from -z (south) through +e_r (equator) to +z (north).
    let mer_axis = cross(e_r, f.z);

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

    let seam_pcs = if o.include_second_seam_pcurve {
        "(#31,#36)"
    } else {
        "(#31)"
    };
    let seam_edge_block = if o.use_seam_curve {
        format!(
            "#37=SEAM_CURVE('',#24,{seam_pcs},.CURVE_3D.);\n\
#38=EDGE_CURVE('',#11,#13,#37,.T.);\n"
        )
    } else {
        "#38=EDGE_CURVE('',#11,#13,#24,.T.);\n".to_string()
    };

    let south_end = if o.corrupt_south_degen_end {
        "#13"
    } else {
        "#11"
    };
    let pole_and_loop_block = if o.include_degen_poles {
        format!(
            "#40=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#41=DIRECTION('',(1.,0.));\n\
#42=VECTOR('',#41,1.);\n\
#43=LINE('',#40,#42);\n\
#44=DEFINITIONAL_REPRESENTATION('',(#43),#9);\n\
#45=DEGENERATE_PCURVE('',#16,#44);\n\
#46=EDGE_CURVE('',#11,{south_end},#45,.T.);\n\
#47=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#48=LINE('',#47,#42);\n\
#49=DEFINITIONAL_REPRESENTATION('',(#48),#9);\n\
#50=DEGENERATE_PCURVE('',#16,#49);\n\
#51=EDGE_CURVE('',#13,#13,#50,.T.);\n\
#52=ORIENTED_EDGE('',*,*,#46,.T.);\n\
#53=ORIENTED_EDGE('',*,*,#38,.T.);\n\
#54=ORIENTED_EDGE('',*,*,#51,.F.);\n\
#55=ORIENTED_EDGE('',*,*,#38,.F.);\n\
#56=EDGE_LOOP('',(#52,#53,#54,#55));\n",
            o.u0, o.south_degen_v, o.u0, FRAC_PI_2
        )
    } else {
        "#52=ORIENTED_EDGE('',*,*,#38,.T.);\n\
#53=ORIENTED_EDGE('',*,*,#38,.F.);\n\
#56=EDGE_LOOP('',(#52,#53));\n"
            .to_string()
    };
    let ss = if o.same_sense { ".T." } else { ".F." };

    let text = format!(
        "ISO-10303-21;\n\
HEADER;\n\
FILE_DESCRIPTION(('Synthetic external tilted sphere'),'2;1');\n\
FILE_NAME('external_sphere.stp','2026-12-30T00:00:00',('Author'),(''),'Independent Generator','Independent Generator','');\n\
FILE_SCHEMA(('{}'));\n\
ENDSEC;\n\
DATA;\n\
{}\
#9=( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') );\n\
#10=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#11=VERTEX_POINT('',#10);\n\
#12=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#13=VERTEX_POINT('',#12);\n\
#14=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));\n\
#15=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#17=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#18=AXIS2_PLACEMENT_3D('',#14,#15,#17);\n\
#16=SPHERICAL_SURFACE('',#18,{:.17e});\n\
#20=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#21=DIRECTION('',({:.17e},{:.17e},{:.17e}));\n\
#22=AXIS2_PLACEMENT_3D('',#14,#20,#21);\n\
#24=CIRCLE('',#22,{:.17e});\n\
#26=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#27=DIRECTION('',(0.,1.));\n\
#28=VECTOR('',#27,1.);\n\
#29=LINE('',#26,#28);\n\
#30=DEFINITIONAL_REPRESENTATION('',(#29),#9);\n\
#31=PCURVE('',#16,#30);\n\
#32=CARTESIAN_POINT('',({:.17e},{:.17e}));\n\
#33=LINE('',#32,#28);\n\
#34=DEFINITIONAL_REPRESENTATION('',(#33),#9);\n\
#36=PCURVE('',#16,#34);\n\
{}\
{}\
#57=FACE_OUTER_BOUND('',#56,.T.);\n\
#58=ADVANCED_FACE('',(#57),#16,{});\n\
#59=CLOSED_SHELL('',(#58));\n\
#60=MANIFOLD_SOLID_BREP('Sphere',#59);\n\
ENDSEC;\n\
END-ISO-10303-21;\n",
        o.schema,
        unit_block,
        v_south[0], v_south[1], v_south[2],
        v_north[0], v_north[1], v_north[2],
        f.origin[0], f.origin[1], f.origin[2],
        f.z[0], f.z[1], f.z[2],
        f.x[0], f.x[1], f.x[2],
        o.radius,
        mer_axis[0], mer_axis[1], mer_axis[2],
        e_r[0], e_r[1], e_r[2],
        o.radius,
        o.u0, -FRAC_PI_2,
        o.u0 + o.seam_u_period, -FRAC_PI_2,
        seam_edge_block,
        pole_and_loop_block,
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
fn external_tilted_ap214_mm_sphere_with_degenerate_poles_and_analytic_roundtrip() {
    let opts = SphereStepOpts::default();
    let (step, frame) = build_external_sphere_step(&opts);
    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(60).unwrap();
    let r = solid.report();

    assert_eq!(r.kind, ExternalAnalyticSolidKind::Sphere);
    assert_eq!(r.vertex_count, 2);
    assert_eq!(r.edge_count, 3);
    assert_eq!(r.face_count, 1);
    assert_eq!(r.euler_characteristic, 2);
    assert_eq!(r.validated_pcurve_count, 4);
    assert!(r.max_boundary_gap_mm <= 1e-11);

    let expected_vol = (4.0 / 3.0) * PI * opts.radius.powi(3);
    let expected_area = 4.0 * PI * opts.radius.powi(2);
    close_rel(r.volume_mm3, expected_vol, 1e-12);
    close_rel(r.area_mm2, expected_area, 1e-12);
    close_pt(r.centroid_mm, frame.origin, 1e-11);
    for k in 0..3 {
        close_rel(r.bounds_mm[k][0], frame.origin[k] - opts.radius, 1e-11);
        close_rel(r.bounds_mm[k][1], frame.origin[k] + opts.radius, 1e-11);
    }

    assert_eq!(
        solid.classify(frame.origin).unwrap(),
        ExternalSolidLocation::Inside
    );
    let north = frame.transform([0.0, 0.0, opts.radius]).unwrap();
    assert_eq!(
        solid.classify(north).unwrap(),
        ExternalSolidLocation::Boundary
    );
    let outside = frame.transform([opts.radius + 1.0, 0.0, 0.0]).unwrap();
    assert_eq!(
        solid.classify(outside).unwrap(),
        ExternalSolidLocation::Outside
    );

    // Deterministic AP242 analytic re-export and re-read round-trip.
    let exp1 = export_external_analytic_solid(&solid).unwrap();
    let exp2 = export_external_analytic_solid(&solid).unwrap();
    assert_eq!(exp1, exp2);
    let reread_file = StepFile::parse(&exp1).unwrap();
    let reread = reread_file
        .external_analytic_solid(reread_file.solid_ids()[0])
        .unwrap();
    assert_eq!(reread.report().kind, ExternalAnalyticSolidKind::Sphere);
    close_rel(reread.report().volume_mm3, r.volume_mm3, 1e-12);
    close_rel(reread.report().area_mm2, r.area_mm2, 1e-12);
    close_pt(reread.report().centroid_mm, r.centroid_mm, 1e-11);
}

#[test]
fn external_tilted_ap242_inch_sphere_two_edge_seam_converts_exact_mm() {
    let opts = SphereStepOpts {
        schema: "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        inches: true,
        origin: [0.4, -0.9, 1.2],
        z_raw: [-0.3, 0.6, 0.74],
        ref_x: [0.7, 0.5, -0.2],
        radius: 1.25,
        u0: -0.9,
        include_degen_poles: false,
        ..Default::default()
    };
    let (step, _) = build_external_sphere_step(&opts);
    let file = StepFile::parse(&step).unwrap();
    let solid = file.external_analytic_solid(60).unwrap();
    let r = solid.report();

    let inch = 25.4_f64;
    let rad_mm = opts.radius * inch;
    assert_eq!(r.kind, ExternalAnalyticSolidKind::Sphere);
    assert_eq!(r.edge_count, 1);
    assert_eq!(r.validated_pcurve_count, 2);
    close_rel(r.length_scale_mm, inch, 1e-12);
    close_rel(r.volume_mm3, (4.0 / 3.0) * PI * rad_mm.powi(3), 1e-12);
    close_rel(r.area_mm2, 4.0 * PI * rad_mm.powi(2), 1e-12);
}

#[test]
fn adversarial_malformed_sphere_seam_pcurve_and_pole_cases_are_rejected() {
    // 1. Non-positive radius
    let (bad_r, _) = build_external_sphere_step(&SphereStepOpts {
        radius: 0.0,
        ..Default::default()
    });
    assert!(StepFile::parse(&bad_r)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());

    // 2. Reversed same_sense
    let (rev_ss, _) = build_external_sphere_step(&SphereStepOpts {
        same_sense: false,
        ..Default::default()
    });
    assert!(StepFile::parse(&rev_ss)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());

    // 3. Missing SEAM_CURVE wrapper on meridian
    let (no_seam, _) = build_external_sphere_step(&SphereStepOpts {
        use_seam_curve: false,
        ..Default::default()
    });
    assert!(StepFile::parse(&no_seam)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());

    // 4. Missing second meridian PCURVE
    let (missing_pc, _) = build_external_sphere_step(&SphereStepOpts {
        include_second_seam_pcurve: false,
        ..Default::default()
    });
    assert!(StepFile::parse(&missing_pc)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());

    // 5. Wrong periodic spacing on meridian seam (pi instead of 2*pi)
    let (bad_period, _) = build_external_sphere_step(&SphereStepOpts {
        seam_u_period: PI,
        ..Default::default()
    });
    assert!(StepFile::parse(&bad_period)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());

    // 6. Off-sphere / displaced south pole vertex
    let (off_pole, _) = build_external_sphere_step(&SphereStepOpts {
        south_pole_offset: [0.5, 0.0, 0.0],
        ..Default::default()
    });
    assert!(StepFile::parse(&off_pole)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());

    // 7. Degenerate pole edge at wrong latitude (v = 0 instead of -pi/2)
    let (bad_lat, _) = build_external_sphere_step(&SphereStepOpts {
        south_degen_v: 0.0,
        ..Default::default()
    });
    assert!(StepFile::parse(&bad_lat)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());

    // 8. Degenerate pole edge connecting south pole to north pole (start != end)
    let (bad_end, _) = build_external_sphere_step(&SphereStepOpts {
        corrupt_south_degen_end: true,
        ..Default::default()
    });
    assert!(StepFile::parse(&bad_end)
        .unwrap()
        .external_analytic_solid(60)
        .is_err());
}

#[test]
fn external_tilted_sphere_to_exact_regular_editable_shell_roundtrip_and_boolean() {
    let opts = SphereStepOpts::default();
    let (step, _) = build_external_sphere_step(&opts);
    let file = StepFile::parse(&step).unwrap();
    let analytic = file.external_analytic_solid(60).unwrap();
    let bridged = file.external_analytic_editable_shell(60).unwrap();

    // 2 stereographic polar caps + 16 biquadratic 45x45 zone patches = 18F / 40E / 24V, genus 0.
    assert_eq!(bridged.shell.faces().len(), 18);
    assert_eq!(bridged.shell.edges().len(), 40);
    assert_eq!(bridged.shell.vertex_count(), 24);
    assert_eq!(bridged.shell.genus(), 0);
    assert!(bridged.max_support_deviation_mm <= 1e-11);

    // Explicit deterministic provenance.
    let src_face = &analytic.faces()[0];
    assert_eq!(
        bridged
            .provenance
            .native_faces_for_source_face(src_face.id)
            .len(),
        18
    );
    assert!(bridged.provenance.face_sources.values().all(|p| matches!(
        p,
        ExternalFaceProvenance::ChartSplit {
            source_face_id,
            chart_count: 18,
            ..
        } if *source_face_id == src_face.id
    )));
    let mer_edges = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| {
            matches!(
                p,
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: 38,
                    ..
                }
            )
        })
        .count();
    let face_edges = bridged
        .provenance
        .edge_sources
        .values()
        .filter(|p| matches!(p, ExternalEdgeProvenance::ChartSplitOnFace { .. }))
        .count();
    assert_eq!(mer_edges, 2);
    assert_eq!(face_edges, 38);

    let mer_verts = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| {
            matches!(
                p,
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: 38,
                    ..
                }
            )
        })
        .count();
    let face_verts = bridged
        .provenance
        .vertex_sources
        .values()
        .filter(|p| matches!(p, ExternalVertexProvenance::ChartSplitOnFace { .. }))
        .count();
    assert_eq!(mer_verts, 3);
    assert_eq!(face_verts, 21);

    // Independently verify exact sphere radius, outward normal, AND regular Jacobian
    // (including at both true poles (0, 0) of the stereographic polar caps!).
    let ExternalAnalyticFaceSupport::Sphere {
        placement,
        radius_mm,
    } = src_face.support
    else {
        panic!("expected sphere support");
    };
    let mut saw_north_pole = false;
    let mut saw_south_pole = false;
    for face in bridged.shell.faces() {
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
                let r_err = (norm(d) - radius_mm).abs();
                assert!(r_err <= 1e-11, "sphere radius error {r_err:.3e}");

                let du = jet[1][0];
                let dv = jet[0][1];
                let n = cross(du, dv);
                let scale = norm(du) * norm(dv);
                let area = norm(n);
                // Conformal / orthogonal charts: area / (|du| |dv|) == 1.0 everywhere!
                assert!(
                    area / scale >= 1.0 - 1e-11,
                    "non-regular Jacobian ratio {:.12} at u={u}, v={v}",
                    area / scale
                );
                let sign = if face.reversed { -1.0 } else { 1.0 };
                let nu = [sign * n[0] / area, sign * n[1] / area, sign * n[2] / area];
                let radial = unit(d);
                assert!(
                    dot(nu, radial) >= 1.0 - 1e-11,
                    "outward normal mismatch: dot={:.15}",
                    dot(nu, radial)
                );

                let z_local = dot(d, placement.z);
                if (z_local - radius_mm).abs() <= 1e-9 {
                    saw_north_pole = true;
                }
                if (z_local + radius_mm).abs() <= 1e-9 {
                    saw_south_pole = true;
                }
            }
        }
    }
    assert!(saw_north_pole, "north pole must be regularly evaluated");
    assert!(saw_south_pole, "south pole must be regularly evaluated");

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
    assert_eq!(reread.genus(), 0);
    let m_re = measure_shell(&reread).unwrap();
    close_rel(m_re.volume_mm3, m.volume_mm3, 1e-8);

    // Real downstream native Boolean: cut a clean half-cap notch (x >= 22 mm, y >= 0 mm)
    // on the tilted sphere; exact removed volume is half of a spherical cap of height h = 8 mm.
    let tool = oriented_tool_box(&placement, [22.0, 40.0], [0.0, 40.0], [-40.0, 40.0]);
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
    assert_eq!(edited_shell.genus(), 0);
    let m_bool = measure_shell(edited_shell).unwrap();
    let h = radius_mm - 22.0;
    let half_cap_vol = 0.5 * PI * h * h * (3.0 * radius_mm - h) / 3.0;
    close_rel(
        m_bool.volume_mm3,
        analytic.report().volume_mm3 - half_cap_vol,
        1e-5,
    );
}
