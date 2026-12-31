//! Test-first native STEP AP242/AP214 color and layer presentation metadata tests.
//! Covers industrial-scale rational curved B-rep round-trip (surface <= 0.001 mm,
//! boundaries <= 0.01 mm, G1 <= 0.1 deg, exact knots/weights/topology/orientation),
//! external-reader OCCT/CATIA/AP214 patterns, and strict refusal of invalid metadata.

use witness_x::nurbs::{Axis, Surface};
use witness_x::sewing::{
    sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace,
};
use witness_x::shell_boolean::measure_shell;
use witness_x::step::{
    export_styled_edited_shell, FaceColorSpec, LayerSpec, Schema, StepColor, StepColorRgb,
    StepError, StepFile, StepPredefinedColor, StepPresentationTargetKind, StepSurfaceSide,
    StyledShellSpec,
};
use witness_x::trim::{FreeTrimRegion, UvCurve};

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
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm([a[0] - b[0], a[1] - b[1], a[2] - b[2]])
}

const AP242: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";
const AP214: &str = "AUTOMOTIVE_DESIGN";
const AP203_ED1: &str = "CONFIG_CONTROL_DESIGN";

fn wrap_step(schema: &str, data: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\n\
         FILE_DESCRIPTION(('Witness X presentation fixture'),'2;1');\n\
         FILE_NAME('fixture.stp','1970-01-01T00:00:00',(''),(''),'WX','WX','');\n\
         FILE_SCHEMA(('{schema}'));\n\
         ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// Independently construct an industrial-scale (200 mm x 140 mm x ~40 mm)
/// rational bicubic curved surface with asymmetric native knot domains and
/// genuine non-unit interior rational weights.
fn industrial_rational_panel(z_base: f64, crown_z: f64, weight_boost: f64) -> Surface {
    let u = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
    let v = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.5, 1.5, 1.5, 1.5]).unwrap();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let mut poles = Vec::with_capacity(nu * nv);
    let mut weights = Vec::with_capacity(nu * nv);
    for j in 0..nv {
        let s = j as f64 / (nv - 1) as f64;
        let y = 140.0 * s;
        for i in 0..nu {
            let r = i as f64 / (nu - 1) as f64;
            let x = 200.0 * r;
            let bump = (r * (1.0 - r)) * (s * (1.0 - s)) * 16.0;
            let z = z_base + crown_z * bump + 1.5 * r - 0.8 * s;
            poles.push([x, y, z]);
            let w = 1.0 + weight_boost * bump;
            weights.push(w);
        }
    }
    Surface::new(u, v, poles, weights).unwrap()
}

fn uv_seg(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    let ax = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    UvCurve::new(ax, vec![a, b], vec![1.0, 1.0]).unwrap()
}

fn ruled_wall(axis_along: Axis, bot_poles: Vec<[f64; 3]>, top_poles: Vec<[f64; 3]>) -> Surface {
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = bot_poles.len();
    let mut poles = Vec::with_capacity(2 * n);
    poles.extend(bot_poles);
    poles.extend(top_poles);
    Surface::new(axis_along, v, poles, vec![1.0; 2 * n]).unwrap()
}

fn build_industrial_rational_shell() -> NativeHoledTrimShell {
    let lower = industrial_rational_panel(0.0, 4.5, 0.25);
    let upper = industrial_rational_panel(40.0, 11.0, 0.40);
    let (u_ax, v_ax) = (lower.axes().0.clone(), lower.axes().1.clone());
    let nu = u_ax.pole_count();
    let nv = v_ax.pole_count();
    let row = |s: &Surface, j: usize| -> Vec<[f64; 3]> {
        (0..nu).map(|i| s.poles()[j * nu + i]).collect()
    };
    let col = |s: &Surface, i: usize| -> Vec<[f64; 3]> {
        (0..nv).map(|j| s.poles()[j * nu + i]).collect()
    };

    // Vertices: bottom 1=(0,0), 2=(2,0), 3=(2,1.5), 4=(0,1.5);
    //           top    5=(0,0), 6=(2,0), 7=(2,1.5), 8=(0,1.5).
    // Edges: bottom 1=(1-2), 2=(2-3), 3=(3-4), 4=(4-1);
    //        top    5=(5-6), 6=(6-7), 7=(7-8), 8=(8-5);
    //        verts  9=(1-5), 10=(2-6), 11=(3-7), 12=(4-8).
    let make_face = |id: u64, s: Surface, reversed: bool, arcs: [(u64, [u64; 2]); 4]| {
        let [u0, u1] = s.axes().0.domain();
        let [v0, v1] = s.axes().1.domain();
        let loop_uv = vec![
            uv_seg([u0, v0], [u1, v0]),
            uv_seg([u1, v0], [u1, v1]),
            uv_seg([u1, v1], [u0, v1]),
            uv_seg([u0, v1], [u0, v0]),
        ];
        NativeSewFace {
            id,
            region: FreeTrimRegion::new(s, loop_uv, vec![]).unwrap(),
            reversed,
            arcs: arcs
                .into_iter()
                .map(|(edge_id, vertices)| NativeSewArc { edge_id, vertices })
                .collect(),
        }
    };

    let wall_south = ruled_wall(u_ax.clone(), row(&lower, 0), row(&upper, 0));
    let wall_east = ruled_wall(v_ax.clone(), col(&lower, nu - 1), col(&upper, nu - 1));
    let wall_north = ruled_wall(u_ax.clone(), row(&lower, nv - 1), row(&upper, nv - 1));
    let wall_west = ruled_wall(v_ax.clone(), col(&lower, 0), col(&upper, 0));

    let faces = vec![
        make_face(
            1,
            lower,
            true,
            [(1, [1, 2]), (2, [2, 3]), (3, [3, 4]), (4, [4, 1])],
        ),
        make_face(
            2,
            upper,
            false,
            [(5, [5, 6]), (6, [6, 7]), (7, [7, 8]), (8, [8, 5])],
        ),
        make_face(
            3,
            wall_south,
            false,
            [(1, [1, 2]), (10, [2, 6]), (5, [6, 5]), (9, [5, 1])],
        ),
        make_face(
            4,
            wall_east,
            false,
            [(2, [2, 3]), (11, [3, 7]), (6, [7, 6]), (10, [6, 2])],
        ),
        make_face(
            5,
            wall_north,
            true,
            [(3, [4, 3]), (11, [3, 7]), (7, [7, 8]), (12, [8, 4])],
        ),
        make_face(
            6,
            wall_west,
            true,
            [(4, [1, 4]), (12, [4, 8]), (8, [8, 5]), (9, [5, 1])],
        ),
    ];
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}

fn unit_normal(surface: &Surface, u: f64, v: f64) -> [f64; 3] {
    let jet = surface.jet_ordered(u, v, 1).unwrap();
    let du = jet[1][0];
    let dv = jet[0][1];
    let n = cross(du, dv);
    let len = norm(n);
    assert!(len > 1e-12, "degenerate surface normal at ({u}, {v})");
    [n[0] / len, n[1] / len, n[2] / len]
}

#[test]
fn industrial_rational_styled_shell_roundtrip() {
    let shell_owned = build_industrial_rational_shell();
    let shell = &shell_owned;

    assert_eq!(shell.faces().len(), 6);
    assert_eq!(shell.edges().len(), 12);
    assert_eq!(shell.vertex_count(), 8);

    let lower_face_id = shell.faces()[0].id;
    let upper_face_id = shell.faces()[1].id;
    let wall_ids: Vec<u64> = shell.faces()[2..].iter().map(|f| f.id).collect();

    let body_rgb = StepColorRgb::new(0.72, 0.74, 0.78).unwrap();
    let skin_rgb = StepColorRgb::new(0.85, 0.12, 0.15).unwrap();
    let primer_rgb = StepColorRgb::new(0.18, 0.20, 0.24).unwrap();

    let face_colors = [
        FaceColorSpec {
            native_face_id: upper_face_id,
            color_name: "ClassASkinRed",
            rgb: skin_rgb,
            side: StepSurfaceSide::Both,
        },
        FaceColorSpec {
            native_face_id: lower_face_id,
            color_name: "UnderbodyPrimer",
            rgb: primer_rgb,
            side: StepSurfaceSide::Positive,
        },
    ];
    let layers = [
        LayerSpec {
            name: "CLASS_A_EXTERIOR",
            description: "Primary styling skin",
            include_solid: false,
            native_face_ids: &[upper_face_id],
        },
        LayerSpec {
            name: "BODY_IN_WHITE",
            description: "Complete solid shell and structural walls",
            include_solid: true,
            native_face_ids: &wall_ids,
        },
    ];
    let spec = StyledShellSpec {
        solid_color_name: Some("BodySilver"),
        solid_color: Some(body_rgb),
        solid_side: StepSurfaceSide::Both,
        face_colors: &face_colors,
        layers: &layers,
    };

    let exported = export_styled_edited_shell(shell, &spec).unwrap();
    if let Some(path) = std::env::var_os("WX_STYLED_STEP_PATH") {
        std::fs::write(path, &exported.text).unwrap();
        let m = measure_shell(shell).unwrap();
        println!("native mass V={:.12} A={:.12}", m.volume_mm3, m.area_mm2);
    }
    assert!(exported.presentation_representation_id.is_some());
    assert!(exported.solid_styled_item_id.is_some());
    assert_eq!(exported.face_styled_item_ids.len(), 2);
    assert_eq!(exported.layer_ids.len(), 2);

    // Independently re-parse and verify both geometry and presentation metadata.
    let parsed = StepFile::parse(&exported.text).unwrap();
    assert_eq!(parsed.schema(), Schema::Ap242);

    // None of our presentation or layer entities may appear as untranslated.
    let untranslated = parsed.untranslated_entity_ids();
    assert!(!untranslated.contains(&exported.presentation_representation_id.unwrap()));
    assert!(!untranslated.contains(&exported.solid_styled_item_id.unwrap()));
    for &si_id in exported.face_styled_item_ids.values() {
        assert!(!untranslated.contains(&si_id));
    }
    for &layer_id in exported.layer_ids.values() {
        assert!(!untranslated.contains(&layer_id));
    }

    // Re-import geometry and verify industrial-scale round-trip thresholds.
    let imported = parsed.edited_native_shell(exported.base.solid_id).unwrap();
    assert_eq!(imported.genus(), shell.genus());
    assert_eq!(imported.faces().len(), shell.faces().len());
    assert_eq!(imported.edges().len(), shell.edges().len());
    assert_eq!(imported.vertex_count(), shell.vertex_count());
    assert!(
        exported.base.max_edge_bound_mm <= 0.01,
        "boundary gap {} exceeds 0.01 mm",
        exported.base.max_edge_bound_mm
    );

    let m_src = measure_shell(shell).unwrap();
    let m_dst = measure_shell(&imported).unwrap();
    assert!((m_src.volume_mm3 - m_dst.volume_mm3).abs() <= 1e-6);
    assert!((m_src.area_mm2 - m_dst.area_mm2).abs() <= 1e-6);
    assert!(distance(m_src.centroid_mm, m_dst.centroid_mm) <= 1e-6);

    let mut max_surface_mm = 0.0_f64;
    let mut max_g1_deg = 0.0_f64;
    for src_face in shell.faces() {
        let step_face_id = exported.base.faces[&src_face.id];
        let dst_face = imported
            .faces()
            .iter()
            .find(|f| f.id == step_face_id)
            .unwrap();
        let s0 = src_face.region.surface();
        let s1 = dst_face.region.surface();

        // Exact preservation of knots, degrees, and rational weights.
        assert_eq!(s0.axes().0.degree(), s1.axes().0.degree());
        assert_eq!(s0.axes().1.degree(), s1.axes().1.degree());
        assert_eq!(s0.axes().0.knots(), s1.axes().0.knots());
        assert_eq!(s0.axes().1.knots(), s1.axes().1.knots());
        assert_eq!(s0.weights(), s1.weights());

        let [u0, u1] = s0.axes().0.domain();
        let [v0, v1] = s0.axes().1.domain();
        for iu in 0..=10 {
            let u = u0 + (u1 - u0) * (iu as f64 / 10.0);
            for iv in 0..=10 {
                let v = v0 + (v1 - v0) * (iv as f64 / 10.0);
                let p0 = s0.jet_ordered(u, v, 0).unwrap()[0][0];
                let p1 = s1.jet_ordered(u, v, 0).unwrap()[0][0];
                max_surface_mm = max_surface_mm.max(distance(p0, p1));

                let n0 = unit_normal(s0, u, v);
                let n1 = unit_normal(s1, u, v);
                let cos_a = dot(n0, n1).clamp(-1.0, 1.0);
                let deg = cos_a.acos().to_degrees();
                max_g1_deg = max_g1_deg.max(deg);
            }
        }
    }
    assert!(
        max_surface_mm <= 0.001,
        "surface deviation {max_surface_mm} mm > 0.001 mm"
    );
    assert!(
        max_g1_deg <= 0.1,
        "G1 normal deviation {max_g1_deg} deg > 0.1 deg"
    );
    println!(
        "industrial styled STEP: bytes={} faces={} edges={} vertices={} genus={} max_surface_mm={:.3e} max_edge_bound_mm={:.3e} max_g1_deg={:.3e} vol_gap_mm3={:.3e} area_gap_mm2={:.3e} centroid_gap_mm={:.3e}",
        exported.text.len(),
        imported.faces().len(),
        imported.edges().len(),
        imported.vertex_count(),
        imported.genus(),
        max_surface_mm,
        exported.base.max_edge_bound_mm,
        max_g1_deg,
        (m_src.volume_mm3 - m_dst.volume_mm3).abs(),
        (m_src.area_mm2 - m_dst.area_mm2).abs(),
        distance(m_src.centroid_mm, m_dst.centroid_mm),
    );

    // Exporter must refuse invalid native face IDs, empty specs, and invalid RGB.
    assert!(StepColorRgb::new(1.1, 0.0, 0.0).is_err());
    assert!(StepColorRgb::new(-0.01, 0.0, 0.0).is_err());
    let empty_spec = StyledShellSpec {
        solid_color_name: None,
        solid_color: None,
        solid_side: StepSurfaceSide::Both,
        face_colors: &[],
        layers: &[],
    };
    assert!(export_styled_edited_shell(shell, &empty_spec).is_err());
    let bad_face_spec = StyledShellSpec {
        solid_color_name: None,
        solid_color: None,
        solid_side: StepSurfaceSide::Both,
        face_colors: &[FaceColorSpec {
            native_face_id: 999_999,
            color_name: "MissingFace",
            rgb: skin_rgb,
            side: StepSurfaceSide::Both,
        }],
        layers: &[],
    };
    assert!(export_styled_edited_shell(shell, &bad_face_spec).is_err());
    let two_sides = [
        FaceColorSpec {
            native_face_id: upper_face_id,
            color_name: "positive",
            rgb: skin_rgb,
            side: StepSurfaceSide::Positive,
        },
        FaceColorSpec {
            native_face_id: upper_face_id,
            color_name: "negative",
            rgb: primer_rgb,
            side: StepSurfaceSide::Negative,
        },
    ];
    let ambiguous_map = StyledShellSpec {
        face_colors: &two_sides,
        ..empty_spec
    };
    assert!(export_styled_edited_shell(shell, &ambiguous_map).is_err());

    // Verify presentation metadata round-trip.
    let meta = parsed.presentation_metadata().unwrap();
    assert_eq!(meta.schema, Schema::Ap242);
    assert_eq!(meta.presentation_representation_ids.len(), 1);
    assert_eq!(meta.styled_items.len(), 3);
    assert_eq!(meta.layers.len(), 2);

    let step_upper_id = exported.base.faces[&upper_face_id];
    let step_lower_id = exported.base.faces[&lower_face_id];
    let step_wall0_id = exported.base.faces[&wall_ids[0]];

    assert_eq!(
        meta.effective_color_for_target(exported.base.solid_id, None),
        Some(body_rgb)
    );
    assert_eq!(
        meta.effective_color_for_target(step_upper_id, Some(exported.base.solid_id)),
        Some(skin_rgb)
    );
    assert_eq!(
        meta.effective_color_for_target(step_lower_id, Some(exported.base.solid_id)),
        Some(primer_rgb)
    );
    // Unstyled wall face inherits solid color via fallback parent.
    assert_eq!(
        meta.effective_color_for_target(step_wall0_id, Some(exported.base.solid_id)),
        Some(body_rgb)
    );
    assert_eq!(
        meta.layers_for_target(step_upper_id),
        vec!["CLASS_A_EXTERIOR"]
    );
    assert_eq!(
        meta.layers_for_target(exported.base.solid_id),
        vec!["BODY_IN_WHITE"]
    );
    assert_eq!(meta.layers_for_target(step_wall0_id), vec!["BODY_IN_WHITE"]);
}

#[test]
fn external_ap214_overriding_and_predefined_colors_and_layers() {
    // Mirrors OCCT XDE / CATIA AP214 output:
    // - DRAUGHTING_PRE_DEFINED_COLOUR('blue') on MANIFOLD_SOLID_BREP
    // - OVER_RIDING_STYLED_ITEM with COLOUR_RGB on ADVANCED_FACE
    // - PRESENTATION_LAYER_ASSIGNMENT covering solid and face
    let data = "\
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));
#10=CARTESIAN_POINT('',(0.,0.,0.));
#11=AXIS2_PLACEMENT_3D('',#10,$,$);
#12=PLANE('',#11);
#13=ADVANCED_FACE('skin',(),#12,.T.);
#14=CLOSED_SHELL('shell',(#13));
#15=MANIFOLD_SOLID_BREP('part',#14);
#20=DRAUGHTING_PRE_DEFINED_COLOUR('blue');
#21=FILL_AREA_STYLE_COLOUR('',#20);
#22=FILL_AREA_STYLE('',(#21));
#23=SURFACE_STYLE_FILL_AREA(#22);
#24=SURFACE_SIDE_STYLE('',(#23));
#25=SURFACE_STYLE_USAGE(.BOTH.,#24);
#26=PRESENTATION_STYLE_ASSIGNMENT((#25));
#27=STYLED_ITEM('body_style',(#26),#15);
#30=COLOUR_RGB('accent',0.9,0.2,0.1);
#31=FILL_AREA_STYLE_COLOUR('',#30);
#32=FILL_AREA_STYLE('',(#31));
#33=SURFACE_STYLE_FILL_AREA(#32);
#34=SURFACE_SIDE_STYLE('',(#33));
#35=SURFACE_STYLE_USAGE(.POSITIVE.,#34);
#36=PRESENTATION_STYLE_ASSIGNMENT((#35));
#37=OVER_RIDING_STYLED_ITEM('face_override',(#36),#13,#27);
#40=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#27,#37),#2);
#41=PRESENTATION_LAYER_ASSIGNMENT('STYLING','External CAD layer',(#15,#13));";

    let parsed = StepFile::parse(&wrap_step(AP214, data)).unwrap();
    assert_eq!(parsed.schema(), Schema::Ap214);
    assert!(parsed.untranslated_entity_ids().is_empty());

    let meta = parsed.presentation_metadata().unwrap();
    assert_eq!(meta.schema, Schema::Ap214);
    assert_eq!(meta.presentation_representation_ids, vec![40]);
    assert_eq!(meta.styled_items.len(), 2);

    let body = &meta.styled_items[0];
    assert_eq!(body.entity_id, 27);
    assert_eq!(body.target_id, 15);
    assert_eq!(
        body.target_kind,
        StepPresentationTargetKind::ManifoldSolidBrep
    );
    assert_eq!(body.color, StepColor::Predefined(StepPredefinedColor::Blue));
    assert_eq!(body.overridden_style_id, None);

    let face = &meta.styled_items[1];
    assert_eq!(face.entity_id, 37);
    assert_eq!(face.target_id, 13);
    assert_eq!(face.target_kind, StepPresentationTargetKind::AdvancedFace);
    assert_eq!(face.side, StepSurfaceSide::Positive);
    assert_eq!(face.overridden_style_id, Some(27));
    assert_eq!(face.color.rgb(), StepColorRgb::new(0.9, 0.2, 0.1).unwrap());

    assert_eq!(
        meta.effective_color_for_target(13, Some(15)),
        Some(StepColorRgb::new(0.9, 0.2, 0.1).unwrap())
    );
    assert_eq!(
        meta.effective_color_for_target(15, None),
        Some(StepColorRgb::new(0.0, 0.0, 1.0).unwrap())
    );
    assert_eq!(meta.layers.len(), 1);
    assert_eq!(meta.layers[0].name, "STYLING");
    assert_eq!(meta.layers[0].target_ids, vec![15, 13]);
}

#[test]
fn ap242_direct_surface_style_usage_accepted() {
    // AP242 ed2+ permits STYLED_ITEM.styles to reference SURFACE_STYLE_USAGE directly.
    let data = "\
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));
#10=CARTESIAN_POINT('',(0.,0.,0.));
#11=AXIS2_PLACEMENT_3D('',#10,$,$);
#12=PLANE('',#11);
#13=ADVANCED_FACE('f',(),#12,.T.);
#20=COLOUR_RGB('teal',0.0,0.5,0.5);
#21=FILL_AREA_STYLE_COLOUR('',#20);
#22=FILL_AREA_STYLE('',(#21));
#23=SURFACE_STYLE_FILL_AREA(#22);
#24=SURFACE_SIDE_STYLE('',(#23));
#25=SURFACE_STYLE_USAGE(.BOTH.,#24);
#26=STYLED_ITEM('',(#25),#13);
#27=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#26),#2);";

    let parsed = StepFile::parse(&wrap_step(AP242, data)).unwrap();
    let meta = parsed.presentation_metadata().unwrap();
    assert_eq!(meta.styled_items.len(), 1);
    assert_eq!(
        meta.effective_color_for_target(13, None),
        Some(StepColorRgb::new(0.0, 0.5, 0.5).unwrap())
    );
}

#[test]
fn strict_refusals_for_schema_range_unsupported_and_conflicts() {
    let base_geom = "\
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));
#10=CARTESIAN_POINT('',(0.,0.,0.));
#11=AXIS2_PLACEMENT_3D('',#10,$,$);
#12=PLANE('',#11);
#13=ADVANCED_FACE('f',(),#12,.T.);";

    let valid_style = "\
#20=COLOUR_RGB('c',0.5,0.5,0.5);
#21=FILL_AREA_STYLE_COLOUR('',#20);
#22=FILL_AREA_STYLE('',(#21));
#23=SURFACE_STYLE_FILL_AREA(#22);
#24=SURFACE_SIDE_STYLE('',(#23));
#25=SURFACE_STYLE_USAGE(.BOTH.,#24);
#26=PRESENTATION_STYLE_ASSIGNMENT((#25));
#27=STYLED_ITEM('',(#26),#13);
#28=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#27),#2);";

    // 1. AP203 ed1 (CONFIG_CONTROL_DESIGN) must refuse presentation entities.
    let ap203 = StepFile::parse(&wrap_step(
        AP203_ED1,
        &format!("{base_geom}\n{valid_style}"),
    ))
    .unwrap();
    assert_eq!(
        ap203.presentation_metadata(),
        Err(StepError::UnsupportedSchema)
    );

    // 2. Out-of-range RGB component (> 1.0 or < 0.0) must refuse.
    let bad_rgb = valid_style.replace("0.5,0.5,0.5", "1.05,0.5,0.5");
    let f = StepFile::parse(&wrap_step(AP242, &format!("{base_geom}\n{bad_rgb}"))).unwrap();
    assert_eq!(f.presentation_metadata(), Err(StepError::InvalidEntity(20)));

    // 3. Unknown predefined colour name must refuse.
    let bad_predef = valid_style.replace(
        "COLOUR_RGB('c',0.5,0.5,0.5)",
        "DRAUGHTING_PRE_DEFINED_COLOUR('chartreuse')",
    );
    let f = StepFile::parse(&wrap_step(AP242, &format!("{base_geom}\n{bad_predef}"))).unwrap();
    assert_eq!(f.presentation_metadata(), Err(StepError::InvalidEntity(20)));

    // 4. Unsupported style entity (CURVE_STYLE) must refuse without silent ignoring.
    let unsupported_style = "\
#20=CURVE_STYLE('cs',$,$,$);
#26=PRESENTATION_STYLE_ASSIGNMENT((#20));
#27=STYLED_ITEM('',(#26),#13);
#28=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#27),#2);";
    let f = StepFile::parse(&wrap_step(
        AP242,
        &format!("{base_geom}\n{unsupported_style}"),
    ))
    .unwrap();
    assert_eq!(
        f.presentation_metadata(),
        Err(StepError::UnsupportedEntity(20))
    );

    // 5. Styling a non-geometric target (CARTESIAN_POINT #10) must refuse.
    let bad_target = valid_style.replace("STYLED_ITEM('',(#26),#13)", "STYLED_ITEM('',(#26),#10)");
    let f = StepFile::parse(&wrap_step(AP242, &format!("{base_geom}\n{bad_target}"))).unwrap();
    assert_eq!(
        f.presentation_metadata(),
        Err(StepError::UnsupportedEntity(10))
    );

    // 6. Conflicting duplicate style on same (target, side) must refuse.
    let dup_style = format!("{valid_style}\n#29=STYLED_ITEM('dup',(#26),#13);")
        .replace("(#27),#2", "(#27,#29),#2");
    let f = StepFile::parse(&wrap_step(AP242, &format!("{base_geom}\n{dup_style}"))).unwrap();
    assert_eq!(f.presentation_metadata(), Err(StepError::InvalidEntity(29)));

    // 7. Orphan STYLED_ITEM not referenced by presentation representation must refuse.
    let orphan = valid_style.replace(
        "#28=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#27),#2);",
        "",
    );
    let f = StepFile::parse(&wrap_step(AP242, &format!("{base_geom}\n{orphan}"))).unwrap();
    assert_eq!(f.presentation_metadata(), Err(StepError::InvalidEntity(27)));

    // 8. Duplicate layer name must refuse.
    let dup_layer = "\
#40=PRESENTATION_LAYER_ASSIGNMENT('L1','',(#13));
#41=PRESENTATION_LAYER_ASSIGNMENT('L1','dup',(#13));";
    let f = StepFile::parse(&wrap_step(AP242, &format!("{base_geom}\n{dup_layer}"))).unwrap();
    assert_eq!(f.presentation_metadata(), Err(StepError::InvalidEntity(41)));

    // 9. Empty layer name must refuse.
    let empty_layer = "#40=PRESENTATION_LAYER_ASSIGNMENT('','',(#13));";
    let f = StepFile::parse(&wrap_step(AP242, &format!("{base_geom}\n{empty_layer}"))).unwrap();
    assert_eq!(f.presentation_metadata(), Err(StepError::InvalidEntity(40)));
}

/// Genuine unmodified STEPCAFControl_Writer files with 20×12×7 mm box,
/// explicit solid and two face styles, and real layer labels. AP242
/// intentionally retains the writer's dotted and line-wrapped OID.
#[test]
fn actual_occt_xde_color_layer_import_both_schemas() {
    for (txt, schema) in [
        (
            include_str!("../fixtures/occt-xde-presentation-ap214.step"),
            Schema::Ap214,
        ),
        (
            include_str!("../fixtures/occt-xde-presentation-ap242.step"),
            Schema::Ap242,
        ),
    ] {
        let p = StepFile::parse(txt).unwrap();
        assert_eq!(p.schema(), schema);
        let m = p.presentation_metadata().unwrap();
        assert_eq!(m.styled_items.len(), 3);
        assert_eq!(m.layers.len(), 2);
        let near = |rgb: StepColorRgb, expected: [f64; 3]| {
            for (a, b) in [rgb.red, rgb.green, rgb.blue].into_iter().zip(expected) {
                assert!((a - b).abs() < 2e-8);
            }
        };
        near(
            m.effective_color_for_target(15, None).unwrap(),
            [0.72, 0.74, 0.78],
        );
        near(
            m.effective_color_for_target(17, Some(15)).unwrap(),
            [0.85, 0.12, 0.15],
        );
        near(
            m.effective_color_for_target(137, Some(15)).unwrap(),
            [0.18, 0.20, 0.24],
        );
        assert_eq!(
            m.styled_items
                .iter()
                .filter(|x| x.overridden_style_id == Some(354))
                .count(),
            2
        );
        assert_eq!(m.layers_for_target(15), vec!["BODY"]);
        assert_eq!(m.layers_for_target(17), vec!["EXTERIOR"]);
        assert_eq!(m.layers_for_target(137), Vec::<&str>::new());
        // Do not broaden DATA string admission while accepting the header.
        assert!(
            StepFile::parse(&txt.replace("STYLED_ITEM('color'", "STYLED_ITEM('co\nlor'")).is_err()
        );
    }
}
