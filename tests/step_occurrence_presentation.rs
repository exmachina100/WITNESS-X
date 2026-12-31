//! Test-first AP242/AP214 per-occurrence surface color/presentation override
//! tests for linked assembly part instances: canonical NAUO path identity,
//! nested rigid transforms, zero bleed between repeated instances, strict
//! refusal of cycles/broken paths/wrong-part targets/conflicts, and
//! deterministic styled nested rigid assembly export/re-read.

use witness_x::nurbs::{Axis, Surface};
use witness_x::sewing::{
    sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace,
};
use witness_x::shell_boolean::measure_shell;
use witness_x::step::{
    export_styled_rigid_nested_edited_assembly, AssemblyDefinitionSpec, AssemblyTarget,
    EditedProductSpec, FaceColorSpec, NestedOccurrenceSpec, OccurrenceOverrideSpec,
    OccurrenceOverrideTarget, PartDefinitionStyleSpec, RigidAssemblyPlacement, Schema,
    StepColorRgb, StepColorSource, StepError, StepFile, StepSurfaceSide, StyledRigidAssemblySpec,
};
use witness_x::trim::{FreeTrimRegion, UvCurve};

const AP214: &str = "AUTOMOTIVE_DESIGN";
const AP203_ED1: &str = "CONFIG_CONTROL_DESIGN";

fn wrap_step(schema: &str, data: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\n\
         FILE_DESCRIPTION(('Witness X nested assembly presentation fixture'),'2;1');\n\
         FILE_NAME('nested-occ.stp','1970-01-01T00:00:00',(''),(''),'WX','WX','');\n\
         FILE_SCHEMA(('{schema}'));\n\
         ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// Independently authored AP214 nested assembly:
///   ROOT_ASM (#100 rep, #106 pd)
///     |-- SUB_L (#140 nauo, #142 cdsr, T=[100,0,0], rotZ=90deg) --> SUB_ASM (#110 rep, #116 pd)
///     |-- SUB_R (#150 nauo, #152 cdsr, T=[300,0,0], identity)   --> SUB_ASM (#110 rep, #116 pd)
///   SUB_ASM
///     |-- BRACKET_A (#160 nauo, #162 cdsr, T=[10,0,0])  --> PART_BRACKET (#20 rep, #26 pd, solid #15, faces #13,#14)
///     |-- BRACKET_B (#170 nauo, #172 cdsr, T=[0,20,0])  --> PART_BRACKET (#20 rep, #26 pd, solid #15, faces #13,#14)
///
/// Definition styles on PART_BRACKET:
///   - solid #15: Blue (0.1, 0.2, 0.8) via STYLED_ITEM #207
///   - face  #13: Green (0.1, 0.7, 0.2) via STYLED_ITEM #217
///
/// Occurrence overrides:
///   - [SUB_L, BRACKET_A] solid #15 -> Red (0.9, 0.1, 0.1) via CDSR context (#142,#162)
///   - [SUB_L, BRACKET_B] face  #13 -> Yellow (0.95, 0.85, 0.1) via SRR context (#141,#171)
///   - [SUB_R, BRACKET_A] NO override (must inherit def solid Blue & def face #13 Green — zero bleed!)
///   - [SUB_R, BRACKET_B] solid #15 -> Cyan (0.0, 0.8, 0.8) AND face #13 -> Magenta (0.85, 0.1, 0.75)
fn ap214_nested_assembly_data() -> &'static str {
    "\
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));
#5=CARTESIAN_POINT('',(0.,0.,0.));
#6=DIRECTION('',(0.,0.,1.));
#7=DIRECTION('',(1.,0.,0.));
#8=AXIS2_PLACEMENT_3D('origin',#5,#6,#7);
#10=PLANE('top_p',#8);
#11=PLANE('side_p',#8);
#13=ADVANCED_FACE('face_top',(),#10,.T.);
#14=ADVANCED_FACE('face_side',(),#11,.T.);
#15=MANIFOLD_SOLID_BREP('bracket_solid',#16);
#16=CLOSED_SHELL('bracket_shell',(#13,#14));
#20=ADVANCED_BREP_SHAPE_REPRESENTATION('PART_BRACKET',(#8,#15),#4);
#21=APPLICATION_CONTEXT('automotive design');
#22=PRODUCT_CONTEXT('',#21,'mechanical');
#23=PRODUCT('PART_BRACKET','Bracket','',(#22));
#24=PRODUCT_DEFINITION_FORMATION('1','',#23);
#25=PRODUCT_DEFINITION_CONTEXT('part definition',#21,'design');
#26=PRODUCT_DEFINITION('design','',#24,#25);
#27=PRODUCT_DEFINITION_SHAPE('','',#26);
#28=SHAPE_DEFINITION_REPRESENTATION(#27,#20);
#30=CARTESIAN_POINT('',(100.,0.,0.));
#31=DIRECTION('',(0.,1.,0.));
#32=AXIS2_PLACEMENT_3D('sub_l_ax',#30,#6,#31);
#33=CARTESIAN_POINT('',(300.,0.,0.));
#34=AXIS2_PLACEMENT_3D('sub_r_ax',#33,#6,#7);
#35=CARTESIAN_POINT('',(10.,0.,0.));
#36=AXIS2_PLACEMENT_3D('brk_a_ax',#35,#6,#7);
#37=CARTESIAN_POINT('',(0.,20.,0.));
#38=AXIS2_PLACEMENT_3D('brk_b_ax',#37,#6,#7);
#100=SHAPE_REPRESENTATION('ROOT_ASM',(#8,#32,#34),#4);
#103=PRODUCT('ROOT_ASM','Root Assembly','',(#22));
#104=PRODUCT_DEFINITION_FORMATION('1','',#103);
#106=PRODUCT_DEFINITION('design','',#104,#25);
#107=PRODUCT_DEFINITION_SHAPE('','',#106);
#108=SHAPE_DEFINITION_REPRESENTATION(#107,#100);
#110=SHAPE_REPRESENTATION('SUB_ASM',(#8,#36,#38),#4);
#113=PRODUCT('SUB_ASM','Sub Assembly','',(#22));
#114=PRODUCT_DEFINITION_FORMATION('1','',#113);
#116=PRODUCT_DEFINITION('design','',#114,#25);
#117=PRODUCT_DEFINITION_SHAPE('','',#116);
#118=SHAPE_DEFINITION_REPRESENTATION(#117,#110);
#139=ITEM_DEFINED_TRANSFORMATION('','',#8,#32);
#140=NEXT_ASSEMBLY_USAGE_OCCURRENCE('SUB_L','SUB_L','',#106,#116,$);
#141=(REPRESENTATION_RELATIONSHIP('','',#110,#100) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#139) SHAPE_REPRESENTATION_RELATIONSHIP());
#143=PRODUCT_DEFINITION_SHAPE('Placement','',#140);
#142=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#141,#143);
#149=ITEM_DEFINED_TRANSFORMATION('','',#8,#34);
#150=NEXT_ASSEMBLY_USAGE_OCCURRENCE('SUB_R','SUB_R','',#106,#116,$);
#151=(REPRESENTATION_RELATIONSHIP('','',#110,#100) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#149) SHAPE_REPRESENTATION_RELATIONSHIP());
#153=PRODUCT_DEFINITION_SHAPE('Placement','',#150);
#152=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#151,#153);
#159=ITEM_DEFINED_TRANSFORMATION('','',#8,#36);
#160=NEXT_ASSEMBLY_USAGE_OCCURRENCE('BRACKET_A','BRACKET_A','',#116,#26,$);
#161=(REPRESENTATION_RELATIONSHIP('','',#20,#110) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#159) SHAPE_REPRESENTATION_RELATIONSHIP());
#163=PRODUCT_DEFINITION_SHAPE('Placement','',#160);
#162=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#161,#163);
#169=ITEM_DEFINED_TRANSFORMATION('','',#8,#38);
#170=NEXT_ASSEMBLY_USAGE_OCCURRENCE('BRACKET_B','BRACKET_B','',#116,#26,$);
#171=(REPRESENTATION_RELATIONSHIP('','',#20,#110) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#169) SHAPE_REPRESENTATION_RELATIONSHIP());
#173=PRODUCT_DEFINITION_SHAPE('Placement','',#170);
#172=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#171,#173);
#200=COLOUR_RGB('DefBlue',0.1,0.2,0.8);
#201=FILL_AREA_STYLE_COLOUR('',#200);
#202=FILL_AREA_STYLE('',(#201));
#203=SURFACE_STYLE_FILL_AREA(#202);
#204=SURFACE_SIDE_STYLE('',(#203));
#205=SURFACE_STYLE_USAGE(.BOTH.,#204);
#206=PRESENTATION_STYLE_ASSIGNMENT((#205));
#207=STYLED_ITEM('def_solid',(#206),#15);
#210=COLOUR_RGB('DefGreen',0.1,0.7,0.2);
#211=FILL_AREA_STYLE_COLOUR('',#210);
#212=FILL_AREA_STYLE('',(#211));
#213=SURFACE_STYLE_FILL_AREA(#212);
#214=SURFACE_SIDE_STYLE('',(#213));
#215=SURFACE_STYLE_USAGE(.BOTH.,#214);
#216=PRESENTATION_STYLE_ASSIGNMENT((#215));
#217=STYLED_ITEM('def_face_top',(#216),#13);
#220=COLOUR_RGB('OccRed',0.9,0.1,0.1);
#221=FILL_AREA_STYLE_COLOUR('',#220);
#222=FILL_AREA_STYLE('',(#221));
#223=SURFACE_STYLE_FILL_AREA(#222);
#224=SURFACE_SIDE_STYLE('',(#223));
#225=SURFACE_STYLE_USAGE(.BOTH.,#224);
#226=PRESENTATION_STYLE_ASSIGNMENT((#225));
#227=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('sub_l_a_solid',(#226),#15,#207,(#142,#162));
#230=COLOUR_RGB('OccYellow',0.95,0.85,0.1);
#231=FILL_AREA_STYLE_COLOUR('',#230);
#232=FILL_AREA_STYLE('',(#231));
#233=SURFACE_STYLE_FILL_AREA(#232);
#234=SURFACE_SIDE_STYLE('',(#233));
#235=SURFACE_STYLE_USAGE(.BOTH.,#234);
#236=PRESENTATION_STYLE_ASSIGNMENT((#235));
#237=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('sub_l_b_face',(#236),#13,#217,(#141,#171));
#240=COLOUR_RGB('OccCyan',0.0,0.8,0.8);
#241=FILL_AREA_STYLE_COLOUR('',#240);
#242=FILL_AREA_STYLE('',(#241));
#243=SURFACE_STYLE_FILL_AREA(#242);
#244=SURFACE_SIDE_STYLE('',(#243));
#245=SURFACE_STYLE_USAGE(.BOTH.,#244);
#246=PRESENTATION_STYLE_ASSIGNMENT((#245));
#247=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('sub_r_b_solid',(#246),#15,#207,(#152,#172));
#250=COLOUR_RGB('OccMagenta',0.85,0.1,0.75);
#251=FILL_AREA_STYLE_COLOUR('',#250);
#252=FILL_AREA_STYLE('',(#251));
#253=SURFACE_STYLE_FILL_AREA(#252);
#254=SURFACE_SIDE_STYLE('',(#253));
#255=SURFACE_STYLE_USAGE(.BOTH.,#254);
#256=PRESENTATION_STYLE_ASSIGNMENT((#255));
#257=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('sub_r_b_face',(#256),#13,#217,(#152,#172));
#260=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#207,#217,#227,#237,#247,#257),#4);"
}

#[test]
fn independent_ap214_nested_assembly_occurrence_overrides_no_bleed() {
    let file = StepFile::parse(&wrap_step(AP214, ap214_nested_assembly_data())).unwrap();
    assert_eq!(file.schema(), Schema::Ap214);
    assert!(!file.untranslated_entity_ids().contains(&227));

    let pres = file.assembly_occurrence_presentation().unwrap();
    assert_eq!(pres.schema, Schema::Ap214);
    assert_eq!(pres.root_product_definition_id, 106);
    assert_eq!(pres.instances.len(), 4);
    assert_eq!(pres.definition_styles.len(), 2);
    assert_eq!(pres.occurrence_overrides.len(), 4);

    let blue = StepColorRgb::new(0.1, 0.2, 0.8).unwrap();
    let green = StepColorRgb::new(0.1, 0.7, 0.2).unwrap();
    let red = StepColorRgb::new(0.9, 0.1, 0.1).unwrap();
    let yellow = StepColorRgb::new(0.95, 0.85, 0.1).unwrap();
    let cyan = StepColorRgb::new(0.0, 0.8, 0.8).unwrap();
    let magenta = StepColorRgb::new(0.85, 0.1, 0.75).unwrap();

    // 1. [SUB_L, BRACKET_A]: rotated 90 deg around Z at [100,0,0] + local [10,0,0] => world [100,10,0].
    let inst_la = pres.instance_by_nauo_path(&[140, 160]).unwrap();
    assert_eq!(
        inst_la.key.occurrence_identifiers,
        vec!["SUB_L", "BRACKET_A"]
    );
    assert!((inst_la.world_placement.origin[0] - 100.0).abs() <= 1e-12);
    assert!((inst_la.world_placement.origin[1] - 10.0).abs() <= 1e-12);
    assert!((inst_la.world_placement.origin[2]).abs() <= 1e-12);
    let c_la_solid = pres.resolve_solid_color(&[140, 160]).unwrap().unwrap();
    assert_eq!(c_la_solid.rgb, red);
    assert_eq!(
        c_la_solid.source,
        StepColorSource::OccurrenceSolidOverride {
            styled_item_id: 227
        }
    );
    // Face #14 (no face override, no def face style) gets instance solid override Red.
    let c_la_side = pres.resolve_face_color(&[140, 160], 14).unwrap().unwrap();
    assert_eq!(c_la_side.rgb, red);
    assert_eq!(
        c_la_side.source,
        StepColorSource::OccurrenceSolidOverride {
            styled_item_id: 227
        }
    );

    // 2. [SUB_L, BRACKET_B]: rotated 90 deg around Z at [100,0,0] + local [0,20,0] => world [80,0,0].
    let inst_lb = pres.instance_by_nauo_path(&[140, 170]).unwrap();
    assert!((inst_lb.world_placement.origin[0] - 80.0).abs() <= 1e-12);
    assert!((inst_lb.world_placement.origin[1]).abs() <= 1e-12);
    let c_lb_top = pres.resolve_face_color(&[140, 170], 13).unwrap().unwrap();
    assert_eq!(c_lb_top.rgb, yellow);
    assert_eq!(
        c_lb_top.source,
        StepColorSource::OccurrenceFaceOverride {
            styled_item_id: 237
        }
    );
    let c_lb_side = pres.resolve_face_color(&[140, 170], 14).unwrap().unwrap();
    assert_eq!(c_lb_side.rgb, blue);
    assert_eq!(
        c_lb_side.source,
        StepColorSource::DefinitionSolidStyle {
            styled_item_id: 207
        }
    );

    // 3. [SUB_R, BRACKET_A]: NO occurrence override -> inherits definition styles with ZERO bleed!
    let inst_ra = pres.instance_by_nauo_path(&[150, 160]).unwrap();
    assert!((inst_ra.world_placement.origin[0] - 310.0).abs() <= 1e-12);
    let c_ra_solid = pres.resolve_solid_color(&[150, 160]).unwrap().unwrap();
    assert_eq!(c_ra_solid.rgb, blue);
    assert_eq!(
        c_ra_solid.source,
        StepColorSource::DefinitionSolidStyle {
            styled_item_id: 207
        }
    );
    let c_ra_top = pres.resolve_face_color(&[150, 160], 13).unwrap().unwrap();
    assert_eq!(c_ra_top.rgb, green);
    assert_eq!(
        c_ra_top.source,
        StepColorSource::DefinitionFaceStyle {
            styled_item_id: 217
        }
    );

    // 4. [SUB_R, BRACKET_B]: face override Magenta beats solid override Cyan on face #13; face #14 gets Cyan.
    let c_rb_top = pres.resolve_face_color(&[150, 170], 13).unwrap().unwrap();
    assert_eq!(c_rb_top.rgb, magenta);
    assert_eq!(
        c_rb_top.source,
        StepColorSource::OccurrenceFaceOverride {
            styled_item_id: 257
        }
    );
    let c_rb_side = pres.resolve_face_color(&[150, 170], 14).unwrap().unwrap();
    assert_eq!(c_rb_side.rgb, cyan);
    assert_eq!(
        c_rb_side.source,
        StepColorSource::OccurrenceSolidOverride {
            styled_item_id: 247
        }
    );

    // Unknown NAUO path or foreign face ID must refuse.
    assert!(pres.resolve_solid_color(&[999]).is_err());
    assert!(pres.resolve_face_color(&[150, 160], 999).is_err());
}

fn rational_box_shell(dx: f64, dy: f64, dz: f64, crown: f64) -> NativeHoledTrimShell {
    let make_panel = |z0: f64, c: f64| -> Surface {
        let u = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = Axis::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut poles = Vec::with_capacity(16);
        let mut weights = Vec::with_capacity(16);
        for j in 0..4 {
            let s = j as f64 / 3.0;
            for i in 0..4 {
                let r = i as f64 / 3.0;
                let bump = r * (1.0 - r) * s * (1.0 - s) * 16.0;
                poles.push([dx * r, dy * s, z0 + c * bump]);
                weights.push(1.0 + 0.2 * bump);
            }
        }
        Surface::new(u, v, poles, weights).unwrap()
    };
    let lower = make_panel(0.0, 0.5 * crown);
    let upper = make_panel(dz, crown);
    let u_ax = lower.axes().0.clone();
    let v_ax = lower.axes().1.clone();
    let uv_seg = |a: [f64; 2], b: [f64; 2]| {
        let ax = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        UvCurve::new(ax, vec![a, b], vec![1.0, 1.0]).unwrap()
    };
    let row = |s: &Surface, j: usize| (0..4).map(|i| s.poles()[j * 4 + i]).collect::<Vec<_>>();
    let col = |s: &Surface, i: usize| (0..4).map(|j| s.poles()[j * 4 + i]).collect::<Vec<_>>();
    let wall = |ax: Axis, b: Vec<[f64; 3]>, t: Vec<[f64; 3]>| {
        let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut p = Vec::with_capacity(8);
        p.extend(b);
        p.extend(t);
        Surface::new(ax, v, p, vec![1.0; 8]).unwrap()
    };
    let mk = |id: u64, s: Surface, reversed: bool, arcs: [(u64, [u64; 2]); 4]| NativeSewFace {
        id,
        region: FreeTrimRegion::new(
            s,
            vec![
                uv_seg([0.0, 0.0], [1.0, 0.0]),
                uv_seg([1.0, 0.0], [1.0, 1.0]),
                uv_seg([1.0, 1.0], [0.0, 1.0]),
                uv_seg([0.0, 1.0], [0.0, 0.0]),
            ],
            vec![],
        )
        .unwrap(),
        reversed,
        arcs: arcs
            .into_iter()
            .map(|(edge_id, vertices)| NativeSewArc { edge_id, vertices })
            .collect(),
    };
    let faces = vec![
        mk(
            1,
            lower.clone(),
            true,
            [(1, [1, 2]), (2, [2, 3]), (3, [3, 4]), (4, [4, 1])],
        ),
        mk(
            2,
            upper.clone(),
            false,
            [(5, [5, 6]), (6, [6, 7]), (7, [7, 8]), (8, [8, 5])],
        ),
        mk(
            3,
            wall(u_ax.clone(), row(&lower, 0), row(&upper, 0)),
            false,
            [(1, [1, 2]), (10, [2, 6]), (5, [6, 5]), (9, [5, 1])],
        ),
        mk(
            4,
            wall(v_ax.clone(), col(&lower, 3), col(&upper, 3)),
            false,
            [(2, [2, 3]), (11, [3, 7]), (6, [7, 6]), (10, [6, 2])],
        ),
        mk(
            5,
            wall(u_ax, row(&lower, 3), row(&upper, 3)),
            true,
            [(3, [4, 3]), (11, [3, 7]), (7, [7, 8]), (12, [8, 4])],
        ),
        mk(
            6,
            wall(v_ax, col(&lower, 0), col(&upper, 0)),
            true,
            [(4, [1, 4]), (12, [4, 8]), (8, [8, 5]), (9, [5, 1])],
        ),
    ];
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}

#[test]
fn export_and_reread_styled_rigid_nested_edited_assembly() {
    let panel = rational_box_shell(60.0, 40.0, 12.0, 3.0);
    let trim = rational_box_shell(30.0, 20.0, 8.0, 1.5);

    let parts = [
        EditedProductSpec {
            identifier: "PART_PANEL",
            name: "Curved Panel",
            revision: "A",
            shell: &panel,
        },
        EditedProductSpec {
            identifier: "PART_TRIM",
            name: "Trim Cap",
            revision: "A",
            shell: &trim,
        },
    ];
    let assemblies = [
        AssemblyDefinitionSpec {
            identifier: "ASM_ROOT",
            name: "Root Assembly",
            revision: "1",
        },
        AssemblyDefinitionSpec {
            identifier: "ASM_MODULE",
            name: "Reusable Module",
            revision: "1",
        },
    ];
    let p_mod_l = RigidAssemblyPlacement::from_axis_angle(
        [100.0, 20.0, 0.0],
        [0.0, 0.0, 1.0],
        std::f64::consts::FRAC_PI_6,
    )
    .unwrap();
    let p_mod_r = RigidAssemblyPlacement::from_axis_angle(
        [250.0, -30.0, 15.0],
        [0.0, 1.0, 0.0],
        std::f64::consts::FRAC_PI_4,
    )
    .unwrap();
    let p_inst_a =
        RigidAssemblyPlacement::from_axis_angle([10.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.0).unwrap();
    let p_inst_b =
        RigidAssemblyPlacement::from_axis_angle([0.0, 50.0, 0.0], [0.0, 0.0, 1.0], 0.0).unwrap();
    let p_trim =
        RigidAssemblyPlacement::from_axis_angle([0.0, 0.0, 40.0], [1.0, 0.0, 0.0], 0.2).unwrap();

    let occurrences = [
        NestedOccurrenceSpec {
            identifier: "MOD_L",
            parent: 0,
            target: AssemblyTarget::Assembly(1),
            placement: p_mod_l,
        },
        NestedOccurrenceSpec {
            identifier: "MOD_R",
            parent: 0,
            target: AssemblyTarget::Assembly(1),
            placement: p_mod_r,
        },
        NestedOccurrenceSpec {
            identifier: "PANEL_A",
            parent: 1,
            target: AssemblyTarget::Part(0),
            placement: p_inst_a,
        },
        NestedOccurrenceSpec {
            identifier: "PANEL_B",
            parent: 1,
            target: AssemblyTarget::Part(0),
            placement: p_inst_b,
        },
        NestedOccurrenceSpec {
            identifier: "TRIM_TOP",
            parent: 0,
            target: AssemblyTarget::Part(1),
            placement: p_trim,
        },
    ];

    let silver = StepColorRgb::new(0.72, 0.74, 0.78).unwrap();
    let primer = StepColorRgb::new(0.20, 0.22, 0.25).unwrap();
    let accent_red = StepColorRgb::new(0.88, 0.12, 0.14).unwrap();
    let accent_blue = StepColorRgb::new(0.10, 0.35, 0.90).unwrap();
    let dark_grey = StepColorRgb::new(0.30, 0.30, 0.32).unwrap();

    let panel_face_styles = [FaceColorSpec {
        native_face_id: 2,
        color_name: "DefPrimer",
        rgb: primer,
        side: StepSurfaceSide::Both,
    }];
    let part_styles = [
        PartDefinitionStyleSpec {
            part_index: 0,
            solid_color_name: "BodySilver",
            solid_color: silver,
            solid_side: StepSurfaceSide::Both,
            face_colors: &panel_face_styles,
        },
        PartDefinitionStyleSpec {
            part_index: 1,
            solid_color_name: "TrimGrey",
            solid_color: dark_grey,
            solid_side: StepSurfaceSide::Both,
            face_colors: &[],
        },
    ];
    let occ_overrides = [
        OccurrenceOverrideSpec {
            occurrence_path: &["MOD_L", "PANEL_A"],
            target: OccurrenceOverrideTarget::Solid,
            color_name: "LeftRed",
            rgb: accent_red,
            side: StepSurfaceSide::Both,
        },
        OccurrenceOverrideSpec {
            occurrence_path: &["MOD_R", "PANEL_A"],
            target: OccurrenceOverrideTarget::NativeFace(2),
            color_name: "RightBlueSkin",
            rgb: accent_blue,
            side: StepSurfaceSide::Both,
        },
    ];
    let style = StyledRigidAssemblySpec {
        part_styles: &part_styles,
        occurrence_overrides: &occ_overrides,
    };

    let exported =
        export_styled_rigid_nested_edited_assembly(&parts, &assemblies, &occurrences, &style)
            .unwrap();
    if let Some(dir) = std::env::var_os("WX_OCCURRENCE_EVIDENCE") {
        let dir = std::path::PathBuf::from(dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("styled.step"), &exported.text).unwrap();
        let plain =
            witness_x::step::export_rigid_nested_edited_assembly(&parts, &assemblies, &occurrences)
                .unwrap();
        std::fs::write(dir.join("unstyled.step"), plain).unwrap();
    }
    assert_eq!(exported.definition_styled_item_ids.len(), 3);
    assert_eq!(exported.occurrence_override_ids.len(), 2);

    let parsed = StepFile::parse(&exported.text).unwrap();
    let pres = parsed.assembly_occurrence_presentation().unwrap();
    assert_eq!(pres.instances.len(), 5);
    assert_eq!(pres.occurrence_overrides.len(), 2);

    // Verify exact color resolution & zero bleed across all 4 PANEL instances.
    let mod_l_a = pres.instance_by_identifiers(&["MOD_L", "PANEL_A"]).unwrap();
    let mod_r_a = pres.instance_by_identifiers(&["MOD_R", "PANEL_A"]).unwrap();
    let mod_l_b = pres.instance_by_identifiers(&["MOD_L", "PANEL_B"]).unwrap();

    // [MOD_L, PANEL_A] solid overridden to accent_red
    assert_eq!(
        pres.resolve_solid_color(&mod_l_a.key.nauo_ids)
            .unwrap()
            .unwrap()
            .rgb,
        accent_red
    );
    assert_eq!(
        pres.resolve_face_color(&mod_l_a.key.nauo_ids, mod_l_a.face_ids[1])
            .unwrap()
            .unwrap()
            .rgb,
        primer
    );
    // [MOD_R, PANEL_A] solid stays silver, face #2 (index 1) overridden to accent_blue
    assert_eq!(
        pres.resolve_solid_color(&mod_r_a.key.nauo_ids)
            .unwrap()
            .unwrap()
            .rgb,
        silver
    );
    let step_face_2 = mod_r_a.face_ids[1];
    assert_eq!(
        pres.resolve_face_color(&mod_r_a.key.nauo_ids, step_face_2)
            .unwrap()
            .unwrap()
            .rgb,
        accent_blue
    );
    // [MOD_L, PANEL_B] unaffected: inherits definition silver & primer
    assert_eq!(
        pres.resolve_solid_color(&mod_l_b.key.nauo_ids)
            .unwrap()
            .unwrap()
            .rgb,
        silver
    );
    assert_eq!(
        pres.resolve_face_color(&mod_l_b.key.nauo_ids, step_face_2)
            .unwrap()
            .unwrap()
            .rgb,
        primer
    );

    // Exact native geometry & topology preserved on the shared part solid.
    let imported_panel = parsed.edited_native_shell(mod_l_a.solid_id).unwrap();
    assert_eq!(imported_panel.faces().len(), panel.faces().len());
    assert_eq!(imported_panel.edges().len(), panel.edges().len());
    assert_eq!(imported_panel.vertex_count(), panel.vertex_count());
    let m0 = measure_shell(&panel).unwrap();
    let m1 = measure_shell(&imported_panel).unwrap();
    assert!((m0.volume_mm3 - m1.volume_mm3).abs() <= 1e-6);
    assert!((m0.area_mm2 - m1.area_mm2).abs() <= 1e-6);
}

#[test]
fn strict_refusals_for_cycles_broken_paths_wrong_owner_and_conflicts() {
    let base = ap214_nested_assembly_data();

    // 1. AP203 ed1 carrying occurrence presentation -> UnsupportedSchema.
    let ap203 = StepFile::parse(&wrap_step(AP203_ED1, base)).unwrap();
    assert_eq!(
        ap203.assembly_occurrence_presentation(),
        Err(StepError::UnsupportedSchema)
    );

    // 2. Broken / non-contiguous style_context (missing parent SUB_L, only leaf #162) -> InvalidEntity(227).
    let broken_path = base.replace("(#142,#162)", "(#162)");
    assert_ne!(base, broken_path);
    let f = StepFile::parse(&wrap_step(AP214, &broken_path)).unwrap();
    assert_eq!(
        f.assembly_occurrence_presentation(),
        Err(StepError::InvalidEntity(227))
    );

    // 3. Conflicting duplicate override on exact same (nauo_path, target, side) -> InvalidEntity.
    let dup = format!(
        "{base}\n#258=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('dup',(#226),#15,#207,(#142,#162));"
    )
    .replace(
        "(#207,#217,#227,#237,#247,#257)",
        "(#207,#217,#227,#237,#247,#257,#258)",
    );
    let f = StepFile::parse(&wrap_step(AP214, &dup)).unwrap();
    assert_eq!(
        f.assembly_occurrence_presentation(),
        Err(StepError::InvalidEntity(258))
    );

    // 4. Orphan CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM outside presentation rep -> InvalidEntity.
    let orphan = base.replace(
        "(#207,#217,#227,#237,#247,#257)",
        "(#207,#217,#237,#247,#257)",
    );
    let f = StepFile::parse(&wrap_step(AP214, &orphan)).unwrap();
    assert_eq!(
        f.assembly_occurrence_presentation(),
        Err(StepError::InvalidEntity(227))
    );

    // 5. Occurrence DAG cycle (SUB_ASM -> ROOT_ASM) -> CyclicReference.
    let cycle = base.replace(
        "#160=NEXT_ASSEMBLY_USAGE_OCCURRENCE('BRACKET_A','BRACKET_A','',#116,#26,$);",
        "#160=NEXT_ASSEMBLY_USAGE_OCCURRENCE('CYCLE_BACK','CYCLE_BACK','',#116,#106,$);",
    )
    .replace(
        "#161=(REPRESENTATION_RELATIONSHIP('','',#20,#110) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#159) SHAPE_REPRESENTATION_RELATIONSHIP());",
        "#161=(REPRESENTATION_RELATIONSHIP('','',#100,#110) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#159) SHAPE_REPRESENTATION_RELATIONSHIP());",
    );
    let f = StepFile::parse(&wrap_step(AP214, &cycle)).unwrap();
    assert!(matches!(
        f.assembly_occurrence_presentation(),
        Err(StepError::CyclicReference(_))
    ));
}
