use witness_x::{
    orthogonal::{Box3, OrthogonalSolid},
    step::{export_box, LegacyFormationSource, Schema, StepFile},
};

fn fixture(ap203: bool) -> (String, u64) {
    let seed = OrthogonalSolid::from_boxes(&[Box3::new([0.; 3], [1., 2., 3.]).unwrap()]).unwrap();
    let mut text = export_box(&seed).unwrap();
    let parsed = StepFile::parse(&text).unwrap();
    let solid_id = parsed.solid_ids()[0];
    let rep_id = solid_id + 1;
    let (schema, protocol, year, context, formation) = if ap203 {
        (
            "CONFIG_CONTROL_DESIGN",
            "config_control_design",
            1994,
            "MECHANICAL_CONTEXT",
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('R7','revision',#1004,.MADE.)",
        )
    } else {
        (
            "AUTOMOTIVE_DESIGN",
            "automotive_design",
            2003,
            "PRODUCT_CONTEXT",
            "PRODUCT_DEFINITION_FORMATION('R7','revision',#1004)",
        )
    };
    text = text.replace("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF", schema);
    // Actual STEP complex subtype form of conversion based inch.
    text = text.replace(
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))",
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#1012,#2,#3)) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#1013))",
    );
    let records = format!(
        "#1001=APPLICATION_CONTEXT('mechanical design');\n         #1002=APPLICATION_PROTOCOL_DEFINITION('international standard','{protocol}',{year},#1001);\n         #1003={context}('part',#1001,'mechanical');\n         #1004=PRODUCT('BODY-01','Body Panel','source example',(#1003));\n         #1005={formation};\n         #1006=PRODUCT_DEFINITION_CONTEXT('part definition',#1001,'design');\n         #1007=PRODUCT_DEFINITION('design','',#1005,#1006);\n         #1008=PRODUCT_DEFINITION_SHAPE('','',#1007);\n         #1009=SHAPE_DEFINITION_REPRESENTATION(#1008,#{rep_id});\n         #1010=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n         #1011=(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1));\n         #1012=(CONVERSION_BASED_UNIT('INCH',#1011) LENGTH_UNIT() NAMED_UNIT(#1010));\n         #1013=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00001),#1012,'distance_accuracy_value','');\n"
    );
    text = text.replace(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{records}ENDSEC;\nEND-ISO-10303-21;"),
    );
    (text, solid_id)
}

#[test]
fn legacy_product_resolves_real_native_solid_and_unit_source() {
    for ap203 in [true, false] {
        let (text, solid_id) = fixture(ap203);
        let f = StepFile::parse(&text).unwrap();
        let r = f.legacy_product_brep(1009).unwrap();
        assert_eq!(r.schema, if ap203 { Schema::Ap203 } else { Schema::Ap214 });
        assert_eq!(
            (
                r.link_id,
                r.product_id,
                r.formation_id,
                r.product_definition_id,
                r.product_definition_shape_id,
                r.representation_id,
                r.context_id,
                r.length_unit_id,
                r.solid_id,
                r.protocol_id,
                r.application_context_id
            ),
            (
                1009,
                1004,
                1005,
                1007,
                1008,
                solid_id + 1,
                4,
                1012,
                solid_id,
                1002,
                1001
            )
        );
        assert_eq!(
            (
                r.product_identifier.as_str(),
                r.product_name.as_str(),
                r.revision.as_str()
            ),
            ("BODY-01", "Body Panel", "R7")
        );
        assert_eq!(
            r.formation_source,
            if ap203 {
                Some(LegacyFormationSource::Made)
            } else {
                None
            }
        );
        assert_eq!(r.length_scale_mm, 25.4);
        assert!((r.uncertainty_mm.unwrap() - 0.000254).abs() < 1e-15);
        let b = r.solid.bounds().unwrap();
        assert_eq!(b.min(), [0.; 3]);
        assert_eq!(b.max(), [25.4, 50.8, 3. * 25.4]);
        assert!((r.solid.volume_mm3() - 6. * 25.4_f64.powi(3)).abs() < 1e-9);
        assert_eq!(r.solid.body_count(), 1);
        assert_eq!(r.solid.shell_count(), 1);
        assert_eq!(r.face_ids.len(), 6);
        assert_eq!(r.edge_ids.len(), 12);
        assert_eq!(r.vertex_ids.len(), 8);
    }
}

#[test]
fn legacy_product_refuses_misdirected_or_ambiguous_chain_and_bad_units() {
    let (text, _) = fixture(true);
    for (original, changed) in [
        ("'config_control_design',1994", "'automotive_design',2003"),
        (".MADE.", ".UNKNOWN."),
        (
            "PRODUCT_DEFINITION_SHAPE('','',#1007)",
            "PRODUCT_DEFINITION_SHAPE('','',#1004)",
        ),
        (
            "GEOMETRIC_REPRESENTATION_CONTEXT(3)",
            "GEOMETRIC_REPRESENTATION_CONTEXT(2)",
        ),
        (
            "LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT",
            "PLANE_ANGLE_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT",
        ),
        (
            "CONFIG_CONTROL_DESIGN",
            "AP203_CONFIGURATION_CONTROLLED_3D_DESIGN_OF_MECHANICAL_PARTS_AND_ASSEMBLIES_MIM_LF",
        ),
        ("LENGTH_MEASURE(25.4),#1", "LENGTH_MEASURE(25.4),#1012"),
        (
            "DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)",
            "DIMENSIONAL_EXPONENTS(0.,1.,0.,0.,0.,0.,0.)",
        ),
    ] {
        let bad = text.replace(original, changed);
        assert_ne!(bad, text);
        assert!(
            StepFile::parse(&bad)
                .unwrap()
                .legacy_product_brep(1009)
                .is_err(),
            "{changed}"
        );
    }
    let ambiguous=text.replace("#1003=MECHANICAL_CONTEXT", "#1014=APPLICATION_PROTOCOL_DEFINITION('international standard','config_control_design',1994,#1001);\n#1003=MECHANICAL_CONTEXT");
    assert!(StepFile::parse(&ambiguous)
        .unwrap()
        .legacy_product_brep(1009)
        .is_err());
}
