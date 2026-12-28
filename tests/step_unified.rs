use witness_x::{
    step::{StepError, StepFile},
    step_compat,
};

const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const SUPPORT: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=CARTESIAN_POINT('',(0.e0,0.,0.));#4=CARTESIAN_POINT('',(10.,0.,0.));#5=CARTESIAN_POINT('',(0.,10.,0.));#6=CARTESIAN_POINT('',(10.,10.,1.));#7=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#3,#5),(#4,#6)),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((2.,4.),(6.,8.))) REPRESENTATION_ITEM('') SURFACE());";
fn document(data: &str) -> String {
    format!("{HEADER}{data}ENDSEC;END-ISO-10303-21;")
}

#[test]
fn canonical_parser_reads_existing_lowercase_exponents_without_underflow() {
    let encoded = document(SUPPORT);
    let d = StepFile::parse(&encoded).unwrap();
    assert_eq!(d.point(3).unwrap(), [0.; 3]);
    assert!(StepFile::parse(&encoded.replace("0.e0", "1.e-999")).is_err());
    assert!(StepFile::parse(&encoded.replace("0.e0", "1.e999")).is_err());
    assert!(step_compat::StepFile::parse(&encoded.replace("0.e0", "1.e-999")).is_err());
}

#[test]
fn strict_geometry_uses_same_record_storage_and_preserves_weight_scale() {
    let encoded = document(SUPPORT);
    let d = StepFile::parse(&encoded).unwrap();
    let strict = d.strict_profile().unwrap();
    assert!(std::ptr::eq(
        d.entity(7).unwrap(),
        strict.entity(7).unwrap()
    ));
    assert_eq!(d.raw_surface_weights(7).unwrap(), vec![2., 6., 4., 8.]);
    let exported = d.export_source_surface(7).unwrap();
    let round = StepFile::parse(&exported).unwrap();
    assert_eq!(
        round.raw_surface_weights(round.surface_ids()[0]).unwrap(),
        d.raw_surface_weights(7).unwrap()
    );
    assert_eq!(d.surface(7).unwrap(), strict.surface(7).unwrap());
}

#[test]
fn strict_geometry_still_rejects_unknown_flags() {
    let encoded = document(SUPPORT).replace(".F.,.F.,.F.", ".U.,.U.,.U.");
    let canonical = StepFile::parse(&encoded).unwrap();
    assert!(canonical.surface(7).is_ok());
    assert_eq!(
        canonical.strict_surface(7),
        Err(StepError::UnsupportedEntity(7))
    );
}

#[test]
fn shared_parser_preserves_strict_file_limit() {
    let mut encoded = document(SUPPORT);
    encoded.push_str(&" ".repeat(8 * 1024 * 1024));
    let d = StepFile::parse(&encoded).unwrap();
    assert!(matches!(d.strict_profile(), Err(StepError::Limit)));
    assert!(matches!(
        step_compat::StepFile::parse(&encoded),
        Err(step_compat::StepError::Limit)
    ));
}

#[test]
fn shared_parser_preserves_strict_header_order() {
    let encoded = document(SUPPORT).replace(
        "FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');",
        "FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_DESCRIPTION(('fixture'),'2;1');",
    );
    let d = StepFile::parse(&encoded).unwrap();
    assert!(matches!(d.strict_profile(), Err(StepError::Syntax(_))));
    assert!(step_compat::StepFile::parse(&encoded).is_err());
}
