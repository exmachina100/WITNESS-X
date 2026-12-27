use witness_x::nurbs::{Axis, Surface};
use witness_x::step::{export_surface, Schema, StepError, StepFile, Value};

const AP242: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";
fn file(schema: &str, data: &str) -> String {
    format!("ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('{schema}'));ENDSEC;DATA;{data}ENDSEC;END-ISO-10303-21;")
}
const UNITS:&str="#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));";
fn mm(data: &str) -> StepFile {
    StepFile::parse(&file(AP242, &format!("{UNITS}{data}"))).unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8, "{a} != {b}");
}
#[test]
fn strict_part21_envelope() {
    let f = file(AP242, "");
    assert!(StepFile::parse(&f).is_ok());
    assert!(StepFile::parse(&f.replace("END-ISO-10303-21;", "")).is_err());
    assert!(StepFile::parse(&(f + "DATA;ENDSEC;")).is_err());
}
#[test]
fn comments_and_whitespace() {
    let f = file(
        AP242,
        "/* #999=FAKE(); */\n #4 = CARTESIAN_POINT ( '', (1.,2.,3.) ) ;",
    );
    let d = StepFile::parse(&f).unwrap();
    assert_eq!(d.entity(4).unwrap().components[0].name, "CARTESIAN_POINT");
    assert!(StepFile::parse(&f.replace("*/", "")).is_err());
}
#[test]
fn doubled_apostrophe_strings() {
    let d = mm("#3=CARTESIAN_POINT('designer''s point',(1.,2.,3.));");
    assert_eq!(
        d.entity(3).unwrap().components[0].args[0],
        Value::Text("designer's point".into())
    );
}
#[test]
fn numeric_and_typed_value_grammar() {
    let d = mm("#3=TEST_ENTITY(-2,+3,1.E-3,-.5,.T.,$,* ,LENGTH_MEASURE(2.5));");
    let a = &d.entity(3).unwrap().components[0].args;
    assert_eq!(a[0], Value::Integer(-2));
    assert_eq!(a[1], Value::Integer(3));
    assert_eq!(a[2], Value::Real(0.001));
    assert_eq!(a[3], Value::Real(-0.5));
    assert_eq!(a[4], Value::Enum("T".into()));
    assert_eq!(a[5], Value::Omitted);
    assert_eq!(a[6], Value::Derived);
    assert!(
        matches!(&a[7],Value::Typed(n,v) if n=="LENGTH_MEASURE" && v.as_slice()==[Value::Real(2.5)])
    );
    assert!(StepFile::parse(&file(AP242, "#3=BAD(1.E999);")).is_err());
}
#[test]
fn nested_values_and_limits() {
    let d = mm("#3=TEST_ENTITY(((1,2),(3,4)));");
    assert!(matches!(&d.entity(3).unwrap().components[0].args[0],Value::List(x) if x.len()==2));
    let s = format!("#3=TEST_ENTITY({}0{});", "(".repeat(40), ")".repeat(40));
    assert!(matches!(
        StepFile::parse(&file(AP242, &s)),
        Err(StepError::Limit)
    ));
}
#[test]
fn duplicate_records_and_components() {
    assert!(matches!(
        StepFile::parse(&file(AP242, "#3=A();#3=B();")),
        Err(StepError::DuplicateId(3))
    ));
    assert!(StepFile::parse(&file(AP242, "#3=(A() A());")).is_err());
    let d = mm("#3=(A() B(1));");
    assert_eq!(d.entity(3).unwrap().components.len(), 2);
}
#[test]
fn reference_integrity_and_cycles() {
    assert!(matches!(
        StepFile::parse(&file(AP242, "#3=A(#9);")),
        Err(StepError::MissingReference(9))
    ));
    let d = mm("#3=A(#4);#4=B(#3);");
    assert!(matches!(
        d.validate_dependencies(3),
        Err(StepError::CyclicReference(_))
    ));
    let d = mm("#3=A(#4,#4);#4=B();");
    assert!(d.validate_dependencies(3).is_ok());
}
#[test]
fn ap242_edition_schema() {
    let d = StepFile::parse(&file(&format!("{AP242} {{ 1 0 10303 442 3 1 4 }}"), "")).unwrap();
    assert_eq!(d.schema(), Schema::Ap242);
}
#[test]
fn ap203_ap214_and_unknown_schema() {
    for (s, expected) in [
        ("CONFIG_CONTROL_DESIGN", Schema::Ap203),
        ("AUTOMOTIVE_DESIGN", Schema::Ap214),
    ] {
        assert_eq!(StepFile::parse(&file(s, "")).unwrap().schema(), expected);
    }
    assert!(matches!(
        StepFile::parse(&file("UNSUPPORTED", "")),
        Err(StepError::UnsupportedSchema)
    ));
}
#[test]
fn unsupported_entity_inventory() {
    let d=mm("#3=ADVANCED_FACE('',(),#4,.T.);#4=PLANE('',#5);#5=AXIS2_PLACEMENT_3D('',#6,$,$);#6=CARTESIAN_POINT('',(0.,0.,0.));");
    assert!(!d.untranslated_entity_ids().contains(&3));
    assert!(d.advanced_face(3).is_err());
    assert!(!d.untranslated_entity_ids().contains(&4));
    assert!(d.analytic_surface(4).is_ok());
    assert!(!d.untranslated_entity_ids().contains(&6));
    assert!(matches!(d.surface(3), Err(StepError::UnsupportedEntity(3))));
}
#[test]
fn explicit_si_length_unit() {
    assert_eq!(mm("").length_scale_mm().unwrap(), 1.0);
    for (prefix, expected) in [("$", 1000.0), (".CENTI.", 10.0), (".MICRO.", 0.001)] {
        let d = StepFile::parse(&file(AP242, &UNITS.replace(".MILLI.", prefix))).unwrap();
        close(d.length_scale_mm().unwrap(), expected);
    }
}
#[test]
fn conversion_based_length_unit() {
    let data="#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);#3=(CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#7));#4=(GLOBAL_UNIT_ASSIGNED_CONTEXT((#3)) REPRESENTATION_CONTEXT('',''));#5=CARTESIAN_POINT('',(1.,2.,3.));#7=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);";
    let d = StepFile::parse(&file(AP242, data)).unwrap();
    close(d.length_scale_mm().unwrap(), 25.4);
    close(d.point(5).unwrap()[1], 50.8);
    let bad = data.replace("LENGTH_MEASURE(25.4),#1", "LENGTH_MEASURE(25.4),#3");
    assert!(StepFile::parse(&file(AP242, &bad))
        .unwrap()
        .length_scale_mm()
        .is_err());
}
#[test]
fn uncertainty_and_ambiguous_units() {
    let d=mm("#3=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.001),#1,'distance_accuracy_value','');#4=(GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#3)) REPRESENTATION_CONTEXT('',''));");
    assert_eq!(d.uncertainty_mm().unwrap(), Some(0.001));
    let missing = StepFile::parse(&file(AP242, "#3=CARTESIAN_POINT('',(1.,2.,3.));")).unwrap();
    assert!(missing.point(3).is_err());
    let d=mm("#3=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.));#4=GLOBAL_UNIT_ASSIGNED_CONTEXT((#3));");
    assert!(matches!(
        d.length_scale_mm(),
        Err(StepError::AmbiguousUnits)
    ));
}
#[test]
fn points_are_native_mm() {
    let d = mm("#3=CARTESIAN_POINT('',(1.5,-2.,3.));#4=CARTESIAN_POINT('',(1.,2.));");
    assert_eq!(d.point(3).unwrap(), [1.5, -2.0, 3.0]);
    assert!(d.point(4).is_err());
}
#[test]
fn placement_orthonormal_axes() {
    let d=mm("#3=CARTESIAN_POINT('',(1.,2.,3.));#4=DIRECTION('',(0.,0.,2.));#5=DIRECTION('',(2.,2.,1.));#6=AXIS2_PLACEMENT_3D('',#3,#4,#5);#7=AXIS2_PLACEMENT_3D('',#3,#4,#4);");
    let p = d.placement(6).unwrap();
    let q = p.transform([1., 0., 0.]).unwrap();
    close(q[0], 1.0 + std::f64::consts::FRAC_1_SQRT_2);
    close(q[1], 2.0 + std::f64::consts::FRAC_1_SQRT_2);
    close(q[2], 3.0);
    assert!(d.placement(7).is_err());
}
#[test]
fn polynomial_curve_native_knots() {
    let d=mm("#3=CARTESIAN_POINT('',(0.,0.,0.));#4=CARTESIAN_POINT('',(10.,0.,0.));#5=B_SPLINE_CURVE_WITH_KNOTS('',1,(#3,#4),.UNSPECIFIED.,.F.,.F.,(2,2),(2.,4.),.UNSPECIFIED.);");
    let c = d.curve(5).unwrap();
    assert_eq!(c.axis().domain(), [2., 4.]);
    close(c.jet(3.).unwrap()[0][0], 5.);
    close(c.jet(3.).unwrap()[1][0], 5.);
}
#[test]
fn rational_curve_analytic_circle() {
    let d=mm("#3=CARTESIAN_POINT('',(10.,0.,0.));#4=CARTESIAN_POINT('',(10.,10.,0.));#5=CARTESIAN_POINT('',(0.,10.,0.));#6=(BOUNDED_CURVE() B_SPLINE_CURVE(2,(#3,#4,#5),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.)) REPRESENTATION_ITEM(''));");
    let c = d.curve(6).unwrap();
    for t in [0., 0.25, 0.5, 0.75, 1.] {
        let p = c.jet(t).unwrap()[0];
        close(p[0].hypot(p[1]), 10.);
    }
}
#[test]
fn surface_uv_transpose_and_rational_weights() {
    let points="#3=CARTESIAN_POINT('',(0.,0.,0.));#4=CARTESIAN_POINT('',(0.,5.,0.));#5=CARTESIAN_POINT('',(10.,0.,0.));#6=CARTESIAN_POINT('',(10.,5.,2.));";
    let data=format!("{points}#7=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#3,#4),(#5,#6)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(2.,4.),(-3.,5.),.UNSPECIFIED.);#8=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#3,#4),(#5,#6)),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(2.,4.),(-3.,5.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((0.5,0.5),(1.,1.))) REPRESENTATION_ITEM('') SURFACE());");
    let d = mm(&data);
    let a = d.surface(7).unwrap();
    let b = d.surface(8).unwrap();
    assert_eq!(
        a.poles(),
        &[[0., 0., 0.], [10., 0., 0.], [0., 5., 0.], [10., 5., 2.]]
    );
    assert_eq!(b.weights(), &[0.5, 1., 0.5, 1.]);
    close(a.jet(3., 1.).unwrap()[0][0][0], 5.);
    close(b.jet(3., 1.).unwrap()[0][0][0], 20. / 3.);
}
#[test]
fn deterministic_surface_geometry_roundtrip() {
    let u = Axis::new(2, vec![2., 2., 2., 3., 4., 4., 4.]).unwrap();
    let v = Axis::new(1, vec![-3., -3., 5., 5.]).unwrap();
    let s = Surface::new(
        u,
        v,
        (0..8)
            .map(|i| [(i % 4) as f64, (i / 4) as f64, (i * i) as f64 * 0.1])
            .collect(),
        (0..8).map(|i| 1. + i as f64 * 0.1).collect(),
    )
    .unwrap();
    let a = export_surface(&s);
    assert_eq!(a, export_surface(&s));
    let d = StepFile::parse(&a).unwrap();
    let ids = d.surface_ids();
    assert_eq!(ids.len(), 1);
    let t = d.surface(ids[0]).unwrap();
    assert_eq!(s, t);
    assert_eq!(s.jet(2.5, 0.).unwrap(), t.jet(2.5, 0.).unwrap());
}
#[test]
fn malformed_geometry_rejected() {
    let d=mm("#3=CARTESIAN_POINT('',(0.,0.,0.));#4=CARTESIAN_POINT('',(10.,0.,0.));#5=B_SPLINE_CURVE_WITH_KNOTS('',1,(#3,#4),.UNSPECIFIED.,.F.,.F.,(2,1),(0.,1.),.UNSPECIFIED.);#6=B_SPLINE_CURVE_WITH_KNOTS('',1,(#3,#4),.UNSPECIFIED.,.T.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);");
    assert!(d.curve(5).is_err());
    assert!(d.curve(6).is_err());
}

#[test]
fn reject_wrong_conversion_dimensions() {
    let data = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);#3=(CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#7));#4=GLOBAL_UNIT_ASSIGNED_CONTEXT((#3));#7=DIMENSIONAL_EXPONENTS(0.,1.,0.,0.,0.,0.,0.);";
    assert!(StepFile::parse(&file(AP242, data))
        .unwrap()
        .length_scale_mm()
        .is_err());
}

#[test]
fn reject_numeric_underflow_and_integer_precision_loss() {
    assert!(StepFile::parse(&file(AP242, "#3=A(1.E-999);")).is_err());
    let d = mm("#3=CARTESIAN_POINT('',(9007199254740993,0.,0.));");
    assert!(d.point(3).is_err());
}

#[test]
fn export_unknown_closure_without_guessing() {
    let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let s = Surface::new(
        axis.clone(),
        axis,
        vec![[0., 0., 0.], [0., 0., 0.], [0., 1., 0.], [0., 1., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let data = export_surface(&s);
    assert!(data.contains(".UNSPECIFIED.,.U.,.U.,.U."));
    let parsed = StepFile::parse(&data).unwrap();
    assert_eq!(parsed.surface(parsed.surface_ids()[0]).unwrap(), s);
}
