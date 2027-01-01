use witness_x::step::{ExternalAnalyticSolidKind, StepFile};

const MULTI: &str = include_str!(
    "../fixtures/external_analytic_actual/countersunk_review/tilted_ap214_mm_multi_top_bottom.stp"
);
const BOTTOM: &str = include_str!(
    "../fixtures/external_analytic_actual/countersunk_review/tilted_ap242_mm_bottom_non45.stp"
);
const INCH: &str = include_str!(
    "../fixtures/external_analytic_actual/countersunk_review/tilted_ap242_inch_non45_top.stp"
);
const SPLIT: &str = include_str!("../fixtures/external_analytic_actual/countersunk_review/unsupported_original_split_transition_ring.stp");

#[test]
fn actual_provider_periodic_cap_rational_pcurves() {
    for (step, v, area, genus, scale) in [
        (MULTI, 116194.74589833939, 19182.24510527417, 2, 1.0),
        (BOTTOM, 106116.54890891947, 16763.805268652835, 1, 1.0),
        (INCH, 159511.87470380616, 21983.818676909854, 1, 25.4),
    ] {
        let f = StepFile::parse(step).unwrap();
        let s = f.external_analytic_solid(f.solid_ids()[0]).unwrap();
        assert_eq!(
            s.report().kind,
            ExternalAnalyticSolidKind::PlanarCountersunkPrism
        );
        assert_eq!(s.report().length_scale_mm, scale);
        assert!((s.report().volume_mm3 - v).abs() < 1e-4);
        assert!((s.report().area_mm2 - area).abs() < 1e-3);
        assert!(s.report().max_boundary_gap_mm <= 1e-6);
        let b = s.to_editable_native_shell().unwrap();
        assert_eq!(b.shell.genus(), genus);
        println!(
            "native source bridge genus {genus}, residual {}",
            s.report().max_boundary_gap_mm
        );
    }
}
#[test]
fn source_rational_cap_mutation_refuses_without_sampling() {
    // Interior control is off the original analytic circle; endpoints unchanged.
    for (old, new) in [
        ("77.5,13.545517328096", "77.5,13.545617328096"),
        (
            "RATIONAL_B_SPLINE_CURVE((1.,0.5,1.,0.5,1.,0.5,1.))",
            "RATIONAL_B_SPLINE_CURVE((1.,0.6,1.,0.5,1.,0.5,1.))",
        ),
        (
            "B_SPLINE_CURVE_WITH_KNOTS((1,2,2,2,2,1)",
            "B_SPLINE_CURVE_WITH_KNOTS((1,2,2,2,1,2)",
        ),
    ] {
        let bad = MULTI.replacen(old, new, 1);
        assert_ne!(bad, MULTI);
        let f = StepFile::parse(&bad).unwrap();
        assert!(
            f.external_analytic_solid(f.solid_ids()[0]).is_err(),
            "mutated original chart accepted: {new}"
        );
    }
    // The original unrelated chart split must not be falsely admitted.
    let f = StepFile::parse(SPLIT).unwrap();
    assert!(f.external_analytic_solid(f.solid_ids()[0]).is_err());
}

#[test]
fn unrelated_real_provider_families_remain_refused() {
    for step in [
        include_str!(
            "../fixtures/external_analytic_actual/countersunk_scope_refusals/held_through_hole.stp"
        ),
        include_str!(
            "../fixtures/external_analytic_actual/countersunk_scope_refusals/held_torus.stp"
        ),
        include_str!(
            "../fixtures/external_analytic_actual/countersunk_scope_refusals/held_sphere.stp"
        ),
    ] {
        let f = StepFile::parse(step).unwrap();
        assert!(
            f.external_analytic_solid(f.solid_ids()[0]).is_err(),
            "an unrelated held external family was admitted"
        );
    }
}

// Exact formerly held input. The prior countersunk-only parser correctly
// refused this family; the independently verified stepped lane now admits it.
#[test]
fn original_held_counterbore_is_verified_stepped_family() {
    use witness_x::{
        shell_boolean::measure_shell,
        step::{export_edited_shell, export_external_analytic_solid},
    };
    let step = include_str!(
        "../fixtures/external_analytic_actual/countersunk_scope_refusals/held_counterbore.stp"
    );
    let f = StepFile::parse(step).unwrap();
    let s = f.external_analytic_solid(f.solid_ids()[0]).unwrap();
    assert_eq!(
        s.report().kind,
        ExternalAnalyticSolidKind::PlanarSteppedPocketPrism
    );
    let v = 80. * 50. * 20. - std::f64::consts::PI * (5. * 5. * 15. + 9. * 9. * 5.);
    let area = 2. * (80. * 50. + 80. * 20. + 50. * 20.)
        + std::f64::consts::TAU * (5. * 15. + 9. * 5.)
        - 2. * std::f64::consts::PI * 5. * 5.;
    assert!((s.report().volume_mm3 - v).abs() < 1e-4);
    assert!((s.report().area_mm2 - area).abs() < 1e-3);
    assert!(s.report().max_boundary_gap_mm <= 1e-6);
    let analytic = export_external_analytic_solid(&s).unwrap();
    let ar = StepFile::parse(&analytic).unwrap();
    assert_eq!(
        ar.external_analytic_solid(ar.solid_ids()[0])
            .unwrap()
            .report()
            .kind,
        s.report().kind
    );
    let b = s.to_editable_native_shell().unwrap();
    assert_eq!(b.shell.genus(), 1);
    assert!(b.max_support_deviation_mm <= 1e-6);
    let e = export_edited_shell(&b.shell).unwrap();
    assert!(e.max_edge_bound_mm <= 1e-6);
    let r = StepFile::parse(&e.text)
        .unwrap()
        .edited_native_shell(e.solid_id)
        .unwrap();
    let m = measure_shell(&r).unwrap();
    assert_eq!(r.genus(), 1);
    assert!((m.volume_mm3 - v).abs() < 1e-4);
    assert!((m.area_mm2 - area).abs() < 1e-3);
}

#[test]
fn additive_bridge_refuses_legacy_analytic_kind() {
    // Existing ordinary external analytic source remains admitted. The
    // new editable bridge intentionally exposes only countersunk prisms.
    let step = include_str!("../fixtures/external_analytic_actual/box_ap214_mm.step");
    let f = StepFile::parse(step).unwrap();
    let solid = f.external_analytic_solid(f.solid_ids()[0]).unwrap();
    assert_eq!(solid.report().kind, ExternalAnalyticSolidKind::ConvexPlanar);
    assert!(matches!(
        solid.to_editable_native_shell(),
        Err(
            witness_x::step::ExternalEditableBridgeError::UnsupportedSolidKind(
                ExternalAnalyticSolidKind::ConvexPlanar
            )
        )
    ));
}
