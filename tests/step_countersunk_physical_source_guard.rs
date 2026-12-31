use witness_x::step::{ExternalAnalyticSolidKind, StepError, StepFile};

const PROVIDER: &str = include_str!(
    "../fixtures/external_analytic_actual/countersunk_source_adversaries/provider_identity_top.stp"
);
const LEVER: &str = include_str!(
    "../fixtures/external_analytic_actual/countersunk_source_adversaries/bad_axis_lever.stp"
);
const CANON: &str = include_str!("../fixtures/external_analytic_actual/countersunk_source_adversaries/canonical_identity_top.stp");
const CAP: &str = include_str!(
    "../fixtures/external_analytic_actual/countersunk_source_adversaries/bad_cap_plane.stp"
);

#[test]
fn source_axis_lever_arm_is_measured_in_physical_mm() {
    let f = StepFile::parse(PROVIDER).unwrap();
    let s = f.external_analytic_solid(f.solid_ids()[0]).unwrap();
    assert_eq!(
        s.report().kind,
        ExternalAnalyticSolidKind::PlanarCountersunkPrism
    );
    // Only one original cylindrical support origin/axis and its 2 axial
    // ring UV ordinates changed. Actual ring remains radius 5mm at z=0.
    // The source axis now tilts 5e-10 over 1e7 mm: at the ring its
    // true radius-to-axis residual is ~0.005 mm (>0.001 and 1e-6).
    let exact_physical_gap = 1e7_f64 * 5e-10 / (1.0_f64 + 5e-10_f64.powi(2)).sqrt();
    assert!(exact_physical_gap > 0.001);
    let f = StepFile::parse(LEVER).unwrap();
    let result = f.external_analytic_solid(f.solid_ids()[0]);
    if let Ok(s) = &result {
        eprintln!(
            "FALSE ADMISSION: source axis gap {exact_physical_gap} mm; report {:?}",
            s.report()
        );
    }
    assert!(
        matches!(result, Err(StepError::InvalidEntity(_))),
        "source axis offset must explicitly refuse"
    );
}

#[test]
fn source_unparameterized_cap_plane_checks_all_outer_vertices() {
    let f = StepFile::parse(CANON).unwrap();
    let s = f.external_analytic_solid(f.solid_ids()[0]).unwrap();
    assert_eq!(
        s.report().kind,
        ExternalAnalyticSolidKind::PlanarCountersunkPrism
    );
    // All vertex/edge geometry unchanged. Only the supplied plane
    // normal of the other cap tilts 5e-8; at y=40 the plane gap is 2e-6.
    // The source analytic canonical writer uses raw straight outer edges
    // without planar pcurves, so checking supplied pcurves alone misses it.
    let gap = 40.0 * 5e-8 / (1.0_f64 + 5e-8_f64.powi(2)).sqrt();
    assert!(gap > 1e-6);
    let f = StepFile::parse(CAP).unwrap();
    let result = f.external_analytic_solid(f.solid_ids()[0]);
    if let Ok(s) = &result {
        eprintln!(
            "FALSE ADMISSION: original cap edge gap {gap} mm; report {:?}",
            s.report()
        );
    }
    assert!(
        matches!(result, Err(StepError::InvalidEntity(_))),
        "source planar support gap must explicitly refuse"
    );
}

#[test]
fn exact_remote_axis_translation_is_not_blanket_refused() {
    // Equal support line: translate only the arbitrary cylinder placement
    // origin along its true axis and re-express chart ordinates. No actual
    // geometry changed, even though the support origin is 1e7 mm distant.
    let original = StepFile::parse(PROVIDER).unwrap();
    let expected = original
        .external_analytic_solid(original.solid_ids()[0])
        .unwrap();
    let step = include_str!(
        "../fixtures/external_analytic_actual/countersunk_source_adversaries/valid_remote_axis.stp"
    );
    let f = StepFile::parse(step).unwrap();
    let s = f.external_analytic_solid(f.solid_ids()[0]).unwrap();
    assert_eq!(
        s.report().kind,
        ExternalAnalyticSolidKind::PlanarCountersunkPrism
    );
    assert!(s.report().max_boundary_gap_mm <= 1e-6);
    assert!((expected.report().volume_mm3 - s.report().volume_mm3).abs() <= 1e-4);
    assert_eq!(s.to_editable_native_shell().unwrap().shell.genus(), 1);
}
