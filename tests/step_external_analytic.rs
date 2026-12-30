//! Test-first independent external CAD (OCCT-layout AP214/AP242) analytic B-rep
//! admission tests: convex planar boxes (mm and inches), right circular
//! cylinders, cone frustums, and pointed apex cones with oriented trims,
//! SURFACE_CURVE/SEAM_CURVE/PCURVE validation, units, placements, and re-export.

use std::fs;
use witness_x::step::{
    export_external_analytic_solid, ExternalAnalyticFaceSupport, ExternalAnalyticSolidKind,
    ExternalSolidLocation, StepError, StepFile,
};

fn load_fixture(name: &str) -> String {
    let path = format!(
        "{}/fixtures/external_analytic/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("failed to read {path}: {e}"))
}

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
            "point[{k}] mismatch: got {:.12}, expected {:.12}",
            a[k],
            b[k]
        );
    }
}

#[test]
fn external_occt_box_ap214_mm_reproduces_legacy_refusal_and_admits() {
    let text = load_fixture("occt_box_ap214_mm.stp");
    let file = StepFile::parse(&text).unwrap();
    let solid_id = 312;

    // Reproduce exact refusal on existing strict routes without weakening them.
    assert!(matches!(
        file.convex_solid(solid_id),
        Err(StepError::UnsupportedEntity(_))
    ));
    assert!(matches!(
        file.edited_native_shell(solid_id),
        Err(StepError::Geometry(_))
    ));

    // New bounded external analytic admission succeeds with exact metrics.
    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::ConvexPlanar);
    assert_eq!(r.solid_id, solid_id);
    assert_eq!(r.length_scale_mm, 1.0);
    assert_eq!((r.vertex_count, r.edge_count, r.face_count), (8, 12, 6));
    assert_eq!(r.euler_characteristic, 2);
    assert!(r.max_boundary_gap_mm <= 1e-8);
    assert_eq!(r.validated_pcurve_count, 24);
    close_rel(r.volume_mm3, 480_000.0, 1e-9);
    close_rel(r.area_mm2, 39_200.0, 1e-9);
    let expected_centroid = [69.66484777344188, 44.46869642621126, 27.13258645804521];
    close_pt(r.centroid_mm, expected_centroid, 1e-8);

    // Exact point-in-solid classification.
    assert_eq!(
        solid.classify(expected_centroid).unwrap(),
        ExternalSolidLocation::Inside
    );
    assert_eq!(
        solid.classify([500.0, 500.0, 500.0]).unwrap(),
        ExternalSolidLocation::Outside
    );
    assert_eq!(
        solid.classify([25.0, -15.0, 10.0]).unwrap(),
        ExternalSolidLocation::Boundary
    );

    // Independent re-export and re-read round-trip.
    let reexported = export_external_analytic_solid(&solid).unwrap();
    let reread_file = StepFile::parse(&reexported).unwrap();
    let reread_id = reread_file.solid_ids()[0];
    let reread = reread_file.external_analytic_solid(reread_id).unwrap();
    close_rel(reread.report().volume_mm3, r.volume_mm3, 1e-11);
    close_rel(reread.report().area_mm2, r.area_mm2, 1e-11);
    close_pt(reread.report().centroid_mm, r.centroid_mm, 1e-10);
    assert!(reread.report().max_boundary_gap_mm <= 1e-8);
}

#[test]
fn external_occt_box_ap242_inch_and_face_bound_only() {
    let text = load_fixture("occt_box_ap242_inch.stp");
    let file = StepFile::parse(&text).unwrap();
    let solid_id = 315;

    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::ConvexPlanar);
    close_rel(r.length_scale_mm, 25.4, 1e-12);
    assert_eq!((r.vertex_count, r.edge_count, r.face_count), (8, 12, 6));
    assert_eq!(r.euler_characteristic, 2);
    assert!(r.max_boundary_gap_mm <= 1e-8);
    assert_eq!(r.validated_pcurve_count, 24);
    close_rel(r.volume_mm3, 24.0 * 25.4_f64.powi(3), 1e-9);
    close_rel(r.area_mm2, 52.0 * 25.4_f64.powi(2), 1e-9);
    close_pt(
        r.centroid_mm,
        [63.639105578279526, 104.74118144721703, 30.179409276391482],
        1e-8,
    );

    // Re-export normalizes cleanly to mm and preserves exact geometry.
    let reexported = export_external_analytic_solid(&solid).unwrap();
    let reread_file = StepFile::parse(&reexported).unwrap();
    let reread = reread_file
        .external_analytic_solid(reread_file.solid_ids()[0])
        .unwrap();
    assert_eq!(reread.report().length_scale_mm, 1.0);
    close_rel(reread.report().volume_mm3, r.volume_mm3, 1e-11);
    close_rel(reread.report().area_mm2, r.area_mm2, 1e-11);
    close_pt(reread.report().centroid_mm, r.centroid_mm, 1e-10);
}

#[test]
fn external_occt_cylinder_ap214_mm_with_seam_curve_and_caps() {
    let text = load_fixture("occt_cylinder_ap214_mm.stp");
    let file = StepFile::parse(&text).unwrap();
    let solid_id = 87;

    let solid = file.external_analytic_solid(solid_id).unwrap();
    let r = solid.report();
    assert_eq!(r.kind, ExternalAnalyticSolidKind::Cylinder);
    assert_eq!((r.vertex_count, r.edge_count, r.face_count), (2, 3, 3));
    assert_eq!(r.euler_characteristic, 2);
    assert!(r.max_boundary_gap_mm <= 1e-8);
    assert!(r.validated_pcurve_count >= 4);

    let pi = std::f64::consts::PI;
    close_rel(r.volume_mm3, pi * 35.0 * 35.0 * 90.0, 1e-11);
    close_rel(r.area_mm2, 2.0 * pi * 35.0 * (35.0 + 90.0), 1e-11);
    let expected_centroid = [30.453376495241965, -14.735999970177005, 44.735999970177005];
    close_pt(r.centroid_mm, expected_centroid, 1e-8);

    // Check exact cylindrical support preserved.
    assert!(solid.faces().iter().any(|f| matches!(
        f.support,
        ExternalAnalyticFaceSupport::Cylinder { radius_mm, .. } if (radius_mm - 35.0).abs() <= 1e-12
    )));

    assert_eq!(
        solid.classify(expected_centroid).unwrap(),
        ExternalSolidLocation::Inside
    );
    assert_eq!(
        solid.classify([300.0, 300.0, 300.0]).unwrap(),
        ExternalSolidLocation::Outside
    );

    // Re-export and re-read round-trip.
    let reexported = export_external_analytic_solid(&solid).unwrap();
    let reread_file = StepFile::parse(&reexported).unwrap();
    let reread = reread_file
        .external_analytic_solid(reread_file.solid_ids()[0])
        .unwrap();
    assert_eq!(reread.report().kind, ExternalAnalyticSolidKind::Cylinder);
    close_rel(reread.report().volume_mm3, r.volume_mm3, 1e-11);
    close_rel(reread.report().area_mm2, r.area_mm2, 1e-11);
    close_pt(reread.report().centroid_mm, r.centroid_mm, 1e-10);
}

#[test]
fn external_occt_cone_frustum_and_pointed_cone_roundtrip() {
    let pi = std::f64::consts::PI;

    // 1. Frustum (R1=15, R2=40, H=75)
    let f_text = load_fixture("occt_cone_frustum_ap242_mm.stp");
    let f_file = StepFile::parse(&f_text).unwrap();
    let frustum = f_file.external_analytic_solid(64).unwrap();
    let fr = frustum.report();
    assert_eq!(fr.kind, ExternalAnalyticSolidKind::ConeFrustum);
    assert_eq!((fr.vertex_count, fr.edge_count, fr.face_count), (2, 3, 3));
    assert_eq!(fr.euler_characteristic, 2);
    assert!(fr.max_boundary_gap_mm <= 1e-8);
    let expected_vol = (pi * 75.0 / 3.0) * (15.0 * 15.0 + 15.0 * 40.0 + 40.0 * 40.0);
    let slant = 75.0_f64.hypot(25.0);
    let expected_area = pi * (15.0 * 15.0 + 40.0 * 40.0) + pi * (15.0 + 40.0) * slant;
    close_rel(fr.volume_mm3, expected_vol, 1e-11);
    close_rel(fr.area_mm2, expected_area, 1e-11);
    close_pt(
        fr.centroid_mm,
        [-38.369044711481244, -11.991817027994877, 48.87771569393669],
        1e-8,
    );
    assert_eq!(
        frustum.classify(fr.centroid_mm).unwrap(),
        ExternalSolidLocation::Inside
    );

    let f_re = export_external_analytic_solid(&frustum).unwrap();
    let f_re_file = StepFile::parse(&f_re).unwrap();
    let f_reread = f_re_file
        .external_analytic_solid(f_re_file.solid_ids()[0])
        .unwrap();
    close_rel(f_reread.report().volume_mm3, fr.volume_mm3, 1e-11);
    close_rel(f_reread.report().area_mm2, fr.area_mm2, 1e-11);

    // 2. Pointed cone (R=30, H=60)
    let c_text = load_fixture("occt_cone_apex_ap242_mm.stp");
    let c_file = StepFile::parse(&c_text).unwrap();
    let cone = c_file.external_analytic_solid(35).unwrap();
    let cr = cone.report();
    assert_eq!(cr.kind, ExternalAnalyticSolidKind::PointedCone);
    assert_eq!((cr.vertex_count, cr.edge_count, cr.face_count), (2, 2, 2));
    assert_eq!(cr.euler_characteristic, 2);
    assert!(cr.max_boundary_gap_mm <= 1e-8);
    close_rel(cr.volume_mm3, (pi / 3.0) * 30.0 * 30.0 * 60.0, 1e-11);
    close_rel(
        cr.area_mm2,
        pi * 30.0 * (30.0 + 60.0_f64.hypot(30.0)),
        1e-11,
    );
    close_pt(
        cr.centroid_mm,
        [1.5195190384357398, 22.651005032974993, 26.170524071410732],
        1e-8,
    );
    assert_eq!(
        cone.classify(cr.centroid_mm).unwrap(),
        ExternalSolidLocation::Inside
    );

    let c_re = export_external_analytic_solid(&cone).unwrap();
    let c_re_file = StepFile::parse(&c_re).unwrap();
    let c_reread = c_re_file
        .external_analytic_solid(c_re_file.solid_ids()[0])
        .unwrap();
    close_rel(c_reread.report().volume_mm3, cr.volume_mm3, 1e-11);
    close_rel(c_reread.report().area_mm2, cr.area_mm2, 1e-11);
}

#[test]
fn external_analytic_refuses_corrupted_orientation_pcurve_and_geometry() {
    // 1. Flipping a box face same_sense breaks outward orientation -> refuse.
    let box_text = load_fixture("occt_box_ap214_mm.stp");
    let flipped_box = box_text.replacen(
        "ADVANCED_FACE('',(#274),#27,.F.)",
        "ADVANCED_FACE('',(#274),#27,.T.)",
        1,
    );
    assert_ne!(box_text, flipped_box);
    let f = StepFile::parse(&flipped_box).unwrap();
    assert!(f.external_analytic_solid(312).is_err());

    // 2. Corrupting a SURFACE_CURVE preferred enum -> refuse.
    let bad_enum = box_text.replacen(".PCURVE_S1.", ".BOGUS_PREF.", 1);
    assert_ne!(box_text, bad_enum);
    let f = StepFile::parse(&bad_enum).unwrap();
    assert!(f.external_analytic_solid(312).is_err());

    // 3. Corrupting a 2D PCURVE origin off-line while keeping 3D LINE intact -> refuse.
    let bad_pc = box_text.replacen(
        "CARTESIAN_POINT('',(0.00000000000000000E+00,0.00000000000000000E+00))",
        "CARTESIAN_POINT('',(5.00000000000000000E+00,5.00000000000000000E+00))",
        1,
    );
    assert_ne!(box_text, bad_pc);
    let f = StepFile::parse(&bad_pc).unwrap();
    assert!(f.external_analytic_solid(312).is_err());

    // 4. Flipping cylinder lateral same_sense -> refuse.
    let cyl_text = load_fixture("occt_cylinder_ap214_mm.stp");
    let flipped_cyl = cyl_text.replacen(
        "ADVANCED_FACE('',(#76),#15,.T.)",
        "ADVANCED_FACE('',(#76),#15,.F.)",
        1,
    );
    assert_ne!(cyl_text, flipped_cyl);
    let f = StepFile::parse(&flipped_cyl).unwrap();
    assert!(f.external_analytic_solid(87).is_err());

    // 5. Changing cylinder radius on CYLINDRICAL_SURFACE without changing cap circles -> refuse.
    let bad_radius = cyl_text.replacen(
        "CYLINDRICAL_SURFACE('',#14,3.50000000000000000E+01)",
        "CYLINDRICAL_SURFACE('',#14,3.55000000000000000E+01)",
        1,
    );
    assert_ne!(cyl_text, bad_radius);
    let f = StepFile::parse(&bad_radius).unwrap();
    assert!(f.external_analytic_solid(87).is_err());

    // 6. Non-finite classify query -> refuse.
    let valid_cyl = StepFile::parse(&cyl_text)
        .unwrap()
        .external_analytic_solid(87)
        .unwrap();
    assert!(valid_cyl.classify([f64::NAN, 0.0, 0.0]).is_err());
}
