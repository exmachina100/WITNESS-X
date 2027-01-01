//! Test-first reproduction and verification for large-world-position editable
//! STEP sewing and outward-certified local-frame interval lift bounds.
//!
//! Covers:
//! 1. Unchanged public OCCT/XDE opposite blind-pocket controls `genuine-2.step`
//!    (origin) and `genuine-5.step` (900,000 mm translation), verifying exact
//!    editable native sewing, `export_edited_shell` -> `edited_native_shell`
//!    round-trip, and translation-invariant mass properties.
//! 2. Direct `validate_paired_pcurves` conditioning tests at large world
//!    translations (single Bezier cell and multi-span B-spline) alongside
//!    true physical perturbation refusals (> 1e-6 mm at both origin and
//!    900,000 mm translation).

use std::f64::consts::PI;
use witness_x::intersection::{validate_paired_pcurves, PcurveError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::shell_boolean::measure_shell;
use witness_x::step::{export_edited_shell, ExternalAnalyticSolidKind, StepFile};
use witness_x::trim::UvCurve;

fn close_rel(a: f64, b: f64, tol: f64) {
    let scale = a.abs().max(b.abs()).max(1.0);
    assert!(
        (a - b).abs() <= tol * scale,
        "mismatch: got {a:.12}, expected {b:.12} (diff {:.3e})",
        (a - b).abs()
    );
}

#[test]
fn public_genuine_translated_stepped_pocket_editable_sewing_and_roundtrip() {
    let origin_text = include_str!("../fixtures/neon_axial_decimal_source/genuine-2.step");
    let trans_text = include_str!("../fixtures/neon_axial_decimal_source/genuine-5.step");

    let f0 = StepFile::parse(origin_text).unwrap();
    let id0 = f0.solid_ids()[0];
    let a0 = f0.external_analytic_solid(id0).unwrap();
    assert_eq!(
        a0.report().kind,
        ExternalAnalyticSolidKind::PlanarSteppedPocketPrism
    );
    let b0 = f0.external_analytic_editable_shell(id0).unwrap();
    let m0 = measure_shell(&b0.shell).unwrap();

    let f5 = StepFile::parse(trans_text).unwrap();
    let id5 = f5.solid_ids()[0];
    let a5 = f5.external_analytic_solid(id5).unwrap();
    assert_eq!(
        a5.report().kind,
        ExternalAnalyticSolidKind::PlanarSteppedPocketPrism
    );
    let b5 = f5
        .external_analytic_editable_shell(id5)
        .expect("900,000 mm translated genuine-5.step MUST sew under strict 1e-6 mm tolerance");
    assert_eq!(b5.shell.genus(), b0.shell.genus());
    assert_eq!(b5.shell.faces().len(), b0.shell.faces().len());
    assert_eq!(b5.shell.edges().len(), b0.shell.edges().len());
    assert!(b5.max_support_deviation_mm <= 1e-6);
    let e39 = b5
        .shell
        .edges()
        .iter()
        .find(|e| e.id == 39)
        .expect("seam edge 39 present");
    let max_lift_b5 = b5
        .shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0.0_f64, f64::max);
    let max_sample_b5 = b5
        .shell
        .edges()
        .iter()
        .map(|e| e.evidence.max_sample_gap_mm)
        .fold(0.0_f64, f64::max);
    eprintln!(
        "genuine-5.step seam39: lift_bound={:.3e} sample={:.3e} margin={:.3e} dmin={:.6}; shell_max: lift_bound={:.3e} sample={:.3e}",
        e39.evidence.lift_gap_bound_mm,
        e39.evidence.max_sample_gap_mm,
        e39.evidence.floating_margin_mm,
        e39.evidence.denominator_lower_bound,
        max_lift_b5,
        max_sample_b5,
    );

    let m5 = measure_shell(&b5.shell).unwrap();
    close_rel(m5.volume_mm3, m0.volume_mm3, 1e-8);
    close_rel(m5.area_mm2, m0.area_mm2, 1e-8);
    close_rel(m5.volume_mm3, a5.report().volume_mm3, 1e-7);
    close_rel(m5.area_mm2, a5.report().area_mm2, 1e-7);

    // Deterministic native edited STEP export and strict re-read at 900,000 mm.
    let exp1 = export_edited_shell(&b5.shell).unwrap();
    let exp2 = export_edited_shell(&b5.shell).unwrap();
    assert_eq!(exp1.text, exp2.text);
    let reread = StepFile::parse(&exp1.text)
        .unwrap()
        .edited_native_shell(exp1.solid_id)
        .expect("re-reading exported edited STEP at 900,000 mm MUST succeed under strict 1e-6 mm");
    assert_eq!(reread.genus(), b5.shell.genus());
    let mr = measure_shell(&reread).unwrap();
    close_rel(mr.volume_mm3, m5.volume_mm3, 1e-8);
    close_rel(mr.area_mm2, m5.area_mm2, 1e-8);
}

fn make_translated_plane_and_cyl_octant(
    offset: [f64; 3],
    radius: f64,
    z_perturbation: f64,
) -> (Surface, Surface, UvCurve, UvCurve) {
    let [ox, oy, oz] = offset;
    let lin = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let plane = Surface::new(
        lin.clone(),
        lin.clone(),
        vec![
            [ox - 50.0, oy - 50.0, oz],
            [ox + 50.0, oy - 50.0, oz],
            [ox - 50.0, oy + 50.0, oz],
            [ox + 50.0, oy + 50.0, oz],
        ],
        vec![1.0; 4],
    )
    .unwrap();

    // Exact 45-degree rational quadratic cylinder octant (w = cos(pi/8)) on z in [oz, oz + 10].
    let half = PI / 8.0;
    let w_mid = half.cos();
    let r_mid = radius / w_mid;
    let p0 = [ox + radius, oy, oz + z_perturbation];
    let pm = [
        ox + r_mid * half.cos(),
        oy + r_mid * half.sin(),
        oz + z_perturbation,
    ];
    let p1 = [
        ox + radius * (PI / 4.0).cos(),
        oy + radius * (PI / 4.0).sin(),
        oz + z_perturbation,
    ];
    let q0 = [p0[0], p0[1], p0[2] + 10.0];
    let qm = [pm[0], pm[1], pm[2] + 10.0];
    let q1 = [p1[0], p1[1], p1[2] + 10.0];

    let quad = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let cyl = Surface::new(
        quad.clone(),
        lin,
        vec![p0, pm, p1, q0, qm, q1],
        vec![1.0, w_mid, 1.0, 1.0, w_mid, 1.0],
    )
    .unwrap();

    let to_plane_uv = |pt: [f64; 3]| [(pt[0] - (ox - 50.0)) / 100.0, (pt[1] - (oy - 50.0)) / 100.0];
    let ca = UvCurve::new(
        quad.clone(),
        vec![to_plane_uv(p0), to_plane_uv(pm), to_plane_uv(p1)],
        vec![1.0, w_mid, 1.0],
    )
    .unwrap();
    let cb = UvCurve::new(
        Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0], [1.0, 0.0]],
        vec![1.0, 1.0],
    )
    .unwrap();
    (plane, cyl, ca, cb)
}

#[test]
fn large_world_local_frame_interval_lift_admits_exact_and_refuses_true_perturbation() {
    let offsets = [
        [0.0, 0.0, 0.0],
        [900_000.0, -750_000.0, 500_000.0],
        [5_000_000.0, 3_000_000.0, -2_000_000.0],
    ];
    for offset in offsets {
        // Exact geometric coincidence MUST pass under unchanged 1e-6 mm tolerance.
        let (plane, cyl, ca, cb) = make_translated_plane_and_cyl_octant(offset, 12.0, 0.0);
        let ev = validate_paired_pcurves(&plane, &cyl, &ca, &cb, 1e-6).unwrap_or_else(|e| {
            panic!("exact coincidence at offset {offset:?} MUST pass 1e-6 mm: {e:?}")
        });
        assert!(ev.lift_gap_bound_mm <= 1e-6);
        assert!(ev.max_sample_gap_mm <= ev.lift_gap_bound_mm);
        assert!(ev.denominator_lower_bound > 0.0);

        // Multi-span B-spline knot-restriction path (subdivided plane with interior knots)
        // at the same large world translation MUST also pass under 1e-6 mm.
        let multi_plane =
            witness_x::refine::insert_knot(&plane, witness_x::refine::Direction::U, 0.5).unwrap();
        let multi_plane =
            witness_x::refine::insert_knot(&multi_plane, witness_x::refine::Direction::V, 0.5)
                .unwrap();
        let ev_multi =
            validate_paired_pcurves(&multi_plane, &cyl, &ca, &cb, 1e-6).unwrap_or_else(|e| {
                panic!("multi-span B-spline at offset {offset:?} MUST pass 1e-6 mm: {e:?}")
            });
        assert!(ev_multi.lift_gap_bound_mm <= 1e-6);
        assert!(ev_multi.max_sample_gap_mm <= ev_multi.lift_gap_bound_mm);

        // True physical perturbation of 1.2e-6 mm (> 1e-6 mm) MUST be refused at every offset.
        let (plane_bad, cyl_bad, ca_bad, cb_bad) =
            make_translated_plane_and_cyl_octant(offset, 12.0, 1.2e-6);
        let err = validate_paired_pcurves(&plane_bad, &cyl_bad, &ca_bad, &cb_bad, 1e-6)
            .expect_err("true 1.2e-6 mm physical gap MUST be rejected");
        match err {
            PcurveError::Tolerance {
                lift_gap_bound_mm,
                target_mm,
                ..
            } => {
                assert_eq!(target_mm, 1e-6);
                assert!(
                    lift_gap_bound_mm >= 1.2e-6 - 1e-9,
                    "bound {lift_gap_bound_mm:.3e} must enclose true 1.2e-6 mm gap"
                );
            }
            other => panic!("expected PcurveError::Tolerance, got {other:?}"),
        }
    }
}
