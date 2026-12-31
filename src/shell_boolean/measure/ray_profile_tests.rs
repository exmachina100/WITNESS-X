//! Independently constructed public synthetic containment regression. The
//! exact predecessor outcome is to be measured before enabling the retry.
use super::*;
use crate::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    solid_fillet::{CylinderRimSolid, OrthogonalBoxSolid},
};

fn perforated_stock() -> NativeHoledTrimShell {
    let a = OrthogonalBoxSolid::new([0.; 3], [100., 80., 25.]).unwrap();
    let b = CylinderRimSolid::new([50., 40.], -5., 10., 40., 0.).unwrap();
    let cut = boolean_shells_flush(
        a.shell(),
        b.shell(),
        Difference,
        ShellBooleanOptions::default(),
    )
    .unwrap();
    assert_eq!(cut.shells().len(), 1);
    assert_eq!(cut.shells()[0].genus(), 1);
    cut.shells()[0].clone()
}

#[test]
fn strict_point_containment_next_to_a_through_hole_at_true_scale() {
    let stock = perforated_stock();
    let before = stock.clone();
    let tolerance = ShellBooleanOptions::default().tolerance_mm;
    let delta = 1. / 1024.; // exact dyadic, strictly larger than existing tolerance
    let cases = [
        ([60. + delta, 40. + delta, 12.5], true),
        ([60. - delta, 40. + delta, 12.5], false),
        ([50., 40., 12.5], false),
        ([10., 10., 12.5], true),
    ];
    for (q, want) in cases {
        assert_eq!(contains(&stock, q, tolerance).unwrap(), Some(want), "{q:?}");
    }
    assert_eq!(stock, before);
}

#[test]
fn ray_profile_proves_original_caps_and_refuses_ambiguous_or_unadmitted_geometry() {
    let stock = perforated_stock();
    let tol = ShellBooleanOptions::default().tolerance_mm;
    let d = 1. / 1024.;
    for (q, answer) in [
        ([60. + d, 40. + d, 12.5], true),
        ([60. - d, 40. + d, 12.5], false),
        ([50., 40., 12.5], false),
        ([10., 10., 12.5], true),
    ] {
        assert_eq!(ray_profile::classify(&stock, q, tol), Some(answer), "{q:?}");
    }
    for q in [
        [60., 40., 12.5],
        [60. + tol * 0.25, 40., 12.5],
        [10., 10., tol * 0.25],
        [10., 10., 25.],
        [0., 0., 12.5],
        [tol * 0.25, tol * 0.25, 12.5],
    ] {
        assert_eq!(ray_profile::classify(&stock, q, tol), None, "{q:?}");
    }
    let cyl = CylinderRimSolid::new([0., 0.], 0., 10., 20., 0.).unwrap();
    let rounded = cyl.fillet_top(2.).unwrap();
    assert_eq!(
        ray_profile::classify(rounded.shell(), [0., 0., 10.], tol),
        None
    );
}

// Independent synthetic rigidly oblique stock, not an application input.
// Preserve every original support, trim and face incidence; the fixed
// 3-4-5 rotation gives an oblique bore axis in world XZ.
fn oblique(p: Point) -> Point {
    [0.8 * p[0] + 0.6 * p[2], p[1], -0.6 * p[0] + 0.8 * p[2]]
}

fn oblique_stock() -> NativeHoledTrimShell {
    use crate::{nurbs::Surface, sewing::sew_closed_native_region_shell, trim::FreeTrimRegion};
    let source = perforated_stock();
    let faces = source
        .faces()
        .iter()
        .cloned()
        .map(|mut face| {
            let s = face.region.surface();
            let (u, v) = s.axes();
            let mapped = Surface::new(
                u.clone(),
                v.clone(),
                s.poles().iter().copied().map(oblique).collect(),
                s.weights().to_vec(),
            )
            .unwrap();
            let loops = face.region.loops();
            face.region =
                FreeTrimRegion::new(mapped, loops[0].clone(), loops[1..].to_vec()).unwrap();
            face
        })
        .collect::<Vec<_>>();
    let stock = sew_closed_native_region_shell(&faces, ShellBooleanOptions::default().tolerance_mm)
        .unwrap();
    assert_eq!(stock.genus(), 1);
    assert_eq!(stock.faces().len(), 10);
    stock
}

#[test]
fn true_scale_oblique_bore_points_resolve_on_both_sides_without_scaling() {
    let stock = oblique_stock();
    let before = stock.clone();
    let tol = ShellBooleanOptions::default().tolerance_mm;
    let d = 1. / 1024.;
    for (q, expected) in [
        ([60. + d, 40. + d, 12.5], true),
        ([60. - d, 40. + d, 12.5], false),
        ([50., 40., 12.5], false),
        ([10., 10., 12.5], true),
    ] {
        let q = oblique(q);
        let measured = contains(&stock, q, tol).unwrap();
        println!("OBLIQUE_CONTAINMENT {q:?} expected={expected} actual={measured:?}");
        assert_eq!(measured, Some(expected), "{q:?}");
    }
    assert_eq!(stock, before);
}

#[test]
fn oblique_direct_certificate_refuses_original_boundary_and_unsupported_support() {
    let stock = oblique_stock();
    let tol = ShellBooleanOptions::default().tolerance_mm;
    let before = stock.clone();
    let d = 1. / 1024.;
    for (p, answer) in [
        ([60. + d, 40. + d, 12.5], true),
        ([60. - d, 40. + d, 12.5], false),
        ([50., 40., 12.5], false),
        ([10., 10., 12.5], true),
    ] {
        assert_eq!(
            ray_profile::classify_oblique(&stock, oblique(p), tol),
            Some(answer),
            "{p:?}"
        );
    }
    for p in [
        [60., 40., 12.5],
        [60. + tol * 0.25, 40., 12.5],
        [10., 10., tol * 0.25],
        [10., 10., 25.],
        [0., 0., 12.5],
    ] {
        assert_eq!(
            ray_profile::classify_oblique(&stock, oblique(p), tol),
            None,
            "{p:?}"
        );
    }
    let rounded = CylinderRimSolid::new([0., 0.], 0., 10., 20., 0.)
        .unwrap()
        .fillet_top(2.)
        .unwrap();
    assert_eq!(
        ray_profile::classify_oblique(rounded.shell(), [0., 0., 10.], tol),
        None
    );
    assert_eq!(stock, before);
}

#[test]
fn oblique_certificate_preserves_transposed_original_wall_chart_orientation() {
    use crate::{
        nurbs::Surface,
        sewing::sew_closed_native_region_shell,
        trim::{FreeTrimRegion, UvCurve},
    };
    let stock = oblique_stock();
    let faces = stock
        .faces()
        .iter()
        .cloned()
        .map(|mut f| {
            let s = f.region.surface();
            let (u, v) = s.axes();
            if u.degree() != 2 || v.degree() != 1 {
                return f;
            }
            let (nu, nv) = (u.pole_count(), v.pole_count());
            let indexes = (0..nu)
                .flat_map(|i| (0..nv).map(move |j| j * nu + i))
                .collect::<Vec<_>>();
            let t = Surface::new(
                v.clone(),
                u.clone(),
                indexes.iter().map(|&i| s.poles()[i]).collect(),
                indexes.iter().map(|&i| s.weights()[i]).collect(),
            )
            .unwrap();
            let loops = f
                .region
                .loops()
                .iter()
                .map(|r| {
                    r.iter()
                        .map(|c| {
                            UvCurve::new(
                                c.axis().clone(),
                                c.poles().iter().map(|p| [p[1], p[0]]).collect(),
                                c.weights().to_vec(),
                            )
                            .unwrap()
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            f.region = FreeTrimRegion::new(t, loops[0].clone(), loops[1..].to_vec()).unwrap();
            f
        })
        .collect::<Vec<_>>();
    let tol = ShellBooleanOptions::default().tolerance_mm;
    let t = sew_closed_native_region_shell(&faces, tol).unwrap();
    let d = 1. / 1024.;
    for (p, expected) in [
        ([60. + d, 40. + d, 12.5], true),
        ([60. - d, 40. + d, 12.5], false),
        ([50., 40., 12.5], false),
    ] {
        assert_eq!(
            ray_profile::classify_oblique(&t, oblique(p), tol),
            Some(expected),
            "{p:?}"
        );
    }
}
