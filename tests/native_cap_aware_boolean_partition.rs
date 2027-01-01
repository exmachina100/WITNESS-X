//! Independently invented public true-size control. All geometry here is
//! analytic and unrelated to downstream private fixtures.
use std::f64::consts::PI;
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    nurbs::Surface,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, measure_shell, NativeSolid, ShellBooleanOptions},
    solid_fillet::{CylinderRimSolid, OrthogonalBoxSolid},
    trim::{FreeTrimRegion, UvCurve},
};
#[path = "fixtures/conic_section_solids.rs"]
mod fixture;
use fixture::{axis, line, outline, sew, P};

fn plane(o: P, u: P, v: P) -> Surface {
    Surface::new(
        axis(1, 0., &[], 1.),
        axis(1, 0., &[], 1.),
        [o, add(o, u), add(o, v), add(add(o, u), v)].to_vec(),
        vec![1.; 4],
    )
    .unwrap()
}
fn add(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] + b[i])
}
fn ring(points: &[[f64; 2]]) -> Vec<UvCurve> {
    points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&a, &b)| line(a, b))
        .collect()
}
fn stock(n: usize, origin: P) -> NativeHoledTrimShell {
    assert!(n == 63 || n == 64);
    let x = [640., 0., 0.];
    let y = [0., 640., 0.];
    let z = [0., 0., 64.];
    let bottom = plane(origin, x, y);
    let top = plane(add(origin, z), x, y);
    // 64 mode is wholly dyadic; 63 control is 63 intervals from removing
    // an original interior break, not a different rational sampling law.
    let breaks = (1..n).map(|i| i as f64 / 64.).collect::<Vec<_>>();
    let top_ring = outline(&top, &breaks, &breaks);
    let mut parts = vec![
        (bottom.clone(), outline(&bottom, &[], &[])),
        (top, top_ring),
    ];
    for (o, u) in [
        (origin, x),
        (add(origin, y), x),
        (origin, y),
        (add(origin, x), y),
    ] {
        let s = plane(o, u, z);
        let mut p = vec![[0., 0.], [1., 0.], [1., 1.]];
        p.extend(breaks.iter().rev().map(|&u| [u, 1.]));
        p.push([0., 1.]);
        parts.push((s, ring(&p)));
    }
    sew(parts, add(origin, [320., 320., 32.]))
}
fn assert_source(s: &NativeHoledTrimShell, n: usize) {
    assert_eq!(s.faces().len(), 6);
    assert_eq!(s.faces()[1].arcs.len(), n * 4);
    assert_eq!(s.edges().len(), n * 4 + 8);
    assert_eq!(s.vertex_count(), n * 4 + 4);
    assert_eq!(s.euler_characteristic(), 2);
    assert_eq!(s.genus(), 0);
    let m = measure_shell(s).unwrap();
    assert!((m.volume_mm3 - 640. * 640. * 64.).abs() <= 1e-4, "{m:?}");
    assert!(
        (m.area_mm2 - 2. * (640. * 640. + 2. * 640. * 64.)).abs() <= 1e-5,
        "{m:?}"
    );
}
fn assert_divider(result: &NativeSolid, old: &NativeHoledTrimShell) {
    let shell = &result.shells()[0];
    let top_id = old.faces()[1].id;
    let top: Vec<_> = shell
        .faces()
        .iter()
        .filter(|f| {
            result
                .face_source(0, f.id)
                .is_some_and(|x| x.operand == 0 && x.face_id == top_id)
        })
        .collect();
    assert_eq!(top.len(), 2);
    assert!(top
        .iter()
        .all(|f| f.region.surface() == old.faces()[1].region.surface()));
    let curves: Vec<_> = top
        .iter()
        .flat_map(|f| f.region.loops().iter().flatten())
        .collect();
    for original in &old.faces()[1].region.loops()[0] {
        let reverse = original.reversed_bezier().unwrap();
        assert_eq!(
            curves
                .iter()
                .filter(|c| ***c == *original || ***c == reverse)
                .count(),
            1,
            "original perimeter arc lost or duplicated: {:?}",
            original.poles()
        );
    }
    let seam: Vec<_> = shell
        .edges()
        .iter()
        .filter(|e| e.uses.iter().all(|u| top.iter().any(|f| f.id == u.face_id)))
        .collect();
    assert_eq!(seam.len(), 1);
    let e = seam[0];
    assert_eq!(
        e.uses[0].vertices,
        [e.uses[1].vertices[1], e.uses[1].vertices[0]]
    );
    assert!(e.evidence.lift_gap_bound_mm <= 1e-6);
    let seam_curves = e.uses.map(|u| {
        let (r, i) = shell.ring_arc(u.face_id, u.arc_index).unwrap();
        &shell
            .faces()
            .iter()
            .find(|f| f.id == u.face_id)
            .unwrap()
            .region
            .loops()[r][i]
    });
    assert_eq!(seam_curves[0].axis().degree(), 1);
    assert!(
        seam_curves[0] == seam_curves[1]
            || seam_curves[0].reversed_bezier().unwrap() == *seam_curves[1]
    );
    let [p, q] = [seam_curves[0].poles()[0], seam_curves[0].poles()[1]];
    assert!(
        (p[0] == q[0] && [p[1], q[1]].contains(&0.) && [p[1], q[1]].contains(&1.))
            || (p[1] == q[1] && [p[0], q[0]].contains(&0.) && [p[0], q[0]].contains(&1.))
    );
    println!("actual protected 256 original perimeter arcs, exact shared divider, paired bound {:.9e} mm",e.evidence.lift_gap_bound_mm);
}
#[test]
fn independent_segmented_affine_stock_is_a_valid_closed_source() {
    for n in [63, 64] {
        let a = stock(n, [0.; 3]);
        assert_source(&a, n);
        assert!(FreeTrimRegion::new(
            a.faces()[1].region.surface().clone(),
            a.faces()[1].region.loops()[0].clone(),
            vec![]
        )
        .is_ok());
    }
}
#[test]
fn true_scale_cap_saturated_affine_stock_round_tool_all_operations() {
    let a = stock(64, [0.; 3]);
    assert_source(&a, 64);
    let r = 32.;
    let b = CylinderRimSolid::new([320., 320.], 32., r, 64., 0.).unwrap();
    let source = a.clone();
    let tool = b.shell().clone();
    let v = 640. * 640. * 64.;
    let common = PI * r * r * 32.;
    let area = 2. * (640. * 640. + 2. * 640. * 64.);
    let extra = 2. * PI * r * 32.;
    for (op, ev, ea) in [
        (Union, v + common, area + extra),
        (Difference, v - common, area + extra),
        (Intersection, common, 2. * PI * r * r + extra),
    ] {
        let result = boolean_shells_flush(&a, b.shell(), op, ShellBooleanOptions::default())
            .unwrap_or_else(|e| panic!("independent cap-saturated operation {op:?}: {e:?}"));
        assert_eq!(result.shells().len(), 1);
        let shell = &result.shells()[0];
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.euler_characteristic(), 2);
        assert!(shell.faces().iter().all(|f| f.arcs.len() <= 256));
        if op != Intersection {
            assert_divider(&result, &a);
        }
        assert!(shell
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
        let m = result.measure();
        assert!(
            (m.volume_mm3 - ev).abs() <= 1e-4,
            "{op:?} {m:?} expected {ev}"
        );
        assert!(
            (m.area_mm2 - ea).abs() <= 1e-5,
            "{op:?} {m:?} expected {ea}"
        );
        println!(
            "cap-saturated {op:?}: {}F/{}E/{}V; Vgap {:.9e}, Agap {:.9e}",
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            (m.volume_mm3 - ev).abs(),
            (m.area_mm2 - ea).abs()
        );
    }
    assert_eq!(a, source);
    assert_eq!(b.shell(), &tool);
}

#[test]
fn independent_closed_cut_explicitly_refuses_only_overcap_region_before_solver() {
    use witness_x::trim::{arrange_free_region, ArrangementCut, ArrangementError};
    let stock = stock(64, [0.; 3]);
    let top = &stock.faces()[1].region;
    let cut = ArrangementCut {
        curves: ring(&[
            [0.4375, 0.4375],
            [0.5625, 0.4375],
            [0.5625, 0.5625],
            [0.4375, 0.5625],
        ]),
        ends: None,
    };
    let got = arrange_free_region(top, &[cut]);
    assert!(
        matches!(
            got,
            Err(ArrangementError::InvalidFace {
                source: witness_x::Error::InvalidInput,
                ..
            })
        ),
        "{got:?}"
    );
}
#[test]
fn true_scale_cap_saturated_affine_stock_orthogonal_tool_all_operations() {
    let a = stock(64, [0.; 3]);
    assert_source(&a, 64);
    let b = OrthogonalBoxSolid::new([288., 288., 32.], [352., 352., 96.]).unwrap();
    let source = a.clone();
    let tool = b.shell().clone();
    let v = 640. * 640. * 64.;
    let common = 64. * 64. * 32.;
    let area = 2. * (640. * 640. + 2. * 640. * 64.);
    let extra = 4. * 64. * 32.;
    for (op, ev, ea) in [
        (Union, v + common, area + extra),
        (Difference, v - common, area + extra),
        (Intersection, common, 2. * 64. * 64. + extra),
    ] {
        let result = boolean_shells_flush(&a, b.shell(), op, ShellBooleanOptions::default())
            .unwrap_or_else(|e| {
                panic!("independent cap-saturated orthogonal operation {op:?}: {e:?}")
            });
        assert_eq!(result.shells().len(), 1);
        let shell = &result.shells()[0];
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.euler_characteristic(), 2);
        assert!(shell.faces().iter().all(|f| f.arcs.len() <= 256));
        if op != Intersection {
            assert_divider(&result, &a);
        }
        assert!(shell
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
        let m = result.measure();
        assert!(
            (m.volume_mm3 - ev).abs() <= 1e-4,
            "{op:?} {m:?} expected {ev}"
        );
        assert!(
            (m.area_mm2 - ea).abs() <= 1e-5,
            "{op:?} {m:?} expected {ea}"
        );
        println!(
            "cap-saturated orthogonal {op:?}: {}F/{}E/{}V; Vgap {:.9e}, Agap {:.9e}",
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            (m.volume_mm3 - ev).abs(),
            (m.area_mm2 - ea).abs()
        );
    }
    assert_eq!(a, source);
    assert_eq!(b.shell(), &tool);
}

#[test]
fn translated_round_tool_constructor_refusal_remains_an_explicit_source_limit() {
    // No new sewing tolerance or kernel behavior: this upstream source
    // constructor refusal occurred before the cap-divider was called.
    let origin = [1024., -512., 128.];
    assert!(matches!(
        CylinderRimSolid::new(
            [origin[0] + 320., origin[1] + 320.],
            origin[2] + 32.,
            32.,
            64.,
            0.
        ),
        Err(witness_x::solid_fillet::SolidFilletError::Sewing)
    ));
}
#[test]
fn exact_translated_cap_saturated_orthogonal_union_repeats_and_preserves_material() {
    let origin = [1024., -512., 128.];
    let a = stock(64, origin);
    assert_source(&a, 64);
    let b = OrthogonalBoxSolid::new(
        add(origin, [288., 288., 32.]),
        add(origin, [352., 352., 96.]),
    )
    .unwrap();
    let x = boolean_shells_flush(&a, b.shell(), Union, ShellBooleanOptions::default()).unwrap();
    let y = boolean_shells_flush(&a, b.shell(), Union, ShellBooleanOptions::default()).unwrap();
    assert_eq!(x, y);
    assert_eq!(x.shells().len(), 1);
    assert_eq!(x.shells()[0].genus(), 0);
    assert_divider(&x, &a);
    assert!(x.shells()[0]
        .edges()
        .iter()
        .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
    let m = x.measure();
    let ev = 640. * 640. * 64. + 64. * 64. * 32.;
    let ea = 2. * (640. * 640. + 2. * 640. * 64.) + 4. * 64. * 32.;
    assert!((m.volume_mm3 - ev).abs() <= 1e-4);
    assert!((m.area_mm2 - ea).abs() <= 1e-5);
    println!(
        "translated cap-saturated orthogonal Union: {}F/{}E/{}V; Vgap {:.9e}, Agap {:.9e}",
        x.shells()[0].faces().len(),
        x.shells()[0].edges().len(),
        x.shells()[0].vertex_count(),
        (m.volume_mm3 - ev).abs(),
        (m.area_mm2 - ea).abs()
    );
}
