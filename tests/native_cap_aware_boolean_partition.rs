//! Independently invented public true-size control. All geometry here is
//! analytic and unrelated to downstream private fixtures.
use std::f64::consts::PI;
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    nurbs::Surface,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    solid_fillet::CylinderRimSolid,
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
