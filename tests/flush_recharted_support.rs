#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell},
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    trim::{FreeTrimRegion, UvCurve},
};
fn rechart(shell: &NativeHoledTrimShell, scale: [f64; 2], shift: [f64; 2]) -> NativeHoledTrimShell {
    let mut faces = shell.faces().to_vec();
    for face in &mut faces {
        let s = face.region.surface();
        let map = |a: &Axis, k: usize| {
            Axis::new(
                a.degree(),
                a.knots().iter().map(|x| x * scale[k] + shift[k]).collect(),
            )
            .unwrap()
        };
        let t = Surface::new(
            map(s.axes().0, 0),
            map(s.axes().1, 1),
            s.poles().to_vec(),
            s.weights().to_vec(),
        )
        .unwrap();
        let mut rings: Vec<Vec<_>> = face
            .region
            .loops()
            .iter()
            .map(|ring| {
                ring.iter()
                    .map(|c| {
                        UvCurve::new(
                            c.axis().clone(),
                            c.poles()
                                .iter()
                                .map(|uv| {
                                    [scale[0] * uv[0] + shift[0], scale[1] * uv[1] + shift[1]]
                                })
                                .collect(),
                            c.weights().to_vec(),
                        )
                        .unwrap()
                    })
                    .collect()
            })
            .collect();
        let outer = rings.remove(0);
        face.region = FreeTrimRegion::new(t, outer, rings).unwrap();
    }
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}
#[test]
fn same_curved_solid_different_rational_chart() {
    let a = cylinder(&UNIT, [0.25, 0.5], 0.5, [0., 1.], 0.);
    let b = rechart(&a, [2., 4.], [0., 0.]);
    assert_ne!(a, b);
    let mut max_jet = 0.0_f64;
    for (fa, fb) in a.faces().iter().zip(b.faces()) {
        for i in 0..=12 {
            for j in 0..=12 {
                let uv = [i as f64 / 12., j as f64 / 12.];
                let ja = fa.region.surface().jet_ordered(uv[0], uv[1], 3).unwrap();
                let jb = fb
                    .region
                    .surface()
                    .jet_ordered(2. * uv[0], 4. * uv[1], 3)
                    .unwrap();
                for u in 0..=3 {
                    for v in 0..=3 - u {
                        let scale = 2_f64.powi(u as i32) * 4_f64.powi(v as i32);
                        let d = (0..3)
                            .map(|k| (ja[u][v][k] - scale * jb[u][v][k]).powi(2))
                            .sum::<f64>()
                            .sqrt();
                        max_jet = max_jet.max(d);
                    }
                }
            }
        }
    }
    assert!(max_jet < 1e-10, "world three-jet residual {max_jet}");
    println!("original support chart world three-jet max {max_jet:e} across 1014 stations");
    let volume = std::f64::consts::PI * 0.25;
    for (left, right) in [(&a, &b), (&b, &a)] {
        for (op, exact) in [(Union, volume), (Intersection, volume), (Difference, 0.)] {
            let r = boolean_shells_flush(left, right, op, ShellBooleanOptions::default()).unwrap();
            println!(
                "rechart {op:?} analytic volume error {:e}",
                (r.measure().volume_mm3 - exact).abs()
            );
            assert!((r.measure().volume_mm3 - exact).abs() < 1e-7);
            assert_eq!(r.shells().len(), usize::from(exact > 0.));
            if exact > 0. {
                let area = std::f64::consts::PI * 1.5;
                assert!((r.measure().area_mm2 - area).abs() < 1e-7);
                assert_eq!(r.shells()[0], *left);
            }
            for shell in r.shells() {
                assert_eq!(shell.euler_characteristic(), 2);
                assert_eq!(shell.genus(), 0);
            }
        }
    }
}

#[test]
fn recharted_rational_bore_plug_restores_box() {
    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let tool = cylinder(&UNIT, [0.5, 0.5], 0.25, [0., 1.], 0.);
    let o = ShellBooleanOptions::default();
    let cut = boolean_shells_flush(&a, &tool, Difference, o).unwrap();
    let hole = &cut.shells()[0];
    assert_eq!(hole.genus(), 1);
    let plug = rechart(&tool, [2., 4.], [2., -4.]);
    for (l, r) in [(hole, &plug), (&plug, hole)] {
        let union = boolean_shells_flush(l, r, Union, o).unwrap();
        assert_eq!(union.shells().len(), 1);
        let s = &union.shells()[0];
        assert_eq!(s.genus(), 0);
        assert_eq!(s.euler_characteristic(), 2);
        assert!((union.measure().volume_mm3 - 1.).abs() < 1e-7);
        assert!((union.measure().area_mm2 - 6.).abs() < 1e-7);
        println!("bore plug volume error {:e}, area error {:e}, topology {}F{}E{}V; paired lift max {:e}",
            (union.measure().volume_mm3-1.).abs(), (union.measure().area_mm2-6.).abs(),
            s.faces().len(),s.edges().len(),s.vertex_count(),
            s.edges().iter().map(|e|e.evidence.lift_gap_bound_mm).fold(0_f64,f64::max));
        assert!(s
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= o.tolerance_mm));
        let common = boolean_shells_flush(l, r, Intersection, o).unwrap();
        assert!(common.shells().is_empty());
    }
    assert!((cut.measure().volume_mm3 - (1. - std::f64::consts::PI / 16.)).abs() < 1e-7);
}

#[test]
fn recharted_nearby_rational_surfaces_are_not_equivalent() {
    let outer = cylinder(&UNIT, [0.5, 0.5], 0.5, [0., 1.], 0.);
    let inner0 = cylinder(&UNIT, [0.5, 0.5], 0.499, [0., 1.], 0.);
    let inner = rechart(&inner0, [2., 4.], [0., 0.]);
    let o = ShellBooleanOptions::default();
    let diff = boolean_shells_flush(&outer, &inner, Difference, o).unwrap();
    assert_eq!(diff.shells().len(), 1);
    assert_eq!(diff.shells()[0].genus(), 1);
    let exact = std::f64::consts::PI * (0.5_f64.powi(2) - 0.499_f64.powi(2));
    assert!((diff.measure().volume_mm3 - exact).abs() < 1e-7);
    println!(
        "distinct chart annulus analytic volume error {:e}; paired lift max {:e}",
        (diff.measure().volume_mm3 - exact).abs(),
        diff.shells()[0]
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0_f64, f64::max)
    );
    assert!(diff.shells()[0]
        .edges()
        .iter()
        .all(|e| e.evidence.lift_gap_bound_mm <= o.tolerance_mm));
}
