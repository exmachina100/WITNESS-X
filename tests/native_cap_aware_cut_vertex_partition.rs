//! Independently invented same-physical-geometry tool with many exact
//! planar side panels. No downstream private coordinates or source data.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    nurbs::Surface,
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, measure_shell, NativeSolid, ShellBooleanOptions},
    trim::UvCurve,
};
#[path = "fixtures/conic_section_solids.rs"]
mod fixture;
use fixture::{axis, line, outline, sew, P};
fn add(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] + b[i])
}
fn plane(o: P, u: P, v: P) -> Surface {
    Surface::new(
        axis(1, 0., &[], 1.),
        axis(1, 0., &[], 1.),
        vec![o, add(o, u), add(o, v), add(add(o, u), v)],
        vec![1.; 4],
    )
    .unwrap()
}
fn ring(p: &[[f64; 2]]) -> Vec<UvCurve> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| line(a, b))
        .collect()
}
fn stock() -> NativeHoledTrimShell {
    let x = [640., 0., 0.];
    let y = [0., 640., 0.];
    let z = [0., 0., 64.];
    let bottom = plane([0.; 3], x, y);
    let top = plane(z, x, y);
    // The upper edge only is 128 exact dyadic arcs. There are no
    // original matching non-corner vertices on opposite domain sides.
    let breaks: Vec<_> = (1..128).map(|i| i as f64 / 128.).collect();
    let mut tp = vec![[0., 0.], [1., 0.], [1., 1.]];
    tp.extend(breaks.iter().rev().map(|&u| [u, 1.]));
    tp.push([0., 1.]);
    let mut parts = vec![
        (bottom.clone(), outline(&bottom, &[], &[])),
        (top, ring(&tp)),
    ];
    for (o, u, segmented) in [
        ([0.; 3], x, false),
        (y, x, true),
        ([0.; 3], y, false),
        (x, y, false),
    ] {
        let s = plane(o, u, z);
        let r = if segmented {
            let mut p = vec![[0., 0.], [1., 0.], [1., 1.]];
            p.extend(breaks.iter().rev().map(|&u| [u, 1.]));
            p.push([0., 1.]);
            ring(&p)
        } else {
            outline(&s, &[], &[])
        };
        parts.push((s, r));
    }
    sew(parts, [320., 320., 32.])
}
fn panel_tool() -> NativeHoledTrimShell {
    // 192 panels at 4 mm each, odd X stations so the stock crosses
    // the first/last panel interiors, not their joining vertex.
    // The original shell remains below the unchanged 256-face cap.
    let mut parts = Vec::new();
    for i in 0..192 {
        let x = -63. + 4. * i as f64;
        let s = plane([x, 320., 32.], [4., 0., 0.], [0., 0., 64.]);
        let r = outline(&s, &[], &[]);
        parts.push((s, r));
    }
    let s = plane([-63., 800., 32.], [768., 0., 0.], [0., 0., 64.]);
    let r = outline(&s, &[], &[]);
    parts.push((s, r));
    for z in [32., 96.] {
        let s = plane([-63., 320., z], [768., 0., 0.], [0., 480., 0.]);
        let mut p: Vec<_> = (0..=192).map(|i| [i as f64 / 192., 0.]).collect();
        p.extend([[1., 1.], [0., 1.]]);
        parts.push((s, ring(&p)));
    }
    for x in [-63., 705.] {
        let s = plane([x, 320., 32.], [0., 480., 0.], [0., 0., 64.]);
        let r = outline(&s, &[], &[]);
        parts.push((s, r));
    }
    sew(parts, [321., 560., 64.])
}
fn assert_tool(t: &NativeHoledTrimShell) {
    assert_eq!(t.faces().len(), 197);
    assert_eq!(t.genus(), 0);
    assert_eq!(t.euler_characteristic(), 2);
    assert!(t.faces().iter().all(|f| f.arcs.len() <= 256));
    let m = measure_shell(t).unwrap();
    let v = 768. * 480. * 64.;
    let a = 2. * (768. * 480. + 768. * 64. + 480. * 64.);
    assert!((m.volume_mm3 - v).abs() <= 1e-4, "{m:?}");
    assert!((m.area_mm2 - a).abs() <= 1e-5, "{m:?}");
}
fn assert_all_supports(result: &NativeSolid, a: &NativeHoledTrimShell, b: &NativeHoledTrimShell) {
    for (i, shell) in result.shells().iter().enumerate() {
        for f in shell.faces() {
            let provenance = result.face_source(i, f.id).unwrap();
            let source = [a, b][provenance.operand]
                .faces()
                .iter()
                .find(|x| x.id == provenance.face_id)
                .unwrap();
            assert_eq!(f.region.surface(), source.region.surface());
            assert!(f.arcs.len() <= 256);
        }
        assert!(shell
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
    }
}
#[test]
fn independent_many_panel_tool_is_closed_original_source() {
    let b = panel_tool();
    assert_tool(&b);
}
#[test]
fn asymmetric_unsaturated_stock_many_panel_contact_requires_cut_vertex_partitions() {
    let a = stock();
    assert_eq!(a.faces()[1].arcs.len(), 131);
    assert_eq!(a.genus(), 0);
    let b = panel_tool();
    assert_tool(&b);
    let source = (a.clone(), b.clone());
    let (va, vb) = (640. * 640. * 64., 768. * 480. * 64.);
    let inter = 640. * 320. * 32.;
    let (aa, ab) = (
        2. * (640. * 640. + 2. * 640. * 64.),
        2. * (768. * 480. + 768. * 64. + 480. * 64.),
    );
    let (a_in, b_in) = (245760., 225280.);
    for (op, ev, ea) in [
        (Union, va + vb - inter, aa + ab - a_in - b_in),
        (Difference, va - inter, aa - a_in + b_in),
        (Intersection, inter, a_in + b_in),
    ] {
        let r = boolean_shells_flush(&a, &b, op, ShellBooleanOptions::default())
            .unwrap_or_else(|e| panic!("independent 192-panel tool {op:?}: {e:?}"));
        assert_eq!(r.shells().len(), 1);
        let sh = &r.shells()[0];
        assert_eq!(sh.genus(), 0);
        assert_eq!(sh.euler_characteristic(), 2);
        assert_all_supports(&r, &a, &b);
        let m = r.measure();
        assert!(
            (m.volume_mm3 - ev).abs() <= 1e-4,
            "{op:?} {m:?} expected {ev}"
        );
        assert!(
            (m.area_mm2 - ea).abs() <= 1e-5,
            "{op:?} {m:?} expected {ea}"
        );
        println!(
            "independent paneled {op:?}: {}F/{}E/{}V; Vgap {:.9e}, Agap {:.9e}",
            sh.faces().len(),
            sh.edges().len(),
            sh.vertex_count(),
            (m.volume_mm3 - ev).abs(),
            (m.area_mm2 - ea).abs()
        );
    }
    assert_eq!(&a, &source.0);
    assert_eq!(b, source.1);
}

fn physical_half_scale_saturated_stock() -> NativeHoledTrimShell {
    // These are the actual physical source dimensions, not an application
    // scaling wrapper. The 256 original top pcurves are exact dyadics.
    let x = [320., 0., 0.];
    let y = [0., 320., 0.];
    let z = [0., 0., 32.];
    let l = plane([0.; 3], x, y);
    let u = plane(z, x, y);
    let breaks = (1..64).map(|i| i as f64 / 64.).collect::<Vec<_>>();
    let mut parts = vec![
        (l.clone(), outline(&l, &[], &[])),
        (u.clone(), outline(&u, &breaks, &breaks)),
    ];
    for (o, d) in [([0.; 3], x), (y, x), ([0.; 3], y), (x, y)] {
        let s = plane(o, d, z);
        let mut p = vec![[0., 0.], [1., 0.], [1., 1.]];
        p.extend(breaks.iter().rev().map(|&u| [u, 1.]));
        p.push([0., 1.]);
        parts.push((s, ring(&p)));
    }
    sew(parts, [160., 160., 16.])
}
fn physical_skew_prism() -> NativeHoledTrimShell {
    let u = [16., 8., 0.];
    let v = [-8., 16., 0.];
    let w = [4., 2., 32.];
    let o = [156., 148., 16.];
    let mut parts = Vec::new();
    for (p, x, y) in [
        (o, u, v),
        (add(o, w), u, v),
        (o, u, w),
        (add(o, v), u, w),
        (o, v, w),
        (add(o, u), v, w),
    ] {
        let s = plane(p, x, y);
        let r = outline(&s, &[], &[]);
        parts.push((s, r));
    }
    sew(
        parts,
        add(
            o,
            add(
                add(u.map(|x| x * 0.5), v.map(|x| x * 0.5)),
                w.map(|x| x * 0.5),
            ),
        ),
    )
}
#[test]
fn strict_cap_skew_prism_requires_certified_generic_contact_retry() {
    use witness_x::{
        shell_boolean::{boolean_shells, ShellBooleanError},
        trim::ArrangementError,
    };
    let a = physical_half_scale_saturated_stock();
    let b = physical_skew_prism();
    assert_eq!(a.faces()[1].arcs.len(), 256);
    assert_eq!(a.genus(), 0);
    assert_eq!(b.genus(), 0);
    assert_eq!(a.euler_characteristic(), 2);
    assert_eq!(b.euler_characteristic(), 2);
    let source = (a.clone(), b.clone());
    let v = 320. * 320. * 32.;
    let area = 2. * (320. * 320. + 2. * 320. * 32.);
    let overlap = 320. * 16.;
    let extra = 256_f64.hypot(512.) + 512_f64.hypot(256.).hypot(80.);
    for (op, ev, ea) in [
        (Union, v + overlap, area + extra),
        (Difference, v - overlap, area + extra),
        (Intersection, overlap, 2. * 320. + extra),
    ] {
        let strict = boolean_shells(&a, &b, op, ShellBooleanOptions::default());
        assert!(
            matches!(
                strict,
                Err(ShellBooleanError::Arrangement {
                    source: ArrangementError::InvalidFace {
                        source: witness_x::Error::InvalidInput,
                        ..
                    },
                    ..
                })
            ),
            "strict case {op:?}: {strict:?}"
        );
        let r = boolean_shells_flush(&a, &b, op, ShellBooleanOptions::default())
            .unwrap_or_else(|e| panic!("strict cap skew {op:?}: {e:?}"));
        assert_eq!(r.shells().len(), 1);
        assert_eq!(r.shells()[0].genus(), 0);
        assert_all_supports(&r, &a, &b);
        let m = r.measure();
        assert!(
            (m.volume_mm3 - ev).abs() <= 1e-4,
            "{op:?} {m:?} expected {ev}"
        );
        assert!(
            (m.area_mm2 - ea).abs() <= 1e-5,
            "{op:?} {m:?} expected {ea}"
        );
        println!(
            "strict cap skew {op:?}: {}F/{}E/{}V; Vgap {:.9e}, Agap {:.9e}",
            r.shells()[0].faces().len(),
            r.shells()[0].edges().len(),
            r.shells()[0].vertex_count(),
            (m.volume_mm3 - ev).abs(),
            (m.area_mm2 - ea).abs()
        );
    }
    assert_eq!((a, b), source);
}
