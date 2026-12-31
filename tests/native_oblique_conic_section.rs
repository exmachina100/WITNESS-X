//! Independently invented true-scale oblique cylinder / planar stock fixture.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    nurbs::Surface,
    orthogonal::{Box3, OrthogonalSolid},
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    trim::UvCurve,
};
#[path = "fixtures/conic_section_solids.rs"]
mod shell_solids;
use shell_solids::*;

fn add(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k] + b[k])
}
fn scale(a: P, s: f64) -> P {
    a.map(|x| x * s)
}
fn unit(a: P) -> P {
    let n = a[0].hypot(a[1]).hypot(a[2]);
    a.map(|x| x / n)
}
fn round(
    start: P,
    direction: P,
    radii: [f64; 2],
    length: f64,
    factor: f64,
) -> NativeHoledTrimShell {
    let z = unit(direction);
    let h = if z[0].abs() < 0.9 {
        [1., 0., 0.]
    } else {
        [0., 1., 0.]
    };
    let n = unit(z);
    let x = unit(cross(cross(n, h), n));
    let y = cross(z, x);
    let point = |h: f64, uv: [f64; 2]| -> P {
        scale(
            add(
                add(add(start, scale(x, uv[0])), scale(y, uv[1])),
                scale(z, h),
            ),
            factor,
        )
    };
    const RING: [[f64; 2]; 8] = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
    ];
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let mut faces = vec![];
    for q in 0..4 {
        let poles = [0., length]
            .into_iter()
            .zip(radii)
            .flat_map(|(h, r)| (0..3).map(move |k| point(h, RING[(2 * q + k) % 8].map(|x| x * r))))
            .collect();
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            poles,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        let o = outline(&s, &[], &[]);
        faces.push((s, o));
    }
    for (r, h) in radii.into_iter().zip([0., length]) {
        let b = 1.25 * r;
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-b, -b], [b, -b], [-b, b], [b, b]]
                .map(|uv| point(h, uv))
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let o = (0..4)
            .map(|q| {
                let uv = |k: usize| RING[(2 * q + k) % 8].map(|x| 0.5 + 0.4 * x);
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    vec![uv(0), uv(1), uv(2)],
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        faces.push((s, o));
    }
    sew(faces, point(0.5 * length, [0.; 2]))
}
fn app_box(hi: P, factor: f64) -> NativeHoledTrimShell {
    let hi = hi.map(|x| x * factor);
    let a = OrthogonalSolid::from_boxes(&[Box3::new([0.; 3], hi).unwrap()]).unwrap();
    let faces = a
        .faces()
        .iter()
        .map(|f| {
            let s = f.surface().unwrap();
            let o = outline(&s, &[], &[]);
            (s, o)
        })
        .collect();
    sew(faces, hi.map(|x| x * 0.5))
}

#[test]
fn compact_true_scale_oblique_cylinder_cut() {
    let a = app_box([450., 300., 200.], 1.);
    let b = round([55., 150., -100.], [3., 0., 4.], [80.; 2], 500., 1.);
    let before = (a.clone(), b.clone());
    let va = 450. * 300. * 200.;
    let vb = std::f64::consts::PI * 80. * 80. * 500.;
    let shared = std::f64::consts::PI * 80. * 80. * 250.;
    let mut fails = vec![];
    for (op, want, genus) in [
        (Union, va + vb - shared, 0),
        (Difference, va - shared, 1),
        (Intersection, shared, 0),
    ] {
        match boolean_shells_flush(&a, &b, op, ShellBooleanOptions::default()) {
            Ok(s) => {
                assert_eq!(s.shells().len(), 1);
                let shell = &s.shells()[0];
                assert_eq!(shell.genus(), genus);
                let originals = [&a, &b];
                for f in shell.faces() {
                    let origin = s.face_source(0, f.id).unwrap();
                    let source = originals[origin.operand]
                        .faces()
                        .iter()
                        .find(|x| x.id == origin.face_id)
                        .unwrap();
                    assert_eq!(source.region.surface(), f.region.surface());
                }
                assert!(shell.faces().iter().all(|f| f.arcs.len() < 32));
                let v = s.measure().volume_mm3;
                assert!((v - want).abs() < 1e-8 * want, "{op:?} {v} {want}");
                let max = shell
                    .edges()
                    .iter()
                    .map(|e| e.evidence.lift_gap_bound_mm)
                    .fold(0., f64::max);
                assert!(max <= ShellBooleanOptions::default().tolerance_mm);
                println!("RAW_CONIC {op:?} volume={v:.12} area={:.12} target={want:.12} F/E/V={}/{}/{} genus={genus} max_gap={max:.12e}",s.measure().area_mm2,shell.faces().len(),shell.edges().len(),shell.vertex_count());
            }
            Err(e) => {
                let d = format!("{e:?}");
                println!(
                    "RAW_CONIC_REFUSED {op:?}: {}",
                    d.chars().take(300).collect::<String>()
                );
                fails.push(op);
            }
        }
    }
    assert_eq!(before, (a, b));
    assert!(fails.is_empty(), "{fails:?}");
}

#[test]
fn compact_true_scale_cap_clipped_oblique_cylinder() {
    let a = app_box([450., 300., 200.], 1.);
    let b = round([100., 150., -40.], [3., 0., 4.], [80.; 2], 340., 1.);
    let before = (a.clone(), b.clone());
    // Actual independent OCCT on the same public original primitives.
    let mut fails = vec![];
    for (op, volume, area) in [
        (Union, 28830682.529688697, 608330.2636929138),
        (Difference, 21994576.915477306, 649761.1239059481),
        (Intersection, 5005423.0845227, 172784.76262832037),
    ] {
        match boolean_shells_flush(&a, &b, op, ShellBooleanOptions::default()) {
            Ok(s) => {
                assert_eq!(s.shells().len(), 1);
                let shell = &s.shells()[0];
                let originals = [&a, &b];
                for f in shell.faces() {
                    let origin = s.face_source(0, f.id).unwrap();
                    let source = originals[origin.operand]
                        .faces()
                        .iter()
                        .find(|x| x.id == origin.face_id)
                        .unwrap();
                    assert_eq!(source.region.surface(), f.region.surface());
                }
                assert!(shell.faces().iter().all(|f| f.arcs.len() < 32));
                let v = s.measure().volume_mm3;
                let ar = s.measure().area_mm2;
                assert!((v - volume).abs() < 1e-4, "{op:?} {v} {volume}");
                assert!((ar - area).abs() < 1e-4, "{op:?} {ar} {area}");
                let max = shell
                    .edges()
                    .iter()
                    .map(|e| e.evidence.lift_gap_bound_mm)
                    .fold(0., f64::max);
                assert!(max <= ShellBooleanOptions::default().tolerance_mm);
                println!("RAW_PARTIAL_CONIC {op:?} volume={v:.12} area={ar:.12} F/E/V={}/{}/{} genus={} max_gap={max:.12e}",shell.faces().len(),shell.edges().len(),shell.vertex_count(),shell.genus());
            }
            Err(e) => {
                println!(
                    "RAW_PARTIAL_CONIC_REFUSED {op:?}: {}",
                    format!("{e:?}").chars().take(300).collect::<String>()
                );
                fails.push(op);
            }
        }
    }
    assert_eq!(before, (a, b));
    assert!(fails.is_empty(), "{fails:?}");
}
