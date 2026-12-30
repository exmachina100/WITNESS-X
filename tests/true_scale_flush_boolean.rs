//! Raw WITNESS-3DX 0475ce3 construction charts at physical millimetre scale.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    nurbs::Surface,
    orthogonal::{Box3, OrthogonalSolid},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    trim::{FreeTrimRegion, UvCurve},
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::{axis, cross, dist, dot, outline, sub, Frame, UNIT};
fn assemble(parts: Vec<(Surface, Vec<UvCurve>)>, center: [f64; 3]) -> NativeHoledTrimShell {
    let mut points: Vec<[f64; 3]> = vec![];
    let mut edges: Vec<([u64; 2], [f64; 3])> = vec![];
    let faces = parts
        .into_iter()
        .enumerate()
        .map(|(i, (s, ring))| {
            let at = |uv: [f64; 2]| s.jet_ordered(uv[0], uv[1], 1).unwrap();
            let mut arcs = vec![];
            for c in &ring {
                let mut vertex = |p: [f64; 3]| {
                    points
                        .iter()
                        .position(|q| dist(*q, p) < 1e-7)
                        .unwrap_or_else(|| {
                            points.push(p);
                            points.len() - 1
                        }) as u64
                        + 1
                };
                let vertices = [
                    vertex(at(c.poles()[0])[0][0]),
                    vertex(at(*c.poles().last().unwrap())[0][0]),
                ];
                let key = [vertices[0].min(vertices[1]), vertices[0].max(vertices[1])];
                let middle = at(c.jet(0.5).unwrap()[0])[0][0];
                let e = edges
                    .iter()
                    .position(|(v, p)| *v == key && dist(*p, middle) < 1e-7)
                    .unwrap_or_else(|| {
                        edges.push((key, middle));
                        edges.len() - 1
                    });
                arcs.push(NativeSewArc {
                    edge_id: e as u64 + 1,
                    vertices,
                });
            }
            let j = at(ring[0].poles()[0]);
            let n = cross(j[1][0], j[0][1]);
            NativeSewFace {
                id: i as u64 + 1,
                reversed: dot(n, sub(j[0][0], center)) < 0.,
                region: FreeTrimRegion::new(s, ring, vec![]).unwrap(),
                arcs,
            }
        })
        .collect::<Vec<_>>();
    // The app's Shell::sewn input construction retries only seam/vertex
    // failures at its explicit documented tolerances. Raw operation still
    // uses unchanged default 1e-6 mm.
    for tol in [1e-6, 1e-5, 1e-4, 1e-3] {
        match sew_closed_native_region_shell(&faces, tol) {
            Ok(shell) => return shell,
            Err(
                witness_x::sewing::NativeSewError::VertexGap { .. }
                | witness_x::sewing::NativeSewError::Seam { .. },
            ) => {}
            Err(e) => panic!("original app input sewing: {e:?}"),
        }
    }
    panic!("original app input sewing exhausted")
}
fn box_app(hi: [f64; 3]) -> NativeHoledTrimShell {
    let s = OrthogonalSolid::from_boxes(&[Box3::new([0.; 3], hi).unwrap()]).unwrap();
    let parts = s
        .faces()
        .iter()
        .map(|f| {
            let s = f.surface().unwrap();
            let r = outline(&s, &[], &[]);
            (s, r)
        })
        .collect();
    assemble(parts, hi.map(|x| x * 0.5))
}
fn cyl_app(origin: [f64; 3], m: Frame, r: f64, h: f64) -> NativeHoledTrimShell {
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
    let up = |z: f64, [x, y]: [f64; 2]| {
        std::array::from_fn(|k| {
            let p = origin[k] + m[0][k] * x + m[1][k] * y;
            p + m[2][k] * z
        })
    };
    let mut parts = vec![];
    for q in 0..4 {
        let mut p = vec![];
        for z in [0., h] {
            for k in 0..3 {
                p.push(up(z, RING[(2 * q + k) % 8].map(|x| x * r)));
            }
        }
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            p,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        let o = outline(&s, &[], &[]);
        parts.push((s, o));
    }
    for z in [0., h] {
        let b = 1.25 * r;
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-b, -b], [b, -b], [-b, b], [b, b]]
                .map(|p| up(z, p))
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let o = (0..4)
            .map(|q| {
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    (0..3)
                        .map(|k| RING[(2 * q + k) % 8].map(|x| 0.5 + 0.4 * x))
                        .collect(),
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        parts.push((s, o));
    }
    assemble(parts, up(h * 0.5, [0., 0.]))
}
fn evidence(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
    expected: f64,
) {
    let prior = (a.clone(), b.clone());
    let actual = boolean_shells_flush(a, b, op, ShellBooleanOptions::default());
    if let Err(e) = &actual {
        eprintln!(
            "raw {op:?} error: {}",
            format!("{e:?}").chars().take(1600).collect::<String>()
        );
    }
    let r = actual.unwrap();
    assert_eq!(prior, (a.clone(), b.clone()));
    let v = r.measure().volume_mm3;
    eprintln!(
        "raw {op:?} volume={v:.9}, expected={expected:.9}, absolute error={:.3e}",
        (v - expected).abs()
    );
    assert!((v - expected).abs() <= 1e-8 * expected.max(1.));
    assert_eq!(r.shells().len(), 1);
    assert_eq!(r.shells()[0].genus(), 0);
    for f in r.shells()[0].faces() {
        let src = r.face_source(0, f.id).unwrap();
        let shell = if src.operand == 0 { a } else { b };
        let owner = shell.faces().iter().find(|g| g.id == src.face_id).unwrap();
        assert_eq!(f.region.surface(), owner.region.surface());
    }
    assert!(r.shells()[0]
        .edges()
        .iter()
        .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
}
#[test]
fn raw_true_scale_default_edge_crossing_cylinder() {
    for scale in [1., 0.1] {
        let hi = [450., 180., 140.].map(|x| x * scale);
        let a = box_app(hi);
        let b = cyl_app(
            [90., 50., 10.].map(|x| x * scale),
            [[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]],
            36. * scale,
            50. * scale,
        );
        let (r, h, d) = (36. * scale, 50. * scale, 10. * scale);
        let area = std::f64::consts::PI * r * r;
        let common = h * (area - r * r * (d / r).acos() + d * (r * r - d * d).sqrt());
        let va = hi.into_iter().product::<f64>();
        let vb = area * h;
        for (op, v) in [
            (Union, va + vb - common),
            (Difference, va - common),
            (Intersection, common),
        ] {
            evidence(&a, &b, op, v);
        }
    }
}
#[test]
fn raw_true_scale_axial_cylinder_boss() {
    for scale in [1., 0.1] {
        let hi = [1000., 600., 400.].map(|x| x * scale);
        let a = box_app(hi);
        let b = cyl_app(
            [500., 300., 100.].map(|x| x * scale),
            UNIT,
            120. * scale,
            900. * scale,
        );
        let area = std::f64::consts::PI * (120. * scale).powi(2);
        let va = hi.into_iter().product::<f64>();
        let vb = area * 900. * scale;
        let common = area * 300. * scale;
        for (op, v) in [
            (Union, va + vb - common),
            (Difference, va - common),
            (Intersection, common),
        ] {
            evidence(&a, &b, op, v);
        }
    }
}

#[test]
fn raw_app_4500mm_wheel_arch() {
    let scale = 10.;
    let hi = [450., 180., 140.].map(|x| x * scale);
    let a = box_app(hi);
    let b = cyl_app(
        [90., 50., 10.].map(|x| x * scale),
        [[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]],
        36. * scale,
        50. * scale,
    );
    let (r, h, d) = (36. * scale, 50. * scale, 10. * scale);
    let area = std::f64::consts::PI * r * r;
    let common = h * (area - r * r * (d / r).acos() + d * (r * r - d * d).sqrt());
    let va = hi.into_iter().product::<f64>();
    let vb = area * h;
    for (op, v) in [
        (Union, va + vb - common),
        (Difference, va - common),
        (Intersection, common),
    ] {
        evidence(&a, &b, op, v);
    }
}
fn sequence(k: f64) {
    let mut plate = box_app([450., 200., 12.].map(|x| x * k));
    let mut left = 450. * 200. * 12. * k * k * k;
    for i in 0..32 {
        let (x, y) = (25. + 50. * (i % 8) as f64, 25. + 50. * (i / 8) as f64);
        let r = (4. + (i % 5) as f64 * 3.) * k;
        let h = cyl_app([x * k, y * k, 0.], UNIT, r, 12. * k);
        let out = boolean_shells_flush(&plate, &h, Difference, ShellBooleanOptions::default())
            .unwrap_or_else(|e| panic!("scale {k} hole {}: {:?}", i + 1, e));
        left -= std::f64::consts::PI * r * r * 12. * k;
        assert!((out.measure().volume_mm3 - left).abs() <= 1e-6 * left.abs());
        assert_eq!(out.shells().len(), 1);
        assert_eq!(out.shells()[0].genus(), i + 1);
        assert!(out.shells()[0]
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
        for f in out.shells()[0].faces() {
            let src = out.face_source(0, f.id).unwrap();
            let a = if src.operand == 0 { &plate } else { &h };
            assert_eq!(
                f.region.surface(),
                a.faces()
                    .iter()
                    .find(|g| g.id == src.face_id)
                    .unwrap()
                    .region
                    .surface()
            );
        }
        plate = out.shells()[0].clone();
        eprintln!(
            "scale {k} hole {}: {}F/{}E/{}V, volume error {:.9e}",
            i + 1,
            plate.faces().len(),
            plate.edges().len(),
            plate.vertex_count(),
            (out.measure().volume_mm3 - left).abs()
        );
    }
}
#[test]
fn raw_app_32_sequential_small_holes() {
    sequence(0.01);
}
#[test]
fn raw_app_32_sequential_full_holes() {
    sequence(1.);
}
