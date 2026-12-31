//! Standalone synthetic C43 true-scale rational Boolean fixtures.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    nurbs::Surface,
    orthogonal::{Box3, OrthogonalSolid},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::{boolean_shells_flush, measure_shell, NativeSolid, ShellBooleanOptions},
    trim::{FreeTrimRegion, UvCurve},
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
#[path = "fixtures/raw_scale_occt.rs"]
mod raw_scale_occt;
use raw_scale_occt::{Reference, ANY_WAY, SEEDED};
fn app_sew(parts: Vec<(Surface, Loop)>, center: P) -> NativeHoledTrimShell {
    let mut points: Vec<P> = vec![];
    let mut edges: Vec<[u64; 2]> = vec![];
    let faces: Vec<_> = parts
        .into_iter()
        .enumerate()
        .map(|(i, (s, outer))| {
            let at = |uv: [f64; 2]| s.jet_ordered(uv[0], uv[1], 1).unwrap();
            let mut vertex = |p: P| {
                let k = points.iter().position(|q| dist(*q, p) < 1e-7);
                k.unwrap_or_else(|| {
                    points.push(p);
                    points.len() - 1
                }) as u64
                    + 1
            };
            let arcs = outer
                .iter()
                .map(|c| {
                    let q = c.poles();
                    let v = [vertex(at(q[0])[0][0]), vertex(at(q[q.len() - 1])[0][0])];
                    let key = [v[0].min(v[1]), v[0].max(v[1])];
                    let e = edges.iter().position(|x| *x == key).unwrap_or_else(|| {
                        edges.push(key);
                        edges.len() - 1
                    });
                    NativeSewArc {
                        edge_id: e as u64 + 1,
                        vertices: v,
                    }
                })
                .collect();
            let mut mid = [0.; 2];
            for c in &outer {
                for (m, x) in mid.iter_mut().zip(c.poles()[0]) {
                    *m += x / outer.len() as f64;
                }
            }
            let j = at(mid);
            NativeSewFace {
                id: i as u64 + 1,
                reversed: dot(cross(j[1][0], j[0][1]), sub(j[0][0], center)) < 0.,
                region: FreeTrimRegion::new(s, outer, vec![]).unwrap(),
                arcs,
            }
        })
        .collect();
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}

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
    app_sew(faces, point(0.5 * length, [0.; 2]))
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
    app_sew(faces, hi.map(|x| x * 0.5))
}

fn map(s: &NativeHoledTrimShell, factor: f64, tol: f64) -> NativeHoledTrimShell {
    let mut faces = s.faces().to_vec();
    for f in &mut faces {
        let old = f.region.surface();
        let new = Surface::new(
            old.axes().0.clone(),
            old.axes().1.clone(),
            old.poles().iter().map(|p| p.map(|v| v * factor)).collect(),
            old.weights().to_vec(),
        )
        .unwrap();
        let mut loops = f.region.loops().to_vec();
        f.region = FreeTrimRegion::new(new, loops.remove(0), loops).unwrap();
    }
    sew_closed_native_region_shell(&faces, tol).unwrap()
}
fn any_way() -> (NativeHoledTrimShell, NativeHoledTrimShell) {
    (
        app_box(
            [237.84123778073993, 79.00705297735499, 154.29011799555127],
            1.,
        ),
        round(
            [83.29164119493467, 59.192601013833006, 27.189312940032725],
            [
                -0.31902814782969835,
                -0.6037271872263001,
                -0.8151573497437281,
            ],
            [34.222957061221884, 27.880957642674993],
            29.474751996463826,
            1.,
        ),
    )
}
const OPS: [NativeBooleanOperation; 3] = [Union, Difference, Intersection];
fn result(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
) -> (NativeSolid, f64) {
    let before = (a.clone(), b.clone());
    let options = ShellBooleanOptions::default();
    let r = boolean_shells_flush(a, b, op, options).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    assert_eq!(before, (a.clone(), b.clone()));
    let mut edge = 0_f64;
    for (i, shell) in r.shells().iter().enumerate() {
        for f in shell.faces() {
            let src = r.face_source(i, f.id).unwrap();
            assert_eq!(r.face_source_shell(i, f.id), Some(0));
            let orig = [a, b][src.operand]
                .faces()
                .iter()
                .find(|f| f.id == src.face_id)
                .unwrap();
            assert_eq!(f.region.surface(), orig.region.surface());
        }
        for e in shell.edges() {
            edge = edge.max(e.evidence.lift_gap_bound_mm);
        }
    }
    assert!(edge <= options.tolerance_mm);
    (r, edge)
}
fn reference(r: &NativeSolid, expect: Reference, factor: f64) {
    let m = r.measure();
    let actual_v = m.volume_mm3 / factor.powi(3);
    let actual_a = m.area_mm2 / factor.powi(2);
    let actual_c = m.centroid_mm.map(|v| v / factor);
    assert!((actual_v - expect.volume).abs() <= 5e-8 * expect.volume.abs().max(1.));
    assert!((actual_a - expect.area).abs() <= 5e-8 * expect.area.abs().max(1.));
    // Actual OCCT adaptive mass center and native numerical mass integrals.
    // Raw scale uses the unchanged physical mm target; normalized control
    // is explicitly only a diagnostic normalized control.
    let center_tol = if factor == 1. { 1e-6 } else { 2e-4 };
    assert!(
        dist(actual_c, expect.center) <= center_tol,
        "center {:?} != {:?}",
        actual_c,
        expect.center
    );
    assert_eq!(r.shells().len(), expect.shells);
    assert_eq!(
        r.shells()
            .iter()
            .map(|s| s.euler_characteristic())
            .sum::<isize>(),
        expect.euler
    );
    assert_eq!(
        r.shells().iter().map(|s| s.genus()).sum::<usize>(),
        expect.genus
    );
}
fn row(label: &str, size: f64, op: NativeBooleanOperation, r: &NativeSolid, edge: f64) {
    let m = r.measure();
    println!("RAW_SCALE {{\"case\":\"{label}\",\"size\":{size},\"operation\":\"{op:?}\",\"volume_mm3\":{},\"area_mm2\":{},\"centroid_mm\":{:?},\"shells\":{},\"euler\":{},\"genus\":{},\"max_edge_bound_mm\":{edge}}}",
        m.volume_mm3,m.area_mm2,m.centroid_mm,r.shells().len(),r.shells().iter().map(|s|s.euler_characteristic()).sum::<isize>(),r.shells().iter().map(|s|s.genus()).sum::<usize>());
}
fn identities(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell, v: [f64; 3]) {
    let va = measure_shell(a).unwrap().volume_mm3;
    let vb = measure_shell(b).unwrap().volume_mm3;
    let [u, d, i] = v;
    assert!((d + i - va).abs() <= 1e-7 * va);
    assert!((u - d - vb).abs() <= 1e-7 * va.max(vb));
}
#[test]
fn actual_app_any_way_raw_reproduces() {
    let (a, b) = any_way();
    for factor in [1., 1. / 256.] {
        let aa = map(&a, factor, 1e-6);
        let bb = map(&b, factor, 1e-6);
        let mut v = [0.; 3];
        for (k, op) in OPS.into_iter().enumerate() {
            let (s, edge) = result(&aa, &bb, op);
            v[k] = s.measure().volume_mm3;
            reference(&s, ANY_WAY[k], factor);
            if factor == 1. {
                row("any_way", 1., op, &s, edge);
            } else {
                println!("normalized app control (not physical budget) {op:?} factor={factor} local edge={edge:e}");
            }
        }
        identities(&aa, &bb, v);
    }
}
#[test]
fn actual_large_world_exact_pair_and_real_gap() {
    use witness_x::intersection::validate_paired_pcurves;
    let s = Surface::new(
        axis(1, 0., &[], 1.),
        axis(1, 0., &[], 1.),
        vec![
            [1024., 2048., -1024.],
            [1124., 2048., -1024.],
            [1024., 2148., -1024.],
            [1124., 2148., -1024.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let c = UvCurve::new(
        axis(3, 0., &[], 1.),
        vec![[0.1, 0.5], [0.3, 0.5], [0.7, 0.5], [0.9, 0.5]],
        vec![1., 0.75, 0.8, 1.],
    )
    .unwrap();
    let e = validate_paired_pcurves(&s, &s, &c, &c, 1e-7).unwrap();
    assert!(e.lift_gap_bound_mm <= 1e-7 && e.denominator_lower_bound > 0.);
    assert_eq!(e.max_sample_gap_mm, 0.);
    println!(
        "large world rational pair verified physical lift {:e}, interval width {:e}",
        e.lift_gap_bound_mm, e.floating_margin_mm
    );
    let shifted = UvCurve::new(
        c.axis().clone(),
        c.poles().iter().map(|p| [p[0], p[1] + 2e-9]).collect(),
        c.weights().to_vec(),
    )
    .unwrap();
    assert!(validate_paired_pcurves(&s, &s, &c, &shifted, 1e-7).is_err());
}

struct Rnd(u64);
impl Rnd {
    fn next(&mut self, a: f64, b: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        a + (b - a) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}
fn seeded_first_two(size: f64) -> [(NativeHoledTrimShell, NativeHoledTrimShell); 2] {
    let mut r = Rnd(0x9e37_79b9_7f4a_7c15);
    std::array::from_fn(|i| {
        let s: P = std::array::from_fn(|_| size * r.next(20., 300.));
        let radius = size * r.next(2., 60.);
        let foot = s.map(|x| r.next(0., x));
        let direction = std::array::from_fn(|_| r.next(-1., 1.));
        let h = size * r.next(10., 400.);
        let top = if i % 3 == 0 {
            radius * r.next(0.3, 1.)
        } else {
            radius
        };
        (app_box(s, 1.), round(foot, direction, [radius, top], h, 1.))
    })
}
#[test]
fn actual_seeded_multi_scale_probe() {
    for (scale_index, size) in [0.1, 1., 5.].into_iter().enumerate() {
        for (case, (a, b)) in seeded_first_two(size).into_iter().enumerate() {
            let mut v = [0.; 3];
            for (k, op) in OPS.into_iter().enumerate() {
                let (s, edge) = result(&a, &b, op);
                v[k] = s.measure().volume_mm3;
                reference(&s, SEEDED[scale_index][case][k], 1.);
                row(
                    if case == 0 { "seed0" } else { "seed1" },
                    size,
                    op,
                    &s,
                    edge,
                );
            }
            identities(&a, &b, v);
        }
    }
}
