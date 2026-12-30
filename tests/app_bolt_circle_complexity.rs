//! Reconstruct original app e04cef9 Shell::revolved full profile and Shell::round
//! native charts, no substitute polygon or normalized Boolean wrapper.
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    trim::{FreeTrimRegion, UvCurve},
};
type Part = (Surface, Vec<UvCurve>, [f64; 3]);
fn assemble(parts: Vec<Part>) -> NativeHoledTrimShell {
    let mut points = Vec::<P>::new();
    let mut edges = Vec::<([u64; 2], P)>::new();
    let mut faces = Vec::new();
    for (i, (s, ring, out)) in parts.into_iter().enumerate() {
        let at = |p: [f64; 2]| s.jet_ordered(p[0], p[1], 1).unwrap();
        let mut uses = Vec::new();
        for arc in &ring {
            let mut vertex = |p: P| {
                points
                    .iter()
                    .position(|q| dist(*q, p) < 1e-7)
                    .unwrap_or_else(|| {
                        points.push(p);
                        points.len() - 1
                    }) as u64
                    + 1
            };
            let vs = [
                vertex(at(arc.poles()[0])[0][0]),
                vertex(at(*arc.poles().last().unwrap())[0][0]),
            ];
            let key = [vs[0].min(vs[1]), vs[0].max(vs[1])];
            let [a, b] = arc.axis().domain();
            let mid = at(arc.bezier_point(a + (b - a) * 0.5).unwrap())[0][0];
            let e = edges
                .iter()
                .position(|(v, p)| *v == key && dist(*p, mid) < 1e-7)
                .unwrap_or_else(|| {
                    edges.push((key, mid));
                    edges.len() - 1
                });
            uses.push(NativeSewArc {
                edge_id: e as u64 + 1,
                vertices: vs,
            });
        }
        let j = at(ring[0].poles()[0]);
        faces.push(NativeSewFace {
            id: i as u64 + 1,
            reversed: dot(cross(j[1][0], j[0][1]), out) < 0.,
            region: FreeTrimRegion::new(s, ring, vec![]).unwrap(),
            arcs: uses,
        });
    }
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}
fn disc(k: f64) -> NativeHoledTrimShell {
    let part = PI / 2.;
    let w = (part / 2.).cos();
    let ring: Vec<_> = (0..=8)
        .map(|i| {
            let i = i % 8;
            let (s, c) = (i as f64 * part / 2.).sin_cos();
            let l = if i % 2 == 1 { 1. / w } else { 1. };
            [c * l, s * l]
        })
        .collect();
    let r = 215. * k;
    let b = 1.25 * r;
    let cap = |z: f64, out: f64| -> Part {
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            vec![[-b, -b, z], [b, -b, z], [-b, b, z], [b, b, z]],
            vec![1.; 4],
        )
        .unwrap();
        let ring = (0..4)
            .map(|q| {
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    (0..3)
                        .map(|j| ring[2 * q + j].map(|x| 0.5 + r * x / (2. * b)))
                        .collect(),
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        (s, ring, [0., 0., out])
    };
    let mut parts = vec![cap(-20. * k, -1.)];
    // Profile is app uniform 4-span line: the vertical meridian is the second span.
    for q in 0..4 {
        let mut poles = vec![];
        let mut weights = vec![];
        for (j, l) in [1., w, 1.].into_iter().enumerate() {
            let d = ring[2 * q + j];
            for z in [-20. * k, 20. * k] {
                poles.push([r * d[0], r * d[1], z]);
                weights.push(l);
            }
        }
        let s = Surface::new(
            axis(1, 0.25, &[], 0.5),
            axis(2, 0., &[], 1.),
            poles,
            weights,
        )
        .unwrap();
        parts.push((
            s.clone(),
            outline(&s, &[], &[]),
            [ring[2 * q][0], ring[2 * q][1], 0.],
        ));
    }
    parts.push(cap(20. * k, 1.));
    assemble(parts)
}
fn drill(k: f64, i: usize) -> NativeHoledTrimShell {
    let (sn, co) = (i as f64 * 2. * PI / 5.).sin_cos();
    let center = [60. * co * k, 60. * sn * k];
    let r = 8. * k;
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
    ];
    let mut parts = vec![];
    for q in 0..4 {
        let mut p = vec![];
        for z in [-50. * k, 50. * k] {
            for j in 0..3 {
                let d = ring[(2 * q + j) % 8];
                p.push([center[0] + r * d[0], center[1] + r * d[1], z]);
            }
        }
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            p,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        parts.push((
            s.clone(),
            outline(&s, &[], &[]),
            [ring[2 * q][0], ring[2 * q][1], 0.],
        ));
    }
    for (z, out) in [(-50. * k, -1.), (50. * k, 1.)] {
        let b = 1.25 * r;
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-b, -b], [b, -b], [-b, b], [b, b]]
                .map(|d| [center[0] + d[0], center[1] + d[1], z])
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let outline = (0..4)
            .map(|q| {
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    (0..3)
                        .map(|j| ring[(2 * q + j) % 8].map(|x| 0.5 + 0.4 * x))
                        .collect(),
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        parts.push((s, outline, [0., 0., out]));
    }
    assemble(parts)
}
fn bolt(k: f64) {
    let mut s = disc(k);
    for i in 0..5 {
        let b = drill(k, i);
        let before = s.clone();
        let r = boolean_shells_flush(&s, &b, Difference, ShellBooleanOptions::default())
            .unwrap_or_else(|e| panic!("scale {k} hole {}: {e:?}", i + 1));
        assert_eq!(s, before);
        assert_eq!(r.shells().len(), 1);
        let orig = r.shells()[0].clone();
        assert_eq!(orig.genus(), i + 1);
        assert_eq!(orig.euler_characteristic(), 2 - 2 * (i + 1) as isize);
        for f in orig.faces() {
            let src = r.face_source(0, f.id).unwrap();
            let body = if src.operand == 0 { &s } else { &b };
            assert_eq!(
                f.region.surface(),
                body.faces()
                    .iter()
                    .find(|q| q.id == src.face_id)
                    .unwrap()
                    .region
                    .surface()
            );
        }
        let exact = PI * (215_f64.powi(2) - (i + 1) as f64 * 64.) * 40. * k.powi(3);
        let m = measure_shell(&orig).unwrap();
        let err = (m.volume_mm3 - exact).abs();
        assert!(err <= 1e-6 * exact, "wrong disc {err:e}");
        let arcs = orig.faces().iter().map(|f| f.arcs.len()).max().unwrap();
        assert!(
            arcs <= 32,
            "bounded exact-section inventory exceeded: {arcs}"
        );
        println!(
            "bolt scale={k} hole={} {}F/{}E/{}V max_arcs={arcs} analytic relative error={:e}",
            i + 1,
            orig.faces().len(),
            orig.edges().len(),
            orig.vertex_count(),
            err / exact
        );
        s = orig;
    }
}
#[test]
fn exact_app_revolved_disc_bolt_circle_scaled() {
    bolt(1. / 256.);
}
#[test]
fn exact_app_revolved_disc_bolt_circle_raw() {
    bolt(1.);
}
