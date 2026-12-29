//! Automatic multi-knot branches imprinted on both complete source faces.
use witness_x::{
    intersection::{discover_multicell_surface_pair, MulticellBranch, MulticellOptions},
    nurbs::{Axis, Surface},
    trim::{
        imprint_paired_branches, FreeTrimPartitionError, FreeTrimRegion, ImprintArcOrigin,
        ImprintError, PairedBranchImprint, TrimLocation, UvCurve,
    },
};

fn axis(d: usize, lo: f64, inner: &[f64], hi: f64) -> Axis {
    Axis::new(
        d,
        [vec![lo; d + 1], inner.to_vec(), vec![hi; d + 1]].concat(),
    )
    .unwrap()
}
fn project(p: [f64; 3]) -> ([f64; 3], f64) {
    let w = 1. + 0.25 * p[0] + 0.125 * p[1];
    (p.map(|v| v / w), w)
}
/// C1 quadratic spline, second derivative 2*c[i] on spans split at `k`.
/// Returned as (value function, Greville-basis coefficients) on [0,1].
fn spline_value(k: f64, c: [f64; 2], x: f64) -> f64 {
    let d = x - k;
    if d < 0. {
        c[0] * d * d
    } else {
        c[1] * d * d
    }
}
fn spline_poles(k: f64, c: [f64; 2]) -> [f64; 4] {
    // Quadratic blossom at (0,0), (0,k), (k,1), (1,1).
    [c[0] * k * k, 0., 0., c[1] * (1. - k) * (1. - k)]
}
fn greville(k: f64) -> [f64; 4] {
    [0., 0.5 * k, 0.5 * (k + 1.), 1.]
}
/// Homogeneous graph (x, y, f(x)+f(y)), then a common projective map, so
/// poles are genuinely rational and the supports genuinely piecewise.
fn bowl(k: f64, c: [f64; 2], native: [[f64; 2]; 2], rational: bool) -> Surface {
    let m = |r: [f64; 2]| axis(2, r[0], &[r[0] + (r[1] - r[0]) * k], r[1]);
    let (g, f) = (greville(k), spline_poles(k, c));
    let mut p = vec![];
    let mut w = vec![];
    for j in 0..4 {
        for i in 0..4 {
            let q = [g[i], g[j], f[i] + f[j]];
            let (a, b) = if rational { project(q) } else { (q, 1.) };
            p.push(a);
            w.push(b);
        }
    }
    Surface::new(m(native[0]), m(native[1]), p, w).unwrap()
}
/// Plane z = z0 + sx*x + sy*y over [-.1,1.1]^2 split by its own knots.
fn plane(z0: f64, sx: f64, sy: f64, rational: bool, reverse_u: bool) -> Surface {
    plane_on([-0.1, 0.35, 1.1], [z0, sx, sy], rational, reverse_u)
}
/// Same outline as the bowl.
fn tight_plane(z0: f64, sx: f64, sy: f64, rational: bool, reverse_u: bool) -> Surface {
    plane_on([0., 0.35, 1.], [z0, sx, sy], rational, reverse_u)
}
fn plane_on(xs: [f64; 3], [z0, sx, sy]: [f64; 3], rational: bool, reverse_u: bool) -> Surface {
    let ys = [xs[0], 0.6, xs[2]];
    let mut p = vec![];
    let mut w = vec![];
    for y in ys {
        for i in 0..3 {
            let x = xs[if reverse_u { 2 - i } else { i }];
            let q = [x, y, z0 + sx * x + sy * y];
            let (a, b) = if rational { project(q) } else { (q, 1.) };
            p.push(a);
            w.push(b);
        }
    }
    let u = if reverse_u {
        axis(1, 0., &[0.75], 1.2)
    } else {
        axis(1, 0., &[0.45], 1.2)
    };
    Surface::new(u, axis(1, 5., &[5.7], 6.2), p, w).unwrap()
}
fn unproject(p: [f64; 3]) -> [f64; 3] {
    // Inverse of project: w = 1/(1 - p.x/4 - p.y/8).
    let w = 1. / (1. - 0.25 * p[0] - 0.125 * p[1]);
    p.map(|v| v * w)
}
const K: f64 = 0.4;
const C: [f64; 2] = [0.5, 1.75];
const NATIVE: [[f64; 2]; 2] = [[-2., 3.], [7., 9.]];

fn full(s: &Surface) -> FreeTrimRegion {
    FreeTrimRegion::untrimmed(s.clone()).unwrap()
}
fn branches(a: &Surface, b: &Surface) -> Vec<MulticellBranch> {
    discover_multicell_surface_pair(a, b, MulticellOptions::default())
        .unwrap()
        .branches
}
/// Signed UV area by Green's theorem, exact Gauss rule for cubic arcs.
fn area(ring: &[UvCurve]) -> f64 {
    let g: [(f64, f64); 4] = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        (-0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    ];
    ring.iter()
        .map(|c| {
            let [l, r] = c.axis().domain();
            let h = 0.5 * (r - l);
            g.iter()
                .map(|(x, w)| {
                    let j = c.jet(l + h * (1. + x)).unwrap();
                    0.5 * w * h * (j[0][0] * j[1][1] - j[0][1] * j[1][0])
                })
                .sum::<f64>()
        })
        .sum()
}
/// Independent checks: exclusive ownership of the whole support, constant
/// sign of the exact base field inside each face, total area, and opposite
/// use of every original cut segment.
fn verify(
    imprint: &PairedBranchImprint,
    sources: [&Surface; 2],
    counts: [usize; 2],
    field: impl Fn(usize, [f64; 3]) -> f64,
    segments: &[usize],
) {
    for side in 0..2 {
        let faces = imprint.faces(side);
        assert_eq!(faces.len(), counts[side], "side {side}");
        let [ud, vd] = [
            sources[side].axes().0.domain(),
            sources[side].axes().1.domain(),
        ];
        let mut signs = vec![0.0_f64; faces.len()];
        const N: usize = 23;
        for i in 0..N {
            for j in 0..N {
                let f = |d: [f64; 2], k: usize| d[0] + (d[1] - d[0]) * (k as f64 + 0.47) / N as f64;
                let uv = [f(ud, i), f(vd, j)];
                let inside: Vec<_> = faces
                    .iter()
                    .enumerate()
                    .filter(|(_, x)| x.region().classify(uv).unwrap() == TrimLocation::Inside)
                    .map(|(k, _)| k)
                    .collect();
                assert_eq!(inside.len(), 1, "side {side} uv {uv:?}");
                let p = sources[side].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                let s = field(side, p);
                if s.abs() > 1e-6 {
                    let old = &mut signs[inside[0]];
                    assert!(*old * s >= 0., "mixed sign in face {}", inside[0]);
                    *old = s.signum();
                }
            }
        }
        assert!(signs.iter().any(|s| *s > 0.) && signs.iter().any(|s| *s < 0.));
        let mut total = 0.;
        let mut uses = segments
            .iter()
            .map(|&n| vec![[0; 2]; n])
            .collect::<Vec<_>>();
        for face in faces {
            assert_eq!(face.region().surface(), sources[side]);
            let rings = face.region().loops();
            total += area(&rings[0]).abs();
            total -= rings[1..].iter().map(|r| area(r).abs()).sum::<f64>();
            assert_eq!(face.arcs().len(), rings.iter().map(Vec::len).sum::<usize>());
            for arc in face.arcs() {
                let target = &rings[arc.target.loop_index][arc.target.segment_index];
                assert_eq!(target.axis().domain(), arc.source_span);
                if let ImprintArcOrigin::Cut { branch, segment } = arc.origin {
                    uses[branch][segment][usize::from(arc.reversed)] += 1;
                }
            }
        }
        let whole = (ud[1] - ud[0]) * (vd[1] - vd[0]);
        assert!((total - whole).abs() < 1e-9 * whole, "area {total} {whole}");
        assert!(uses.iter().flatten().all(|u| *u == [1, 1]));
    }
    assert!(imprint.max_lift_gap_bound_mm() <= 1e-7);
}

#[test]
fn open_multi_knot_branch_splits_both_faces_from_automatic_output() {
    let (z0, sx, sy) = (0.02, 0.3, 0.2);
    for rational in [false, true] {
        for rev in [false, true] {
            // B's outline is A's own, so every end meets two edges. The
            // exact field is negative in one band and positive in both
            // opposite corners: two branches, three faces per side.
            let a = bowl(K, C, NATIVE, rational);
            let b = tight_plane(z0, sx, sy, rational, rev);
            let found = branches(&a, &b);
            assert_eq!(found.len(), 2);
            let cuts = [&found[0].segments[..], &found[1].segments[..]];
            let (ra, rb) = (full(&a), full(&b));
            let r = imprint_paired_branches(&ra, &rb, &cuts, 1e-7).unwrap();
            let height = |p: [f64; 3]| if rational { unproject(p) } else { p };
            verify(
                &r,
                [&a, &b],
                [3, 3],
                |side, p| {
                    let p = height(p);
                    if side == 0 {
                        p[2] - z0 - sx * p[0] - sy * p[1]
                    } else {
                        p[2] - spline_value(K, C, p[0]) - spline_value(K, C, p[1])
                    }
                },
                &cuts.map(<[_]>::len),
            );
            assert_eq!(r.revalidate(&ra, &rb).unwrap(), r);
            // Any change of either source is stale, never silently reused.
            let moved = full(&tight_plane(z0 + 1e-9, sx, sy, rational, rev));
            assert_eq!(r.revalidate(&ra, &moved), Err(ImprintError::StaleSource));
        }
    }
}

#[test]
fn closed_multi_knot_loop_makes_a_disc_and_a_holed_face_on_each_side() {
    let level = 0.045;
    for rational in [false, true] {
        let a = bowl(K, C, NATIVE, rational);
        let b = plane(level, 0., 0., rational, false);
        let found = branches(&a, &b);
        assert_eq!(found.len(), 1);
        assert!(found[0].closed);
        let r = imprint_paired_branches(&full(&a), &full(&b), &[&found[0].segments], 1e-7).unwrap();
        verify(
            &r,
            [&a, &b],
            [2, 2],
            |_, p| {
                let p = if rational { unproject(p) } else { p };
                spline_value(K, C, p[0]) + spline_value(K, C, p[1]) - level
            },
            &[found[0].segments.len()],
        );
        for side in 0..2 {
            let holes: Vec<_> = r
                .faces(side)
                .iter()
                .map(|f| f.region().loops().len() - 1)
                .collect();
            assert_eq!(holes, [0, 1]);
        }
    }
}

#[test]
fn two_disconnected_branches_make_three_faces_in_either_order() {
    let level = 0.06;
    let (f, g) = (spline_poles(K, C), greville(K));
    let p = [0., 0.5, 1.]
        .iter()
        .flat_map(|&y| (0..4).map(move |i| [g[i], y, f[i]]))
        .collect();
    let a = Surface::new(
        axis(2, -2., &[0.], 3.),
        axis(1, 7., &[8.], 9.),
        p,
        vec![1.; 12],
    )
    .unwrap();
    let b = tight_plane(level, 0., 0., false, false);
    let found = branches(&a, &b);
    assert_eq!(found.len(), 2);
    for order in [[0, 1], [1, 0]] {
        let cuts = order.map(|i| found[i].segments.as_slice());
        let r = imprint_paired_branches(&full(&a), &full(&b), &cuts, 1e-7).unwrap();
        verify(
            &r,
            [&a, &b],
            [3, 3],
            |_, p| spline_value(K, C, p[0]) - level,
            &cuts.map(<[_]>::len),
        );
    }
    // The same branch twice is an overlap, not a second face.
    let twice = [found[0].segments.as_slice(); 2];
    assert!(matches!(
        imprint_paired_branches(&full(&a), &full(&b), &twice, 1e-7),
        Err(ImprintError::NoOwningFace { branch: 1, .. })
    ));
}

#[test]
fn dangling_and_broken_cuts_are_refused_atomically() {
    // B is larger than A, so the branch ends inside B: an incomplete cut.
    let a = bowl(K, C, NATIVE, false);
    let b = plane(0.02, 0.3, 0.2, false, false);
    let found = branches(&a, &b);
    let r = imprint_paired_branches(&full(&a), &full(&b), &[&found[0].segments], 1e-7);
    assert!(matches!(
        r,
        Err(ImprintError::Cut {
            branch: 0,
            side: 1,
            source: FreeTrimPartitionError::DanglingEndpoint { .. },
        })
    ));
    let b = tight_plane(0.02, 0.3, 0.2, false, false);
    let found = branches(&a, &b);
    let mut gap = found[0].segments.clone();
    gap.remove(gap.len() / 2);
    assert!(imprint_paired_branches(&full(&a), &full(&b), &[&gap], 1e-7).is_err());
    // One representable step off the edge is dangling, never pulled back.
    let mut off = found[0].segments.clone();
    let first = &off[0].a;
    let mut poles = first.poles().to_vec();
    let [u, v] = [a.axes().0.domain(), a.axes().1.domain()];
    for (x, d) in poles[0].iter_mut().zip([u, v]) {
        if *x == d[0] {
            *x = x.next_up();
        } else if *x == d[1] {
            *x = x.next_down();
        }
    }
    off[0].a = UvCurve::new(first.axis().clone(), poles, first.weights().to_vec()).unwrap();
    assert!(matches!(
        imprint_paired_branches(&full(&a), &full(&b), &[&off], 1e-7),
        Err(ImprintError::Cut {
            source: FreeTrimPartitionError::DanglingEndpoint { .. },
            ..
        })
    ));
    assert_eq!(
        imprint_paired_branches(&full(&a), &full(&b), &[], 1e-7),
        Err(ImprintError::InvalidInput)
    );
}
