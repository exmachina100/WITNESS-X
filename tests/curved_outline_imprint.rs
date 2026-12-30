//! Branches clipped by curved outlines and holes, then a general face
//! arrangement, checked against exact circles and the exact base field.
use witness_x::{
    intersection::{discover_multicell_surface_pair, MulticellOptions, PairedPcurveSegment},
    nurbs::{Axis, Surface},
    trim::{
        arrange_free_region, clip_paired_branch, imprint_trimmed_faces, ArrangementCut,
        ArrangementError, ClipError, CutEnd, FreeTrimRegion, ImprintArcOrigin, ImprintFace,
        SideImprint, TrimLocation, TrimmedImprint, UvCurve,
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

/// Signed UV area by Green's theorem, composite Gauss rule for rational arcs.
fn area(ring: &[UvCurve]) -> f64 {
    let g: [(f64, f64); 4] = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        (-0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    ];
    ring.iter()
        .map(|c| {
            const N: usize = 16;
            let [l, r] = c.axis().domain();
            let h = 0.5 * (r - l) / N as f64;
            (0..N)
                .flat_map(|k| g.iter().map(move |q| (k, q)))
                .map(|(k, (x, w))| {
                    let j = c.jet(l + h * (2. * k as f64 + 1. + x)).unwrap();
                    0.5 * w * h * (j[0][0] * j[1][1] - j[0][1] * j[1][0])
                })
                .sum::<f64>()
        })
        .sum()
}

/// Exact circle about `c` in base XY, as four rational quarters in a
/// native chart that is affine in base XY.
fn circle(
    c: [f64; 2],
    r: f64,
    native: [[f64; 2]; 2],
    base: [[f64; 2]; 2],
    ccw: bool,
) -> Vec<UvCurve> {
    let m = |p: [f64; 2]| -> [f64; 2] {
        std::array::from_fn(|k| {
            native[k][0]
                + (native[k][1] - native[k][0]) * (p[k] - base[k][0]) / (base[k][1] - base[k][0])
        })
    };
    let w = 0.5_f64.sqrt();
    let d = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.], [1., 0.]];
    let mut arcs: Vec<_> = (0..4)
        .map(|i| {
            let (p, q) = (d[i], d[i + 1]);
            let at = |x: [f64; 2]| m([c[0] + r * x[0], c[1] + r * x[1]]);
            UvCurve::new(
                axis(2, 0., &[], 1.),
                vec![at(p), at([p[0] + q[0], p[1] + q[1]]), at(q)],
                vec![1., w, 1.],
            )
            .unwrap()
        })
        .collect();
    if !ccw {
        arcs = arcs
            .iter()
            .rev()
            .map(|c| c.reversed_bezier().unwrap())
            .collect();
    }
    arcs
}
const UNIT: [[f64; 2]; 2] = [[0., 1.], [0., 1.]];
fn outline(s: &Surface) -> Vec<UvCurve> {
    FreeTrimRegion::untrimmed(s.clone()).unwrap().loops()[0].clone()
}
/// Single-span plane on the unit square: its chart is affine in base XY.
fn affine_plane(z: [f64; 3], native: [[f64; 2]; 2]) -> Surface {
    let p = [[0., 0.], [1., 0.], [0., 1.], [1., 1.]]
        .map(|[x, y]| [x, y, z[0] + z[1] * x + z[2] * y])
        .to_vec();
    Surface::new(
        axis(1, native[0][0], &[], native[0][1]),
        axis(1, native[1][0], &[], native[1][1]),
        p,
        vec![1.; 4],
    )
    .unwrap()
}
fn found(a: &Surface, b: &Surface) -> Vec<Vec<PairedPcurveSegment>> {
    discover_multicell_surface_pair(a, b, MulticellOptions::default())
        .unwrap()
        .branches
        .into_iter()
        .map(|b| b.segments)
        .collect()
}
fn imprint(a: &FreeTrimRegion, b: &FreeTrimRegion) -> TrimmedImprint {
    let all = found(a.surface(), b.surface());
    let cuts: Vec<_> = all.iter().map(Vec::as_slice).collect();
    let r = imprint_trimmed_faces(a, b, &cuts, 1e-7).unwrap();
    assert_eq!(r.revalidate(a, b).unwrap(), r);
    r
}
fn faces(r: &TrimmedImprint, side: usize) -> &[ImprintFace] {
    match r.side(side) {
        SideImprint::Split(x) => x.faces(),
        other => panic!("side {side}: {other:?}"),
    }
}
/// Same independent oracle as the untrimmed imprint: exclusive ownership of
/// exactly the original material, one field sign per face, exact total
/// area, and balanced use of each cut span.
fn verify(
    source: &FreeTrimRegion,
    faces: &[ImprintFace],
    count: usize,
    whole: f64,
    field: impl Fn([f64; 3]) -> f64,
) {
    assert_eq!(faces.len(), count);
    let s = source.surface();
    let (ud, vd) = (s.axes().0.domain(), s.axes().1.domain());
    let mut signs = vec![0.0_f64; count];
    const N: usize = 41;
    for i in 0..N {
        for j in 0..N {
            let f = |d: [f64; 2], k: usize| d[0] + (d[1] - d[0]) * (k as f64 + 0.47) / N as f64;
            let uv = [f(ud, i), f(vd, j)];
            let inside: Vec<_> = (0..count)
                .filter(|&k| faces[k].region().classify(uv).unwrap() == TrimLocation::Inside)
                .collect();
            let material = source.classify(uv).unwrap() == TrimLocation::Inside;
            assert_eq!(inside.len(), usize::from(material), "{uv:?}");
            if material {
                let x = field(s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]);
                if x.abs() > 1e-6 {
                    let old = &mut signs[inside[0]];
                    assert!(*old * x >= 0., "mixed sign");
                    *old = x.signum();
                }
            }
        }
    }
    let mut total = 0.;
    let mut uses = std::collections::BTreeMap::new();
    for face in faces {
        assert_eq!(face.region().surface(), s);
        let rings = face.region().loops();
        assert!(area(&rings[0]) > 0. && rings[1..].iter().all(|r| area(r) < 0.));
        total += rings.iter().map(|r| area(r)).sum::<f64>();
        for a in face.arcs() {
            if let ImprintArcOrigin::Cut { branch, segment } = a.origin {
                uses.entry((branch, segment)).or_insert([0, 0])[usize::from(a.reversed)] += 1;
            }
        }
    }
    assert!((total - whole).abs() < 1e-9 * whole, "area {total} {whole}");
    assert!(!uses.is_empty() && uses.values().all(|u| *u == [1, 1]));
}
fn bowl_field(z: [f64; 3]) -> impl Fn([f64; 3]) -> f64 {
    move |p| spline_value(K, C, p[0]) + spline_value(K, C, p[1]) - z[0] - z[1] * p[0] - z[2] * p[1]
}
const PI: f64 = std::f64::consts::PI;
/// Native area scale of the bowl chart over the unit square.
const SCALE: f64 = 5. * 2.;

#[test]
fn curved_outline_clips_the_branch_and_splits_only_the_completed_face() {
    let z = [0.045, 0., 0.];
    let (c, r) = ([0.55, 0.5], 0.13);
    let s = bowl(K, C, NATIVE, false);
    let a = FreeTrimRegion::new(s.clone(), circle(c, r, NATIVE, UNIT, true), vec![]).unwrap();
    let b = FreeTrimRegion::untrimmed(plane(z[0], 0., 0., false, false)).unwrap();
    let got = imprint(&a, &b);
    assert_eq!(got.pieces().len(), 1);
    verify(&a, faces(&got, 0), 2, PI * r * r * SCALE, bowl_field(z));
    // Exact references for both ends: on the circle and on the field.
    for end in got.pieces()[0].ends.as_ref().unwrap() {
        assert!(end.contacts[0].is_some() && end.contacts[1].is_none());
        let p = s.jet_ordered(end.uv[0], end.uv[1], 0).unwrap()[0][0];
        assert!(((p[0] - c[0]).hypot(p[1] - c[1]) - r).abs() < 1e-14);
        assert!(bowl_field(z)(p).abs() < 1e-9, "{:e}", bowl_field(z)(p));
        assert!(end.gap_mm <= 1e-9);
    }
    // B only received an unfinished cut; it must say so and stay whole.
    assert!(matches!(got.side(1), SideImprint::Incomplete { open_ends } if open_ends.len() == 2));
}

#[test]
fn branch_through_a_hole_splits_the_face_and_consumes_the_hole() {
    let z = [0.02, 0.3, 0.2];
    // Center on the true lower branch near the corner, found by bisection.
    let f = bowl_field(z);
    let (mut lo, mut hi) = (0., 0.4);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if f([m, m, 0.]) > 0. {
            lo = m
        } else {
            hi = m
        }
    }
    let (c, r) = ([lo, lo + 0.01], 0.06);
    let s = bowl(K, C, NATIVE, false);
    for ccw in [false, true] {
        let hole = circle(c, r, NATIVE, UNIT, ccw);
        let a = FreeTrimRegion::new(s.clone(), outline(&s), vec![hole]).unwrap();
        let b = FreeTrimRegion::untrimmed(tight_plane(z[0], z[1], z[2], false, false)).unwrap();
        let got = imprint(&a, &b);
        // Two pieces around the hole and the untouched far branch.
        assert_eq!(got.pieces().len(), 3);
        let fs = faces(&got, 0);
        verify(&a, fs, 3, (1. - PI * r * r) * SCALE, bowl_field(z));
        assert!(fs.iter().all(|f| f.region().loops().len() == 1));
        assert!(
            matches!(got.side(1), SideImprint::Incomplete { open_ends } if open_ends.len() == 2)
        );
    }
}

#[test]
fn shared_curved_outline_splits_both_faces_at_one_joint_point() {
    let z = [0.045, 0., 0.];
    let (c, r) = ([0.55, 0.5], 0.13);
    let nb = [[3., 5.], [-1., 3.]];
    let a = FreeTrimRegion::new(
        bowl(K, C, NATIVE, false),
        circle(c, r, NATIVE, UNIT, true),
        vec![],
    )
    .unwrap();
    let flat = |c| {
        FreeTrimRegion::new(affine_plane(z, nb), circle(c, r, nb, UNIT, false), vec![]).unwrap()
    };
    let b = flat(c);
    let got = imprint(&a, &b);
    verify(&a, faces(&got, 0), 2, PI * r * r * SCALE, bowl_field(z));
    verify(&b, faces(&got, 1), 2, PI * r * r * 8., |p| {
        bowl_field([0.; 3])(p) - p[2]
    });
    for end in got.pieces()[0].ends.as_ref().unwrap() {
        assert!(end.contacts.iter().all(Option::is_some));
        assert!(end.gap_mm <= 1e-13);
    }
    // Outlines 5e-11 apart are different edges: refused, not merged.
    let near = flat([c[0] + 5e-11, c[1]]);
    let cuts = found(a.surface(), near.surface());
    assert!(matches!(
        clip_paired_branch(&a, &near, &cuts[0], 1e-7),
        Err(ClipError::AmbiguousContact { .. })
    ));
}

#[test]
fn closed_loop_is_kept_whole_clipped_or_dropped_by_the_outline() {
    let z = [0.045, 0., 0.];
    let s = bowl(K, C, NATIVE, true);
    let b = FreeTrimRegion::untrimmed(plane(z[0], 0., 0., true, false)).unwrap();
    let cuts = found(&s, b.surface());
    let field = |p: [f64; 3]| bowl_field(z)(unproject(p));
    // Exact loop about the knot corner in polar form, independent of the
    // solver: how many separate stretches lie inside the circle?
    let stretches = |c: [f64; 2], r: f64| {
        const N: usize = 100_000;
        let inside = |k: usize| {
            let t = 2. * PI * k as f64 / N as f64;
            let (x, y) = (t.cos(), t.sin());
            let q = |d: f64| C[usize::from(d > 0.)] * d * d;
            let rho = (z[0] / (q(x) + q(y))).sqrt();
            (K + rho * x - c[0]).hypot(K + rho * y - c[1]) < r
        };
        let changes = (0..N).filter(|&k| inside(k) != inside((k + 1) % N)).count();
        (changes / 2, inside(0))
    };
    for (c, r, expected) in [
        ([0.42, 0.45], 0.4, 0),
        ([0.42, 0.42], 0.215, 1),
        ([0.33, 0.33], 0.225, 3),
        ([0.85, 0.85], 0.1, 0),
    ] {
        let (open, inside) = stretches(c, r);
        assert_eq!(open, expected, "fixture");
        let pieces = if open == 0 { usize::from(inside) } else { open };
        let a = FreeTrimRegion::new(s.clone(), circle(c, r, NATIVE, UNIT, true), vec![]).unwrap();
        let got = clip_paired_branch(&a, &b, &cuts[0], 1e-7).unwrap();
        assert_eq!(got.len(), pieces, "radius {r}");
        assert!(got.iter().all(|p| p.closed == (open == 0)));
        let whole = imprint_trimmed_faces(&a, &b, &[&cuts[0]], 1e-7).unwrap();
        if pieces == 0 {
            assert!(matches!(whole.side(0), SideImprint::Untouched));
            assert!(matches!(whole.side(1), SideImprint::Untouched));
        } else {
            verify(&a, faces(&whole, 0), pieces + 1, PI * r * r * SCALE, field);
        }
    }
}

#[test]
fn grazing_and_vertex_contacts_are_refused_not_resolved_by_tolerance() {
    let a = affine_plane([0.; 3], UNIT);
    let b = FreeTrimRegion::untrimmed(
        Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            vec![[0.5, 0., -1.], [0.5, 1., -1.], [0.5, 0., 1.], [0.5, 1., 1.]],
            vec![1.; 4],
        )
        .unwrap(),
    )
    .unwrap();
    let cuts = found(&a, b.surface());
    let clip = |c, r| {
        let a = FreeTrimRegion::new(a.clone(), circle(c, r, UNIT, UNIT, true), vec![]).unwrap();
        clip_paired_branch(&a, &b, &cuts[0], 1e-7)
    };
    // The line x=1/2 grazes this circle.
    assert!(matches!(
        clip([0.75, 0.5], 0.25),
        Err(ClipError::UnresolvedCrossing { side: 0, .. } | ClipError::AmbiguousContact { .. })
    ));
    // It meets this one exactly where two outline arcs join.
    assert!(matches!(
        clip([0.5, 0.5], 0.25),
        Err(ClipError::AmbiguousContact { .. })
    ));
    // Off the joint, the same circle is an ordinary double crossing.
    assert_eq!(clip([0.45, 0.5], 0.25).unwrap().len(), 1);
}

fn line(p: [f64; 2], q: [f64; 2]) -> UvCurve {
    UvCurve::new(axis(1, 0., &[], 1.), vec![p, q], vec![1.; 2]).unwrap()
}

#[test]
fn arrangement_joins_cuts_inside_a_face_and_types_every_refusal() {
    let r = FreeTrimRegion::untrimmed(affine_plane([0.; 3], UNIT)).unwrap();
    let cut = |curves: Vec<UvCurve>, ends| ArrangementCut { curves, ends };
    let edge = |p| r.domain_side_contact(p).unwrap().unwrap();
    let (o, x) = ([0.5, 0.5], [[0.25, 0.], [0.875, 0.], [0.5, 1.]]);
    // Three cuts from a common interior point: a Y, three faces.
    let y = x.map(|p| {
        cut(
            vec![line(p, o)],
            Some([CutEnd::Outline(edge(p)), CutEnd::Interior]),
        )
    });
    let got = arrange_free_region(&r, &y).unwrap();
    assert_eq!(got.faces().len(), 3);
    let mut areas: Vec<_> = got
        .faces()
        .iter()
        .map(|f| area(&f.region().loops()[0]))
        .collect();
    areas.sort_by(f64::total_cmp);
    let expected = [0.15625, 0.40625, 0.4375];
    assert!(
        areas
            .iter()
            .zip(expected)
            .all(|(a, e)| (a - e).abs() < 1e-14),
        "{areas:?}"
    );
    assert_eq!(got.revalidate(&r).unwrap(), got);
    // One arm removed is a bent cut; two removed leave a loose end.
    assert_eq!(arrange_free_region(&r, &y[..2]).unwrap().faces().len(), 2);
    assert!(matches!(
        arrange_free_region(&r, &y[..1]),
        Err(ArrangementError::DanglingEnd { cut: 0, end: 1, .. })
    ));
    // Unmarked crossing cuts.
    let whole = |p, q| {
        cut(
            vec![line(p, q)],
            Some([CutEnd::Outline(edge(p)), CutEnd::Outline(edge(q))]),
        )
    };
    assert!(matches!(
        arrange_free_region(
            &r,
            &[whole([0.25, 0.], [0.75, 1.]), whole([0.75, 0.], [0.25, 1.])]
        ),
        Err(ArrangementError::Contact { .. })
    ));
    // A bridge from the outline to a hole does not separate anything.
    let hole = circle([0.5, 0.5], 0.25, UNIT, UNIT, true);
    let holed = FreeTrimRegion::new(
        affine_plane([0.; 3], UNIT),
        outline(r.surface()),
        vec![hole],
    )
    .unwrap();
    let arc = &holed.loops()[1][2];
    let t = 0.5;
    let at = arc.bezier_point(t).unwrap();
    let p = [0.3, 0.];
    let bridge = cut(
        vec![line(p, at)],
        Some([
            CutEnd::Outline(edge(p)),
            CutEnd::Outline(holed.arc_contact(1, 2, t).unwrap()),
        ]),
    );
    assert!(matches!(
        arrange_free_region(&holed, &[bridge]),
        Err(ArrangementError::Slit { .. })
    ));
}
