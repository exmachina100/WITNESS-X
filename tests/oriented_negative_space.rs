//! Protected negative space of a rotated rectangular volume. Every expected
//! distance is known in closed form.
#[path = "support/oriented_dump.rs"]
mod dump;
use witness_x::{
    negative_space::{
        certify_clearance, certify_oriented_clearance, ClearanceError, ClearanceReport,
        OrientedBox, OrientedBoxError, MAX_CLEARANCE_CELLS,
    },
    nurbs::{Axis, Surface},
    orthogonal::Box3,
    Error, Point,
};

const U: [f64; 2] = [-2., 6.];
const V: [f64; 2] = [10., 10.5];
fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
    Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
}
/// One span of degree `p` on U by V, with poles `f` at uniform places.
fn patch(p: usize, f: impl Fn(f64, f64) -> Point) -> Surface {
    let at = |i: usize| i as f64 / p as f64;
    let q = (0..=p).flat_map(|j| (0..=p).map(move |i| (i, j)));
    let q = q.map(|(i, j)| f(at(i), at(j))).collect();
    Surface::new(axis(p, U), axis(p, V), q, vec![1.; (p + 1) * (p + 1)]).unwrap()
}
fn dot(a: Point, b: Point) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}
fn units(b: &OrientedBox) -> [Point; 3] {
    b.axes().map(|a| a.map(|x| x / dot(a, a).sqrt()))
}
/// The point with these coordinates in the frame of the box.
fn world(b: &OrientedBox, y: Point) -> Point {
    let (c, e) = (b.center_mm(), units(b));
    [0, 1, 2].map(|k| c[k] + (0..3).map(|i| y[i] * e[i][k]).sum::<f64>())
}
fn distance(p: Point, b: &OrientedBox) -> f64 {
    let (c, h) = (b.center_mm(), b.half_extents_mm());
    let r = [0, 1, 2].map(|k| p[k] - c[k]);
    let e = units(b);
    let d = [0, 1, 2].map(|k| dot(e[k], r).abs() - h[k]);
    if d.iter().all(|d| *d <= 0.) {
        d.into_iter().fold(f64::NEG_INFINITY, f64::max)
    } else {
        d.iter().map(|d| d.max(0.).powi(2)).sum::<f64>().sqrt()
    }
}
/// The smallest axis-aligned box around the volume, rounded up.
fn around(b: &OrientedBox) -> Box3 {
    let (c, h, e) = (b.center_mm(), b.half_extents_mm(), units(b));
    let r = [0, 1, 2].map(|k| (0..3).map(|i| h[i] * e[i][k].abs()).sum::<f64>() + 1e-9);
    Box3::new(
        [0, 1, 2].map(|k| c[k] - r[k]),
        [0, 1, 2].map(|k| c[k] + r[k]),
    )
    .unwrap()
}
fn check(s: &Surface, b: &OrientedBox, r: &ClearanceReport, exact: f64) {
    assert!(r.lower_bound_mm <= exact + 1e-12, "{r:?} {exact}");
    assert!(
        exact <= r.nearest.distance_upper_mm + 1e-12,
        "{r:?} {exact}"
    );
    assert!(r.lower_margin_mm <= r.lower_bound_mm - r.required_mm);
    assert!(r.cells <= MAX_CLEARANCE_CELLS);
    let [u, v] = r.nearest.uv;
    let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
    assert!((distance(p, b) - r.nearest.distance_upper_mm).abs() < 1e-8);
}
fn breach(s: &Surface, b: &OrientedBox, required: f64) -> ClearanceReport {
    match certify_oriented_clearance(s, b, required) {
        Err(ClearanceError::Breach(r)) => {
            assert!(r.nearest.distance_upper_mm < required);
            *r
        }
        other => panic!("{other:?}"),
    }
}
fn unresolved(s: &Surface, b: &OrientedBox, required: f64) -> ClearanceReport {
    match certify_oriented_clearance(s, b, required) {
        Err(ClearanceError::Unresolved(r)) => *r,
        other => panic!("{other:?}"),
    }
}
/// Clear just below and breached just above the known distance.
fn sharp(s: &Surface, b: &OrientedBox, exact: f64, step: f64) {
    let r = certify_oriented_clearance(s, b, exact - step).unwrap();
    check(s, b, &r, exact);
    assert!(r.lower_bound_mm > exact - step);
    check(s, b, &breach(s, b, exact + step), exact);
}

const TURNED: [Point; 3] = [[3., 4., 0.], [-4., 3., 0.], [0., 0., 1.]];
fn long_box() -> OrientedBox {
    OrientedBox::new([200., -50., 30.], TURNED, [60., 5., 20.]).unwrap()
}
/// A wall beside the long side of a volume, `gap` mm away.
fn wall(b: &OrientedBox, gap: f64) -> Surface {
    let h = b.half_extents_mm();
    patch(2, |x, y| {
        world(b, [140. * x - 70., h[1] + gap, 70. * y - 35.])
    })
}

#[test]
fn a_rotated_volume_is_clear_where_its_world_box_is_not() {
    let b = long_box();
    let s = wall(&b, 6.);
    let r = certify_oriented_clearance(&s, &b, 5.5).unwrap();
    check(&s, &b, &r, 6.);
    assert!(r.lower_bound_mm > 6. - 1e-9);
    assert!(r.cells < 64, "{}", r.cells);
    assert!(matches!(
        certify_clearance(&s, &around(&b), 0.),
        Err(ClearanceError::Breach(_))
    ));
    sharp(&s, &b, 6., 1e-6);
    // The input is kept as it was given.
    assert_eq!(b.axes(), TURNED);
    assert_eq!(b.center_mm(), [200., -50., 30.]);
    assert_eq!(b.half_extents_mm(), [60., 5., 20.]);
    dump::write(
        "wall.json",
        &[
            dump::case("clear", &s, &b, 5.5),
            dump::case("just clear", &s, &b, 6. - 1e-6),
            dump::case("just breached", &s, &b, 6. + 1e-6),
        ],
    );
}

/// 100 by 90 mm, level at 45 mm.
fn level() -> Surface {
    patch(3, |x, y| [100. * x, 90. * y, 45.])
}

/// An edge at 45 degrees and a corner of a general rotation point up. The
/// lengths of these axes are not rational.
#[test]
fn edges_and_corners_of_the_volume_decide() {
    let s = level();
    let diamond = [[1., 0., 1.], [0., 1., 0.], [-1., 0., 1.]];
    let edge = OrientedBox::new([50., 40., 20.], diamond, [10., 15., 4.]).unwrap();
    sharp(&s, &edge, 25. - 14. * 0.5_f64.sqrt(), 1e-6);
    let corner = OrientedBox::from_rotation([50., 40., 10.], [1, 2, 3, 4], [12., 7., 9.]).unwrap();
    let (e, h) = (units(&corner), corner.half_extents_mm());
    let up: f64 = (0..3).map(|i| h[i] * e[i][2].abs()).sum();
    sharp(&s, &corner, 35. - up, 1e-6);
    let long = OrientedBox::new(
        [50., 40., 10.],
        [[1., 1., 1.], [1., -1., 0.], [1., 1., -2.]],
        [20., 5., 3.],
    )
    .unwrap();
    let up = 20. / 3_f64.sqrt() + 6. / 6_f64.sqrt();
    sharp(&s, &long, 35. - up, 1e-6);
    dump::write(
        "corners.json",
        &[
            dump::case("edge clear", &s, &edge, 15.),
            dump::case("edge breached", &s, &edge, 15.2),
            dump::case("corner clear", &s, &corner, 35. - 20.),
            dump::case("corner breached", &s, &corner, 35.),
            dump::case("irrational lengths clear", &s, &long, 35. - up - 1e-6),
            dump::case("irrational lengths breached", &s, &long, 35. - up + 1e-6),
        ],
    );
}

/// A rational quarter cylinder of radius 100 on its own domain. The volume
/// lies along the radius (3, 4) and ends at 90 mm.
#[test]
fn a_rational_arc_keeps_its_exact_distance() {
    let w = 0.5_f64.sqrt();
    let row = [[100., 0.], [100., 100.], [0., 100.]];
    let q = [0., 50.].map(|z| row.map(|p| [p[0], p[1], z])).concat();
    let w = [[1., w, 1.]; 2].concat();
    let s = Surface::new(axis(2, U), axis(1, V), q, w).unwrap();
    let b = OrientedBox::new([30., 40., 20.], TURNED, [40., 5., 10.]).unwrap();
    let exact = 100. - 90_f64.hypot(5.);
    sharp(&s, &b, exact, 1e-5);
    dump::write(
        "arc.json",
        &[
            dump::case("arc clear", &s, &b, exact - 1e-5),
            dump::case("arc clear early", &s, &b, 9.),
            dump::case("arc breached", &s, &b, exact + 1e-5),
        ],
    );
}

/// A dip that lies between two of 33 stations each way.
fn dipped(depth: f64) -> Surface {
    let axis = |[a, b]: [f64; 2]| {
        let inner = (0..7).map(|i| 0.505 + 0.003 * i as f64);
        let k = [0.; 4].into_iter().chain(inner).chain([1.; 4]);
        Axis::new(3, k.map(|k| a + (b - a) * k).collect()).unwrap()
    };
    let (u, v) = (axis(U), axis(V));
    let n = u.pole_count();
    let place = |a: &Axis, i: usize| {
        let [lo, hi] = a.domain();
        (a.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3. - lo) / (hi - lo)
    };
    let mut q = vec![];
    for j in 0..n {
        for i in 0..n {
            let dip = if (i, j) == (5, 5) { depth } else { 0. };
            q.push([100. * place(&u, i), 90. * place(&v, j), 45. - dip]);
        }
    }
    Surface::new(u, v, q, vec![1.; n * n]).unwrap()
}

#[test]
fn a_breach_between_stations_is_found() {
    let s = dipped(8.);
    let b = OrientedBox::new([50., 45., 30.], TURNED, [30., 20., 10.]).unwrap();
    for j in 0..=32 {
        for i in 0..=32 {
            let at = |[a, b]: [f64; 2], i: usize| a + (b - a) * i as f64 / 32.;
            let p = s.jet_ordered(at(U, i), at(V, j), 0).unwrap()[0][0];
            assert!(distance(p, &b) > 4.999);
        }
    }
    check(&s, &b, &breach(&s, &b, 4.), 5. - 32. / 9.);
    sharp(&s, &b, 5. - 32. / 9., 1e-6);
    // A rotated needle that no corner of the patch sees.
    let needle = OrientedBox::from_rotation([33.3, 44.4, 45.], [7, 1, 0, 2], [0.05, 0.04, 2.]);
    let needle = needle.unwrap();
    assert!(breach(&level(), &needle, 0.).nearest.distance_upper_mm < 0.);
    dump::write(
        "hidden.json",
        &[
            dump::case("dip", &s, &b, 4.),
            dump::case("dip cleared", &s, &b, 1.4),
            dump::case("needle", &level(), &needle, 0.),
        ],
    );
}

#[test]
fn crossing_and_enclosure_are_breaches() {
    let b = long_box();
    let inside = patch(1, |x, y| world(&b, [10. * x, 2. * y, 3.]));
    let r = breach(&inside, &b, 0.);
    check(&inside, &b, &r, -5.);
    let across = patch(1, |x, y| world(&b, [5., 40. * x - 20., 10. * y]));
    check(&across, &b, &breach(&across, &b, 0.), -5.);
    dump::write(
        "breached.json",
        &[
            dump::case("inside", &inside, &b, 0.),
            dump::case("across", &across, &b, 0.),
        ],
    );
}

/// Contact, and everything within the position gate of it, proves nothing.
#[test]
fn tangency_is_refused_without_a_verdict() {
    let b = long_box();
    let mut cases = vec![];
    for (gap, required) in [(0., 0.), (6., 6.), (6., 6. - 5e-9)] {
        let s = wall(&b, gap);
        let r = unresolved(&s, &b, required);
        check(&s, &b, &r, gap);
        assert!(r.lower_margin_mm <= 1e-8 && r.lower_margin_mm > -1e-6);
        cases.push(dump::case("tangent", &s, &b, required));
    }
    dump::write("tangent.json", &cases);
}

/// Order, sign and length of the axes describe the same volume.
#[test]
fn signed_permutations_are_equivalent() {
    let s = patch(2, |x, y| [100. * x, 90. * y, 45. + 3. * x - 2. * y]);
    let orders = [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [0, 2, 1],
        [2, 1, 0],
        [1, 0, 2],
    ];
    let unit = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let tilted = [[1., 2., 2.], [2., 1., -2.], [2., -2., 1.]];
    let (c, h) = ([35., 45., 20.], [25., 25., 15.]);
    let aligned = Box3::new([10., 20., 5.], [60., 70., 35.]).unwrap();
    let mut cases = vec![];
    for (axes, known) in [(unit, Some(aligned)), (tilted, None)] {
        let base = OrientedBox::new(c, axes, h).unwrap();
        let first = certify_oriented_clearance(&s, &base, 0.5);
        let first = match known {
            Some(b) => certify_clearance(&s, &b, 0.5),
            None => first,
        };
        for (n, order) in orders.iter().enumerate() {
            for signs in 0..8 {
                let turn = |k: usize| {
                    let f = [1., 2., 0.5][k] * if signs >> k & 1 == 1 { -1. } else { 1. };
                    axes[order[k]].map(|x| f * x)
                };
                let b = OrientedBox::new(c, [0, 1, 2].map(turn), order.map(|k| h[k])).unwrap();
                let (r, f) = match (certify_oriented_clearance(&s, &b, 0.5), &first) {
                    (Ok(r), Ok(f)) => (r, *f),
                    (Err(ClearanceError::Breach(r)), Err(ClearanceError::Breach(f))) => (*r, **f),
                    other => panic!("{other:?}"),
                };
                assert!((r.lower_bound_mm - f.lower_bound_mm).abs() < 1e-11);
                let d = r.nearest.distance_upper_mm - f.nearest.distance_upper_mm;
                assert!(d.abs() < 1e-11);
                if signs == 5 && n < 2 {
                    cases.push(dump::case("permuted", &s, &b, 0.5));
                }
            }
        }
    }
    dump::write("permuted.json", &cases);
}

/// Only exactly perpendicular axes are a frame. Nothing is repaired.
#[test]
fn a_frame_that_is_not_proved_is_refused() {
    let new = |axes| OrientedBox::new([0.; 3], axes, [1.; 3]);
    // Any binary64 cosine and sine give an exact frame about one axis.
    for i in 0..500 {
        let (s, c) = (0.01234 * i as f64).sin_cos();
        assert!(new([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]]).is_ok());
    }
    // One unit in the last place is enough.
    let (s, c) = 0.3_f64.sin_cos();
    assert_eq!(
        new([[c, s, 0.], [-s, c.next_up(), 0.], [0., 0., 1.]]),
        Err(OrientedBoxError::Skew { axes: [0, 1] })
    );
    let big = 1e8;
    assert_eq!(
        new([[big, 1., 0.], [0., 0., 1.], [-1., big + 1., 0.]]),
        Err(OrientedBoxError::Skew { axes: [0, 2] })
    );
    // The product of two rounded rotations is not exactly orthogonal.
    let (t, d) = 0.7_f64.sin_cos();
    let rounded = [[c, s, 0.], [-s * d, c * d, t], [s * t, -c * t, d]];
    assert!(matches!(new(rounded), Err(OrientedBoxError::Skew { .. })));
    // A rounded dot product of these axes is zero, the exact one is not.
    let e = 2_f64.powi(-60);
    let hidden = [[1., 1., 0.], [1. + 2_f64.powi(-52), -1., e], [0., 0., 1.]];
    assert!(matches!(new(hidden), Err(OrientedBoxError::Skew { .. })));
    let hidden = [[1., 1., 1.], [1., -1., e], [0., 0., 1.]];
    assert_eq!(new(hidden), Err(OrientedBoxError::Skew { axes: [0, 1] }));
    assert_eq!(
        new([[1., 0., 0.], [0.; 3], [0., 0., 1.]]),
        Err(OrientedBoxError::ZeroAxis { axis: 1 })
    );
    let unit = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    for x in [f64::NAN, f64::INFINITY, 1e-320, 1e-200, 1e200] {
        let mut a = unit;
        a[1][1] = x;
        assert_eq!(new(a), Err(OrientedBoxError::Value));
    }
    for h in [0., -1., f64::NAN, f64::INFINITY] {
        assert_eq!(
            OrientedBox::new([0.; 3], unit, [1., h, 1.]),
            Err(OrientedBoxError::Value)
        );
    }
    assert_eq!(
        OrientedBox::new([f64::NAN, 0., 0.], unit, [1.; 3]),
        Err(OrientedBoxError::Value)
    );
    let turn = |q| OrientedBox::from_rotation([0.; 3], q, [1.; 3]);
    assert_eq!(turn([0; 4]), Err(OrientedBoxError::ZeroAxis { axis: 0 }));
    let most = 1 << 25;
    assert!(turn([most, most - 1, 1 - most, most - 7]).is_ok());
    for q in [most + 1, i32::MIN] {
        assert_eq!(turn([1, q, 0, 0]), Err(OrientedBoxError::Value));
    }
}

/// Integer quaternions turn as the textbook says.
#[test]
fn integer_rotations_are_exact() {
    let b = OrientedBox::from_rotation([0.; 3], [2, 0, 0, 1], [1.; 3]).unwrap();
    assert_eq!(b.axes(), [[3., 4., 0.], [-4., 3., 0.], [0., 0., 5.]]);
    let b = OrientedBox::from_rotation([0.; 3], [1, 1, 1, 1], [1.; 3]).unwrap();
    assert_eq!(b.axes(), [[0., 4., 0.], [0., 0., 4.], [4., 0., 0.]]);
}

#[test]
fn unusable_requirements_and_poles_are_refused() {
    let (s, b) = (level(), long_box());
    for r in [-1., f64::NAN, f64::INFINITY] {
        assert_eq!(
            certify_oriented_clearance(&s, &b, r),
            Err(ClearanceError::Geometry(Error::InvalidInput))
        );
    }
    let low = OrientedBox::new([50., 40., 0.], TURNED, [9., 8., 10.]).unwrap();
    let pole = patch(1, |x, y| [100. * x * y, 90. * y, 45.]);
    let Err(ClearanceError::Singular { uv, report, .. }) =
        certify_oriented_clearance(&pole, &low, 30.)
    else {
        panic!()
    };
    assert_eq!(uv, [U[0], V[0]]);
    assert!(report.lower_margin_mm > 0.);
    let huge = patch(1, |x, y| [1e308 * x, 1e308 * y, 1e308]);
    assert!(certify_oriented_clearance(&huge, &b, 1.).is_err());
    dump::write("singular.json", &[dump::case("pole", &pole, &low, 30.)]);
}

/// Rational splines and random exact rotations. Stations may only contradict
/// a wrong certificate. They never support one.
#[test]
fn no_station_contradicts_a_certificate() {
    let mut state = 0x6a09_e667_f3bc_c908_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut count = [0; 3];
    let mut cases = vec![];
    for round in 0..80 {
        let p = 1 + round % 4;
        let n = p + 2;
        let mut axis = |[a, b]: [f64; 2]| {
            let k = [vec![0.; p + 1], vec![0.3 + 0.4 * next()], vec![1.; p + 1]].concat();
            Axis::new(p, k.iter().map(|k| a + (b - a) * k).collect()).unwrap()
        };
        let (u, v) = (axis(U), axis(V));
        let far = if round % 5 == 0 { 1e5 } else { 0. };
        let mut q = vec![];
        let mut w = vec![];
        for j in 0..n {
            for i in 0..n {
                let (x, y) = (i as f64 / (n - 1) as f64, j as f64 / (n - 1) as f64);
                q.push([
                    far + 100. * x + 9. * next(),
                    far + 90. * y + 9. * next(),
                    far + 25. * next(),
                ]);
                w.push(0.3 + next());
            }
        }
        let s = Surface::new(u, v, q, w).unwrap();
        let big = if round % 2 == 0 { 9. } else { 2e7 };
        let r = [0; 4].map(|_| (big * (2. * next() - 1.)) as i32 + 1);
        let c = [
            far + 20. + 60. * next(),
            far + 20. + 50. * next(),
            far + 20. + 40. * next(),
        ];
        let h = [0; 3].map(|_| 1. + 14. * next());
        let b = OrientedBox::from_rotation(c, r, h).unwrap();
        let required = 6. * next();
        if round < 12 {
            cases.push(dump::case("random", &s, &b, required));
        }
        let (r, slot) = match certify_oriented_clearance(&s, &b, required) {
            Ok(r) => {
                assert!(r.lower_bound_mm > required + 1e-8);
                (r, 0)
            }
            Err(ClearanceError::Breach(r)) => (*r, 1),
            Err(ClearanceError::Unresolved(r)) => (*r, 2),
            Err(e) => panic!("{e:?}"),
        };
        count[slot] += 1;
        let at = |[a, b]: [f64; 2], i: usize| a + (b - a) * i as f64 / 40.;
        for j in 0..=40 {
            for i in 0..=40 {
                let p = s.jet_ordered(at(U, i), at(V, j), 0).unwrap()[0][0];
                assert!(distance(p, &b) >= r.lower_bound_mm - 1e-9, "{round}");
            }
        }
        let [x, y] = r.nearest.uv;
        let p = s.jet_ordered(x, y, 0).unwrap()[0][0];
        assert!((distance(p, &b) - r.nearest.distance_upper_mm).abs() < 1e-8);
    }
    dump::write("random.json", &cases);
    assert!(count[0] > 10 && count[1] > 10, "{count:?}");
    assert_eq!(count[2], 0);
}
