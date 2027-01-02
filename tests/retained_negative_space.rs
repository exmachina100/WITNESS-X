//! Protected negative space against the retained part of a trimmed face.
//! Every expected distance is known in closed form.
#[path = "support/retained_dump.rs"]
mod dump;
use witness_x::{
    negative_space::{
        certify_clearance, certify_retained_clearance, ClearanceError, RetainedClearanceError,
        RetainedClearanceReport, MAX_CLEARANCE_CELLS,
    },
    nurbs::{Axis, Surface},
    orthogonal::Box3,
    trim::{FreeTrimRegion, TrimDomain, TrimLocation, TrimmedSurface, UvCurve},
    Error, Point,
};
type Uv = [f64; 2];

const U: Uv = [-2., 6.];
const V: Uv = [10., 10.5];
/// One span of degree `p` on U by V, with poles `f` at uniform places.
fn patch(p: usize, f: impl Fn(f64, f64) -> Point) -> Surface {
    let axis = |[a, b]: Uv| Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap();
    let at = |i: usize| i as f64 / p as f64;
    let q = (0..=p).flat_map(|j| (0..=p).map(move |i| (i, j)));
    let q = q.map(|(i, j)| f(at(i), at(j))).collect();
    Surface::new(axis(U), axis(V), q, vec![1.; (p + 1) * (p + 1)]).unwrap()
}
/// Native place of a fraction of the domain.
fn uv(x: f64, y: f64) -> Uv {
    [U[0] + (U[1] - U[0]) * x, V[0] + (V[1] - V[0]) * y]
}
fn rectangle([a, b]: Uv, [c, d]: Uv) -> Vec<Uv> {
    vec![uv(a, c), uv(b, c), uv(b, d), uv(a, d)]
}
fn arc(poles: Vec<Uv>, weights: Vec<f64>) -> UvCurve {
    let p = poles.len() - 1;
    let axis = Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap();
    UvCurve::new(axis, poles, weights).unwrap()
}
fn ring(p: &[Uv]) -> Vec<UvCurve> {
    let n = p.len();
    let line = |i: usize| arc(vec![p[i], p[(i + 1) % n]], vec![1.; 2]);
    (0..n).map(line).collect()
}
fn reversed(mut p: Vec<Uv>) -> Vec<Uv> {
    p.reverse();
    p
}
fn straight(s: &Surface, outer: Vec<Uv>, holes: Vec<Vec<Uv>>) -> TrimmedSurface {
    let holes = holes.into_iter().map(reversed).collect();
    TrimmedSurface::new(s.clone(), TrimDomain::new([U, V], outer, holes).unwrap()).unwrap()
}
fn free(s: &Surface, outer: &[Uv], holes: &[Vec<Uv>]) -> FreeTrimRegion {
    let holes = holes.iter().map(|h| ring(h)).collect();
    FreeTrimRegion::new(s.clone(), ring(outer), holes).unwrap()
}
fn volume(min: Point, max: Point) -> Box3 {
    Box3::new(min, max).unwrap()
}
fn distance(p: Point, b: &Box3) -> f64 {
    let d = [0, 1, 2].map(|k| (b.min()[k] - p[k]).max(p[k] - b.max()[k]));
    if d.iter().all(|d| *d <= 0.) {
        d.into_iter().fold(f64::NEG_INFINITY, f64::max)
    } else {
        d.iter().map(|d| d.max(0.).powi(2)).sum::<f64>().sqrt()
    }
}
type Verdict = Result<RetainedClearanceReport, RetainedClearanceError>;
/// The report brackets the known distance and its witness is retained.
fn check(f: &impl dump::Face, b: &Box3, r: &RetainedClearanceReport, exact: f64) {
    assert!(r.lower_bound_mm <= exact + 1e-12, "{r:?}");
    assert!(r.lower_margin_mm <= r.lower_bound_mm - r.required_mm);
    assert!(r.cells <= MAX_CLEARANCE_CELLS);
    if let Some(n) = r.nearest {
        assert!(n.distance_upper_mm + 1e-12 >= exact, "{r:?}");
        let s = f.surface();
        let p = s.jet_ordered(n.uv[0], n.uv[1], 0).unwrap()[0][0];
        assert!((distance(p, b) - n.distance_upper_mm).abs() < 1e-9);
        let region = FreeTrimRegion::new(s.clone(), f.loops()[0].clone(), f.loops()[1..].to_vec());
        assert_eq!(region.unwrap().classify(n.uv), Ok(TrimLocation::Inside));
    }
}
fn solve(f: &impl dump::Face, b: &Box3, required: f64) -> Verdict {
    certify_retained_clearance(f.face(), b, required)
}
fn breach(f: &impl dump::Face, b: &Box3, required: f64) -> RetainedClearanceReport {
    match solve(f, b, required) {
        Err(RetainedClearanceError::Breach(r)) => {
            assert!(r.nearest.unwrap().distance_upper_mm < required);
            *r
        }
        other => panic!("{other:?}"),
    }
}
fn unresolved(f: &impl dump::Face, b: &Box3, required: f64) -> RetainedClearanceReport {
    match solve(f, b, required) {
        Err(RetainedClearanceError::Unresolved(r)) => *r,
        other => panic!("{other:?}"),
    }
}

/// 100 by 90 mm, level at 45 mm.
fn level() -> Surface {
    patch(3, |x, y| [100. * x, 90. * y, 45.])
}
/// 100 by 90 mm, falling from 65 to 25 mm along U.
fn ramp() -> Surface {
    patch(2, |x, y| [100. * x, 90. * y, 65. - 40. * x])
}
fn floor() -> Box3 {
    volume([-50., -50., 0.], [150., 150., 40.])
}

/// The ramp runs into the volume, but only behind the trim at x = 50 mm.
#[test]
fn an_off_trim_breach_is_not_a_breach_of_the_face() {
    let (s, b) = (ramp(), floor());
    assert!(matches!(
        certify_clearance(&s, &b, 0.),
        Err(ClearanceError::Breach(_))
    ));
    let outer = rectangle([0.1, 0.5], [0.2, 0.9]);
    let a = straight(&s, outer.clone(), vec![]);
    let c = free(&s, &outer, &[]);
    for f in [&a as &dyn Any2, &c] {
        let r = f.solve(&b, 4.999).unwrap();
        assert!(r.lower_bound_mm > 4.999 && r.lower_bound_mm <= 5.);
        assert!(r.excluded > 0);
    }
    let r = solve(&a, &b, 4.999).unwrap();
    check(&a, &b, &r, 5.);
    assert_eq!(r.trim.unwrap().loop_index, 0);
    check(&a, &b, &breach(&a, &b, 5.001), 5.);
    // An edge that no halving of the domain meets.
    let odd = straight(&s, rectangle([0.1, 0.437], [0.2, 0.9]), vec![]);
    let exact = 25. - 43.7 * 0.4;
    check(&odd, &b, &solve(&odd, &b, exact - 1e-3).unwrap(), exact);
    check(&odd, &b, &breach(&odd, &b, exact + 1e-3), exact);
    dump::write(
        "off_trim.json",
        &[
            dump::case("clear", &a, &b, 4.999),
            dump::case("clear as free loops", &c, &b, 4.999),
            dump::case("retained breach", &a, &b, 5.001),
            dump::case("odd edge clear", &odd, &b, exact - 1e-3),
            dump::case("odd edge breach", &odd, &b, exact + 1e-3),
        ],
    );
}
trait Any2 {
    fn solve(&self, b: &Box3, required: f64) -> Verdict;
}
impl<T: dump::Face> Any2 for T {
    fn solve(&self, b: &Box3, required: f64) -> Verdict {
        solve(self, b, required)
    }
}

/// A pillar stands in a hole, 5 mm from its nearest edge.
#[test]
fn a_hole_gives_way_to_a_pillar() {
    let s = level();
    let full = rectangle([0., 1.], [0., 1.]);
    let hole = rectangle([0.3, 0.6], [0.3, 0.7]);
    let b = volume([38., 35., 0.], [55., 45., 90.]);
    assert!(matches!(
        certify_clearance(&s, &b, 0.),
        Err(ClearanceError::Breach(_))
    ));
    let f = straight(&s, full.clone(), vec![hole.clone()]);
    let r = solve(&f, &b, 4.99).unwrap();
    check(&f, &b, &r, 5.);
    assert!(r.trim.is_some());
    check(&f, &b, &breach(&f, &b, 5.01), 5.);
    // The same hole elsewhere leaves the pillar in the face.
    let g = straight(
        &s,
        full.clone(),
        vec![rectangle([0.7, 0.9], [0.3, 0.7]), hole.clone()],
    );
    check(&g, &b, &solve(&g, &b, 4.99).unwrap(), 5.);
    let h = straight(&s, full.clone(), vec![rectangle([0.7, 0.9], [0.3, 0.7])]);
    assert!(breach(&h, &b, 0.).nearest.unwrap().distance_upper_mm < 0.);
    // The pillar touches the edge of the hole.
    let wide = volume([30., 35., 0.], [55., 45., 90.]);
    let t = unresolved(&f, &wide, 0.);
    check(&f, &wide, &t, 0.);
    assert!(t.lower_margin_mm > -1e-3, "{t:?}");
    // It stands 1e-3 mm in the face.
    let over = volume([29.999, 35., 0.], [55., 45., 90.]);
    breach(&f, &over, 0.);
    dump::write(
        "hole.json",
        &[
            dump::case("pillar clear", &f, &b, 4.99),
            dump::case("pillar too near", &f, &b, 5.01),
            dump::case("two holes", &g, &b, 4.99),
            dump::case("wrong hole", &h, &b, 0.),
            dump::case("hole edge contact", &f, &wide, 0.),
            dump::case("hole edge crossed", &f, &over, 0.),
        ],
    );
}

/// Within the position gate of the requirement nothing is decided.
#[test]
fn contact_at_a_trim_and_inside_stays_open() {
    let (s, b) = (ramp(), floor());
    let f = straight(&s, rectangle([0., 0.5], [0., 1.]), vec![]);
    let mut cases = vec![];
    for required in [5., 5. - 5e-9] {
        let r = unresolved(&f, &b, required);
        check(&f, &b, &r, 5.);
        assert!(
            r.lower_margin_mm <= 1e-8 && r.lower_margin_mm > -1e-5,
            "{r:?}"
        );
        cases.push(dump::case("edge contact", &f, &b, required));
    }
    let l = straight(&level(), rectangle([0.2, 0.8], [0.2, 0.8]), vec![]);
    let r = unresolved(&l, &b, 5.);
    check(&l, &b, &r, 5.);
    cases.push(dump::case("level contact", &l, &b, 5.));
    dump::write("contact.json", &cases);
}

/// Quarter circles of 20 mm around (50, 45) in the 100 by 90 mm plane.
fn circle(r: f64) -> Vec<UvCurve> {
    let h = 0.5_f64.sqrt();
    let c = [
        [1, 0],
        [1, 1],
        [0, 1],
        [-1, 1],
        [-1, 0],
        [-1, -1],
        [0, -1],
        [1, -1],
    ];
    let p = |i: usize| {
        let [x, y] = c[i % 8];
        uv(0.5 + r * x as f64 / 100., 0.5 + r * y as f64 / 90.)
    };
    let quarter = |i: usize| arc(vec![p(2 * i), p(2 * i + 1), p(2 * i + 2)], vec![1., h, 1.]);
    (0..4).map(quarter).collect()
}

#[test]
fn rational_arcs_bound_the_face() {
    let s = level();
    let full = ring(&rectangle([0., 1.], [0., 1.]));
    // A square post of 20 mm in a round hole.
    let post = volume([40., 35., 0.], [60., 55., 90.]);
    let f = FreeTrimRegion::new(s.clone(), full, vec![circle(20.)]).unwrap();
    let exact = 20. - 200_f64.sqrt();
    let r = solve(&f, &post, exact - 0.05).unwrap();
    check(&f, &post, &r, exact);
    check(&f, &post, &breach(&f, &post, exact + 0.05), exact);
    // A round face between two walls.
    let disc = FreeTrimRegion::new(s, circle(20.), vec![]).unwrap();
    let wall = volume([75., -10., 0.], [200., 200., 90.]);
    let r = solve(&disc, &wall, 4.95).unwrap();
    check(&disc, &wall, &r, 5.);
    check(&disc, &wall, &breach(&disc, &wall, 5.05), 5.);
    dump::write(
        "arcs.json",
        &[
            dump::case("post in round hole", &f, &post, exact - 0.05),
            dump::case("post too near", &f, &post, exact + 0.05),
            dump::case("disc clear", &disc, &wall, 4.95),
            dump::case("disc too near", &disc, &wall, 5.05),
        ],
    );
}

/// The volume stands in the notch of a concave face with an oblique side.
#[test]
fn a_concave_loop_leaves_its_notch_free() {
    let s = level();
    let outer = [
        [0., 0.],
        [1., 0.],
        [1., 0.4],
        [0.4, 0.4],
        [0.2, 1.],
        [0., 1.],
    ];
    let outer: Vec<Uv> = outer.iter().map(|p| uv(p[0], p[1])).collect();
    let f = straight(&s, outer, vec![]);
    let b = volume([50., 42., 0.], [90., 80., 90.]);
    let r = solve(&f, &b, 5.95).unwrap();
    check(&f, &b, &r, 6.);
    check(&f, &b, &breach(&f, &b, 6.05), 6.);
    dump::write(
        "notch.json",
        &[
            dump::case("notch clear", &f, &b, 5.95),
            dump::case("notch too near", &f, &b, 6.05),
        ],
    );
}

/// A dip between stations, once in the face and once in a hole.
#[test]
fn a_hidden_dip_counts_only_where_it_is_retained() {
    let axis = |[a, b]: Uv| {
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
            let dip = if (i, j) == (5, 5) { 8. } else { 0. };
            q.push([100. * place(&u, i), 90. * place(&v, j), 45. - dip]);
        }
    }
    let s = Surface::new(u, v, q, vec![1.; n * n]).unwrap();
    let b = floor();
    let outer = rectangle([0.11, 0.93], [0.07, 0.9]);
    let f = straight(&s, outer.clone(), vec![]);
    for j in 0..=32 {
        for i in 0..=32 {
            let [u, v] = uv(i as f64 / 32., j as f64 / 32.);
            let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
            assert!(distance(p, &b) > 4.999);
        }
    }
    let r = breach(&f, &b, 4.);
    check(&f, &b, &r, 5. - 32. / 9.);
    let g = straight(&s, outer, vec![rectangle([0.5, 0.53], [0.5, 0.53])]);
    let c = solve(&g, &b, 4.9).unwrap();
    check(&g, &b, &c, 5.);
    dump::write(
        "dip.json",
        &[
            dump::case("dip retained", &f, &b, 4.),
            dump::case("dip in a hole", &g, &b, 4.9),
        ],
    );
}

/// Loop direction, chart direction and chart exchange change no verdict.
#[test]
fn reversed_and_exchanged_charts_agree() {
    let b = volume([38., 35., 0.], [55., 45., 90.]);
    let place = |x: f64, y: f64| [100. * x, 90. * y, 45. + 3. * x - 2. * y];
    let hole = ([0.3, 0.6], [0.3, 0.7]);
    let full = rectangle([0., 1.], [0., 1.]);
    let flip = |[a, b]: Uv| [1. - b, 1. - a];
    let s = patch(2, place);
    let base = free(&s, &full, &[rectangle(hole.0, hole.1)]);
    let turned = free(
        &s,
        &reversed(full.clone()),
        &[reversed(rectangle(hole.0, hole.1))],
    );
    let mirrored = patch(2, |x, y| place(1. - x, y));
    let mirrored = free(&mirrored, &full, &[rectangle(flip(hole.0), hole.1)]);
    let swapped = patch(2, |x, y| place(y, x));
    let swapped = free(&swapped, &full, &[rectangle(hole.1, hole.0)]);
    let mut cases = vec![];
    for (name, f) in [
        ("base", &base),
        ("turned loops", &turned),
        ("mirrored chart", &mirrored),
        ("exchanged chart", &swapped),
    ] {
        check(f, &b, &solve(f, &b, 4.9).unwrap(), 5.);
        check(f, &b, &breach(f, &b, 5.1), 5.);
        cases.push(dump::case(name, f, &b, 4.9));
        cases.push(dump::case(name, f, &b, 5.1));
    }
    assert_eq!(
        solve(&base, &b, 4.9),
        solve(&turned, &b, 4.9).map(|mut r| {
            // Only the number of the arc differs.
            r.trim = solve(&base, &b, 4.9).unwrap().trim;
            r
        })
    );
    dump::write("charts.json", &cases);
}

/// A pole of the support matters only if the face reaches it.
#[test]
fn a_collapsed_edge_may_be_trimmed_away() {
    let s = patch(1, |x, y| [100. * x * y, 90. * y, 45.]);
    let b = floor();
    assert!(matches!(
        certify_clearance(&s, &b, 4.),
        Err(ClearanceError::Singular { .. })
    ));
    let whole = FreeTrimRegion::untrimmed(s.clone()).unwrap();
    let Err(RetainedClearanceError::Singular { uv, report, .. }) = solve(&whole, &b, 4.) else {
        panic!()
    };
    assert_eq!(uv, [U[0], V[0]]);
    assert!(report.lower_margin_mm > 0.9);
    let part = straight(&s, rectangle([0., 1.], [0.25, 1.]), vec![]);
    check(&part, &b, &solve(&part, &b, 4.).unwrap(), 5.);
    dump::write(
        "collapsed.json",
        &[
            dump::case("pole retained", &whole, &b, 4.),
            dump::case("pole trimmed away", &part, &b, 4.),
        ],
    );
}

/// Curved rational supports with random faces. Stations may only contradict
/// a wrong certificate. They never support one.
#[test]
fn no_retained_station_contradicts_a_certificate() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut count = [0; 3];
    let mut cases = vec![];
    for round in 0..48 {
        let p = 2 + round % 3;
        let n = p + 2;
        let axis = |[a, b]: Uv, x: f64| {
            let k = [vec![0.; p + 1], vec![x], vec![1.; p + 1]].concat();
            Axis::new(p, k.iter().map(|k| a + (b - a) * k).collect()).unwrap()
        };
        let (u, v) = (axis(U, 0.3 + 0.4 * next()), axis(V, 0.3 + 0.4 * next()));
        let mut q = vec![];
        let mut w = vec![];
        for j in 0..n {
            for i in 0..n {
                let (x, y) = (i as f64 / (n - 1) as f64, j as f64 / (n - 1) as f64);
                q.push([
                    100. * x + 5. * next(),
                    90. * y + 5. * next(),
                    30. + 30. * next(),
                ]);
                w.push(0.5 + next());
            }
        }
        let s = Surface::new(u, v, q, w).unwrap();
        let (x, y) = (0.25 + 0.2 * next(), 0.25 + 0.2 * next());
        let hole = [[x, y], [x + 0.3, y + 0.05 * next()], [x + 0.2, y + 0.3]];
        let hole = hole.map(|p| uv(p[0], p[1])).to_vec();
        let outer = [
            [0.05, 0.1],
            [0.9, 0.02],
            [0.97, 0.9],
            [0.5, 0.8],
            [0.1, 0.95],
        ];
        let outer: Vec<Uv> = outer.iter().map(|p| uv(p[0], p[1])).collect();
        let f = straight(&s, outer, vec![hole]);
        let c = [100. * (x + 0.17), 90. * (y + 0.1)];
        let r = 1. + 5. * next();
        let b = volume(
            [c[0] - r, c[1] - r, 0.],
            [c[0] + r, c[1] + r, 50. + 50. * next()],
        );
        let required = 2. * next();
        if round < 8 {
            cases.push(dump::case("curved support", &f, &b, required));
        }
        let (r, slot) = match solve(&f, &b, required) {
            Ok(r) => {
                assert!(r.lower_bound_mm > required + 1e-8);
                (r, 0)
            }
            Err(RetainedClearanceError::Breach(r)) => {
                let n = r.nearest.unwrap();
                assert!(n.distance_upper_mm < required);
                assert_eq!(f.domain().classify(n.uv), Ok(TrimLocation::Inside));
                (*r, 1)
            }
            Err(RetainedClearanceError::Unresolved(r)) => (*r, 2),
            Err(e) => panic!("{e:?}"),
        };
        count[slot] += 1;
        for j in 0..=60 {
            for i in 0..=60 {
                let t = uv(i as f64 / 60., j as f64 / 60.);
                if f.domain().classify(t).unwrap() != TrimLocation::Outside {
                    let p = s.jet_ordered(t[0], t[1], 0).unwrap()[0][0];
                    assert!(distance(p, &b) >= r.lower_bound_mm - 1e-11, "{round}");
                }
            }
        }
    }
    dump::write("curved.json", &cases);
    assert!(count[0] > 5 && count[1] > 5, "{count:?}");
    assert!(count[2] < 3, "{count:?}");
}

#[test]
fn unusable_requirements_and_large_grids_are_refused() {
    let f = straight(&level(), rectangle([0., 0.5], [0., 1.]), vec![]);
    for r in [-1., f64::NAN, f64::INFINITY] {
        assert_eq!(
            solve(&f, &floor(), r),
            Err(RetainedClearanceError::Geometry(Error::InvalidInput))
        );
    }
    let k = [0.; 2].into_iter().chain((1..65).map(|i| i as f64));
    let a = Axis::new(1, k.chain([65.; 2]).collect()).unwrap();
    let n = a.pole_count();
    let q = (0..n * n).map(|i| [(i % n) as f64, (i / n) as f64, 99.]);
    let many = Surface::new(a.clone(), a.clone(), q.collect(), vec![1.; n * n]).unwrap();
    let many = FreeTrimRegion::untrimmed(many).unwrap();
    assert_eq!(
        solve(&many, &floor(), 1.),
        Err(RetainedClearanceError::CellLimit {
            cells: 65 * 65,
            limit: MAX_CLEARANCE_CELLS
        })
    );
}
