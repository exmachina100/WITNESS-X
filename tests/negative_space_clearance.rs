//! Protected negative space: a whole native surface against a closed box.
//! Every expected distance is known in closed form.
#[path = "support/clearance_dump.rs"]
mod dump;
use witness_x::{
    negative_space::{certify_clearance, ClearanceError, ClearanceReport, MAX_CLEARANCE_CELLS},
    nurbs::{Axis, Surface},
    orthogonal::Box3,
    Error, Point,
};

fn bezier(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
/// One span of degree `p` with poles `f` at the uniform control parameters.
fn patch(p: usize, f: impl Fn(f64, f64) -> Point) -> Surface {
    let at = |i: usize| i as f64 / p as f64;
    let q = (0..=p).flat_map(|j| (0..=p).map(move |i| (i, j)));
    let q = q.map(|(i, j)| f(at(i), at(j))).collect();
    Surface::new(bezier(p), bezier(p), q, vec![1.; (p + 1) * (p + 1)]).unwrap()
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
/// The report brackets the known distance and names a real point.
fn check(s: &Surface, b: &Box3, r: &ClearanceReport, exact: f64) {
    assert!(r.lower_bound_mm <= exact && exact <= r.nearest.distance_upper_mm + 1e-12);
    assert!(r.lower_margin_mm <= r.lower_bound_mm - r.required_mm);
    let [u, v] = r.nearest.uv;
    let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
    assert!((distance(p, b) - r.nearest.distance_upper_mm).abs() < 1e-9);
    for [lo, hi] in r.cell.fraction {
        assert!(0. <= lo && lo < hi && hi <= 1.);
    }
}
fn breach(s: &Surface, b: &Box3, required: f64) -> ClearanceReport {
    match certify_clearance(s, b, required) {
        Err(ClearanceError::Breach(r)) => *r,
        other => panic!("{other:?}"),
    }
}
fn unresolved(s: &Surface, b: &Box3, required: f64) -> ClearanceReport {
    match certify_clearance(s, b, required) {
        Err(ClearanceError::Unresolved(r)) => *r,
        other => panic!("{other:?}"),
    }
}

const ENGINE: ([f64; 3], [f64; 3]) = ([10., 20., 0.], [60., 70., 40.]);
fn engine() -> Box3 {
    volume(ENGINE.0, ENGINE.1)
}
/// A hood panel 45 mm above the ground, 5 mm above the engine.
fn hood(z: f64) -> Surface {
    patch(3, |u, v| [100. * u, 90. * v, z])
}

#[test]
fn a_planar_panel_keeps_its_exact_distance() {
    let (s, b) = (hood(45.), engine());
    let r = certify_clearance(&s, &b, 4.5).unwrap();
    check(&s, &b, &r, 5.);
    assert!(r.lower_margin_mm > 0.);
    let near = certify_clearance(&s, &b, 5. - 2e-8).unwrap();
    assert!(near.lower_bound_mm > 5. - 1e-8);
    let over = breach(&s, &b, 5. + 1e-9);
    check(&s, &b, &over, 5.);
    dump::write(
        "planar.json",
        &[
            dump::case("clear", &s, &b, 4.5),
            dump::case("just clear", &s, &b, 5. - 2e-8),
            dump::case("just breached", &s, &b, 5. + 1e-9),
        ],
    );
}

/// Contact, and everything within the position gate of it, proves nothing.
#[test]
fn tangency_is_refused_without_a_verdict() {
    let b = engine();
    let mut cases = vec![];
    for (s, required, exact) in [
        (hood(40.), 0., 0.),
        (hood(45.), 5., 5.),
        (hood(45.), 5. - 5e-9, 5.),
    ] {
        let r = unresolved(&s, &b, required);
        check(&s, &b, &r, exact);
        assert!(r.lower_margin_mm <= 1e-8 && r.lower_margin_mm > -1e-6);
        cases.push(dump::case("tangent", &s, &b, required));
    }
    // One inner point of a bowl touches the top.
    let bowl = patch(2, |u, v| {
        let q = |t: f64| if t == 0.5 { -1. } else { 1. };
        [100. * u, 90. * v, 40. + 30. * (q(u) + q(v)) / 2.]
    });
    let r = unresolved(&bowl, &b, 0.);
    check(&bowl, &b, &r, 0.);
    assert!(r.cells <= MAX_CLEARANCE_CELLS);
    cases.push(dump::case("bowl", &bowl, &b, 0.));
    dump::write("tangent.json", &cases);
}

/// A rational quarter cylinder of radius 100 around a box corner at 90.
#[test]
fn a_rational_arc_keeps_its_exact_distance() {
    let h = 0.5_f64.sqrt();
    let row = [[100., 0.], [100., 100.], [0., 100.]];
    let q = [0., 50.].map(|z| row.map(|p| [p[0], p[1], z])).concat();
    let w = [[1., h, 1.]; 2].concat();
    let s = Surface::new(bezier(2), bezier(1), q, w).unwrap();
    let b = volume([0., 0., 10.], [54., 72., 30.]);
    let r = certify_clearance(&s, &b, 10. - 1e-6).unwrap();
    check(&s, &b, &r, 10.);
    check(&s, &b, &breach(&s, &b, 10. + 1e-6), 10.);
    let cases = [1e-6, 2e-3, -1e-6].map(|d| dump::case("arc", &s, &b, 10. - d));
    dump::write("rational.json", &cases);
}

/// Supporting planes, not boxes around cells, decide an oblique panel.
#[test]
fn an_oblique_panel_needs_few_cells() {
    let b = volume([0.; 3], [10.; 3]);
    // x + y + z = 33 passes the corner (10, 10, 10) at a distance of sqrt 3.
    let s = patch(1, |u, v| {
        let (x, y) = (60. * u - 20., 60. * v - 20.);
        [x, y, 33. - x - y]
    });
    let exact = 3_f64.sqrt();
    let r = certify_clearance(&s, &b, exact - 1e-6).unwrap();
    check(&s, &b, &r, exact);
    assert!(r.cells < 64, "{}", r.cells);
    check(&s, &b, &breach(&s, &b, exact + 1e-6), exact);
    dump::write("oblique.json", &[dump::case("oblique", &s, &b, 1.5)]);
}

/// A dip that lies between two of 33 stations each way.
fn dipped(depth: f64) -> Surface {
    let axis = || {
        let inner = (0..7).map(|i| 0.505 + 0.003 * i as f64);
        let k = [0.; 4].into_iter().chain(inner).chain([1.; 4]);
        Axis::new(3, k.collect()).unwrap()
    };
    let (u, v) = (axis(), axis());
    let n = u.pole_count();
    let greville = |a: &Axis, i: usize| a.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.;
    let mut q = vec![];
    for j in 0..n {
        for i in 0..n {
            let dip = if (i, j) == (5, 5) { depth } else { 0. };
            q.push([100. * greville(&u, i), 90. * greville(&v, j), 45. - dip]);
        }
    }
    Surface::new(u, v, q, vec![1.; n * n]).unwrap()
}

#[test]
fn a_breach_between_stations_is_found() {
    let b = engine();
    let s = dipped(8.);
    for j in 0..=32 {
        for i in 0..=32 {
            let p = s.jet_ordered(i as f64 / 32., j as f64 / 32., 0).unwrap()[0][0];
            assert!(distance(p, &b) > 4.999);
        }
    }
    let r = breach(&s, &b, 4.);
    assert!(r.nearest.distance_upper_mm < 4.);
    assert!(r.nearest.uv.iter().all(|t| (0.505..0.523).contains(t)));
    // The dip is 8 (2/3)^2 mm deep at its center.
    let low = 5. - 8. * 4. / 9.;
    let r = certify_clearance(&s, &b, low - 1e-6).unwrap();
    check(&s, &b, &r, low);
    check(&s, &b, &breach(&s, &b, low + 1e-6), low);
    dump::write(
        "between_stations.json",
        &[
            dump::case("hidden breach", &s, &b, 4.),
            dump::case("dip cleared", &s, &b, low - 1e-3),
        ],
    );
}

#[test]
fn penetration_and_enclosure_are_breaches() {
    let big = volume([-10.; 3], [200.; 3]);
    let inside = breach(&hood(45.), &big, 0.);
    assert!(inside.nearest.distance_upper_mm <= 0.);
    let crossing = patch(1, |u, v| [100. * u, 90. * v, 60. * u]);
    let r = breach(&crossing, &engine(), 0.);
    assert!(r.nearest.distance_upper_mm < 0.);
    // A needle that no corner of the patch sees.
    let needle = volume([33.3, 44.4, 44.], [33.4, 44.5, 46.]);
    let r = breach(&hood(45.), &needle, 0.);
    assert!(r.nearest.distance_upper_mm < 0.);
    dump::write(
        "breached.json",
        &[
            dump::case("inside", &hood(45.), &big, 0.),
            dump::case("crossing", &crossing, &engine(), 0.),
            dump::case("needle", &hood(45.), &needle, 0.),
        ],
    );
}

/// Nonuniform knots, a domain off the unit square and unequal weights.
#[test]
fn a_rational_spline_on_its_own_domain() {
    let u = Axis::new(3, vec![-2., -2., -2., -2., 0.5, 3., 3., 7., 7., 7., 7.]).unwrap();
    let v = Axis::new(2, vec![10., 10., 10., 10.25, 11., 11., 11.]).unwrap();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let mut q = vec![];
    let mut w = vec![];
    for j in 0..nv {
        for i in 0..nu {
            let (x, y) = (i as f64 / (nu - 1) as f64, j as f64 / (nv - 1) as f64);
            q.push([100. * x, 90. * y, 52. + 3. * ((i + 2 * j) % 3) as f64]);
            w.push(1. + ((i * 3 + j) % 4) as f64 / 2.);
        }
    }
    let s = Surface::new(u, v, q, w).unwrap();
    let b = engine();
    let r = certify_clearance(&s, &b, 12.).unwrap();
    assert!(r.lower_bound_mm > 12. && r.nearest.distance_upper_mm > r.lower_bound_mm);
    assert!(r.cell.span[0] < 3 && r.cell.span[1] < 2);
    for k in 0..2 {
        let (a, c) = ([-2., 10.][k], [7., 11.][k]);
        let [lo, hi] = r.cell.uv[k];
        assert!(a <= lo && lo < hi && hi <= c);
    }
    breach(&s, &b, 16.);
    let cases = [12., 13., 16.].map(|d| dump::case("spline", &s, &b, d));
    dump::write("spline.json", &cases);
}

/// The distance holds, but the patch has no normal at a pole.
#[test]
fn a_collapsed_edge_is_refused_with_its_margin() {
    let s = patch(1, |u, v| [100. * u * v, 90. * v, 45.]);
    let Err(ClearanceError::Singular { uv, report, .. }) = certify_clearance(&s, &engine(), 4.)
    else {
        panic!()
    };
    assert_eq!(uv, [0., 0.]);
    assert!(report.lower_margin_mm > 0.9);
    // A breach stays a breach.
    breach(&s, &engine(), 6.);
    dump::write(
        "singular.json",
        &[dump::case("collapsed", &s, &engine(), 4.)],
    );
}

#[test]
fn limits_and_unusable_numbers_are_refused() {
    let (s, b) = (hood(45.), engine());
    let bad = Err(ClearanceError::Geometry(Error::InvalidInput));
    for r in [-1., -1e-300, f64::NAN, f64::INFINITY] {
        assert_eq!(certify_clearance(&s, &b, r), bad);
    }
    for x in [1e308, f64::MAX] {
        let huge = patch(1, |u, v| [x * (u - 0.5), x * v, x]);
        assert!(certify_clearance(&huge, &b, 1.).is_err());
    }
    // 65 by 65 spans.
    let k = [0.; 2].into_iter().chain((1..65).map(|i| i as f64));
    let a = Axis::new(1, k.chain([65.; 2]).collect()).unwrap();
    let n = a.pole_count();
    let q = (0..n * n).map(|i| [(i % n) as f64, (i / n) as f64, 99.]);
    let many = Surface::new(a.clone(), a.clone(), q.collect(), vec![1.; n * n]).unwrap();
    assert_eq!(
        certify_clearance(&many, &b, 1.),
        Err(ClearanceError::CellLimit {
            cells: 65 * 65,
            limit: MAX_CLEARANCE_CELLS
        })
    );
}

/// Many rational splines of changing degree, scale and place. Stations may
/// only contradict a wrong certificate. They never support one.
#[test]
fn no_station_contradicts_a_certificate() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut count = [0; 3];
    for round in 0..60 {
        let p = [1 + round % 5, 1 + round % 4];
        let axes = p.map(|p| {
            let (a, w) = (20. * next() - 10., 1e-3 + 5. * next());
            let inner = [0.2 + 0.2 * next(), 0.5 + 0.3 * next()];
            let k = [vec![0.; p + 1], inner.to_vec(), vec![1.; p + 1]].concat();
            Axis::new(p, k.iter().map(|k| a + w * k).collect()).unwrap()
        });
        let [u, v] = axes;
        let (nu, nv) = (u.pole_count(), v.pole_count());
        let size = 10_f64.powi(round as i32 % 5 - 1);
        let far = if round % 7 == 0 { 1e5 } else { 0. };
        let turn = round % 3;
        let put = |p: Point| [0, 1, 2].map(|k| far + size * p[(k + turn) % 3]);
        let mut q = vec![];
        let mut w = vec![];
        for j in 0..nv {
            for i in 0..nu {
                let (x, y) = (i as f64 / (nu - 1) as f64, j as f64 / (nv - 1) as f64);
                q.push(put([x + 0.1 * next(), y + 0.1 * next(), 0.4 * next()]));
                w.push(0.2 + next());
            }
        }
        let s = Surface::new(u, v, q, w).unwrap();
        let (a, c) = (0.2 + 0.3 * next(), 0.2 + 0.3 * next());
        let z = 0.1 + 0.5 * next();
        let (lo, hi) = (put([a, c, z]), put([a + 0.3, c + 0.2, z + 0.4]));
        let b = volume(lo, hi);
        let required = size * 0.2 * next();
        let (r, slot) = match certify_clearance(&s, &b, required) {
            Ok(r) => {
                assert!(r.lower_bound_mm > required + 1e-8);
                (r, 0)
            }
            Err(ClearanceError::Breach(r)) => {
                assert!(r.nearest.distance_upper_mm < required);
                (*r, 1)
            }
            Err(ClearanceError::Unresolved(r)) => (*r, 2),
            Err(e) => panic!("{e:?}"),
        };
        count[slot] += 1;
        let (u, v) = s.axes();
        let at = |a: &Axis, i: usize| {
            let [lo, hi] = a.domain();
            (lo + (hi - lo) * i as f64 / 40.).min(hi)
        };
        let slack = 1e-12 * (size + far);
        for j in 0..=40 {
            for i in 0..=40 {
                let p = s.jet_ordered(at(u, i), at(v, j), 0).unwrap()[0][0];
                assert!(distance(p, &b) >= r.lower_bound_mm - slack, "{round}");
            }
        }
        let [x, y] = r.nearest.uv;
        let p = s.jet_ordered(x, y, 0).unwrap()[0][0];
        assert!(distance(p, &b) <= r.nearest.distance_upper_mm + 1e-9 * (size + far));
    }
    assert!(count[0] > 10 && count[1] > 10, "{count:?}");
    assert_eq!(count[2], 0);
}

/// The highest admitted degree and coordinates far from the origin.
#[test]
fn high_degrees_and_far_places_keep_the_bounds() {
    let b = engine();
    let s = patch(12, |u, v| [100. * u, 90. * v, 45. + 2. * u * v]);
    let r = certify_clearance(&s, &b, 4.9).unwrap();
    check(&s, &b, &r, 5.);
    let o = 1e6;
    let far = volume([o; 3], [o + 50.; 3]);
    let s = patch(3, |u, v| [o + 100. * u, o + 90. * v, o + 55.]);
    let r = certify_clearance(&s, &far, 4.999).unwrap();
    check(&s, &far, &r, 5.);
    assert!(r.lower_bound_mm > 5. - 1e-7);
}
