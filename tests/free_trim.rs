use witness_x::constraints::{solve_hybrid_components, Constraint, SolveError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{FreeTrimRegion, TrimLocation::*, UvCurve};
type P = [f64; 2];
fn arc(p: Vec<P>) -> UvCurve {
    let n = p.len();
    let mut k = vec![-2.; n];
    k.extend(vec![4.; n]);
    let mut w = vec![1.; n];
    if n == 3 {
        w[1] = 0.5;
    }
    UvCurve::new(Axis::new(n - 1, k).unwrap(), p, w).unwrap()
}
fn ring(p: &[P]) -> Vec<UvCurve> {
    (0..p.len())
        .map(|i| arc(vec![p[i], p[(i + 1) % p.len()]]))
        .collect()
}
fn support() -> Surface {
    let a = Axis::new(1, vec![0., 0., 10., 10.]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![[0.; 3], [10., 0., 0.], [0., 10., 0.], [10., 10., 2.]],
        vec![1.; 4],
    )
    .unwrap()
}
fn outer() -> Vec<UvCurve> {
    let mut r = ring(&[
        [0., 0.],
        [10., 0.],
        [10., 10.],
        [7., 10.],
        [7., 3.],
        [3., 3.],
        [3., 10.],
        [0., 10.],
    ]);
    r[4] = arc(vec![[7., 3.], [5., 0.], [3., 3.]]);
    r
}
#[test]
fn concave_rational_with_holes_and_no_radial_center() {
    let left = ring(&[[1., 4.], [1., 6.], [2., 6.], [2., 4.]]);
    let right = ring(&[[8., 4.], [9., 4.], [9., 6.], [8., 6.]]);
    let f = FreeTrimRegion::new(support(), outer(), vec![left, right]).unwrap();
    for (p, want) in [
        ([5., 2.], Boundary),
        ([5., 1.], Inside),
        ([5., 2.1], Outside),
        ([5., 5.], Outside),
        ([1., 5.], Boundary),
        ([1.5, 5.], Outside),
        ([8.5, 5.], Outside),
        ([7.5, 7.], Inside),
    ] {
        assert_eq!(f.classify(p).unwrap(), want);
        assert_eq!(f.jet(p).is_ok(), want != Outside);
    }
    assert!(f.classify([f64::NAN, 0.]).is_err());
    assert_eq!(f.boundary_jet(0, 4, 1.).unwrap()[0][0], 5.);
}
#[test]
fn invalid_topology_fails_closed() {
    let mut open = outer();
    open.pop();
    for r in [
        open,
        ring(&[[0., 0.], [9., 9.], [0., 9.], [9., 0.]]),
        ring(&[[1., 1.], [9., 1.], [2., 1.], [2., 5.]]),
    ] {
        assert!(FreeTrimRegion::new(support(), r, vec![]).is_err());
    }
    for h in [
        ring(&[[4., 5.], [6., 5.], [5., 7.]]),
        ring(&[[2., 4.], [4., 4.], [2., 6.]]),
        ring(&[[1., 4.], [3., 5.], [2., 6.]]),
    ] {
        assert!(FreeTrimRegion::new(support(), outer(), vec![h]).is_err());
    }
}
#[test]
fn rational_crossings_return_both_native_parameters() {
    let a = arc(vec![[0., 0.], [1., 3.], [2., 0.]]);
    let hits = a.intersect_segment([0., 0.5], [2., 0.5]).unwrap();
    assert_eq!(hits.len(), 2);
    for h in hits {
        let p = a.bezier_point(h.t).unwrap();
        assert!((p[1] - 0.5).abs() < 1e-10 && (p[0] - 2. * h.s).abs() < 1e-10);
    }
    assert!(a.intersect_segment([0., 1.], [2., 1.]).is_err());
    assert!(a.intersect_segment([0., 2.], [2., 2.]).unwrap().is_empty());
    assert!(a.intersect_segment([0., 0.], [0., 0.]).is_err());
    let h = a.intersect_segment([1., 0.], [1., 2.]).unwrap();
    assert_eq!(h.len(), 1);
    assert!((h[0].t - 1.).abs() < 1e-10);
}
#[test]
fn hybrid_mixed_size_rank_and_conflict() {
    let input: Vec<_> = (0..603).map(|i| [i as f64, 0., 0.]).collect();
    let mut rows: Vec<_> = (0..599)
        .map(|i| Constraint {
            terms: vec![(i, 1.), (i + 1, -1.)],
            target: [0.; 3],
        })
        .collect();
    rows.push(Constraint {
        terms: vec![(600, 1.), (601, -1.)],
        target: [0.; 3],
    });
    rows.push(Constraint {
        terms: vec![(0, 1.), (599, -1.)],
        target: [0.; 3],
    });
    let p = solve_hybrid_components(&input, &rows).unwrap();
    assert_eq!(p.rank, 600);
    assert!(p.max_residual <= 1e-8);
    assert!(p.points[..600].iter().all(|x| (x[0] - 299.5).abs() < 1e-7));
    assert_eq!(p.points[602], input[602]);
    assert!((p.points[600][0] - 600.5).abs() < 1e-9);
    rows.last_mut().unwrap().target[0] = 1.;
    assert_eq!(
        solve_hybrid_components(&input, &rows),
        Err(SolveError::Infeasible)
    );
}
#[test]
fn clip_concave_with_two_holes_both_directions() {
    let left = ring(&[[1., 4.], [1., 6.], [2., 6.], [2., 4.]]);
    let right = ring(&[[8., 4.], [9., 4.], [9., 6.], [8., 6.]]);
    let f = FreeTrimRegion::new(support(), outer(), vec![left, right]).unwrap();
    for (a, b) in [([0., 5.], [10., 5.]), ([10., 5.], [0., 5.])] {
        let hits = f.clip_segment(a, b).unwrap();
        assert_eq!(hits.len(), 4);
        for (v, t) in hits
            .iter()
            .flatten()
            .zip([0., 0.1, 0.2, 0.3, 0.7, 0.8, 0.9, 1.])
        {
            assert!((v - t).abs() < 1e-10);
        }
    }
    assert!(f.clip_segment([0., 2.], [10., 2.]).is_err());
    assert!(f.clip_segment([0., 0.], [10., 0.]).is_err());
}
#[test]
fn guarded_non_radial_transaction() {
    use witness_x::{
        network::{Edit, NetworkError},
        trim::FreeTrimDocument,
    };
    let hole = ring(&[[1., 4.], [1., 6.], [2., 6.], [2., 4.]]);
    let f = FreeTrimRegion::new(support(), outer(), vec![hole]).unwrap();
    let mut doc = FreeTrimDocument::new(f.clone(), [0., 0., 1.]).unwrap();
    let edit = |uv| Edit::Point {
        patch: 0,
        uv,
        target: [8., 6., 4.],
    };
    assert!(doc.preview(&[edit([1.5, 5.])]).is_err());
    assert!(doc.preview(&[edit([5., 6.])]).is_err());
    let edits = [
        edit([8., 6.]),
        Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0.; 3],
        },
    ];
    let p = doc.preview(&edits).unwrap();
    let stale = doc.preview(&edits).unwrap();
    assert_eq!(doc.region(), &f);
    assert!((p.region().jet([8., 6.]).unwrap()[0][0][2] - 4.).abs() < 1e-8);
    doc.commit(p).unwrap();
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    assert_eq!(doc.region().loops(), f.loops());
    assert!(doc
        .preview(&[Edit::Pole {
            patch: 0,
            u: 1,
            v: 1,
            target: [-20., -20., 2.]
        }])
        .is_err());
    doc.undo().unwrap();
    assert_eq!(doc.region(), &f);
    assert_eq!(doc.revision(), 2);
}

#[test]
fn two_rational_arcs_cross_twice_with_swapped_traversal() {
    let a = arc(vec![[0., 0.], [1., 3.], [2., 0.]]);
    let b = arc(vec![[0., 1.], [1., -2.], [2., 1.]]);
    for other in [b.clone(), b.reversed_bezier().unwrap()] {
        let hits = a.intersect_bezier(&other).unwrap();
        assert_eq!(hits.len(), 2);
        for (h, sign) in hits.iter().zip([-1., 1.]) {
            // y=3q(1-q)/(1-q+q^2)=1/2 implies q(1-q)=1/7.
            let q = 0.5 * (1. + sign * (3.0_f64 / 7.).sqrt());
            assert!((h.a - (-2. + 6. * q)).abs() < 1e-9);
            let x = a.bezier_point(h.a).unwrap();
            let y = other.bezier_point(h.b).unwrap();
            assert!((x[0] - y[0]).hypot(x[1] - y[1]) < 1e-10);
        }
    }
}
#[test]
fn arc_contact_is_not_a_transverse_solution() {
    let a = arc(vec![[0., 0.], [1., 3.], [2., 0.]]);
    let tangent = arc(vec![[0., 2.], [1., -1.], [2., 2.]]);
    assert!(a.intersect_bezier(&tangent).is_err());
    assert!(a.intersect_bezier(&a).is_err());
    assert!(a
        .intersect_bezier(&arc(vec![[0., 2.], [1., 0.], [2., 2.]]))
        .unwrap()
        .is_empty());
    let b = arc(vec![[1., -2.], [1., 3.]]);
    let hits = a.intersect_bezier(&b).unwrap();
    assert_eq!(hits.len(), 1);
    assert!((hits[0].a - 1.).abs() < 1e-9);
}

#[test]
fn clip_rational_path_returns_exact_children_in_source_domain() {
    let f = FreeTrimRegion::new(support(), outer(), vec![]).unwrap();
    let path = arc(vec![[1., 6.], [5., 9.], [9., 6.]]);
    let pieces = f.clip_bezier(&path).unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].axis().domain()[0], -2.);
    assert_eq!(pieces[1].axis().domain()[1], 4.);
    for piece in pieces {
        let [a, b] = piece.axis().domain();
        for i in 0..=20 {
            let t = if i == 20 {
                b
            } else {
                a + (b - a) * (i as f64 / 20.)
            };
            let p = piece.bezier_point(t).unwrap();
            let q = path.bezier_point(t).unwrap();
            assert!((p[0] - q[0]).hypot(p[1] - q[1]) < 1e-10);
            assert_ne!(f.classify(p).unwrap(), Outside);
        }
    }
}
