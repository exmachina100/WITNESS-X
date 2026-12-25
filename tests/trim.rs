use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{TrimDomain, TrimLocation, TrimmedSurface};
use witness_x::Error;

fn outer() -> Vec<[f64; 2]> {
    vec![
        [2.0, -3.0],
        [6.0, -3.0],
        [6.0, 3.0],
        [4.0, 3.0],
        [4.0, 1.0],
        [2.0, 1.0],
    ]
}
fn hole() -> Vec<[f64; 2]> {
    vec![[2.5, -2.0], [2.5, -1.0], [3.5, -1.0], [3.5, -2.0]]
}
fn bounds() -> [[f64; 2]; 2] {
    [[2.0, 6.0], [-3.0, 3.0]]
}
fn plane() -> Surface {
    let u = Axis::new(1, vec![2.0, 2.0, 6.0, 6.0]).unwrap();
    let v = Axis::new(1, vec![-3.0, -3.0, 3.0, 3.0]).unwrap();
    Surface::new(
        u,
        v,
        vec![
            [0.0, 0.0, 0.0],
            [100.0, 0.0, 0.0],
            [0.0, 120.0, 0.0],
            [100.0, 120.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap()
}

#[test]
fn concave_native_domain_with_hole_and_exact_boundary_classification() {
    let d = TrimDomain::new(bounds(), outer(), vec![hole()]).unwrap();
    assert_eq!(d.classify([5.0, 2.0]).unwrap(), TrimLocation::Inside);
    assert_eq!(d.classify([3.0, 2.0]).unwrap(), TrimLocation::Outside);
    assert_eq!(d.classify([3.0, -1.5]).unwrap(), TrimLocation::Outside);
    assert_eq!(d.classify([2.5, -1.5]).unwrap(), TrimLocation::Boundary);
    assert_eq!(d.classify([4.0, 2.0]).unwrap(), TrimLocation::Boundary);
    assert_eq!(d.classify([7.0, 0.0]).unwrap(), TrimLocation::Outside);
    assert_eq!(d.classify([f64::NAN, 0.0]), Err(Error::InvalidInput));
    assert_eq!(d.outer(), outer());
    assert_eq!(d.holes(), &[hole()]);
}

#[test]
fn invalid_loops_and_hole_topology_fail_closed() {
    let bow = vec![[2.0, -3.0], [6.0, 3.0], [2.0, 3.0], [6.0, -3.0]];
    assert!(TrimDomain::new(bounds(), bow, vec![]).is_err());
    let mut wrong = outer();
    wrong.reverse();
    assert!(TrimDomain::new(bounds(), wrong, vec![]).is_err());
    let mut wrong = hole();
    wrong.reverse();
    assert!(TrimDomain::new(bounds(), outer(), vec![wrong]).is_err());
    let touching = vec![[2.0, -2.0], [2.0, -1.0], [3.0, -1.0], [3.0, -2.0]];
    assert!(TrimDomain::new(bounds(), outer(), vec![touching]).is_err());
    let outside = vec![[2.5, 1.5], [2.5, 2.5], [3.5, 2.5], [3.5, 1.5]];
    assert!(TrimDomain::new(bounds(), outer(), vec![outside]).is_err());
    let nested = vec![[2.6, -1.9], [2.6, -1.1], [3.4, -1.1], [3.4, -1.9]];
    assert!(TrimDomain::new(bounds(), outer(), vec![hole(), nested]).is_err());
}

#[test]
fn trimmed_surface_preserves_exact_native_evaluation() {
    let s = plane();
    let d = TrimDomain::new(bounds(), outer(), vec![hole()]).unwrap();
    let t = TrimmedSurface::new(s.clone(), d).unwrap();
    for uv in [[5.0, 2.0], [2.5, -1.5], [4.0, 2.0]] {
        assert_eq!(t.jet(uv[0], uv[1]).unwrap(), s.jet(uv[0], uv[1]).unwrap());
    }
    assert_eq!(t.jet(3.0, -1.5), Err(Error::ConstraintViolation));
    assert_eq!(t.jet(3.0, 2.0), Err(Error::ConstraintViolation));
    assert_eq!(t.surface(), &s);
    let incompatible = TrimDomain::new(
        [[0.0, 1.0], [0.0, 1.0]],
        vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        vec![],
    )
    .unwrap();
    assert!(TrimmedSurface::new(s, incompatible).is_err());
}
