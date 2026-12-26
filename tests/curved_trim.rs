use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{CurvedTrimmedSurface, RadialTrimDomain, TrimLocation, UvCurve};

fn arc(i: usize) -> UvCurve {
    let pts = [[0.8, 0.5], [0.5, 0.8], [0.2, 0.5], [0.5, 0.2]];
    let a = pts[i];
    let b = pts[(i + 1) % 4];
    let corner = [a[0] + b[0] - 0.5, a[1] + b[1] - 0.5];
    UvCurve::new(
        Axis::new(2, vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0]).unwrap(),
        vec![a, corner, b],
        vec![1.0, 0.5_f64.sqrt(), 1.0],
    )
    .unwrap()
}

#[test]
fn exact_rational_split_retains_native_jets() {
    let c = arc(0);
    let (a, b) = c.split_bezier(3.2).unwrap();
    assert_eq!(a.axis().domain(), [2.0, 3.2]);
    assert_eq!(b.axis().domain(), [3.2, 5.0]);
    for i in 0..=50 {
        let t = 2.0 + 3.0 * i as f64 / 50.0;
        let x = c.jet(t).unwrap();
        let y = if t <= 3.2 { a.jet(t) } else { b.jet(t) }.unwrap();
        for (u, v) in x.iter().flatten().zip(y.iter().flatten()) {
            assert!((u - v).abs() < 1e-9);
        }
    }
    assert!(c.split_bezier(2.0).is_err());
}

#[test]
fn rational_radial_loop_classification_and_admission() {
    let curves: Vec<_> = (0..4).map(arc).collect();
    let d = RadialTrimDomain::new([[0.0, 1.0]; 2], [0.5, 0.5], curves.clone()).unwrap();
    for p in [[0.5, 0.5], [0.7, 0.7], [0.21, 0.5]] {
        assert_eq!(d.classify(p).unwrap(), TrimLocation::Inside);
    }
    for p in [[0.81, 0.5], [0.75, 0.75], [1.1, 0.5]] {
        assert_eq!(d.classify(p).unwrap(), TrimLocation::Outside);
    }
    let p = curves[1].jet(3.4).unwrap()[0];
    assert_eq!(d.classify(p).unwrap(), TrimLocation::Boundary);
    assert_eq!(d.curves(), curves);
    let mut bad = curves.clone();
    bad.swap(1, 2);
    assert!(RadialTrimDomain::new([[0.0, 1.0]; 2], [0.5, 0.5], bad).is_err());
    assert!(RadialTrimDomain::new([[0.0, 1.0]; 2], [0.9, 0.9], curves).is_err());
}

#[test]
fn curved_trim_surface_evaluates_original_nurbs_and_boundary() {
    let d = RadialTrimDomain::new([[0.0, 1.0]; 2], [0.5, 0.5], (0..4).map(arc).collect()).unwrap();
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 0.0],
            [100.0, 0.0, 0.0],
            [0.0, 100.0, 0.0],
            [100.0, 100.0, 20.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let t = CurvedTrimmedSurface::new(s.clone(), d).unwrap();
    assert_eq!(t.jet(0.6, 0.6).unwrap(), s.jet(0.6, 0.6).unwrap());
    assert!(t.jet(0.1, 0.1).is_err());
    assert_eq!(
        t.boundary_jet(0, 3.1).unwrap(),
        arc(0).lifted_jet(&s, 3.1).unwrap()
    );
    assert!(t.boundary_jet(4, 3.1).is_err());
}

fn small_circle(center: [f64; 2], radius: f64) -> RadialTrimDomain {
    let points = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
        .map(|p| [center[0] + radius * p[0], center[1] + radius * p[1]]);
    let arcs = (0..4)
        .map(|i| {
            let a = points[i];
            let b = points[(i + 1) % 4];
            UvCurve::new(
                Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![a, [a[0] + b[0] - center[0], a[1] + b[1] - center[1]], b],
                vec![1.0, 0.5_f64.sqrt(), 1.0],
            )
            .unwrap()
        })
        .collect();
    RadialTrimDomain::new([[0.0, 1.0]; 2], center, arcs).unwrap()
}

#[test]
fn disjoint_curved_holes_admitted_with_exact_boundary_evaluation() {
    use witness_x::trim::{CurvedTrimmedRegion, RadialTrimRegion};
    let outer = small_circle([0.5, 0.5], 0.4);
    let a = small_circle([0.4, 0.5], 0.04);
    let b = small_circle([0.6, 0.5], 0.04);
    let d = RadialTrimRegion::new(outer, vec![a.clone(), b.clone()]).unwrap();
    assert_eq!(d.classify([0.4, 0.5]).unwrap(), TrimLocation::Outside);
    assert_eq!(d.classify([0.6, 0.5]).unwrap(), TrimLocation::Outside);
    assert_eq!(d.classify([0.5, 0.5]).unwrap(), TrimLocation::Inside);
    let p = a.curves()[0].jet(0.3).unwrap()[0];
    assert_eq!(d.classify(p).unwrap(), TrimLocation::Boundary);
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0, 0.0, 0.0],
            [100.0, 0.0, 0.0],
            [0.0, 100.0, 0.0],
            [100.0, 100.0, 10.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let face = CurvedTrimmedRegion::new(s.clone(), d).unwrap();
    assert!(face.jet(0.4, 0.5).is_err());
    assert_eq!(face.jet(0.5, 0.5).unwrap(), s.jet(0.5, 0.5).unwrap());
    assert_eq!(
        face.boundary_jet(1, 0, 0.3).unwrap(),
        a.curves()[0].lifted_jet(&s, 0.3).unwrap()
    );
}

#[test]
fn uncertified_curved_hole_topology_rejected() {
    use witness_x::trim::RadialTrimRegion;
    let outer = small_circle([0.5, 0.5], 0.4);
    let a = small_circle([0.4, 0.5], 0.04);
    assert!(RadialTrimRegion::new(outer.clone(), vec![a.clone(), a]).is_err());
    assert!(RadialTrimRegion::new(outer.clone(), vec![small_circle([0.85, 0.5], 0.04)]).is_err());
    assert!(RadialTrimRegion::new(
        outer,
        vec![
            small_circle([0.5, 0.5], 0.08),
            small_circle([0.5, 0.5], 0.04)
        ]
    )
    .is_err());
}
