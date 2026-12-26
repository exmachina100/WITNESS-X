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

fn curved_join_fixture() -> (
    Vec<witness_x::trim::CurvedTrimmedRegion>,
    Vec<witness_x::trim::TrimJoin>,
) {
    use witness_x::differential::NormalAlignment;
    use witness_x::trim::{CurvedTrimmedRegion, RadialTrimRegion, TrimJoin, TrimSeam, TrimSegment};
    let axis = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            poles.push([50.0 * i as f64, 50.0 * j as f64, 0.0]);
            weights.push(0.8 + 0.04 * (i + j) as f64);
        }
    }
    let s = Surface::new(axis.clone(), axis, poles, weights).unwrap();
    let hole = small_circle([0.5, 0.5], 0.1);
    let a = RadialTrimRegion::new(small_circle([0.5, 0.5], 0.4), vec![hole.clone()]).unwrap();
    let b = RadialTrimRegion::new(hole, vec![]).unwrap();
    let faces = vec![
        CurvedTrimmedRegion::new(s.clone(), a).unwrap(),
        CurvedTrimmedRegion::new(s, b).unwrap(),
    ];
    let join = TrimJoin {
        a: 0,
        b: 1,
        seam: TrimSeam {
            a: TrimSegment {
                loop_index: 1,
                segment_index: 0,
            },
            b: TrimSegment {
                loop_index: 0,
                segment_index: 0,
            },
            reverse: false,
            alignment: NormalAlignment::Same,
        },
    };
    (faces, vec![join])
}

#[test]
fn curved_rational_join_edits_preserve_domains_and_geometric_jets() {
    use witness_x::differential::{compare, NormalAlignment};
    use witness_x::network::Edit;
    use witness_x::trim::CurvedTrimNetwork;
    let (faces, joins) = curved_join_fixture();
    for order in [0, 3] {
        let n = CurvedTrimNetwork::new(faces.clone(), joins.clone(), order).unwrap();
        let uv = faces[0].domain().holes()[0].curves()[0].jet(0.5).unwrap()[0];
        let mut target = faces[0].jet(uv[0], uv[1]).unwrap()[0][0];
        target[2] += 3.0;
        let c = n
            .propose(&[Edit::Point {
                patch: 0,
                uv,
                target,
            }])
            .unwrap();
        assert!(c.max_position_gap_mm <= 1e-8 && c.max_edit_residual <= 1e-8);
        assert_eq!(n.faces(), faces);
        for (a, b) in faces.iter().zip(&c.faces) {
            assert_eq!(a.domain(), b.domain());
            assert_eq!(a.surface().axes(), b.surface().axes());
            assert_eq!(a.surface().weights(), b.surface().weights());
        }
        for i in 0..=100 {
            let uv = faces[0].domain().holes()[0].curves()[0]
                .jet(i as f64 / 100.0)
                .unwrap()[0];
            let a = c.faces[0].jet(uv[0], uv[1]).unwrap();
            let b = c.faces[1].jet(uv[0], uv[1]).unwrap();
            let r = compare(&a, &b, NormalAlignment::Same).unwrap();
            assert!(r.position_gap_mm <= 1e-8);
            if order == 3 {
                assert!(
                    r.normal_angle_deg <= 1e-8
                        && r.shape_operator_gap <= 1e-8
                        && r.curvature_gradient_gap <= 1e-8
                );
            }
        }
    }
}

#[test]
fn curved_join_rejects_invalid_correspondence_and_outside_handles() {
    use witness_x::network::{Edit, NetworkError};
    use witness_x::trim::CurvedTrimNetwork;
    let (faces, mut joins) = curved_join_fixture();
    let n = CurvedTrimNetwork::new(faces.clone(), joins.clone(), 0).unwrap();
    assert!(matches!(
        n.propose(&[Edit::Point {
            patch: 0,
            uv: [0.5, 0.5],
            target: [50.0, 50.0, 1.0]
        }]),
        Err(NetworkError::InvalidInput)
    ));
    joins[0].seam.reverse = true;
    assert!(matches!(
        CurvedTrimNetwork::new(faces.clone(), joins.clone(), 3),
        Err(NetworkError::Unsupported)
    ));
    joins[0].seam.b.loop_index = 9;
    assert!(CurvedTrimNetwork::new(faces, joins, 0).is_err());
}
