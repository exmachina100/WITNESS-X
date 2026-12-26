use witness_x::nurbs::Axis;
use witness_x::trim::{RadialTrimDomain, RadialTrimRegion, TrimLocation, UvCurve};

fn rectangle(center: [f64; 2], half: [f64; 2]) -> RadialTrimDomain {
    let [x, y] = center;
    let [a, b] = half;
    let points = [
        [x - a, y - b],
        [x + a, y - b],
        [x + a, y + b],
        [x - a, y + b],
    ];
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let curves = (0..4)
        .map(|i| {
            UvCurve::new(
                axis.clone(),
                vec![points[i], points[(i + 1) % 4]],
                vec![1.0; 2],
            )
            .unwrap()
        })
        .collect();
    RadialTrimDomain::new([[0.0, 1.0]; 2], center, curves).unwrap()
}

#[test]
fn admits_holes_outside_the_outer_inscribed_disk() {
    let outer = rectangle([0.5, 0.5], [0.45, 0.2]);
    let hole = rectangle([0.8, 0.5], [0.04, 0.04]);
    assert!(RadialTrimRegion::new_refined(outer.clone(), vec![hole.clone()]).is_err());
    let region = RadialTrimRegion::new_topological(outer, vec![hole]).unwrap();
    assert_eq!(region.classify([0.8, 0.5]).unwrap(), TrimLocation::Outside);
    assert_eq!(region.classify([0.7, 0.5]).unwrap(), TrimLocation::Inside);
    assert_eq!(
        region.classify([0.84, 0.5]).unwrap(),
        TrimLocation::Boundary
    );
}

#[test]
fn rejects_crossing_touching_external_and_nested_loops() {
    let outer = rectangle([0.5, 0.5], [0.375, 0.25]);
    for hole in [
        rectangle([0.875, 0.5], [0.0625, 0.0625]),
        rectangle([0.8125, 0.5], [0.0625, 0.0625]),
        rectangle([0.5, 0.875], [0.0625, 0.0625]),
        rectangle([0.5, 0.5], [0.4375, 0.375]),
    ] {
        assert!(RadialTrimRegion::new_topological(outer.clone(), vec![hole]).is_err());
    }
    let a = rectangle([0.5, 0.5], [0.125, 0.125]);
    let b = rectangle([0.5, 0.5], [0.0625, 0.0625]);
    assert!(RadialTrimRegion::new_topological(outer, vec![a, b]).is_err());
}

#[test]
fn admits_rational_circle_near_elongated_outer_boundary() {
    let center = [0.8, 0.5];
    let radius = 0.04;
    let [x, y] = center;
    let p = [
        [x + radius, y],
        [x, y + radius],
        [x - radius, y],
        [x, y - radius],
    ];
    let q = [
        [x + radius, y + radius],
        [x - radius, y + radius],
        [x - radius, y - radius],
        [x + radius, y - radius],
    ];
    let axis = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curves = (0..4)
        .map(|i| {
            UvCurve::new(
                axis.clone(),
                vec![p[i], q[i], p[(i + 1) % 4]],
                vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
            )
            .unwrap()
        })
        .collect();
    let hole = RadialTrimDomain::new([[0.0, 1.0]; 2], center, curves).unwrap();
    let outer = rectangle([0.5, 0.5], [0.45, 0.2]);
    let region = RadialTrimRegion::new_topological(outer, vec![hole]).unwrap();
    assert_eq!(region.classify(center).unwrap(), TrimLocation::Outside);
    assert_eq!(region.classify([0.83, 0.53]).unwrap(), TrimLocation::Inside);
    assert_eq!(region.classify(p[0]).unwrap(), TrimLocation::Boundary);
}
