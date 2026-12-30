use witness_x::{
    intersection::{
        affine_certificate::{certify_affine_ssi_box, AffineSsiProof},
        TraceAxis,
    },
    nurbs::{Axis, Surface},
    Point,
};
fn rect(p: Point, u: Point, v: Point, d: [[f64; 2]; 2]) -> Surface {
    let add = |a: Point, b: Point| std::array::from_fn(|k| a[k] + b[k]);
    let ax = |[a, b]: [f64; 2]| Axis::new(1, vec![a, a, b, b]).unwrap();
    Surface::new(
        ax(d[0]),
        ax(d[1]),
        vec![p, add(p, u), add(p, v), add(add(p, u), v)],
        vec![1.; 4],
    )
    .unwrap()
}
#[test]
fn whole_gauge_existence_unique_and_actual_original_endpoint_enclosures() {
    let a = rect(
        [0., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [[-2., 2.], [4., 8.]],
    );
    let b = rect(
        [0., 0.5, -0.5],
        [1., 0., 0.],
        [0., 0., 1.],
        [[10., 12.], [-5., -3.]],
    );
    let bx = [[-1., 1.], [5., 7.], [10.25, 11.75], [-4.5, -3.5]];
    let r = certify_affine_ssi_box(&a, &b, bx, TraceAxis::AU).unwrap();
    let AffineSsiProof::UniqueTransverseTube {
        endpoints,
        contraction_upper,
        ..
    } = r
    else {
        panic!("{r:?}")
    };
    assert!(contraction_upper < 1.);
    let mut max_gap = 0_f64;
    for i in 0..=100 {
        let t = i as f64 / 100.;
        let p = a.jet_ordered(-1. + 2. * t, 6., 0).unwrap()[0][0];
        let q = b.jet_ordered(10.5 + t, -4., 0).unwrap()[0][0];
        max_gap = max_gap.max(p.into_iter().zip(q).fold(0_f64, |r, (x, y)| r.hypot(x - y)));
    }
    println!("AFFINE orthogonal endpoints={endpoints:?} contraction={contraction_upper:e} 101 original gap={max_gap:e}");
    assert!(max_gap <= 1e-12);
    for (endpoint, truth) in endpoints
        .iter()
        .zip([[-1., 6., 10.5, -4.], [1., 6., 11.5, -4.]])
    {
        for (i, x) in truth.iter().enumerate() {
            assert!(endpoint[i][0] <= *x && *x <= endpoint[i][1]);
            assert!(endpoint[i][1] - endpoint[i][0] < 1e-12);
        }
    }
    let swapped = [bx[2], bx[3], bx[0], bx[1]];
    assert!(matches!(
        certify_affine_ssi_box(&b, &a, swapped, TraceAxis::BU).unwrap(),
        AffineSsiProof::UniqueTransverseTube { .. }
    ));
    assert!(matches!(
        certify_affine_ssi_box(&a, &b, bx, TraceAxis::AV).unwrap(),
        AffineSsiProof::Unresolved
    ));
}
#[test]
fn rotated_skew_affine_charts_and_near_miss_not_tolerance_based() {
    let a = rect([0., 0., 0.], [2., 0., 2.], [0., 2., 0.], [[0., 1.]; 2]);
    let b = rect([0., 1., -1.], [2., 0., 2.], [0., 0., 4.], [[0., 1.]; 2]);
    let bx = [[0.25, 0.75], [0.25, 0.75], [0.125, 0.875], [0.125, 0.375]];
    let r = certify_affine_ssi_box(&a, &b, bx, TraceAxis::AU).unwrap();
    let AffineSsiProof::UniqueTransverseTube { endpoints, .. } = r else {
        panic!("{r:?}")
    };
    for (p, t) in endpoints
        .iter()
        .zip([[0.25, 0.5, 0.25, 0.25], [0.75, 0.5, 0.75, 0.25]])
    {
        for k in 0..4 {
            assert!(p[k][0] <= t[k] && t[k] <= p[k][1]);
        }
    }
    let near = rect(
        [0., 0., 2_f64.powi(-40)],
        [1., 0., 0.],
        [0., 1., 0.],
        [[0., 1.]; 2],
    );
    let flat = rect([0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [[0., 1.]; 2]);
    let r = certify_affine_ssi_box(&flat, &near, [[0., 1.]; 4], TraceAxis::AU).unwrap();
    assert!(
        matches!(r,AffineSsiProof::Separated{world_gap_lower_mm} if world_gap_lower_mm>0. && world_gap_lower_mm<=2_f64.powi(-40))
    );
    assert_eq!(
        certify_affine_ssi_box(&flat, &flat, [[0., 1.]; 4], TraceAxis::AU).unwrap(),
        AffineSsiProof::Unresolved
    );
}
#[test]
fn nonaffine_and_boundary_only_root_refuse() {
    let a = rect([0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [[0., 1.]; 2]);
    let b = rect([0., 0.5, 0.], [1., 0., 0.], [0., 0., 1.], [[0., 1.]; 2]);
    assert_eq!(
        certify_affine_ssi_box(&a, &b, [[0., 1.]; 4], TraceAxis::AU).unwrap(),
        AffineSsiProof::Unresolved
    );
    let ax = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let warped = Surface::new(
        ax.clone(),
        ax,
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 1e-12]],
        vec![1.; 4],
    )
    .unwrap();
    assert!(certify_affine_ssi_box(&warped, &b, [[0., 1.]; 4], TraceAxis::AU).is_err());
}

#[test]
fn opposite_parameter_directions_and_nonunit_equal_weights_are_admitted() {
    let a = rect([1., 1., 0.], [-1., 0., 0.], [0., -1., 0.], [[0., 1.]; 2]);
    let b0 = rect([1., 0.5, 0.5], [-1., 0., 0.], [0., 0., -1.], [[0., 1.]; 2]);
    let b = Surface::new(
        b0.axes().0.clone(),
        b0.axes().1.clone(),
        b0.poles().to_vec(),
        vec![0.5; 4],
    )
    .unwrap();
    let r = certify_affine_ssi_box(
        &a,
        &b,
        [[0.25, 0.75], [0.25, 0.75], [0.125, 0.875], [0.25, 0.75]],
        TraceAxis::AU,
    )
    .unwrap();
    let AffineSsiProof::UniqueTransverseTube { endpoints, .. } = r else {
        panic!("{r:?}")
    };
    for (p, t) in endpoints
        .iter()
        .zip([[0.25, 0.5, 0.25, 0.5], [0.75, 0.5, 0.75, 0.5]])
    {
        for k in 0..4 {
            assert!(p[k][0] <= t[k] && t[k] <= p[k][1]);
        }
    }
}
