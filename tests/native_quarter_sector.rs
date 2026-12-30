use witness_x::{
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};
fn seg(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        vec![a, b],
        vec![1.; 2],
    )
    .unwrap()
}
fn surface() -> Surface {
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    Surface::new(
        a.clone(),
        a,
        vec![[0., 0., 0.], [10., 0., 0.], [0., 10., 0.], [10., 10., 0.]],
        vec![1.; 4],
    )
    .unwrap()
}
fn sector(r: f64) -> Vec<UvCurve> {
    let o = [0.5, 0.5];
    let a = [0.5 + r, 0.5];
    let b = [0.5, 0.5 + r];
    let arc = UvCurve::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        vec![a, [0.5 + r, 0.5 + r], b],
        vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.],
    )
    .unwrap();
    vec![seg(o, a), arc, seg(b, o)]
}
#[test]
fn exact_native_quarter_sector_has_original_boundary_and_location() {
    let r = sector(0.4);
    let s = surface();
    let f = FreeTrimRegion::new(s.clone(), r.clone(), vec![]).unwrap();
    assert_eq!(f.surface(), &s);
    assert_eq!(f.loops()[0], r);
    assert_eq!(f.classify([0.6, 0.6]).unwrap(), TrimLocation::Inside);
    assert_eq!(f.classify([0.85, 0.85]).unwrap(), TrimLocation::Outside);
    assert_eq!(f.classify([0.4, 0.6]).unwrap(), TrimLocation::Outside);
    assert_eq!(f.classify([0.5, 0.5]).unwrap(), TrimLocation::Boundary);
    for i in 0..=128 {
        let p = f.boundary_jet(0, 1, i as f64 / 128.).unwrap()[0];
        assert!(((p[0] - 5.).hypot(p[1] - 5.) - 4.).abs() < 1e-12);
    }
    let mut reverse = Vec::new();
    for c in r.iter().rev() {
        reverse.push(c.reversed_bezier().unwrap());
    }
    let q = FreeTrimRegion::new(s, reverse, vec![]).unwrap();
    assert_eq!(q.classify([0.6, 0.6]).unwrap(), TrimLocation::Inside);
}
#[test]
fn overlapping_adjacent_sector_still_refuses() {
    let mut r = sector(0.4);
    // Join the last arc back along the same straight diameter or through
    // the arc interior; cannot be separated by a strict joint line.
    r[2] = UvCurve::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        vec![[0.5, 0.9], [0.9, 0.9], [0.5, 0.5]],
        vec![1.; 3],
    )
    .unwrap();
    assert!(FreeTrimRegion::new(surface(), r, vec![]).is_err());
}
