use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::Direction;
use witness_x::section::MatchedSurfaceSection;

fn pair(weights: Vec<f64>) -> (Surface, Surface) {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        a.clone(),
        a.clone(),
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 10.0, 5.0],
            [10.0, 10.0, 20.0],
        ],
        weights.clone(),
    )
    .unwrap();
    let t = Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 8.0],
            [10.0, 0.0, 8.0],
            [0.0, 10.0, 10.0],
            [10.0, 10.0, 12.0],
        ],
        weights,
    )
    .unwrap();
    (s, t)
}

#[test]
fn continuous_two_nonplanar_surfaces_with_analytic_uv_jet() {
    let (a, b) = pair(vec![1.0; 4]);
    let section = MatchedSurfaceSection::new(&a, &b, Direction::U).unwrap();
    assert_eq!(section.fixed_domain(), [0.0, 1.0]);
    for i in 0..=32 {
        let v = i as f64 / 32.0;
        let d = 10.0 + 3.0 * v;
        let expected = [
            (8.0 - 3.0 * v) / d,
            -54.0 / d.powi(2),
            324.0 / d.powi(3),
            -2916.0 / d.powi(4),
        ];
        let j = section.jet(v).unwrap();
        for (k, e) in expected.into_iter().enumerate() {
            assert!((j.uv[k][0] - e).abs() <= 1e-10);
            assert!((j.xyz[k][0] - 10.0 * e).abs() <= 1e-8);
        }
        assert!(j.max_position_gap_mm <= 1e-8);
        assert!(j.max_jet_gap <= 1e-8);
        assert!((j.xyz[0][2] - (8.0 + 2.0 * v + 2.0 * j.uv[0][0] * v)).abs() <= 1e-8);
    }
}

#[test]
fn rational_pair_swap_and_fail_closed() {
    let (a, b) = pair(vec![1.0, 0.75, 1.0, 0.75]);
    let s = MatchedSurfaceSection::new(&a, &b, Direction::U).unwrap();
    let t = MatchedSurfaceSection::new(&b, &a, Direction::U).unwrap();
    for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let x = s.jet(v).unwrap();
        let y = t.jet(v).unwrap();
        assert!(x.max_jet_gap <= 1e-8);
        assert!(y.max_jet_gap <= 1e-8);
        assert!((x.uv[0][0] - y.uv[0][0]).abs() <= 1e-10);
    }
    assert!(MatchedSurfaceSection::new(&a, &a, Direction::U).is_err());
    let (_, c) = pair(vec![1.0; 4]);
    assert!(MatchedSurfaceSection::new(&a, &c, Direction::U).is_err());
    assert!(s.jet(f64::NAN).is_err());
}

#[test]
fn affine_pair_with_swapped_reversed_axes_and_unequal_domains() {
    let (a, b) = pair(vec![1.0, 0.75, 1.0, 0.75]);
    let u = Axis::new(1, vec![-3.0, -3.0, 5.0, 5.0]).unwrap();
    let v = Axis::new(1, vec![2.0, 2.0, 4.0, 4.0]).unwrap();
    let reordered = [2, 0, 3, 1];
    let mapped = Surface::new(
        u,
        v,
        reordered.iter().map(|&i| b.poles()[i]).collect(),
        reordered.iter().map(|&i| b.weights()[i]).collect(),
    )
    .unwrap();
    let original = MatchedSurfaceSection::new(&a, &b, Direction::U).unwrap();
    let section =
        MatchedSurfaceSection::new_affine(&a, &mapped, Direction::U, true, [true, false]).unwrap();
    for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let j = section.jet(v).unwrap();
        let old = original.jet(v).unwrap();
        assert_eq!(j.uv, old.uv);
        assert_eq!(j.xyz, old.xyz);
        assert!(j.max_jet_gap <= 1e-8);
        let uv = section.other_uv_jet(&j.uv).unwrap();
        assert!((uv[0][0] - (5.0 - 8.0 * v)).abs() <= 1e-12);
        assert!((uv[0][1] - (2.0 + 2.0 * j.uv[0][0])).abs() <= 1e-12);
        assert_eq!(uv[1][0], -8.0);
        assert!((uv[1][1] - 2.0 * j.uv[1][0]).abs() <= 1e-12);
        assert_eq!(uv[2][0], 0.0);
        use witness_x::section::SectionSide;
        assert_eq!(section.classify_b(uv[0]).unwrap(), SectionSide::Boundary);
        let low = [uv[0][0], (2.0 + uv[0][1]) * 0.5];
        let high = [uv[0][0], (4.0 + uv[0][1]) * 0.5];
        assert_eq!(
            section.classify_b(low).unwrap(),
            SectionSide::LowerParameter
        );
        assert_eq!(
            section.classify_b(high).unwrap(),
            SectionSide::UpperParameter
        );
        assert!(section
            .face_b_jet(SectionSide::LowerParameter, high[0], high[1])
            .is_err());
        let p = mapped.jet(uv[0][0], uv[0][1]).unwrap()[0][0];
        assert!(p.iter().zip(j.xyz[0]).all(|(&x, y)| (x - y).abs() <= 1e-8));
    }
    assert!(
        MatchedSurfaceSection::new_affine(&a, &mapped, Direction::U, true, [false, false]).is_err()
    );
    assert!(MatchedSurfaceSection::new(&a, &mapped, Direction::U).is_err());
}

#[test]
fn section_partitions_both_original_faces_without_refitting() {
    use witness_x::section::SectionSide;
    let (a, b) = pair(vec![1.0; 4]);
    let section = MatchedSurfaceSection::new(&a, &b, Direction::U).unwrap();
    for v in [0.0, 0.5, 1.0] {
        let j = section.jet(v).unwrap();
        let u = j.uv[0][0];
        assert_eq!(
            section.classify_a([u * 0.5, v]).unwrap(),
            SectionSide::LowerParameter
        );
        assert_eq!(section.classify_a([u, v]).unwrap(), SectionSide::Boundary);
        assert_eq!(
            section.classify_a([(u + 1.0) * 0.5, v]).unwrap(),
            SectionSide::UpperParameter
        );
        assert_eq!(section.classify_b([u, v]).unwrap(), SectionSide::Boundary);
        let p = section
            .face_a_jet(SectionSide::LowerParameter, u * 0.5, v)
            .unwrap();
        assert_eq!(p, a.jet(u * 0.5, v).unwrap());
        assert!(section
            .face_a_jet(SectionSide::LowerParameter, (u + 1.0) * 0.5, v)
            .is_err());
        assert!(section
            .face_b_jet(SectionSide::UpperParameter, u * 0.5, v)
            .is_err());
    }
    assert!(section.classify_a([f64::NAN, 0.0]).is_err());
    assert!(section.classify_b([1.1, 0.0]).is_err());
}
