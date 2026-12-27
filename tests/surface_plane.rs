use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::Direction;

fn cylinder() -> Surface {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 4.0, 4.0, 4.0]).unwrap();
    let v = Axis::new(1, vec![-3.0, -3.0, 5.0, 5.0]).unwrap();
    let mut poles = Vec::new();
    for z in [0.0, 200.0] {
        poles.extend([[100.0, 0.0, z], [100.0, 100.0, z], [0.0, 100.0, z]]);
    }
    Surface::new(
        u,
        v,
        poles,
        [1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0].repeat(2),
    )
    .unwrap()
}

#[test]
fn rational_surface_iso_plane_crossings_native_domains() {
    let s = cylinder();
    let hits = s
        .isolate_iso_plane_crossings(Direction::U, 1.0, [50.0, 0.0, 0.0], [1.0, 0.0, 0.0])
        .unwrap();
    assert_eq!(hits.len(), 1);
    let t = (hits[0][0] + hits[0][1]) * 0.5;
    let p = s.jet(t, 1.0).unwrap()[0][0];
    assert!(hits[0][1] - hits[0][0] <= 2e-10);
    assert!((p[0] - 50.0).abs() <= 1e-8);
    assert!((p[1] - 75.0_f64.sqrt() * 10.0).abs() <= 1e-8);
    assert!((p[2] - 100.0).abs() <= 1e-8);
    let hits = s
        .isolate_iso_plane_crossings(Direction::V, 3.0, [0.0, 0.0, 75.0], [0.0, 0.0, 1.0])
        .unwrap();
    assert_eq!(hits.len(), 1);
    assert!(hits[0][0] <= 0.0 && 0.0 <= hits[0][1]);
}

#[test]
fn iso_plane_no_hit_and_ambiguous_cases() {
    let s = cylinder();
    assert!(s
        .isolate_iso_plane_crossings(Direction::U, 1.0, [110.0, 0.0, 0.0], [1.0, 0.0, 0.0])
        .unwrap()
        .is_empty());
    assert!(s
        .isolate_iso_plane_crossings(Direction::U, 1.0, [100.0, 0.0, 0.0], [1.0, 0.0, 0.0])
        .is_err());
    assert!(s
        .isolate_iso_plane_crossings(Direction::U, 1.0, [0.0, 0.0, 100.0], [0.0, 0.0, 1.0])
        .is_err());
    assert!(s
        .isolate_iso_plane_crossings(Direction::U, 9.0, [0.0; 3], [1.0, 0.0, 0.0])
        .is_err());
    assert!(s
        .isolate_iso_plane_crossings(Direction::U, 1.0, [0.0; 3], [0.0; 3])
        .is_err());
}

#[test]
fn refined_surface_plane_crossing_preserves_native_parameter() {
    use witness_x::refine::insert_knot;
    let s = cylinder();
    let refined = insert_knot(&s, Direction::U, 2.5).unwrap();
    let a = s
        .isolate_iso_plane_crossings(Direction::U, 1.0, [50.0, 0.0, 0.0], [1.0, 0.0, 0.0])
        .unwrap();
    let b = refined
        .isolate_iso_plane_crossings(Direction::U, 1.0, [50.0, 0.0, 0.0], [1.0, 0.0, 0.0])
        .unwrap();
    assert_eq!(a.len(), 1);
    assert_eq!(b.len(), 1);
    assert!(a[0][0] <= b[0][1] && b[0][0] <= a[0][1]);
}
