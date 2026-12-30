//! Full admitted grid, bit 127, overlap, disjoint bodies, and refusal.
use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation};

fn cell(i: usize) -> Box3 {
    let x = i % 16;
    let y = (i / 16 + x * 3) % 16;
    let z = (i / 16 * 5 + x * 7) % 16;
    let lo = [x, y, z].map(|x| 2.0 * x as f64 - 20.0);
    Box3::new(lo, lo.map(|x| x + 1.0)).unwrap()
}
#[test]
fn max_boxes_and_all_boolean_set_results() {
    let inputs: Vec<_> = (0..128).map(cell).collect();
    let total = OrthogonalSolid::from_boxes(&inputs).unwrap();
    assert_eq!(total.volume_mm3(), 128.0);
    assert_eq!(total.area_mm2(), 768.0);
    assert_eq!(total.body_count(), 128);
    assert_eq!(total.shell_count(), 128);
    assert_eq!(total.faces().len(), 768);
    assert_eq!(
        OrthogonalSolid::decode_wxos(&total.encode_wxos()).unwrap(),
        total
    );
    let mut reversed = inputs.clone();
    reversed.reverse();
    assert_eq!(OrthogonalSolid::from_boxes(&reversed).unwrap(), total);
    let a = OrthogonalSolid::from_boxes(&inputs[..96]).unwrap();
    let b = OrthogonalSolid::from_boxes(&inputs[32..]).unwrap();
    for (op, expected, start, end) in [
        (BooleanOp::Union, 128, 0, 128),
        (BooleanOp::Intersection, 64, 32, 96),
        (BooleanOp::Difference, 32, 0, 32),
    ] {
        let result = a.boolean(&b, op).unwrap();
        assert_eq!(result.volume_mm3(), expected as f64);
        assert_eq!(result.body_count(), expected);
        assert_eq!(result.shell_count(), expected);
        assert_eq!(result.area_mm2(), 6.0 * expected as f64);
        for (i, bx) in inputs.iter().enumerate() {
            let center = bx.min().map(|x| x + 0.5);
            assert_eq!(
                result.classify(center).unwrap(),
                if (start..end).contains(&i) {
                    PointLocation::Inside
                } else {
                    PointLocation::Outside
                }
            );
        }
    }
    // The last box occupies a unique cell and is represented by bit 127.
    assert_eq!(
        total.classify(inputs[127].min().map(|x| x + 0.5)).unwrap(),
        PointLocation::Inside
    );
}
#[test]
fn empty_shared_plane_duplicate_and_invalid_contacts() {
    let empty = OrthogonalSolid::from_boxes(&[]).unwrap();
    let one = Box3::new([-1., 0., 0.], [0., 1., 1.]).unwrap();
    let two = Box3::new([0., 0., 0.], [1., 1., 1.]).unwrap();
    let left = OrthogonalSolid::from_boxes(&[one; 128]).unwrap();
    let right = OrthogonalSolid::from_boxes(&[two]).unwrap();
    assert_eq!(left.boolean(&empty, BooleanOp::Union).unwrap(), left);
    assert_eq!(empty.boolean(&left, BooleanOp::Union).unwrap(), left);
    assert!(empty
        .boolean(&left, BooleanOp::Difference)
        .unwrap()
        .is_empty());
    assert!(left
        .boolean(&empty, BooleanOp::Intersection)
        .unwrap()
        .is_empty());
    assert!(left
        .boolean(&right, BooleanOp::Intersection)
        .unwrap()
        .is_empty());
    let union = left.boolean(&right, BooleanOp::Union).unwrap();
    assert_eq!(union.body_count(), 1);
    assert_eq!(union.volume_mm3(), 2.);
    assert_eq!(
        union.classify([0., 0.5, 0.5]).unwrap(),
        PointLocation::Inside
    );
    let touching = Box3::new([0., 1., 0.], [1., 2., 1.]).unwrap();
    assert!(OrthogonalSolid::from_boxes(&[one, touching]).is_err());
    assert!(OrthogonalSolid::from_boxes(&[one; 129]).is_err());
}
