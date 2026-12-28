use witness_x::nurbs::{Axis, Surface};
use witness_x::{step, step_native};

fn surface() -> Surface {
    let u = Axis::new(2, vec![2., 2., 2., 3., 4., 4., 4.]).unwrap();
    let v = Axis::new(1, vec![-3., -3., 5., 5.]).unwrap();
    Surface::new(
        u,
        v,
        (0..8)
            .map(|i| [(i % 4) as f64, (i / 4) as f64, (i * i) as f64 * 0.1])
            .collect(),
        (0..8).map(|i| 1. + i as f64 * 0.1).collect(),
    )
    .unwrap()
}

#[test]
fn living_export_is_readable_by_native_parser() {
    let source = surface();
    let file = step_native::StepFile::parse(&step::export_surface(&source)).unwrap();
    let ids = file.surface_ids();
    assert_eq!(ids.len(), 1);
    assert_eq!(file.surface(ids[0]).unwrap(), source);
}

#[test]
fn native_export_is_readable_by_living_parser() {
    let source = surface();
    let file = step::StepFile::parse(&step_native::export_surface(&source)).unwrap();
    let ids = file.surface_ids();
    assert_eq!(ids.len(), 1);
    assert_eq!(file.surface(ids[0]).unwrap(), source);
}
