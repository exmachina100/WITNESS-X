use witness_x::{
    iges::{export_iges, import_iges, IgesError, IgesGeometry},
    nurbs::{Axis, IsoCurve, Surface},
};
#[test]
fn rational_curve_and_multispan_surface_coefficients_roundtrip() {
    let u = Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap();
    let c = IsoCurve::new(
        u.clone(),
        vec![[3., 0., 2.], [3., 3., 2.], [0., 3., 2.]],
        vec![0.5, 0.5, 1.],
    )
    .unwrap();
    let v = Axis::new(2, vec![4., 4., 4., 6., 9., 9., 9.]).unwrap();
    let mut p = Vec::new();
    let mut w = Vec::new();
    for j in 0..4 {
        for (i, x) in c.poles().iter().enumerate() {
            p.push([x[0] + j as f64, x[1], 2. + j as f64]);
            w.push(c.weights()[i] * if j % 2 == 0 { 1. } else { 0.5 });
        }
    }
    let s = Surface::new(u, v, p, w).unwrap();
    let g = [IgesGeometry::Curve(c), IgesGeometry::Surface(s)];
    let data = export_iges(&g).unwrap();
    assert!(data.lines().all(|l| l.len() == 80));
    assert_eq!(import_iges(&data).unwrap(), g);
    assert_eq!(
        import_iges(&data.replace("2HMM", "2HIN")),
        Err(IgesError::Unsupported)
    );
    let mut lines: Vec<_> = data.lines().map(str::to_string).collect();
    let p = lines.iter_mut().find(|l| l.as_bytes()[72] == b'P').unwrap();
    p.replace_range(64..72, "       9");
    assert_eq!(
        import_iges(&(lines.join("\n") + "\n")),
        Err(IgesError::Malformed)
    );
    let mut lines: Vec<_> = data.lines().map(str::to_string).collect();
    let d = lines.iter_mut().find(|l| l.as_bytes()[72] == b'D').unwrap();
    d.replace_range(48..56, "       1");
    assert_eq!(
        import_iges(&(lines.join("\n") + "\n")),
        Err(IgesError::Unsupported)
    );
    let bad = data.replace("1H,", "1H:");
    assert!(import_iges(&bad).is_err());
}
