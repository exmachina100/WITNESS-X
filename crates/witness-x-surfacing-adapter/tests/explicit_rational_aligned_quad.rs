use witness_x::nurbs::{Axis, IsoCurve};
use witness_x_surfacing_adapter::*;
fn request() -> FillRequest {
    let a = [
        AxisData {
            degree: 2,
            knots: vec![2., 2., 2., 6., 6., 6.],
        },
        AxisData {
            degree: 1,
            knots: vec![0., 0., 10., 10.],
        },
        AxisData {
            degree: 3,
            knots: vec![-2., -2., -2., -2., 0., 2., 2., 2., 2.],
        },
        AxisData {
            degree: 2,
            knots: vec![10., 10., 10., 20., 20., 20.],
        },
    ];
    let ws = [
        vec![1., 0.9, 1.],
        vec![1.; 2],
        vec![1., 0.96, 1.04, 0.96, 1.],
        vec![1., 1.02, 1.],
    ];
    let boundaries = a
        .into_iter()
        .zip(ws)
        .enumerate()
        .map(|(i, (axis, weights))| {
            let count = weights.len();
            let p = axis.degree;
            let lo = axis.knots[p];
            let hi = axis.knots[count];
            let poles_mm = (0..count)
                .map(|j| {
                    let native = axis.knots[j + 1..=j + p].iter().sum::<f64>() / p as f64;
                    let t = (native - lo) / (hi - lo);
                    let z = if j == 0 || j + 1 == count {
                        0.
                    } else {
                        0.05 * (i + 1) as f64
                    };
                    match i {
                        0 => [4. * t, 0., z],
                        1 => [4., 3. * t, z],
                        2 => [4. * (1. - t), 3., z],
                        _ => [0., 3. * (1. - t), z],
                    }
                })
                .collect();
            BoundaryInput {
                source_id: format!("native-rational-side-{i}"),
                curve: CurveData {
                    axis,
                    poles_mm,
                    weights,
                },
                continuity: Continuity::G0,
                neighbor: None,
            }
        })
        .collect();
    FillRequest {
        schema_version: 1,
        base_revision: "explicit-rational-quad".into(),
        method: FillMethod::CoonsFour,
        boundaries,
        options: FillOptions {
            quad_sided: true,
            ..FillOptions::default()
        },
    }
}
#[test]
fn explicit_untrimmed_quad_aligns_distinct_original_rational_native_axes() {
    let req = request();
    let saved = req.clone();
    let mut strict = req.clone();
    strict.options.quad_sided = false;
    assert!(fill_surface(&strict).is_err());
    let response: FillResponse =
        serde_json::from_str(&fill_surface_json(&serde_json::to_string(&req).unwrap())).unwrap();
    let FillResponse::Success { result } = response else {
        panic!("{response:?}")
    };
    assert_eq!(result.patches.len(), 1);
    assert!(result.patches[0].trim_arcs.is_empty());
    assert!(result.patches[0]
        .surface
        .weights
        .iter()
        .any(|w| (*w - 1.).abs() > 1e-5));
    let s = result.patches[0].surface.native().unwrap();
    assert_eq!(s.axes().0.degree(), 3);
    assert_eq!(s.axes().1.degree(), 2);
    assert!(s.axes().0.knots().contains(&0.5));
    for (i, b) in req.boundaries.iter().enumerate() {
        assert!(result.boundaries[i].max_gap_mm < 1e-8);
        let c = IsoCurve::new(
            Axis::new(b.curve.axis.degree, b.curve.axis.knots.clone()).unwrap(),
            b.curve.poles_mm.clone(),
            b.curve.weights.clone(),
        )
        .unwrap();
        let [lo, hi] = c.axis().domain();
        for j in 0..=128 {
            let t = j as f64 / 128.;
            let [u, v] = match i {
                0 => [t, 0.],
                1 => [1., t],
                2 => [1. - t, 1.],
                _ => [0., 1. - t],
            };
            let a = c.jet_ordered(lo + (hi - lo) * t, 0).unwrap()[0];
            let b = s.jet_ordered(u, v, 0).unwrap()[0][0];
            assert!((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]) < 1e-8);
        }
    }
    assert_eq!(req, saved);
}
