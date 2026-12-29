use witness_x::{
    boundary::{
        fill_spatial_boundary_curves, fill_spatial_closed_curve, PlaneFrame, SpatialFillError,
    },
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
};

fn frame() -> PlaneFrame {
    PlaneFrame {
        origin_mm: [7., 2., 5.],
        u_direction: [1., 0., 0.],
        v_direction: [0., 1., 0.],
    }
}
fn ellipse(rx: f64, ry: f64, height: f64, f: PlaneFrame, clockwise: bool) -> IsoCurve {
    let coords = [
        [rx, 0., height],
        [rx, ry, height * 0.4],
        [0., ry, -height],
        [-rx, ry, height * 0.2],
        [-rx, 0., height],
        [-rx, -ry, height * 0.3],
        [0., -ry, -height],
        [rx, -ry, -height * 0.6],
        [rx, 0., height],
    ];
    let n = [
        f.u_direction[1] * f.v_direction[2] - f.u_direction[2] * f.v_direction[1],
        f.u_direction[2] * f.v_direction[0] - f.u_direction[0] * f.v_direction[2],
        f.u_direction[0] * f.v_direction[1] - f.u_direction[1] * f.v_direction[0],
    ];
    let mut p: Vec<_> = coords
        .iter()
        .map(|&[u, v, z]| {
            std::array::from_fn(|i| {
                f.origin_mm[i] + u * f.u_direction[i] + v * f.v_direction[i] + z * n[i]
            })
        })
        .collect();
    if clockwise {
        p.reverse();
    }
    let w = 1. / 2.0_f64.sqrt();
    IsoCurve::new(
        Axis::new(2, vec![-2., -2., -2., 0., 0., 2., 2., 5., 5., 9., 9., 9.]).unwrap(),
        p,
        vec![1., w, 1., w, 1., w, 1., w, 1.],
    )
    .unwrap()
}
fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(
        a.iter().zip(b).all(|(a, b)| (a - b).abs() <= 1e-8),
        "{a:?} != {b:?}"
    );
}

#[test]
fn forty_spatial_closed_curves_preserve_exact_native_boundary() {
    for i in 0..40 {
        let f = if i % 2 == 0 {
            frame()
        } else {
            PlaneFrame {
                origin_mm: [-5., 1., 12.],
                u_direction: [0., 1., 0.],
                v_direction: [0., 0., 1.],
            }
        };
        let c = ellipse(
            3. + 0.13 * i as f64,
            2. + 0.11 * i as f64,
            0.3 + 0.04 * i as f64,
            f,
            i % 4 >= 2,
        );
        let snapshot = c.clone();
        let s = fill_spatial_closed_curve(&c, f, [0., 0.], 0.4)
            .unwrap_or_else(|e| panic!("case {i}: {e:?}"));
        assert_eq!(c, snapshot);
        assert!(s.ring.len() >= 4);
        assert!(s.max_boundary_gap_mm <= 1e-8);
        assert!(s.max_internal_gap_mm <= 1e-8);
        assert!(s.max_center_normal_angle_deg <= 0.1);
        assert!(s.max_center_shape_operator_gap <= 1e-7);
        assert_eq!(
            s.center.domain().classify([0., 0.]).unwrap(),
            TrimLocation::Inside
        );
        assert_eq!(
            s.center.domain().classify([20., 0.]).unwrap(),
            TrimLocation::Outside
        );
        let mut start = c.axis().domain()[0];
        for (j, r) in s.ring.iter().enumerate() {
            let surface = &r.patch.surface;
            assert_eq!(r.source_curve_index, 0);
            assert_eq!(surface.axes().0.domain(), r.source_range);
            assert_eq!(r.source_range[0], start);
            start = r.source_range[1];
            assert!(r.patch.projected_normal_lower_bound > 0.);
            for k in 0..=20 {
                let t =
                    r.source_range[0] + (r.source_range[1] - r.source_range[0]) * k as f64 / 20.;
                near(
                    surface.jet_ordered(t, 0., 0).unwrap()[0][0],
                    c.jet_ordered(t, 0).unwrap()[0],
                );
                let b = &s.center.domain().curves()[r.center_trim_arc];
                let [a, z] = b.axis().domain();
                let q = if r.center_trim_reversed {
                    a + (z - t)
                } else {
                    t
                };
                near(
                    surface.jet_ordered(t, 1., 0).unwrap()[0][0],
                    s.center.boundary_jet(r.center_trim_arc, q).unwrap()[0],
                );
            }
            let next = &s.ring[(j + 1) % s.ring.len()];
            for k in 0..=16 {
                let v = k as f64 / 16.;
                near(
                    surface.jet_ordered(r.source_range[1], v, 0).unwrap()[0][0],
                    next.patch
                        .surface
                        .jet_ordered(next.source_range[0], v, 0)
                        .unwrap()[0][0],
                );
            }
        }
        assert_eq!(start, c.axis().domain()[1]);
    }
}

#[test]
fn independent_curves_can_keep_mixed_native_domains_and_source_identity() {
    let f = frame();
    let c = ellipse(4., 3., 1., f, false);
    let spans = [[-2., 0.], [0., 2.], [2., 5.], [5., 9.]];
    let edges: Vec<_> = (0..4)
        .map(|i| {
            let [a, b] = spans[i];
            IsoCurve::new(
                Axis::new(2, vec![a, a, a, b, b, b]).unwrap(),
                c.poles()[2 * i..=2 * i + 2].to_vec(),
                c.weights()[2 * i..=2 * i + 2].to_vec(),
            )
            .unwrap()
        })
        .collect();
    let s = fill_spatial_boundary_curves(&edges, f, [0.2, 0.1], 0.6).unwrap();
    let mut seen = [false; 4];
    for r in &s.ring {
        seen[r.source_curve_index] = true;
        let e = &edges[r.source_curve_index];
        for k in 0..=16 {
            let t = r.source_range[0] + (r.source_range[1] - r.source_range[0]) * k as f64 / 16.;
            near(
                r.patch.surface.jet_ordered(t, 0., 0).unwrap()[0][0],
                e.jet_ordered(t, 0).unwrap()[0],
            );
        }
    }
    assert!(seen.into_iter().all(|x| x));
}

#[test]
fn crossing_open_outside_center_and_invalid_scale_are_rejected() {
    let f = frame();
    let line = |p: Vec<[f64; 3]>| {
        IsoCurve::new(
            Axis::new(1, vec![0., 0., 1., 2., 3., 4., 4.]).unwrap(),
            p,
            vec![1.; 5],
        )
        .unwrap()
    };
    let open = line(vec![
        [3., -2., 6.],
        [11., -2., 5.],
        [11., 6., 7.],
        [3., 6., 5.],
        [3., -1.9, 6.],
    ]);
    assert!(
        matches!(fill_spatial_closed_curve(&open,f,[0.,0.],0.5),Err(SpatialFillError::OpenLoop{gap_mm,..}) if gap_mm > 0.09)
    );
    let cross = line(vec![
        [3., -2., 6.],
        [11., 6., 5.],
        [3., 6., 7.],
        [11., -2., 5.],
        [3., -2., 6.],
    ]);
    assert!(fill_spatial_closed_curve(&cross, f, [0., 0.], 0.5).is_err());
    let c = ellipse(4., 3., 1., f, false);
    assert!(fill_spatial_closed_curve(&c, f, [20., 0.], 0.5).is_err());
    for scale in [0., 1., f64::NAN] {
        assert!(fill_spatial_closed_curve(&c, f, [0., 0.], scale).is_err());
    }
}
