use witness_x::{
    intersection::{
        trace_cross_cell_intersection, CrossCellError, CrossCellLeg, OpenPcurveOptions,
        PcurveOptions, TraceAxis, TraceOptions,
    },
    nurbs::{Axis, Surface},
};
fn fixture(multiplicity: usize) -> (Surface, Surface) {
    let knots = [vec![0.; 4], vec![0.5; multiplicity], vec![1.; 4]].concat();
    let u = Axis::new(3, knots.clone()).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let n = u.pole_count();
    let x: Vec<_> = (0..n)
        .map(|i| knots[i + 1..i + 4].iter().sum::<f64>() / 3.)
        .collect();
    let mut pa = vec![];
    let mut pb = vec![];
    for j in 0..2 {
        for (i, &x) in x.iter().enumerate() {
            pa.push([
                x,
                j as f64,
                0.11 * (i as f64).powi(2) / (n * n) as f64 + 0.18 * x + 0.03 * j as f64,
            ]);
            pb.push([x, 0.4, -1. + 2. * j as f64]);
        }
    }
    (
        Surface::new(u.clone(), v.clone(), pa, vec![1.; n * 2]).unwrap(),
        Surface::new(u, v, pb, vec![1.; n * 2]).unwrap(),
    )
}
fn point(a: &Surface, x: f64) -> [f64; 4] {
    let z = a.jet_ordered(x, 0.4, 0).unwrap()[0][0][2];
    [x, 0.4, x, (z + 1.) / 2.]
}
fn leg(a: &Surface, range: [f64; 2], end: f64) -> CrossCellLeg {
    CrossCellLeg {
        cells: [range, [0., 1.], range, [0., 1.]],
        end: point(a, end),
    }
}
fn opts() -> OpenPcurveOptions {
    OpenPcurveOptions {
        trace: TraceOptions {
            max_step: 0.2,
            ..TraceOptions::default()
        },
        curves: PcurveOptions {
            tolerance_mm: 1e-6,
            max_segments: 256,
            max_subdivision_depth: 8,
        },
    }
}
#[test]
fn c2_real_two_support_cells_forward_reverse() {
    let (a, b) = fixture(1);
    for (start, legs) in [
        (
            0.12,
            vec![leg(&a, [0., 0.5], 0.5), leg(&a, [0.5, 1.], 0.89)],
        ),
        (
            0.89,
            vec![leg(&a, [0.5, 1.], 0.5), leg(&a, [0., 0.5], 0.12)],
        ),
    ] {
        let r = trace_cross_cell_intersection(
            &a,
            &b,
            point(&a, start),
            TraceAxis::AU,
            &legs,
            2,
            opts(),
        )
        .unwrap();
        assert_eq!(r.events[0].crossed_axes, [true, false, true, false]);
        assert!(r.events[0].max_relative_second_jet_gap.unwrap() < 1e-8);
        assert!(r.max_normalized_join_derivative_gap < 1e-7);
        assert!(r.max_lift_gap_bound_mm < 1e-6);
        assert!(r.max_off_grid_original_gap_mm < 1e-8);
        let k = r.leg_segment_ranges[0][1];
        assert_eq!(r.segments[k - 1].a.poles().last().unwrap()[0], 0.5);
        assert_eq!(r.segments[k].b.poles()[0][0], 0.5);
        for s in &r.segments {
            let [l, h] = s.a.axis().domain();
            for i in 0..9 {
                let t = l + (h - l) * (i as f64 + 0.381) / 9.;
                let u = s.a.jet(t).unwrap()[0];
                let v = s.b.jet(t).unwrap()[0];
                let p = a.jet_ordered(u[0], u[1], 0).unwrap()[0][0];
                let q = b.jet_ordered(v[0], v[1], 0).unwrap()[0][0];
                let gap = p
                    .into_iter()
                    .zip(q)
                    .fold(0.0_f64, |d, (x, y)| d.hypot(x - y));
                assert!(gap <= s.evidence.lift_gap_bound_mm);
            }
        }
    }
}
#[test]
fn c1_admission_and_c2_or_c0_refusal() {
    for m in [2, 3] {
        let (a, b) = fixture(m);
        let legs = vec![leg(&a, [0., 0.5], 0.5), leg(&a, [0.5, 1.], 0.89)];
        let seed = point(&a, 0.12);
        let e = trace_cross_cell_intersection(&a, &b, seed, TraceAxis::AU, &legs, 2, opts())
            .unwrap_err();
        assert!(matches!(e, CrossCellError::KnotContinuity { .. }), "{e:?}");
        let r = trace_cross_cell_intersection(&a, &b, seed, TraceAxis::AU, &legs, 1, opts());
        if m == 2 {
            assert!(r.is_ok(), "{r:?}");
            assert_eq!(r.unwrap().events[0].max_relative_second_jet_gap, None);
        } else {
            assert!(
                matches!(r, Err(CrossCellError::KnotContinuity { .. })),
                "{r:?}"
            );
        }
    }
}
#[test]
fn mismatching_event_is_refused() {
    let (a, b) = fixture(1);
    let mut legs = vec![leg(&a, [0., 0.5], 0.5), leg(&a, [0.5, 1.], 0.89)];
    legs[0].end[3] += 0.001;
    assert!(matches!(
        trace_cross_cell_intersection(&a, &b, point(&a, 0.12), TraceAxis::AU, &legs, 2, opts()),
        Err(CrossCellError::Endpoint { .. })
    ));
}
