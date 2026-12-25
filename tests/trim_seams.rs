use witness_x::differential::NormalAlignment;
use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{compare_trim_segments, TrimDomain, TrimSeam, TrimSegment, TrimmedSurface};

fn patch(shift: f64, upper: bool) -> TrimmedSurface {
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        a.clone(),
        a,
        vec![
            [shift, 0.0, 0.0],
            [shift + 100.0, 0.0, 0.0],
            [shift, 100.0, 0.0],
            [shift + 100.0, 100.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let (lo, hi) = if upper { (0.5, 0.9) } else { (0.1, 0.5) };
    let d = TrimDomain::new(
        [[0.0, 1.0]; 2],
        vec![[0.2, lo], [0.8, lo], [0.8, hi], [0.2, hi]],
        vec![],
    )
    .unwrap();
    TrimmedSurface::new(s, d).unwrap()
}
fn pair() -> TrimSeam {
    TrimSeam {
        a: TrimSegment {
            loop_index: 0,
            segment_index: 2,
        },
        b: TrimSegment {
            loop_index: 0,
            segment_index: 0,
        },
        reverse: true,
        alignment: NormalAlignment::Same,
    }
}

#[test]
fn exact_trim_boundary_lift_and_reversed_correspondence() {
    let a = patch(0.0, false);
    let b = patch(0.0, true);
    let j = a.boundary_jet(pair().a, 0.25).unwrap();
    let expected = [[65.0, 50.0, 0.0], [-60.0, 0.0, 0.0], [0.0; 3], [0.0; 3]];
    for (p, q) in j.iter().zip(expected) {
        for (x, y) in p.iter().zip(q) {
            assert!((x - y).abs() < 1e-9);
        }
    }
    let report = compare_trim_segments(&a, &b, pair(), 40).unwrap();
    assert_eq!(report.samples, 41);
    assert!(
        report.max_position_gap_mm < 1e-8
            && report.max_normal_angle_deg < 1e-8
            && report.max_shape_operator_gap < 1e-8
            && report.max_curvature_gradient_gap < 1e-8
    );
    let gapped = patch(2.0, true);
    let report = compare_trim_segments(&a, &gapped, pair(), 40).unwrap();
    assert!((report.max_position_gap_mm - 2.0).abs() < 1e-8);
    let wrong = TrimSeam {
        reverse: false,
        ..pair()
    };
    assert!(
        compare_trim_segments(&a, &b, wrong, 40)
            .unwrap()
            .max_position_gap_mm
            > 59.0
    );
}

#[test]
fn invalid_segment_parameters_and_missing_loop_are_rejected() {
    let a = patch(0.0, false);
    let b = patch(0.0, true);
    assert!(a.boundary_jet(pair().a, -0.1).is_err());
    let bad = TrimSegment {
        loop_index: 1,
        segment_index: 0,
    };
    assert!(a.boundary_jet(bad, 0.5).is_err());
    assert!(compare_trim_segments(&a, &b, pair(), 0).is_err());
    assert!(compare_trim_segments(&a, &b, pair(), 257).is_err());
}
