use witness_x::differential::NormalAlignment;
use witness_x::network::{Edit, NetworkError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{
    compare_curved_trim_segments_partitioned, CurvedTrimNetwork, CurvedTrimmedRegion,
    RadialTrimDomain, RadialTrimRegion, TrimJoin, TrimSeam, TrimSegment, UvCurve,
};

fn face(map: usize, elevated: bool) -> CurvedTrimmedRegion {
    let transform = |[u, v]: [f64; 2]| match map {
        1 => [1.0 - u, v],
        2 => [v, u],
        3 => [1.0 - v, u],
        _ => [u, v],
    };
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut poles = vec![[0.0; 3]; 4];
    for v in 0..2 {
        for u in 0..2 {
            let p = transform([u as f64, v as f64]);
            poles[p[1] as usize * 2 + p[0] as usize] = [10.0 * u as f64, 10.0 * v as f64, 0.0];
        }
    }
    let surface = Surface::new(axis.clone(), axis.clone(), poles, vec![1.0; 4]).unwrap();
    let mut points = [
        transform([0.25, 0.25]),
        transform([0.75, 0.25]),
        transform([0.75, 0.75]),
        transform([0.25, 0.75]),
    ];
    if map == 1 || map == 2 {
        points[1..].reverse();
    }
    let curves = (0..4)
        .map(|i| {
            let c = UvCurve::new(
                axis.clone(),
                vec![points[i], points[(i + 1) % 4]],
                vec![1.0; 2],
            )
            .unwrap();
            if elevated {
                c.elevated_bezier().unwrap()
            } else {
                c
            }
        })
        .collect();
    let domain = RadialTrimDomain::new([[0.0, 1.0]; 2], [0.5, 0.5], curves).unwrap();
    CurvedTrimmedRegion::new(surface, RadialTrimRegion::new(domain, vec![]).unwrap()).unwrap()
}

fn seam(map: usize) -> TrimSeam {
    let reverse = map == 1 || map == 2;
    TrimSeam {
        a: TrimSegment {
            loop_index: 0,
            segment_index: 0,
        },
        b: TrimSegment {
            loop_index: 0,
            segment_index: if reverse { 3 } else { 0 },
        },
        reverse,
        alignment: if reverse {
            NormalAlignment::Opposite
        } else {
            NormalAlignment::Same
        },
    }
}

fn verify(map: usize, elevated: bool) {
    let a = face(0, false);
    let b = face(map, elevated);
    let join = TrimJoin {
        a: 0,
        b: 1,
        seam: seam(map),
    };
    let network = CurvedTrimNetwork::new(vec![a, b], vec![join], 3).unwrap();
    let candidate = network
        .propose(&[Edit::Point {
            patch: 0,
            uv: [0.5, 0.25],
            target: [5.0, 2.5, 1.0],
        }])
        .unwrap();
    let report = compare_curved_trim_segments_partitioned(
        &candidate.faces[0],
        &candidate.faces[1],
        seam(map),
        &[0.5],
        8,
    )
    .unwrap();
    assert!(report.max_position_gap_mm <= 1e-8);
    assert!(report.max_normal_angle_deg <= 1e-8);
    assert!(report.max_shape_operator_gap <= 1e-8);
    assert!(report.max_curvature_gradient_gap <= 1e-8);
    assert_eq!(report.samples, 18);
}

#[test]
fn reflected_native_axis() {
    verify(1, false);
}

#[test]
fn swapped_native_axes() {
    verify(2, false);
}

#[test]
fn swapped_and_reflected_native_axes() {
    verify(3, false);
}

#[test]
fn different_exact_bezier_degrees() {
    verify(0, true);
}

#[test]
fn partition_diagnostics_reject_invalid_breaks() {
    let a = face(0, false);
    let b = face(0, false);
    for breaks in [vec![0.5, 0.5], vec![0.0], vec![f64::NAN]] {
        assert_eq!(
            compare_curved_trim_segments_partitioned(&a, &b, seam(0), &breaks, 8),
            Err(NetworkError::InvalidInput)
        );
    }
}
