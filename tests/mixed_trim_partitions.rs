use witness_x::differential::NormalAlignment;
use witness_x::network::{Edit, NetworkError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{
    compare_curved_trim_segments_ordered, curved_trim_partition, CurvedTrimDocument,
    CurvedTrimNetwork, CurvedTrimmedRegion, RadialTrimDomain, RadialTrimRegion, TrimDocument,
    TrimDomain, TrimJoin, TrimNetwork, TrimSeam, TrimSegment, TrimmedSurface, UvCurve,
};

const P: [[f64; 2]; 4] = [[0.125, 0.25], [0.875, 0.25], [0.875, 0.75], [0.125, 0.75]];

fn surface(knot: Option<f64>) -> Surface {
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let (u, xs) = if let Some(k) = knot {
        (
            Axis::new(2, vec![0.0, 0.0, 0.0, k, 1.0, 1.0, 1.0]).unwrap(),
            vec![0.0, k * 5.0, (k + 1.0) * 5.0, 10.0],
        )
    } else {
        (v.clone(), vec![0.0, 10.0])
    };
    let mut poles = Vec::new();
    for y in [0.0, 10.0] {
        for &x in &xs {
            poles.push([x, y, 0.0]);
        }
    }
    let weights = vec![1.0; poles.len()];
    Surface::new(u, v, poles, weights).unwrap()
}

fn curved(kind: usize, knot: Option<f64>) -> CurvedTrimmedRegion {
    let line = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let quad = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curves = (0..4)
        .map(|i| {
            if i == 0 && kind == 2 {
                UvCurve::new(
                    quad.clone(),
                    vec![P[0], [0.5, 0.125], P[1]],
                    vec![1.0, 0.5, 1.0],
                )
                .unwrap()
            } else {
                let w = if i == 0 && kind == 1 {
                    vec![1.0, 0.5]
                } else {
                    vec![1.0; 2]
                };
                UvCurve::new(line.clone(), vec![P[i], P[(i + 1) % 4]], w).unwrap()
            }
        })
        .collect();
    let outer = RadialTrimDomain::new([[0.0, 1.0]; 2], [0.5; 2], curves).unwrap();
    CurvedTrimmedRegion::new(surface(knot), RadialTrimRegion::new(outer, vec![]).unwrap()).unwrap()
}

fn seam(index: usize) -> TrimSeam {
    let s = TrimSegment {
        loop_index: 0,
        segment_index: index,
    };
    TrimSeam {
        a: s,
        b: s,
        reverse: false,
        alignment: NormalAlignment::Same,
    }
}

fn joins() -> Vec<TrimJoin> {
    vec![
        TrimJoin {
            a: 0,
            b: 1,
            seam: seam(0),
        },
        TrimJoin {
            a: 1,
            b: 2,
            seam: seam(2),
        },
    ]
}

fn straight() -> TrimmedSurface {
    TrimmedSurface::new(
        surface(None),
        TrimDomain::new([[0.0, 1.0]; 2], P.to_vec(), vec![]).unwrap(),
    )
    .unwrap()
}

#[test]
fn mixed_straight_orders_persist_and_validate() {
    let faces = vec![straight(); 3];
    assert!(TrimNetwork::new_mixed(faces.clone(), joins(), vec![0, 4]).is_err());
    let network = TrimNetwork::new_mixed(faces.clone(), joins(), vec![0, 3]).unwrap();
    assert_eq!(network.join_orders(), &[0, 3]);
    let mut doc = TrimDocument::new(network).unwrap();
    let proposal = doc
        .preview(&[Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0.0, 0.0, 0.25],
        }])
        .unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.network().join_orders(), &[0, 3]);
    doc.undo().unwrap();
    assert_eq!(doc.network().join_orders(), &[0, 3]);
    assert_eq!(doc.network().faces(), faces);
}

#[test]
fn mixed_curved_orders_persist_and_validate() {
    let faces = vec![curved(0, None); 3];
    assert!(
        CurvedTrimNetwork::new_mixed(faces.clone(), joins(), vec![3], vec![vec![]; 2]).is_err()
    );
    let network =
        CurvedTrimNetwork::new_mixed(faces.clone(), joins(), vec![0, 3], vec![vec![]; 2]).unwrap();
    let mut doc = CurvedTrimDocument::new(network).unwrap();
    let proposal = doc
        .preview(&[Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0.0, 0.0, 0.25],
        }])
        .unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.network().join_orders(), &[0, 3]);
    doc.undo().unwrap();
    assert_eq!(doc.network().join_orders(), &[0, 3]);
    assert_eq!(doc.network().faces(), faces);
}

#[test]
fn automatic_rational_line_partition() {
    let a = curved(1, Some(0.375));
    let b = a.clone();
    assert_eq!(
        curved_trim_partition(&a, &b, seam(0), 1).unwrap(),
        vec![0.5]
    );
    let net = CurvedTrimNetwork::new_auto_partitioned(
        vec![a, b],
        vec![TrimJoin {
            a: 0,
            b: 1,
            seam: seam(0),
        }],
        vec![1],
    )
    .unwrap();
    assert_eq!(net.partitions(), &[vec![0.5]]);
    assert!(net.propose(&[]).is_ok());
}

#[test]
fn automatic_dyadic_curved_partition() {
    let a = curved(2, Some(0.5));
    assert_eq!(
        curved_trim_partition(&a, &a, seam(0), 1).unwrap(),
        vec![0.5]
    );
    assert_eq!(
        curved_trim_partition(&a, &a, seam(0), 3),
        Err(NetworkError::Unsupported)
    );
    let unresolved = curved(2, Some(0.375));
    assert!(curved_trim_partition(&unresolved, &unresolved, seam(0), 1).is_err());
}

#[test]
fn order_specific_diagnostics_do_not_claim_higher_continuity() {
    let a = curved(2, Some(0.5));
    let r = compare_curved_trim_segments_ordered(&a, &a, seam(0), &[0.5], 1, 16).unwrap();
    assert_eq!(r.max_position_gap_mm, 0.0);
    assert_eq!(r.max_normal_angle_deg, Some(0.0));
    assert_eq!(r.max_shape_operator_gap, None);
    assert_eq!(r.max_curvature_gradient_gap, None);
    assert_eq!(r.samples, 34);
    let r = compare_curved_trim_segments_ordered(&a, &a, seam(0), &[0.5], 0, 16).unwrap();
    assert_eq!(r.max_normal_angle_deg, None);
    assert!(compare_curved_trim_segments_ordered(&a, &a, seam(0), &[0.5], 3, 16).is_err());
}

#[test]
fn automatic_non_dyadic_rational_crossing() {
    // Knot is the exact floating-point homogeneous split endpoint at t=1/3.
    let a = curved(2, Some(0.33928571428571425));
    let breaks = curved_trim_partition(&a, &a, seam(0), 1).unwrap();
    assert_eq!(breaks.len(), 1);
    assert!((breaks[0] - 1.0 / 3.0).abs() <= 1e-15);
    let net = CurvedTrimNetwork::new_auto_partitioned(
        vec![a.clone(), a],
        vec![TrimJoin {
            a: 0,
            b: 1,
            seam: seam(0),
        }],
        vec![1],
    )
    .unwrap();
    assert_eq!(net.partitions(), &[breaks]);
    assert!(net.propose(&[]).is_ok());
}
