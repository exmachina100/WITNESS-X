use witness_x::differential::NormalAlignment;
use witness_x::network::{Edit, NetworkError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{
    compare_curved_trim_segments, CurvedTrimDocument, CurvedTrimNetwork, CurvedTrimmedRegion,
    RadialTrimDomain, RadialTrimRegion, TrimJoin, TrimSeam, TrimSegment, UvCurve,
};

fn face(swapped: bool) -> CurvedTrimmedRegion {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut poles = vec![[0.0; 3]; 4];
    for v in 0..2 {
        for u in 0..2 {
            let i = if swapped { u * 2 + v } else { v * 2 + u };
            poles[i] = [10.0 * u as f64, 10.0 * v as f64, 0.0];
        }
    }
    let surface = Surface::new(axis.clone(), axis, poles, vec![1.0, 0.75, 0.75, 1.0]).unwrap();
    let curve_axis = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let p = [[0.75, 0.5], [0.5, 0.75], [0.25, 0.5], [0.5, 0.25]];
    let q = [[0.75, 0.75], [0.25, 0.75], [0.25, 0.25], [0.75, 0.25]];
    let curves = (0..4)
        .map(|i| {
            let mut points = if swapped {
                let k = 3 - i;
                vec![p[(k + 1) % 4], q[k], p[k]]
            } else {
                vec![p[i], q[i], p[(i + 1) % 4]]
            };
            if swapped {
                for uv in &mut points {
                    uv.swap(0, 1);
                }
            }
            UvCurve::new(curve_axis.clone(), points, vec![1.0, 0.75, 1.0]).unwrap()
        })
        .collect();
    let domain = RadialTrimDomain::new([[0.0, 1.0]; 2], [0.5; 2], curves).unwrap();
    CurvedTrimmedRegion::new(surface, RadialTrimRegion::new(domain, vec![]).unwrap()).unwrap()
}

#[test]
fn rational_curved_g3_join_with_lock_and_revision_guard() {
    let a = face(false);
    let b = face(true);
    let seam = TrimSeam {
        a: TrimSegment {
            loop_index: 0,
            segment_index: 0,
        },
        b: TrimSegment {
            loop_index: 0,
            segment_index: 3,
        },
        reverse: true,
        alignment: NormalAlignment::Opposite,
    };
    let uv = a.domain().outer().curves()[0].bezier_point(0.5).unwrap();
    let mut target = a.jet(uv[0], uv[1]).unwrap()[0][0];
    target[2] += 0.25;
    let original = vec![a.clone(), b.clone()];
    let network = CurvedTrimNetwork::new(vec![a, b], vec![TrimJoin { a: 0, b: 1, seam }], 3)
        .unwrap()
        .with_projected_normals(vec![[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]])
        .unwrap();
    let mut doc = CurvedTrimDocument::new(network).unwrap();
    let edits = [
        Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0.0; 3],
        },
        Edit::Point {
            patch: 0,
            uv,
            target,
        },
    ];
    let proposal = doc.preview(&edits).unwrap();
    let stale = doc.preview(&edits).unwrap();
    let candidate = proposal.candidate();
    assert!(candidate.max_edit_residual <= 1e-8);
    assert_eq!(doc.network().faces(), original);
    let report =
        compare_curved_trim_segments(&candidate.faces[0], &candidate.faces[1], seam, 128).unwrap();
    assert!(report.max_position_gap_mm <= 1e-8);
    assert!(report.max_normal_angle_deg <= 1e-8);
    assert!(report.max_shape_operator_gap <= 1e-8);
    assert!(report.max_curvature_gradient_gap <= 1e-8);
    doc.commit(proposal).unwrap();
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    doc.undo().unwrap();
    assert_eq!(doc.network().faces(), original);
}

#[test]
fn audit_split_rational_boundary_and_collapsed_support() {
    let a = face(false);
    let split = a.domain().outer().subdivide_arc(0, 0.37).unwrap();
    let region = RadialTrimRegion::new(split, vec![]).unwrap();
    let f = CurvedTrimmedRegion::new(a.surface().clone(), region.clone()).unwrap();
    let report = f.audit_boundaries().unwrap();
    assert_eq!(report.samples, 105);
    assert!(report.min_speed > 0. && report.max_gap_mm <= 1e-8);
    let axis = a.surface().axes().0.clone();
    let flat = Surface::new(axis.clone(), axis, vec![[0.; 3]; 4], vec![1.; 4]).unwrap();
    assert!(CurvedTrimmedRegion::new(flat, region)
        .unwrap()
        .audit_boundaries()
        .is_err());
}

#[test]
fn audit_includes_curved_hole() {
    let a = face(false);
    let outer = a.domain().outer();
    let arcs = outer
        .curves()
        .iter()
        .map(|c| {
            UvCurve::new(
                c.axis().clone(),
                c.poles()
                    .iter()
                    .map(|p| p.map(|v| 0.5 + (v - 0.5) * 0.2))
                    .collect(),
                c.weights().to_vec(),
            )
            .unwrap()
        })
        .collect();
    let hole = RadialTrimDomain::new([[0., 1.]; 2], [0.5; 2], arcs).unwrap();
    let region = RadialTrimRegion::new_topological(outer.clone(), vec![hole]).unwrap();
    let f = CurvedTrimmedRegion::new(a.surface().clone(), region).unwrap();
    assert_eq!(f.audit_boundaries().unwrap().samples, 168);
    assert!(f.jet(0.5, 0.5).is_err());
}
