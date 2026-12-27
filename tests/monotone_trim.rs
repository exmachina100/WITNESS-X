use witness_x::nurbs::{Axis, Surface};
use witness_x::trim::{
    MonotoneTrimLoop, MonotoneTrimRegion, MonotoneTrimmedSurface, TrimLocation, UvCurve,
};

const B: [[f64; 2]; 2] = [[0.0, 1.0]; 2];

fn polygon(points: &[[f64; 2]]) -> Vec<UvCurve> {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    (0..points.len())
        .map(|i| {
            UvCurve::new(
                axis.clone(),
                vec![points[i], points[(i + 1) % points.len()]],
                vec![1.0; 2],
            )
            .unwrap()
        })
        .collect()
}

fn u_loop() -> MonotoneTrimLoop {
    let mut arcs = polygon(&[
        [0.125, 0.125],
        [0.875, 0.125],
        [0.875, 0.875],
        [0.625, 0.875],
        [0.625, 0.375],
        [0.375, 0.375],
        [0.375, 0.875],
        [0.125, 0.875],
    ]);
    arcs[0] = UvCurve::new(
        Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.125, 0.125], [0.5, 0.125], [0.875, 0.125]],
        vec![1.0, 0.5, 1.0],
    )
    .unwrap();
    MonotoneTrimLoop::new(B, arcs).unwrap()
}

#[test]
fn non_star_shaped_loop_exact_classification() {
    let loop_ = u_loop();
    for p in [[0.25, 0.75], [0.75, 0.75], [0.5, 0.25]] {
        assert_eq!(loop_.classify(p).unwrap(), TrimLocation::Inside);
    }
    for p in [[0.5, 0.75], [0.0, 0.5], [0.5, 0.0]] {
        assert_eq!(loop_.classify(p).unwrap(), TrimLocation::Outside);
    }
    for p in [[0.5, 0.125], [0.625, 0.5], [0.375, 0.375], [0.875, 0.875]] {
        assert_eq!(loop_.classify(p).unwrap(), TrimLocation::Boundary);
    }
}

#[test]
fn holes_and_exact_surface_lift() {
    let outer = u_loop();
    let hole = MonotoneTrimLoop::new(
        B,
        polygon(&[
            [0.1875, 0.5],
            [0.3125, 0.5],
            [0.3125, 0.625],
            [0.1875, 0.625],
        ]),
    )
    .unwrap();
    let region = MonotoneTrimRegion::new(outer, vec![hole]).unwrap();
    assert_eq!(
        region.classify([0.25, 0.55]).unwrap(),
        TrimLocation::Outside
    );
    assert_eq!(
        region.classify([0.1875, 0.55]).unwrap(),
        TrimLocation::Boundary
    );
    let a = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        a.clone(),
        a,
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 10.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let face = MonotoneTrimmedSurface::new(s, region).unwrap();
    assert!(face.jet(0.25, 0.55).is_err());
    let p = face.boundary_jet(0, 0, 0.5).unwrap()[0];
    assert!((p[0] - 5.0).abs() <= 1e-8 && (p[1] - 1.25).abs() <= 1e-8);
}

#[test]
fn reject_crossings_overlap_and_external_holes() {
    assert!(MonotoneTrimLoop::new(
        B,
        polygon(&[
            [0.125, 0.125],
            [0.875, 0.875],
            [0.125, 0.875],
            [0.875, 0.125]
        ])
    )
    .is_err());
    assert!(MonotoneTrimLoop::new(
        B,
        polygon(&[[0.125, 0.125], [0.875, 0.125], [0.5, 0.125], [0.5, 0.875]])
    )
    .is_err());
    let outside = MonotoneTrimLoop::new(
        B,
        polygon(&[
            [0.4375, 0.5],
            [0.5625, 0.5],
            [0.5625, 0.625],
            [0.4375, 0.625],
        ]),
    )
    .unwrap();
    assert!(MonotoneTrimRegion::new(u_loop(), vec![outside]).is_err());
}

#[test]
fn rational_curved_edge_and_reverse_traversal() {
    let mut arcs = polygon(&[
        [0.125, 0.125],
        [0.875, 0.125],
        [0.875, 0.875],
        [0.125, 0.875],
    ]);
    arcs[1] = UvCurve::new(
        Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.875, 0.125], [0.8125, 0.5], [0.875, 0.875]],
        vec![1.0, 0.5, 1.0],
    )
    .unwrap();
    let boundary = arcs[1].bezier_point(0.5).unwrap();
    let reversed = arcs
        .iter()
        .rev()
        .map(|arc| arc.reversed_bezier().unwrap())
        .collect();
    for loop_ in [
        MonotoneTrimLoop::new(B, arcs).unwrap(),
        MonotoneTrimLoop::new(B, reversed).unwrap(),
    ] {
        assert_eq!(loop_.classify(boundary).unwrap(), TrimLocation::Boundary);
        assert_eq!(loop_.classify([0.85, 0.5]).unwrap(), TrimLocation::Inside);
        assert_eq!(loop_.classify([0.86, 0.5]).unwrap(), TrimLocation::Outside);
    }
}

#[test]
fn non_radial_connected_g3_edit_with_hole_and_undo() {
    use witness_x::differential::NormalAlignment;
    use witness_x::network::{Edit, NetworkError};
    use witness_x::trim::{
        compare_curved_trim_segments_ordered, CurvedTrimDocument, CurvedTrimNetwork,
        CurvedTrimmedRegion, TrimJoin, TrimSeam, TrimSegment,
    };
    let hole = MonotoneTrimLoop::new(
        B,
        polygon(&[
            [0.1875, 0.5],
            [0.3125, 0.5],
            [0.3125, 0.625],
            [0.1875, 0.625],
        ]),
    )
    .unwrap();
    let region = MonotoneTrimRegion::new(u_loop(), vec![hole]).unwrap();
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let surface = Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 10.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let face = CurvedTrimmedRegion::new(surface, region).unwrap();
    let original = vec![face.clone(), face];
    let segment = TrimSegment {
        loop_index: 0,
        segment_index: 0,
    };
    let seam = TrimSeam {
        a: segment,
        b: segment,
        reverse: false,
        alignment: NormalAlignment::Same,
    };
    let network = CurvedTrimNetwork::new_auto_partitioned(
        original.clone(),
        vec![TrimJoin { a: 0, b: 1, seam }],
        vec![3],
    )
    .unwrap()
    .with_projected_normals(vec![[0.0, 0.0, 1.0]; 2])
    .unwrap();
    let mut doc = CurvedTrimDocument::new(network).unwrap();
    assert!(doc
        .preview(&[Edit::Point {
            patch: 0,
            uv: [0.5, 0.75],
            target: [5.0, 7.5, 1.0]
        }])
        .is_err());
    assert!(doc
        .preview(&[Edit::Point {
            patch: 0,
            uv: [0.25, 0.55],
            target: [2.5, 5.5, 1.0]
        }])
        .is_err());
    let edits = [
        Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0.0; 3],
        },
        Edit::Point {
            patch: 0,
            uv: [0.5, 0.125],
            target: [5.0, 1.25, 0.5],
        },
    ];
    let proposal = doc.preview(&edits).unwrap();
    let stale = doc.preview(&edits).unwrap();
    let candidate = proposal.candidate();
    let report = compare_curved_trim_segments_ordered(
        &candidate.faces[0],
        &candidate.faces[1],
        seam,
        &[],
        3,
        128,
    )
    .unwrap();
    assert!(report.max_position_gap_mm <= 1e-8);
    assert!(report.max_normal_angle_deg.unwrap() <= 1e-8);
    assert!(report.max_shape_operator_gap.unwrap() <= 1e-8);
    assert!(report.max_curvature_gradient_gap.unwrap() <= 1e-8);
    assert!(candidate.max_edit_residual <= 1e-8);
    assert_eq!(doc.network().faces(), original);
    doc.commit(proposal).unwrap();
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    assert_eq!(doc.network().faces()[0].domain(), original[0].domain());
    doc.undo().unwrap();
    assert_eq!(doc.network().faces(), original);
}

#[test]
fn mixed_radial_and_nonradial_domains_preserve_topology_during_g3_edit() {
    use witness_x::differential::NormalAlignment;
    use witness_x::network::{Edit, NetworkError};
    use witness_x::trim::{
        compare_curved_trim_segments_ordered, CurvedTrimDocument, CurvedTrimNetwork,
        CurvedTrimmedRegion, MixedTrimRegion, RadialTrimDomain, RadialTrimRegion, TrimJoin,
        TrimSeam, TrimSegment,
    };
    let mono = MonotoneTrimRegion::new(u_loop(), vec![]).unwrap();
    let mut arcs = polygon(&[
        [0.125, 0.125],
        [0.875, 0.125],
        [0.875, 0.875],
        [0.125, 0.875],
    ]);
    arcs[0] = mono.outer().curves()[0].clone();
    let radial =
        RadialTrimRegion::new(RadialTrimDomain::new(B, [0.5; 2], arcs).unwrap(), vec![]).unwrap();
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 10.0, 0.0],
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let original = vec![
        CurvedTrimmedRegion::new(s.clone(), MixedTrimRegion::from(radial)).unwrap(),
        CurvedTrimmedRegion::new(s, MixedTrimRegion::from(mono)).unwrap(),
    ];
    let segment = TrimSegment {
        loop_index: 0,
        segment_index: 0,
    };
    let seam = TrimSeam {
        a: segment,
        b: segment,
        reverse: false,
        alignment: NormalAlignment::Same,
    };
    let network = CurvedTrimNetwork::new_auto_partitioned(
        original.clone(),
        vec![TrimJoin { a: 0, b: 1, seam }],
        vec![3],
    )
    .unwrap()
    .with_projected_normals(vec![[0.0, 0.0, 1.0]; 2])
    .unwrap();
    let mut doc = CurvedTrimDocument::new(network).unwrap();
    assert!(doc
        .preview(&[Edit::Point {
            patch: 1,
            uv: [0.5, 0.75],
            target: [5.0, 7.5, 0.5]
        }])
        .is_err());
    let edits = [
        Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0.0; 3],
        },
        Edit::Point {
            patch: 1,
            uv: [0.5, 0.125],
            target: [5.0, 1.25, 0.5],
        },
    ];
    let proposal = doc.preview(&edits).unwrap();
    let stale = doc.preview(&edits).unwrap();
    let c = proposal.candidate();
    let report =
        compare_curved_trim_segments_ordered(&c.faces[0], &c.faces[1], seam, &[], 3, 128).unwrap();
    assert!(report.max_position_gap_mm <= 1e-8);
    assert!(report.max_curvature_gradient_gap.unwrap() <= 1e-8);
    assert!(c.max_edit_residual <= 1e-8);
    doc.commit(proposal).unwrap();
    assert_eq!(doc.commit(stale), Err(NetworkError::StaleProposal));
    for (face, old) in doc.network().faces().iter().zip(&original) {
        assert_eq!(face.domain(), old.domain());
    }
    doc.undo().unwrap();
    assert_eq!(doc.network().faces(), original);
}
