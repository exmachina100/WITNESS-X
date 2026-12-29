use witness_x::{
    intersection::{
        trace_regular_open_surface_pair, BoundarySide, RegularOpenTraceOptions, TraceAxis,
    },
    nurbs::{Axis, Surface},
    trim::{
        partition_paired_free_regions_by_open_pcurves, FreeTrimRegion, PartitionSide,
        TrimBoundaryPoint, TrimLocation, UvCurve,
    },
};

fn axis() -> Axis {
    Axis::new(1, vec![0., 0., 1., 1.]).unwrap()
}

fn rectangle(surface: Surface) -> FreeTrimRegion {
    let v = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let loops = (0..4)
        .map(|i| UvCurve::new(axis(), vec![v[i], v[(i + 1) % 4]], vec![1.; 2]).unwrap())
        .collect();
    FreeTrimRegion::new(surface, loops, vec![]).unwrap()
}

#[test]
fn actual_automatic_intersection_output_retrims_both_current_original_regions() {
    let a = rectangle(
        Surface::new(
            axis(),
            axis(),
            vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
            vec![1.; 4],
        )
        .unwrap(),
    );
    let b = rectangle(
        Surface::new(
            axis(),
            axis(),
            vec![[0., 0.5, -1.], [1., 0.5, -1.], [0., 0.5, 1.], [1., 0.5, 1.]],
            vec![1.; 4],
        )
        .unwrap(),
    );
    let branch = trace_regular_open_surface_pair(
        a.surface(),
        b.surface(),
        [0.5, 0.5, 0.5, 0.5],
        RegularOpenTraceOptions::default(),
    )
    .unwrap();
    let pick = |axis| {
        [&branch.start, &branch.end].map(|e| {
            let contact = e.contacts.iter().find(|c| c.axis == axis).unwrap();
            TrimBoundaryPoint {
                arc_index: if contact.side == BoundarySide::Lower {
                    3
                } else {
                    1
                },
                native_parameter: 0.5,
            }
        })
    };
    // Feed the actual automatic solver's native paired pcurve output,
    // not a manually reconstructed or snapped curve.
    let partition = partition_paired_free_regions_by_open_pcurves(
        &a,
        &b,
        &branch.segments,
        pick(TraceAxis::AU),
        pick(TraceAxis::BU),
        1e-7,
    )
    .unwrap();
    assert_eq!(partition.revalidate(&a, &b).unwrap(), partition);
    for (p, source) in [(partition.a(), &a), (partition.b(), &b)] {
        for side in [PartitionSide::First, PartitionSide::Second] {
            assert_eq!(p.child(side).region().surface(), source.surface());
        }
        // Independent point ownership in the two complementary regions,
        // avoiding the actual common intersection edge.
        for uv in [[0.25, 0.25], [0.75, 0.25], [0.25, 0.75], [0.75, 0.75]] {
            let inside = [PartitionSide::First, PartitionSide::Second]
                .iter()
                .filter(|side| {
                    p.child(**side).region().classify(uv).unwrap() == TrimLocation::Inside
                })
                .count();
            assert_eq!(inside, 1);
        }
    }
    assert!(partition
        .evidence()
        .iter()
        .all(|e| e.lift_gap_bound_mm <= 1e-7));
}
