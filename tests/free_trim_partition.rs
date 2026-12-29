use witness_x::{
    nurbs::{Axis, Surface},
    trim::{
        partition_free_region_by_closed_pcurves, partition_free_region_by_open_pcurves,
        FreeTrimPartition, FreeTrimPartitionError, FreeTrimRegion, PartitionSide, TrimArcOrigin,
        TrimBoundaryPoint, TrimLocation, UvCurve,
    },
};
fn bezier(p: usize, domain: [f64; 2]) -> Axis {
    Axis::new(p, [vec![domain[0]; p + 1], vec![domain[1]; p + 1]].concat()).unwrap()
}
fn curve(a: [f64; 2], m: [f64; 2], b: [f64; 2], w: f64, domain: [f64; 2]) -> UvCurve {
    UvCurve::new(bezier(2, domain), vec![a, m, b], vec![1., w, 1.]).unwrap()
}
fn curved_ring(
    vertices: [[f64; 2]; 4],
    controls: [[f64; 2]; 4],
    weights: [f64; 4],
) -> Vec<UvCurve> {
    let domains = [[2., 6.], [-4., 2.], [10., 14.], [1., 11.]];
    (0..4)
        .map(|i| {
            curve(
                vertices[i],
                controls[i],
                vertices[(i + 1) % 4],
                weights[i],
                domains[i],
            )
        })
        .collect()
}
fn hole(center: [f64; 2], r: f64) -> Vec<UvCurve> {
    let [x, y] = center;
    curved_ring(
        [[x - r, y], [x, y - r], [x + r, y], [x, y + r]],
        [
            [x - r, y - r],
            [x + r, y - r],
            [x + r, y + r],
            [x - r, y + r],
        ],
        [0.75; 4],
    )
}
fn source() -> FreeTrimRegion {
    let mut poles = vec![];
    for (j, y) in [0., 5., 10.].into_iter().enumerate() {
        for (i, x) in [0., 5., 10.].into_iter().enumerate() {
            poles.push([x, y, 0.04 * x + 0.07 * y + 0.22 * ((i * j) % 3) as f64]);
        }
    }
    let s = Surface::new(
        bezier(2, [0., 10.]),
        bezier(2, [0., 10.]),
        poles,
        vec![1., 0.8, 1.2, 0.9, 1.1, 0.7, 1., 0.8, 1.3],
    )
    .unwrap();
    let outer = curved_ring(
        [[1., 1.], [9., 2.], [8., 9.], [0.8, 8.]],
        [[4.5, 0.5], [9.5, 5.5], [4.5, 9.5], [0.4, 4.8]],
        [0.8, 0.65, 0.75, 0.9],
    );
    FreeTrimRegion::new(s, outer, vec![hole([2.4, 4.4], 0.55), hole([7., 5.7], 0.6)]).unwrap()
}
fn endpoint(source: &FreeTrimRegion, arc: usize, t: f64) -> [f64; 2] {
    *source.loops()[0][arc]
        .split_bezier(t)
        .unwrap()
        .0
        .poles()
        .last()
        .unwrap()
}
fn open_path(source: &FreeTrimRegion) -> (Vec<UvCurve>, [TrimBoundaryPoint; 2]) {
    let picks = [
        TrimBoundaryPoint {
            arc_index: 0,
            native_parameter: 4.,
        },
        TrimBoundaryPoint {
            arc_index: 2,
            native_parameter: 12.5,
        },
    ];
    let a = endpoint(source, 0, 4.);
    let b = endpoint(source, 2, 12.5);
    let m = [4.8, 5.];
    let path = vec![
        curve(a, [5.6, 3.4], m, 0.7, [-5., -2.]),
        curve(m, [4.4, 7.2], b, 0.6, [7., 12.]),
    ];
    (path, picks)
}
fn check_partition(source: &FreeTrimRegion, cut: &[UvCurve], p: &FreeTrimPartition) {
    let mut max_gap = 0.0_f64;
    let mut max_derivative = 0.0_f64;
    let mut count = 0;
    let mut original_uses = vec![];
    let mut cutter_uses = vec![];
    for side in [PartitionSide::First, PartitionSide::Second] {
        let child = p.child(side);
        assert_eq!(child.region().surface(), source.surface());
        for (i, ring) in child.region().loops().iter().enumerate() {
            for (j, arc) in ring.iter().enumerate() {
                assert_eq!(
                    arc.poles().last(),
                    ring[(j + 1) % ring.len()].poles().first()
                );
                let provenance = child
                    .arc_uses()
                    .iter()
                    .find(|q| q.target.loop_index == i && q.target.segment_index == j)
                    .unwrap();
                let original = match provenance.origin {
                    TrimArcOrigin::Original(s) => {
                        original_uses.push((s, provenance.source_span));
                        &source.loops()[s.loop_index][s.segment_index]
                    }
                    TrimArcOrigin::Cutter { segment_index } => {
                        cutter_uses.push((segment_index, provenance.reversed));
                        &cut[segment_index]
                    }
                };
                let domain = arc.axis().domain();
                assert_eq!(domain, provenance.source_span);
                for k in 0..=32 {
                    let f = k as f64 / 32.;
                    let t = domain[0] + (domain[1] - domain[0]) * f;
                    let u = domain[0]
                        + (domain[1] - domain[0]) * if provenance.reversed { 1. - f } else { f };
                    let a = arc.lifted_jet(source.surface(), t).unwrap();
                    let b = original.lifted_jet(source.surface(), u).unwrap();
                    let sign = if provenance.reversed { -1. } else { 1. };
                    for d in 0..3 {
                        max_gap = max_gap.max((a[0][d] - b[0][d]).abs());
                        max_derivative = max_derivative.max((a[1][d] - sign * b[1][d]).abs());
                    }
                    count += 1;
                }
            }
        }
    }
    for (i, ring) in source.loops().iter().enumerate() {
        for (j, arc) in ring.iter().enumerate() {
            let mut uses = original_uses
                .iter()
                .filter(|(s, _)| s.loop_index == i && s.segment_index == j)
                .map(|(_, r)| *r)
                .collect::<Vec<_>>();
            uses.sort_by(|a, b| a[0].total_cmp(&b[0]));
            assert!(!uses.is_empty());
            assert_eq!(
                [uses.first().unwrap()[0], uses.last().unwrap()[1]],
                arc.axis().domain()
            );
            assert!(uses.windows(2).all(|w| w[0][1] == w[1][0]));
            if i > 0 {
                assert_eq!(uses.len(), 1);
            }
        }
    }
    for i in 0..cut.len() {
        assert_eq!(cutter_uses.iter().filter(|x| x.0 == i && x.1).count(), 1);
        assert_eq!(cutter_uses.iter().filter(|x| x.0 == i && !x.1).count(), 1);
    }
    assert!(
        max_gap <= 1e-8 && max_derivative <= 1e-7,
        "gap {max_gap} derivative {max_derivative}"
    );
    let mut classified = 0;
    let mut inside_samples = 0;
    let (u, v) = source.surface().axes();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    for i in 0..31 {
        for j in 0..31 {
            let uv = [
                u0 + (i as f64 + 0.33) * (u1 - u0) / 31.,
                v0 + (j as f64 + 0.41) * (v1 - v0) / 31.,
            ];
            let a = source.classify(uv).unwrap();
            let b = p.child(PartitionSide::First).region().classify(uv).unwrap();
            let c = p
                .child(PartitionSide::Second)
                .region()
                .classify(uv)
                .unwrap();
            if [a, b, c].contains(&TrimLocation::Boundary) {
                continue;
            }
            assert_eq!(
                usize::from(b == TrimLocation::Inside) + usize::from(c == TrimLocation::Inside),
                usize::from(a == TrimLocation::Inside),
                "uv {uv:?}, {a:?} {b:?} {c:?}"
            );
            classified += 1;
            inside_samples += usize::from(a == TrimLocation::Inside);
        }
    }
    assert!(inside_samples > 0);
    println!("actual original curved partition: {count} independent original XYZ/jet stations, max gap {max_gap:.12e} mm, derivative {max_derivative:.12e}, {classified} exclusive UV ownership classifications");
}
#[test]
fn actual_open_rational_cut_splits_general_outer_and_assigns_two_holes() {
    let source = source();
    let before = source.clone();
    let (path, picks) = open_path(&source);
    let p = partition_free_region_by_open_pcurves(&source, &path, picks).unwrap();
    check_partition(&source, &path, &p);
    let owners = p.hole_ownership();
    assert_eq!(owners.len(), 2);
    assert_ne!(owners[0].side, owners[1].side);
    assert_eq!(owners[0].source_ring, 1);
    assert_eq!(owners[1].source_ring, 2);
    assert_eq!(p.revalidate(&source).unwrap(), p);
    assert_eq!(source, before);
}
#[test]
fn reversed_multisegment_cutter_preserves_original_uses_and_swaps_child_ownership() {
    let source = source();
    let (path, picks) = open_path(&source);
    let p = partition_free_region_by_open_pcurves(&source, &path, picks).unwrap();
    let rev = path
        .iter()
        .rev()
        .map(|c| c.reversed_bezier().unwrap())
        .collect::<Vec<_>>();
    let q = partition_free_region_by_open_pcurves(&source, &rev, [picks[1], picks[0]]).unwrap();
    check_partition(&source, &rev, &q);
    for h in p.hole_ownership() {
        let other = q
            .hole_ownership()
            .iter()
            .find(|x| x.source_ring == h.source_ring)
            .unwrap();
        assert_ne!(other.side, h.side);
    }
}
#[test]
fn actual_closed_rational_retrim_assigns_nested_original_hole_and_preserves_other() {
    let source = source();
    let cutter = curved_ring(
        [[1.45, 3.], [3.6, 3.1], [3.7, 5.8], [1.4, 5.6]],
        [[2.5, 2.9], [3.9, 4.5], [2.5, 5.9], [1.3, 4.4]],
        [0.8, 0.7, 0.85, 0.9],
    );
    let p = partition_free_region_by_closed_pcurves(&source, &cutter).unwrap();
    check_partition(&source, &cutter, &p);
    assert_eq!(p.hole_ownership()[0].side, PartitionSide::First);
    assert_eq!(p.hole_ownership()[1].side, PartitionSide::Second);
    assert_eq!(p.child(PartitionSide::First).region().loops().len(), 2);
    assert_eq!(p.child(PartitionSide::Second).region().loops().len(), 3);
}
#[test]
fn original_endpoint_mismatch_and_invalid_source_location_do_not_snap() {
    let source = source();
    let (mut path, mut picks) = open_path(&source);
    let mut poles = path[0].poles().to_vec();
    poles[0][0] += 1e-10;
    path[0] = UvCurve::new(path[0].axis().clone(), poles, path[0].weights().to_vec()).unwrap();
    assert!(matches!(
        partition_free_region_by_open_pcurves(&source, &path, picks),
        Err(FreeTrimPartitionError::EndpointMismatch { .. })
    ));
    picks[0].native_parameter = -100.;
    assert!(matches!(
        partition_free_region_by_open_pcurves(&source, &path, picks),
        Err(FreeTrimPartitionError::InvalidEndpoint { .. })
    ));
}
#[test]
fn cutter_crossing_existing_hole_or_self_overlap_refuses_atomically() {
    let source = source();
    let before = source.clone();
    let (_, picks) = open_path(&source);
    let a = endpoint(&source, 0, 4.);
    let b = endpoint(&source, 2, 12.5);
    let hit = [2.4, 4.4];
    let path = vec![
        curve(a, [3.5, 2.4], hit, 0.8, [0., 1.]),
        curve(hit, [2.9, 6.6], b, 0.7, [1., 2.]),
    ];
    assert!(partition_free_region_by_open_pcurves(&source, &path, picks).is_err());
    let bad = vec![
        curve(a, [4., 3.], [4.5, 6.], 0.8, [0., 1.]),
        curve([4.5, 6.], [5.2, 4.], [3.5, 2.5], 0.8, [1., 2.]),
        curve([3.5, 2.5], [4.1, 7.4], b, 0.8, [2., 3.]),
    ];
    assert!(partition_free_region_by_open_pcurves(&source, &bad, picks).is_err());
    assert_eq!(source, before);
}
#[test]
fn closed_cut_in_original_hole_or_crossing_it_and_stale_source_refuse() {
    let source = source();
    assert!(partition_free_region_by_closed_pcurves(&source, &hole([2.4, 4.4], 0.2)).is_err());
    assert!(partition_free_region_by_closed_pcurves(&source, &hole([2.9, 4.4], 0.6)).is_err());
    let (path, picks) = open_path(&source);
    let p = partition_free_region_by_open_pcurves(&source, &path, picks).unwrap();
    let s = source.surface();
    let mut poles = s.poles().to_vec();
    poles[0][2] += 0.1;
    let changed = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )
    .unwrap();
    let stale = FreeTrimRegion::new(
        changed,
        source.loops()[0].clone(),
        source.loops()[1..].to_vec(),
    )
    .unwrap();
    assert!(matches!(
        p.revalidate(&stale),
        Err(FreeTrimPartitionError::StaleSource)
    ));
}

#[test]
fn actual_paired_curved_intersection_handoff_on_two_existing_reversed_native_charts() {
    use witness_x::{
        intersection::{PairedPcurveSegment, PcurveError, PcurveEvidence},
        trim::{partition_paired_free_regions_by_open_pcurves, PairedFreeTrimPartitionError},
    };
    let make = |b: bool| {
        let (u, v) = if b {
            (bezier(2, [10., 18.]), bezier(1, [-4., 4.]))
        } else {
            (bezier(2, [0., 8.]), bezier(1, [0., 8.]))
        };
        let mut poles = Vec::new();
        for y in [0., 8.] {
            let xs = if b { [8., 4., 0.] } else { [0., 4., 8.] };
            for (i, x) in xs.into_iter().enumerate() {
                // Original B: z=y-2-x^2/16 with reversed native x.
                let z = if b {
                    y - 2. - if i == 0 { 4. } else { 0. }
                } else {
                    0.
                };
                poles.push([x, y, z]);
            }
        }
        let s = Surface::new(u, v, poles, vec![1.; 6]).unwrap();
        let verts = if b {
            [[11., -4.], [17., -4.], [17., 4.], [11., 4.]]
        } else {
            [[1., 0.], [7., 0.], [7., 8.], [1., 8.]]
        };
        let outer = (0..4)
            .map(|i| {
                UvCurve::new(
                    bezier(1, [0., 8.]),
                    vec![verts[i], verts[(i + 1) % 4]],
                    vec![1.; 2],
                )
                .unwrap()
            })
            .collect();
        let holes = if b {
            vec![hole([15.5, 1.5], 0.3), hole([12., -1.8], 0.25)]
        } else {
            vec![hole([2.5, 5.5], 0.3), hole([6., 2.2], 0.25)]
        };
        FreeTrimRegion::new(s, outer, holes).unwrap()
    };
    let a = make(false);
    let b = make(true);
    // Exact curved intersection lies on original A z=0 and B
    // z=y-2-x^2/16=0, native x directions are opposite.
    let ca = curve([1., 2.0625], [4., 2.4375], [7., 5.0625], 1., [-2., 4.]);
    let cb = curve([17., -1.9375], [14., -1.5625], [11., 1.0625], 1., [-2., 4.]);
    let picks_a = [
        TrimBoundaryPoint {
            arc_index: 3,
            native_parameter: 5.9375,
        },
        TrimBoundaryPoint {
            arc_index: 1,
            native_parameter: 5.0625,
        },
    ];
    let picks_b = [
        TrimBoundaryPoint {
            arc_index: 1,
            native_parameter: 2.0625,
        },
        TrimBoundaryPoint {
            arc_index: 3,
            native_parameter: 2.9375,
        },
    ];
    // Incoming evidence deliberately stale; the actual supports must be
    // certified again rather than trusting these numbers.
    let old = PcurveEvidence {
        lift_gap_bound_mm: 0.,
        max_sample_gap_mm: 0.,
        denominator_lower_bound: 0.,
        floating_margin_mm: 0.,
        stations: 0,
    };
    let seg = PairedPcurveSegment {
        a: ca.clone(),
        b: cb.clone(),
        evidence: old,
    };
    let partition = partition_paired_free_regions_by_open_pcurves(
        &a,
        &b,
        std::slice::from_ref(&seg),
        picks_a,
        picks_b,
        1e-8,
    )
    .unwrap();
    assert_ne!(partition.evidence()[0], old);
    assert!(partition.evidence()[0].lift_gap_bound_mm <= 1e-8);
    check_partition(&a, &[ca], partition.a());
    check_partition(&b, &[cb], partition.b());
    assert_eq!(partition.revalidate(&a, &b).unwrap(), partition);
    let mut moved = seg;
    let mut bad = moved.b.poles().to_vec();
    bad[1][1] += 0.01;
    moved.b = UvCurve::new(moved.b.axis().clone(), bad, moved.b.weights().to_vec()).unwrap();
    assert!(matches!(
        partition_paired_free_regions_by_open_pcurves(&a, &b, &[moved], picks_a, picks_b, 1e-8),
        Err(PairedFreeTrimPartitionError::Pcurve {
            source: PcurveError::Tolerance { .. },
            ..
        })
    ));
    println!(
        "paired current original supports: whole lift bound {:.12e} mm, sampled gap {:.12e} mm",
        partition.evidence()[0].lift_gap_bound_mm,
        partition.evidence()[0].max_sample_gap_mm
    );
}
