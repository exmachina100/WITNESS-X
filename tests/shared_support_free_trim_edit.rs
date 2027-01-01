#[path = "support/c07_free_trim_fixture.rs"]
mod fixture;
use witness_x::{
    network::Edit,
    trim::{partition_free_region_by_open_pcurves, FreeTrimDocument, PartitionSide},
};

#[test]
fn actual_two_legacy_sibling_copies_do_not_keep_a_shared_support() {
    let original = fixture::source();
    let (cut, picks) = fixture::open_path(&original);
    let partition = partition_free_region_by_open_pcurves(&original, &cut, picks).unwrap();
    let mut first = FreeTrimDocument::new(
        partition.child(PartitionSide::First).region().clone(),
        [0., 0., 1.],
    )
    .unwrap();
    let second = FreeTrimDocument::new(
        partition.child(PartitionSide::Second).region().clone(),
        [0., 0., 1.],
    )
    .unwrap();
    let mut p = original.surface().poles()[4];
    p[2] += 0.3;
    let proposal = first
        .preview(&[Edit::Pole {
            patch: 0,
            u: 1,
            v: 1,
            target: p,
        }])
        .unwrap();
    first.commit(proposal).unwrap();
    let uv = [4.8, 5.];
    let a = first.region().surface().jet(uv[0], uv[1]).unwrap();
    let b = second.region().surface().jet(uv[0], uv[1]).unwrap();
    let gap = (a[0][0][2] - b[0][0][2]).abs();
    println!("actual legacy sibling source divergence at shared cutter: {gap:.15e} mm");
    assert!(
        gap > 1e-8,
        "legacy divergence should remain demonstrated, gap {gap:.15e} mm"
    );
}

use witness_x::trim::{
    partition_free_region_by_closed_pcurves, FreeTrimPartition, FreeTrimRegion,
    SharedFreeTrimDocument, SharedFreeTrimEdit, SharedFreeTrimError, SharedRegionId,
    SharedSupportId, TrimArcOrigin, TrimLocation,
};
const SUPPORT: SharedSupportId = SharedSupportId(701);
const IDS: [SharedRegionId; 2] = [SharedRegionId(705), SharedRegionId(709)];

fn partition(source: &FreeTrimRegion, closed: bool) -> FreeTrimPartition {
    if closed {
        partition_free_region_by_closed_pcurves(source, &fixture::closed_path()).unwrap()
    } else {
        let (cut, picks) = fixture::open_path(source);
        partition_free_region_by_open_pcurves(source, &cut, picks).unwrap()
    }
}
fn document(closed: bool) -> SharedFreeTrimDocument {
    let source = fixture::source();
    let p = partition(&source, closed);
    SharedFreeTrimDocument::new(SUPPORT, IDS, source, p, [0., 0., 1.], &[[0, 0], [2, 2]]).unwrap()
}
fn edit(doc: &SharedFreeTrimDocument) -> SharedFreeTrimEdit {
    let mut target = doc.support().poles()[4];
    target[2] += 0.3;
    SharedFreeTrimEdit::SupportPole {
        support: SUPPORT,
        u: 1,
        v: 1,
        target,
    }
}

#[test]
fn actual_open_and_closed_original_partitions_share_one_atomic_edited_net() {
    for closed in [false, true] {
        let mut doc = document(closed);
        let original = doc.support().clone();
        let p = doc.preview(&[edit(&doc)]).unwrap();
        assert_eq!(doc.support(), &original);
        assert_eq!(
            p.regions()[0].region().surface(),
            p.regions()[1].region().surface()
        );
        assert_eq!(p.support().poles()[0], original.poles()[0]);
        assert_eq!(p.support().poles()[8], original.poles()[8]);
        assert_eq!(p.support().axes(), original.axes());
        assert_eq!(p.support().weights(), original.weights());
        assert!(p.max_edit_residual_mm() <= 1e-8);
        let mut gap = 0_f64;
        let mut jet_gap = 0_f64;
        let mut count = 0;
        for (i, side) in [PartitionSide::First, PartitionSide::Second]
            .into_iter()
            .enumerate()
        {
            let original_child = doc.original_partition().child(side);
            let view = &p.regions()[i];
            assert_eq!(view.support_id(), SUPPORT);
            assert_eq!(view.id(), IDS[i]);
            assert_eq!(view.side(), side);
            assert_eq!(view.region().loops(), original_child.region().loops());
            assert_eq!(view.arc_uses(), original_child.arc_uses());
            for arc in view.arc_uses() {
                if let TrimArcOrigin::Cutter { segment_index } = arc.origin {
                    let a = &view.region().loops()[arc.target.loop_index][arc.target.segment_index];
                    let other = p.regions()[1 - i]
                        .arc_uses()
                        .iter()
                        .find(|x| x.origin == TrimArcOrigin::Cutter { segment_index })
                        .unwrap();
                    assert_ne!(arc.reversed, other.reversed);
                    assert_eq!(arc.source_span, other.source_span);
                    let b = &p.regions()[1 - i].region().loops()[other.target.loop_index]
                        [other.target.segment_index];
                    let [lo, hi] = arc.source_span;
                    for k in 0..=32 {
                        let f = k as f64 / 32.;
                        let x = a
                            .lifted_jet(view.region().surface(), lo + (hi - lo) * f)
                            .unwrap();
                        let y = b
                            .lifted_jet(p.support(), lo + (hi - lo) * (1. - f))
                            .unwrap();
                        for d in 0..3 {
                            gap = gap.max((x[0][d] - y[0][d]).abs());
                            jet_gap = jet_gap.max((x[1][d] + y[1][d]).abs());
                        }
                        count += 1;
                    }
                }
            }
        }
        assert!(gap <= 1e-8 && jet_gap <= 1e-7);
        let mut membership = 0;
        for i in 0..31 {
            for j in 0..31 {
                let uv = [(i as f64 + 0.33) * 10. / 31., (j as f64 + 0.41) * 10. / 31.];
                let source = doc.original_source().classify(uv).unwrap();
                let a = p.regions()[0].region().classify(uv).unwrap();
                let b = p.regions()[1].region().classify(uv).unwrap();
                if [source, a, b].contains(&TrimLocation::Boundary) {
                    continue;
                }
                assert_eq!(
                    usize::from(source == TrimLocation::Inside),
                    usize::from(a == TrimLocation::Inside) + usize::from(b == TrimLocation::Inside)
                );
                membership += 1;
            }
        }
        assert!(membership > 900);
        let changed = p.support().clone();
        assert_ne!(changed, original);
        let stale = doc.preview(&[edit(&doc)]).unwrap();
        doc.commit(p).unwrap();
        assert_eq!(doc.support(), &changed);
        assert!(matches!(
            doc.commit(stale),
            Err(SharedFreeTrimError::StaleProposal)
        ));
        assert_eq!(
            doc.region(IDS[0]).unwrap().region().surface(),
            doc.region(IDS[1]).unwrap().region().surface()
        );
        doc.undo().unwrap();
        assert_eq!(doc.support(), &original);
        doc.redo().unwrap();
        assert_eq!(doc.support(), &changed);
        assert_eq!(doc.revision(), 3);
        println!("closed={closed}: {count} shared seam stations; gap {gap:.15e} mm derivative {jet_gap:.15e}; {membership} exclusive ownership classifications");
    }
}

#[test]
fn region_point_admission_and_atomic_refusals() {
    let mut doc = document(false);
    let before = doc.support().clone();
    let uv = [7., 3.];
    let i = IDS
        .iter()
        .position(|&r| {
            doc.region(r).unwrap().region().classify(uv).unwrap() == TrimLocation::Inside
        })
        .unwrap();
    let mut target = doc.support().jet(uv[0], uv[1]).unwrap()[0][0];
    target[2] += 0.02;
    let good = SharedFreeTrimEdit::RegionPoint {
        region: IDS[i],
        uv,
        target,
    };
    let other = SharedFreeTrimEdit::RegionPoint {
        region: IDS[1 - i],
        uv,
        target,
    };
    assert!(matches!(
        doc.preview(&[other]),
        Err(SharedFreeTrimError::OutsideRegion { .. })
    ));
    for id in IDS {
        for uv in [[2.4, 4.4], [7., 5.7], [-1., 1.]] {
            assert!(matches!(
                doc.preview(&[SharedFreeTrimEdit::RegionPoint {
                    region: id,
                    uv,
                    target
                }]),
                Err(SharedFreeTrimError::OutsideRegion { .. })
            ));
        }
    }
    assert!(matches!(
        doc.preview(&[SharedFreeTrimEdit::RegionPoint {
            region: SharedRegionId(1),
            uv,
            target
        }]),
        Err(SharedFreeTrimError::UnknownRegion(_))
    ));
    assert!(matches!(
        doc.preview(&[SharedFreeTrimEdit::SupportPole {
            support: SharedSupportId(1),
            u: 1,
            v: 1,
            target
        }]),
        Err(SharedFreeTrimError::UnknownSupport(_))
    ));
    assert!(matches!(
        doc.preview(&[SharedFreeTrimEdit::SupportPole {
            support: SUPPORT,
            u: 0,
            v: 0,
            target
        }]),
        Err(SharedFreeTrimError::ProtectedPole { .. })
    ));
    let fold = SharedFreeTrimEdit::SupportPole {
        support: SUPPORT,
        u: 1,
        v: 1,
        target: [-100., -100., 0.],
    };
    assert!(doc.preview(&[fold]).is_err());
    let conflict = SharedFreeTrimEdit::RegionPoint {
        region: IDS[i],
        uv,
        target: [target[0], target[1], target[2] + 1.],
    };
    assert!(doc.preview(&[good, conflict]).is_err());
    assert!(doc.preview(&vec![good; 4096]).is_err());
    assert!(doc.preview(&[]).is_err());
    let p = doc.preview(&[good]).unwrap();
    let q = p.support().jet(uv[0], uv[1]).unwrap()[0][0];
    assert!(q.iter().zip(target).all(|(a, b)| (a - b).abs() <= 1e-8));
    let foreign = document(false).preview(&[good]).unwrap();
    assert!(matches!(
        doc.commit(foreign),
        Err(SharedFreeTrimError::StaleProposal)
    ));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.support(), &before);
    doc.commit(p).unwrap();
    doc.undo().unwrap();
    let p = doc.preview(&[edit(&doc)]).unwrap();
    doc.commit(p).unwrap();
    assert!(matches!(doc.redo(), Err(SharedFreeTrimError::NoRedo)));
}

#[test]
fn original_partition_identity_is_not_inferred_from_equal_labels() {
    let source = fixture::source();
    let partition = partition(&source, false);
    assert!(matches!(
        SharedFreeTrimDocument::new(
            SUPPORT,
            [IDS[0], IDS[0]],
            source.clone(),
            partition.clone(),
            [0., 0., 1.],
            &[]
        ),
        Err(SharedFreeTrimError::InvalidIdentity)
    ));
    let changed = witness_x::nurbs::Surface::new(
        source.surface().axes().0.clone(),
        source.surface().axes().1.clone(),
        source
            .surface()
            .poles()
            .iter()
            .map(|&[x, y, z]| [x, y, z + 0.1])
            .collect(),
        source.surface().weights().to_vec(),
    )
    .unwrap();
    let foreign = FreeTrimRegion::new(
        changed,
        source.loops()[0].clone(),
        source.loops()[1..].to_vec(),
    )
    .unwrap();
    assert!(matches!(
        SharedFreeTrimDocument::new(SUPPORT, IDS, foreign, partition.clone(), [0., 0., 1.], &[]),
        Err(SharedFreeTrimError::InvalidPartition(_))
    ));
    assert!(matches!(
        SharedFreeTrimDocument::new(
            SUPPORT,
            IDS,
            source,
            partition,
            [0., 0., 1.],
            &[[0, 0], [0, 0]]
        ),
        Err(SharedFreeTrimError::InvalidInput)
    ));
}
