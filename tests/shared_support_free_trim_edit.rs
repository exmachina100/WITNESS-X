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
        gap <= 1e-8,
        "legacy independent support copies separated by {gap:.15e} mm"
    );
}
