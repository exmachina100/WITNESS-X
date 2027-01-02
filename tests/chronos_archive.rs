use witness_x::{
    chronos::{ChronosArchiveError, ChronosDocument, ChronosError, IntentChange, IntentHandle},
    network::{Edge, EdgeRef, Edit, Seam},
    nurbs::{Axis, Surface},
};

fn fixture() -> (Vec<Surface>, Vec<Seam>, Vec<IntentHandle>, Vec<Edit>) {
    let axis = Axis::new(3, vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.]).unwrap();
    let mut surfaces = Vec::new();
    for patch in 0..2 {
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for j in 0..axis.pole_count() {
            for i in 0..axis.pole_count() {
                let x = axis.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.;
                let y = axis.knots()[j + 1..=j + 3].iter().sum::<f64>() / 3.;
                points.push([50. * (patch as f64 + x), 60. * y, 0.]);
                weights.push([1., 0.9, 0.6, 0.8, 1.][j]);
            }
        }
        surfaces.push(Surface::new(axis.clone(), axis.clone(), points, weights).unwrap());
    }
    let seams = vec![Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: false,
        order: 2,
        widths: [50., 50.],
    }];
    let handles = vec![
        IntentHandle {
            id: 10,
            patch: 0,
            uv: [1., 0.3],
        },
        IntentHandle {
            id: 20,
            patch: 1,
            uv: [0., 0.7],
        },
        IntentHandle {
            id: 30,
            patch: 1,
            uv: [0., 0.3],
        }, // equivalent seam position across a distinct source chart
    ];
    let mut protected = Vec::new();
    for (p, s) in surfaces.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        for v in 0..nv {
            for u in 0..nu {
                if v == 0 || v == nv - 1 || (p == 0 && u == 0) || (p == 1 && u == nu - 1) {
                    protected.push(Edit::Pole {
                        patch: p,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    (surfaces, seams, handles, protected)
}
fn doc() -> ChronosDocument {
    let (s, seams, handles, protected) = fixture();
    ChronosDocument::new(s, seams, handles, protected, vec![[0., 0., 1.]; 2]).unwrap()
}
fn change(d: &ChronosDocument, id: u64, z: f64) -> IntentChange {
    let mut p = d.original_handle_position(id).unwrap();
    p[2] += z;
    IntentChange {
        id,
        target: Some(p),
    }
}

fn checksum(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf29ce484222325, |h, b| {
        (h ^ u64::from(*b)).wrapping_mul(0x100000001b3)
    })
}
fn resign(bytes: &mut [u8]) {
    let n = bytes.len() - 8;
    let hash = checksum(&bytes[..n]);
    bytes[n..].copy_from_slice(&hash.to_le_bytes());
}
fn archive_fixture() -> (ChronosDocument, u64, u64, u64) {
    let mut d = doc();
    d.fork("left", "trunk").unwrap();
    d.fork("right", "trunk").unwrap();
    let l = d
        .commit(d.preview_edit("left", &[change(&d, 10, 3.)]).unwrap())
        .unwrap();
    let r = d
        .commit(d.preview_edit("right", &[change(&d, 20, -2.)]).unwrap())
        .unwrap();
    let m = d.commit(d.preview_merge("left", "right").unwrap()).unwrap();
    d.rollback("left", l).unwrap();
    (d, l, r, m)
}
fn point_distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}
#[test]
fn archive_replays_rational_branch_merge_rollback_and_preserves_future_revision() {
    let (mut d, l, r, m) = archive_fixture();
    let archive = d.export_archive_v1().unwrap();
    assert_eq!(archive, d.export_archive_v1().unwrap());
    assert_eq!(&archive[..8], b"WXCHRON\0");
    assert_eq!(u32::from_le_bytes(archive[8..12].try_into().unwrap()), 1);
    assert_eq!(
        u64::from_le_bytes(archive[12..20].try_into().unwrap()) as usize,
        archive.len() - 28
    );
    assert_eq!(
        checksum(&archive[..archive.len() - 8]),
        u64::from_le_bytes(archive[archive.len() - 8..].try_into().unwrap())
    );
    let stale = d.preview_edit("left", &[change(&d, 20, -2.)]).unwrap();
    let mut imported = ChronosDocument::import_archive_v1(&archive).unwrap();
    assert_eq!(imported.export_archive_v1().unwrap(), archive);
    assert_eq!(imported.head("trunk").unwrap(), 0);
    assert_eq!(imported.head("left").unwrap(), l);
    assert_eq!(imported.head("right").unwrap(), r);
    assert_eq!(imported.revision_parents(m).unwrap(), [l, r]);
    assert_eq!(imported.commit(stale), Err(ChronosError::StaleProposal));
    for i in 0..=m {
        let a = d.revision_surfaces(i).unwrap();
        let b = imported.revision_surfaces(i).unwrap();
        assert_eq!(a, b);
        for (x, y) in a.iter().zip(b) {
            assert_eq!(
                x.poles()
                    .iter()
                    .flatten()
                    .map(|x| x.to_bits())
                    .collect::<Vec<_>>(),
                y.poles()
                    .iter()
                    .flatten()
                    .map(|x| x.to_bits())
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                x.weights().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                y.weights().iter().map(|x| x.to_bits()).collect::<Vec<_>>()
            );
        }
    }
    let original = imported.revision_surfaces(0).unwrap();
    let merged = imported.revision_surfaces(m).unwrap();
    let mut peak_seam = 0.0_f64;
    let mut protected_move = 0.0_f64;
    for (p, s) in merged.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        for v in 0..nv {
            for u in 0..nu {
                if v == 0 || v == nv - 1 || (p == 0 && u == 0) || (p == 1 && u == nu - 1) {
                    protected_move = protected_move.max(point_distance(
                        s.poles()[v * nu + u],
                        original[p].poles()[v * nu + u],
                    ));
                }
            }
        }
    }
    for k in 0..=50 {
        let t = k as f64 / 50.;
        let a = merged[0].jet_ordered(1., t, 2).unwrap();
        let b = merged[1].jet_ordered(0., t, 2).unwrap();
        for i in 0..=2 {
            for j in 0..=2 - i {
                peak_seam = peak_seam.max(point_distance(a[i][j], b[i][j]) / 50f64.powi(i as i32));
            }
        }
    }
    assert!(protected_move <= 1e-8);
    assert!(peak_seam <= 1e-7);
    for (id, p, uv, delta) in [(10, 0, [1., 0.3], 3.), (20, 1, [0., 0.7], -2.)] {
        let mut target = d.original_handle_position(id).unwrap();
        target[2] += delta;
        let actual = merged[p].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        assert!(point_distance(target, actual) <= 1e-8);
    }
    println!("chronos archive len={} retained merge={} protected pole movement={protected_move:e} 51 independent seam max={peak_seam:e}",archive.len(),m);
    if let Ok(path) = std::env::var("WX_CHRONOS_ARCHIVE_EVIDENCE") {
        std::fs::write(path, &archive).unwrap();
    }
    let next_a = d.commit(d.preview_merge("left", "right").unwrap()).unwrap();
    let next_b = imported
        .commit(imported.preview_merge("left", "right").unwrap())
        .unwrap();
    assert_eq!(next_a, m + 1);
    assert_eq!(next_a, next_b);
    assert_eq!(
        d.export_archive_v1().unwrap(),
        imported.export_archive_v1().unwrap()
    );
}
#[test]
fn malformed_archive_and_forged_valid_checksum_fail_atomically() {
    let (d, _, _, _) = archive_fixture();
    let bytes = d.export_archive_v1().unwrap();
    assert!(matches!(
        ChronosDocument::import_archive_v1(&bytes[..bytes.len() - 1]),
        Err(ChronosArchiveError::Malformed)
    ));
    let mut corrupt = bytes.clone();
    corrupt[30] ^= 1;
    assert!(matches!(
        ChronosDocument::import_archive_v1(&corrupt),
        Err(ChronosArchiveError::Integrity)
    ));
    let mut wrong_version = bytes.clone();
    wrong_version[8..12].copy_from_slice(&2u32.to_le_bytes());
    resign(&mut wrong_version);
    assert!(matches!(
        ChronosDocument::import_archive_v1(&wrong_version),
        Err(ChronosArchiveError::UnsupportedVersion)
    ));
    let mut wrong_len = bytes.clone();
    wrong_len[12..20].copy_from_slice(&u64::MAX.to_le_bytes());
    resign(&mut wrong_len);
    assert!(ChronosDocument::import_archive_v1(&wrong_len).is_err());
    let mut over_count = bytes.clone();
    over_count[20..24].copy_from_slice(&u32::MAX.to_le_bytes());
    resign(&mut over_count);
    assert!(ChronosDocument::import_archive_v1(&over_count).is_err());
    let mut trailing = bytes.clone();
    trailing.insert(trailing.len() - 8, 0);
    let plen = (trailing.len() - 28) as u64;
    trailing[12..20].copy_from_slice(&plen.to_le_bytes());
    resign(&mut trailing);
    assert!(ChronosDocument::import_archive_v1(&trailing).is_err());
    let oversized = vec![0; 32 * 1024 * 1024 + 1];
    assert!(ChronosDocument::import_archive_v1(&oversized).is_err());
    assert_eq!(d.export_archive_v1().unwrap(), bytes);
}
