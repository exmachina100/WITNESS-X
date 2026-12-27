use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation};
fn solid(min: [f64; 3], max: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(min, max).unwrap()]).unwrap()
}
fn cavity() -> OrthogonalSolid {
    solid([0.0; 3], [3.0; 3])
        .boolean(&solid([1.0; 3], [2.0; 3]), BooleanOp::Difference)
        .unwrap()
}
#[test]
fn compact_exact_redundant_cuts() {
    let a = solid([0.0; 3], [2.0; 3]);
    let b = solid([0.5; 3], [1.5; 3]);
    let union = a.boolean(&b, BooleanOp::Union).unwrap();
    assert!(union.faces().len() > 6);
    assert_eq!(union.compact().unwrap(), a);
}
#[test]
fn compact_empty_and_outer_margin() {
    let a = solid([0.0; 3], [2.0; 3]);
    let b = solid([1.0; 3], [3.0; 3]);
    assert_eq!(
        a.boolean(&a, BooleanOp::Difference)
            .unwrap()
            .compact()
            .unwrap(),
        OrthogonalSolid::from_boxes(&[]).unwrap()
    );
    assert_eq!(
        a.boolean(&b, BooleanOp::Intersection)
            .unwrap()
            .compact()
            .unwrap(),
        solid([1.0; 3], [2.0; 3])
    );
}
#[test]
fn occupied_bounds_exclude_cutter_extent() {
    let a = solid([0.0; 3], [2.0; 3]);
    let b = solid([1.0, -5.0, -5.0], [4.0, 5.0, 5.0]);
    let d = a.boolean(&b, BooleanOp::Difference).unwrap();
    let bounds = d.bounds().unwrap();
    assert_eq!(bounds.min(), [0.0; 3]);
    assert_eq!(bounds.max(), [1.0, 2.0, 2.0]);
    assert!(a
        .boolean(&a, BooleanOp::Difference)
        .unwrap()
        .bounds()
        .is_none());
}
#[test]
fn centroid_offcenter_cavity() {
    let a = solid([10.0, 20.0, 30.0], [14.0, 24.0, 34.0]);
    let b = solid([11.0, 21.0, 31.0], [12.0, 22.0, 32.0]);
    let d = a.boolean(&b, BooleanOp::Difference).unwrap();
    let c = d.centroid_mm().unwrap().unwrap();
    for (i, base) in [10.0, 20.0, 30.0].into_iter().enumerate() {
        assert!((c[i] - (base + 126.5 / 63.0)).abs() <= 1e-12);
    }
    assert!(a
        .boolean(&a, BooleanOp::Difference)
        .unwrap()
        .centroid_mm()
        .unwrap()
        .is_none());
}
#[test]
fn indexed_boundary_deterministic_vertices() {
    let a = solid([0.0; 3], [2.0; 3]);
    let t = a.topology().unwrap();
    assert_eq!(t.vertices.len(), 8);
    assert_eq!(t.faces.len(), 6);
    for (f, q) in t.faces.iter().zip(a.faces()) {
        assert_eq!(f.map(|i| t.vertices[i]), *q.vertices());
    }
    assert_eq!(t, a.topology().unwrap());
}
#[test]
fn oriented_edge_uses_are_paired() {
    let t = solid([0.0; 3], [1.0; 3]).topology().unwrap();
    assert_eq!(t.edges.len(), 12);
    for e in &t.edges {
        assert!(e.vertices[0] < e.vertices[1]);
        assert_ne!(e.faces[0], e.faces[1]);
        for (i, &face) in e.faces.iter().enumerate() {
            let q = t.faces[face];
            let [a, b] = if e.forward[i] {
                e.vertices
            } else {
                [e.vertices[1], e.vertices[0]]
            };
            assert!((0..4).any(|k| q[k] == a && q[(k + 1) % 4] == b));
        }
        assert_ne!(e.forward[0], e.forward[1]);
    }
}
#[test]
fn genus_through_hole_and_cavity() {
    let a = solid([0.0; 3], [3.0; 3]);
    let b = solid([1.0, 1.0, -1.0], [2.0, 2.0, 4.0]);
    let t = a
        .boolean(&b, BooleanOp::Difference)
        .unwrap()
        .topology()
        .unwrap();
    assert_eq!(t.shells.len(), 1);
    assert_eq!(t.shells[0].euler_characteristic, 0);
    assert_eq!(t.shells[0].genus, 1);
    let t = cavity().topology().unwrap();
    assert_eq!(t.shells.len(), 2);
    assert!(t
        .shells
        .iter()
        .all(|s| s.euler_characteristic == 2 && s.genus == 0));
}
#[test]
fn signed_shell_volume_agrees_with_cell_volume() {
    let d = cavity();
    let t = d.topology().unwrap();
    let mut v: Vec<_> = t.shells.iter().map(|s| s.signed_volume_mm3).collect();
    v.sort_by(f64::total_cmp);
    assert_eq!(v, vec![-1.0, 27.0]);
    assert_eq!(v.iter().sum::<f64>(), d.volume_mm3());
}
#[test]
fn native_solid_exchange_exact_roundtrip() {
    for s in [
        cavity(),
        solid([0.0; 3], [2.0; 3]),
        OrthogonalSolid::from_boxes(&[]).unwrap(),
    ] {
        let bytes = s.encode_wxos();
        let decoded = OrthogonalSolid::decode_wxos(&bytes).unwrap();
        assert_eq!(decoded, s);
        assert_eq!(decoded.encode_wxos(), bytes);
        assert_eq!(decoded.topology().unwrap(), s.topology().unwrap());
    }
}
#[test]
fn malformed_exchange_is_rejected() {
    let s = cavity();
    let bytes = s.encode_wxos();
    for i in 0..bytes.len() {
        assert!(OrthogonalSolid::decode_wxos(&bytes[..i]).is_err());
    }
    let mut bad = bytes.clone();
    bad[4] = 99;
    assert!(OrthogonalSolid::decode_wxos(&bad).is_err());
    let mut bad = bytes.clone();
    bad[8] = 255;
    assert!(OrthogonalSolid::decode_wxos(&bad).is_err());
    let mut bad = bytes.clone();
    bad[12..20].copy_from_slice(&f64::NAN.to_le_bytes());
    assert!(OrthogonalSolid::decode_wxos(&bad).is_err());
    let mut bad = bytes.clone();
    *bad.last_mut().unwrap() = 2;
    assert!(OrthogonalSolid::decode_wxos(&bad).is_err());
    let mut bad = bytes.clone();
    bad.push(0);
    assert!(OrthogonalSolid::decode_wxos(&bad).is_err());
    assert_eq!(
        OrthogonalSolid::decode_wxos(&bytes)
            .unwrap()
            .classify([1.5; 3])
            .unwrap(),
        PointLocation::Outside
    );
}

#[test]
fn decoder_rejects_point_contact_nonmanifold_payload() {
    let mut bytes = b"WXOS".to_vec();
    bytes.extend_from_slice(&[1, 1, 1, 0, 3, 3, 3, 0]);
    for _ in 0..3 {
        for x in [0.0_f64, 1.0, 2.0] {
            bytes.extend_from_slice(&x.to_le_bytes());
        }
    }
    bytes.extend_from_slice(&[1, 0, 0, 0, 0, 0, 0, 1]);
    assert!(OrthogonalSolid::decode_wxos(&bytes).is_err());
}
