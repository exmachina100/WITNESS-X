use witness_x::exchange::{decode, encode, ExchangeError};
use witness_x::nurbs::{Axis, Surface};

fn fixture() -> Surface {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 3.5, 5.0, 5.0, 5.0]).unwrap();
    let v = Axis::new(1, vec![-1.0, -1.0, 3.0, 3.0]).unwrap();
    let poles = [0.0, 100.0]
        .into_iter()
        .flat_map(|y| {
            [
                [0.0, y, 0.0],
                [10.0, y, 5.0],
                [20.0, y, 8.0],
                [30.0, y, 0.0],
            ]
        })
        .collect();
    Surface::new(u, v, poles, vec![1.0, 0.7, 0.5, 1.0, 1.0, 0.8, 0.6, 1.0]).unwrap()
}

#[test]
fn exact_round_trip_preserves_native_domains_and_derivatives() {
    let original = fixture();
    let bytes = encode(&original);
    let recovered = decode(&bytes).unwrap();
    assert_eq!(original, recovered);
    assert_eq!(encode(&recovered), bytes);
    assert_eq!(recovered.axes().0.domain(), [2.0, 5.0]);
    assert_eq!(recovered.axes().1.domain(), [-1.0, 3.0]);
    for u in [2.0, 2.7, 3.5, 4.1, 5.0] {
        for v in [-1.0, 0.0, 3.0] {
            assert_eq!(original.jet(u, v), recovered.jet(u, v));
        }
    }
}

#[test]
fn header_and_payload_are_canonical() {
    let data = encode(&fixture());
    assert_eq!(
        &data[..16],
        b"WXNS\x01\x01\x01\x00\x02\x01\x04\x00\x02\x00\x00\x00"
    );
    assert_eq!(data.len(), 16 + 8 * (7 + 4 + 8 * 4));
    assert_eq!(&data[16..24], &2.0_f64.to_le_bytes());
    assert_eq!(&data[104..112], &0.0_f64.to_le_bytes());
}

#[test]
fn refuses_truncated_trailing_and_unsupported_records() {
    let bytes = encode(&fixture());
    for i in 0..bytes.len() {
        assert!(decode(&bytes[..i]).is_err());
    }
    let mut b = bytes.clone();
    b.push(0);
    assert_eq!(decode(&b), Err(ExchangeError::Malformed));
    for index in [4, 5, 6, 7, 14, 15] {
        let mut b = bytes.clone();
        b[index] = 99;
        assert_eq!(decode(&b), Err(ExchangeError::Unsupported));
    }
    let mut b = bytes.clone();
    b[0] = b'Z';
    assert_eq!(decode(&b), Err(ExchangeError::Malformed));
    let mut b = bytes;
    b[10..12].copy_from_slice(&u16::MAX.to_le_bytes());
    assert_eq!(decode(&b), Err(ExchangeError::Malformed));
}

#[test]
fn rejects_invalid_numeric_geometry_and_noncanonical_weights() {
    let data = encode(&fixture());
    let mut b = data.clone();
    b[16..24].copy_from_slice(&f64::NAN.to_le_bytes());
    assert!(decode(&b).is_err());
    let mut b = data.clone();
    b[104..112].copy_from_slice(&f64::INFINITY.to_le_bytes());
    assert!(decode(&b).is_err());
    let mut b = data.clone();
    b[128..136].copy_from_slice(&0.0_f64.to_le_bytes());
    assert!(decode(&b).is_err());
    let mut b = data;
    b[128..136].copy_from_slice(&2.0_f64.to_le_bytes());
    assert!(decode(&b).is_err());
}

#[test]
fn known_bilinear_record_decodes_without_using_encoder() {
    let mut b = b"WXNS\x01\x01\x01\x00\x01\x01\x02\x00\x02\x00\x00\x00".to_vec();
    for n in [0.0_f64, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0] {
        b.extend_from_slice(&n.to_le_bytes());
    }
    for p in [
        [0.0_f64, 0.0, 0.0, 1.0],
        [2.0, 0.0, 0.0, 1.0],
        [0.0, 3.0, 0.0, 1.0],
        [2.0, 3.0, 0.0, 1.0],
    ] {
        for n in p {
            b.extend_from_slice(&n.to_le_bytes());
        }
    }
    let s = decode(&b).unwrap();
    let j = s.jet(0.25, 0.5).unwrap();
    assert_eq!(j[0][0], [0.5, 1.5, 0.0]);
    assert_eq!(j[1][0], [2.0, 0.0, 0.0]);
    assert_eq!(j[0][1], [0.0, 3.0, 0.0]);
}
