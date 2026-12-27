use witness_x::differential::infer_local_map;
use witness_x::{Error, Jet};

fn fixture() -> (Jet, Jet) {
    // Independently differentiated polynomial composition:
    // B(u,v)=(u,v,u^2+uv+v^2+u^3).
    // u=2x+y+x^2+xy, v=-x+3y+y^2+x^3, at (0,0).
    let mut b = [[[0.0; 3]; 4]; 4];
    b[1][0] = [1.0, 0.0, 0.0];
    b[0][1] = [0.0, 1.0, 0.0];
    b[2][0] = [0.0, 0.0, 2.0];
    b[1][1] = [0.0, 0.0, 1.0];
    b[0][2] = [0.0, 0.0, 2.0];
    b[3][0] = [0.0, 0.0, 6.0];
    let mut a = [[[0.0; 3]; 4]; 4];
    a[1][0] = [2.0, -1.0, 0.0];
    a[0][1] = [1.0, 3.0, 0.0];
    a[2][0] = [2.0, 0.0, 6.0];
    a[1][1] = [1.0, 0.0, 3.0];
    a[0][2] = [0.0, 2.0, 26.0];
    a[3][0] = [0.0, 6.0, 66.0];
    a[2][1] = [0.0, 0.0, 40.0];
    a[1][2] = [0.0, 0.0, 22.0];
    a[0][3] = [0.0, 0.0, 48.0];
    (a, b)
}

#[test]
fn recover_general_sheared_nonlinear_map_through_third_order() {
    let (a, b) = fixture();
    let map = infer_local_map(&a, &b, 3).unwrap();
    for (i, row) in a.iter().enumerate() {
        for (j, point) in row.iter().enumerate().take(4 - i) {
            for (k, expected) in point.iter().enumerate().take(2) {
                assert!((map.derivatives[i][j][k] - expected).abs() < 1e-10);
            }
        }
    }
    assert!((map.determinant - 7.0).abs() < 1e-10);
    assert!(map.max_residual <= 1e-8);
    let mut reversed = a;
    for (i, row) in reversed.iter_mut().enumerate() {
        for (j, p) in row.iter_mut().enumerate().take(4 - i) {
            *p = a[j][i];
        }
    }
    let map = infer_local_map(&reversed, &b, 3).unwrap();
    assert!((map.determinant + 7.0).abs() < 1e-10);
}

#[test]
fn distinguish_geometric_order_and_reject_nonregular_or_gapped_jets() {
    let (mut a, b) = fixture();
    a[2][1][2] += 0.01;
    assert!(infer_local_map(&a, &b, 2).is_ok());
    assert_eq!(infer_local_map(&a, &b, 3), Err(Error::ConstraintViolation));
    a[2][0][2] += 0.01;
    assert!(infer_local_map(&a, &b, 1).is_ok());
    assert_eq!(infer_local_map(&a, &b, 2), Err(Error::ConstraintViolation));
    a[0][0][0] += 0.01;
    assert_eq!(infer_local_map(&a, &b, 1), Err(Error::ConstraintViolation));
    let (mut a, b) = fixture();
    a[0][1] = a[1][0];
    assert!(infer_local_map(&a, &b, 1).is_err());
    let (a, b) = fixture();
    assert_eq!(infer_local_map(&a, &b, 0), Err(Error::InvalidInput));
    assert_eq!(infer_local_map(&a, &b, 4), Err(Error::InvalidInput));
}
