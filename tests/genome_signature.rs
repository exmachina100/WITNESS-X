use witness_x::{
    genome::{capture_normal_feature, signature, transplant_normal_feature},
    nurbs::{Axis, Surface},
    Error, Point,
};

fn chart(ax: f64, ay: f64, width: f64, height: f64, domain: [[f64; 2]; 2]) -> Surface {
    let axis = |[a, b]: [f64; 2]| Axis::new(8, [vec![a; 9], vec![b; 9]].concat()).unwrap();
    let square = |i: usize| i as f64 * (i as f64 - 1.0) / 56.0 - i as f64 / 8.0 + 0.25;
    let mut poles = Vec::new();
    for j in 0..9 {
        for i in 0..9 {
            poles.push([
                width * (i as f64 / 8.0 - 0.5),
                height * (j as f64 / 8.0 - 0.5),
                ax * width * width * square(i) + ay * height * height * square(j),
            ]);
        }
    }
    Surface::new(axis(domain[0]), axis(domain[1]), poles, vec![1.0; 81]).unwrap()
}

fn with_poles(s: &Surface, poles: Vec<Point>) -> Surface {
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )
    .unwrap()
}

fn center_edit(s: &Surface, displacement: f64) -> Surface {
    let mut poles = s.poles().to_vec();
    poles[40][2] += displacement;
    with_poles(s, poles)
}

fn jet(s: &Surface, u: f64, v: f64) -> witness_x::Jet {
    let [a, b] = s.axes().0.domain();
    let [c, d] = s.axes().1.domain();
    s.jet(a + (b - a) * u, c + (d - c) * v).unwrap()
}

fn near(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() < tolerance, "{a} vs {b}, tol {tolerance}");
}

#[test]
fn rigid_similarity_and_independent_curvature_signature() {
    let s = chart(0.12, 0.31, 4.0, 3.0, [[-2.0, 6.0], [10.0, 12.0]]);
    let a = signature(&s).unwrap();
    assert_eq!(a, signature(&s).unwrap());
    let center = a.stations[40];
    // Independent Monge-patch analytic center curvatures: z_xx=2ax,z_yy=2ay.
    near(center.principal_per_mm[0], 0.24, 1e-11);
    near(center.principal_per_mm[1], 0.62, 1e-11);
    near(center.gradient_per_mm2, 0.0, 1e-11);
    // Independent analytic mean and Gaussian curvature away from the center.
    for station in &a.stations {
        let [u, v] = station.normalized_uv;
        let zx = 2.0 * 0.12 * 4.0 * (u - 0.5);
        let zy = 2.0 * 0.31 * 3.0 * (v - 0.5);
        let q = 1.0 + zx * zx + zy * zy;
        let mean = ((1.0 + zy * zy) * 0.24 + (1.0 + zx * zx) * 0.62) / (2.0 * q.powf(1.5));
        let gaussian = 0.24 * 0.62 / (q * q);
        let [k, l] = station.principal_per_mm;
        near((k + l) / 2.0, mean, 1e-11);
        near(k * l, gaussian, 1e-11);
    }
    for scale in [1.0, 3.0] {
        let transformed = with_poles(
            &s,
            s.poles()
                .iter()
                .map(|p| [p[2] * scale + 5.0, p[0] * scale - 2.0, p[1] * scale + 8.0])
                .collect(),
        );
        let b = signature(&transformed).unwrap();
        near(b.length_mm, a.length_mm * scale, 1e-11);
        near(
            b.area_estimate_mm2,
            a.area_estimate_mm2 * scale * scale,
            1e-10,
        );
        for (aa, bb) in a.stations.iter().zip(&b.stations) {
            for k in 0..2 {
                near(
                    aa.principal_per_mm[k] / scale,
                    bb.principal_per_mm[k],
                    2e-11,
                );
                near(
                    aa.normalized_principal[k],
                    bb.normalized_principal[k],
                    2e-10,
                );
            }
            near(aa.normalized_gradient, bb.normalized_gradient, 1e-9);
        }
    }
    let plane = chart(0.0, 0.0, 4.0, 3.0, [[0.0, 1.0]; 2]);
    let p = signature(&plane).unwrap();
    near(p.area_estimate_mm2, 12.0, 1e-12);
    assert!(p
        .stations
        .iter()
        .all(|q| q.normalized_principal.iter().all(|v| v.abs() < 1e-11)));
}

#[test]
fn transplant_between_convex_and_saddle_preserves_complete_boundary_jet() {
    let source = chart(0.12, 0.31, 4.0, 3.0, [[0.0, 1.0]; 2]);
    let donor = center_edit(&source, 0.8);
    let destination = chart(-0.08, 0.19, 8.0, 5.0, [[-3.0, 4.0], [1.0, 3.0]]);
    let feature = capture_normal_feature(&source, &donor).unwrap();
    let result =
        transplant_normal_feature(&feature, &destination, 0.3, &[[0.0, 0.38], [1.0, 0.63]])
            .unwrap();
    let d = result.surface;
    let expected_peak = 0.8 * signature(&destination).unwrap().length_mm
        / signature(&source).unwrap().length_mm
        * (70.0_f64 / 256.0).powi(2);
    near(result.peak_displacement_mm, expected_peak, 1e-12);
    let mut max_gap = 0.0_f64;
    for i in 0..=24 {
        let t = i as f64 / 24.0;
        for (u, v) in [(t, 0.0), (t, 1.0), (0.0, t), (1.0, t)] {
            let a = jet(&destination, u, v);
            let b = jet(&d, u, v);
            for (du, row) in a.iter().enumerate() {
                for (dv, p) in row.iter().enumerate().take(4 - du) {
                    for k in 0..3 {
                        max_gap = max_gap.max((p[k] - b[du][dv][k]).abs());
                    }
                }
            }
        }
    }
    assert!(max_gap < 1e-10);
    // Independent entire normalized shape: scalar tensor-product bubble, exact x/y preserved.
    for j in 1..16 {
        for i in 1..16 {
            let u = i as f64 / 16.0;
            let v = j as f64 / 16.0;
            let bubble = |t: f64| (4.0 * t * (1.0 - t)).powi(4);
            let a = jet(&destination, u, v)[0][0];
            let b = jet(&d, u, v)[0][0];
            near(a[0], b[0], 1e-12);
            near(a[1], b[1], 1e-12);
            near(b[2] - a[2], expected_peak * bubble(u) * bubble(v), 1e-12);
        }
    }
    assert!(result.normal_lower_bound > 0.0);
    // Native curvature signature actually changed.
    let before = signature(&destination).unwrap();
    let after = signature(&d).unwrap();
    assert!(
        before.stations[40].normalized_principal[0] * after.stations[40].normalized_principal[0]
            > 0.0
    );
    assert!(
        (before.stations[40].normalized_principal[0] - after.stations[40].normalized_principal[0])
            .abs()
            > 0.01
    );
    println!(
        "Genome actual peak {expected_peak:.12e} mm, boundary jets {max_gap:.3e}, rank {:.6e}",
        result.normal_lower_bound
    );
}

#[test]
fn incompatible_transfer_and_singular_inputs_refuse_without_mutation() {
    let s = chart(0.12, 0.31, 4.0, 3.0, [[0.0, 1.0]; 2]);
    let changed = center_edit(&s, 0.8);
    let feature = capture_normal_feature(&s, &changed).unwrap();
    let copy = s.clone();
    assert_eq!(
        transplant_normal_feature(&feature, &s, 0.001, &[]).unwrap_err(),
        Error::ConstraintViolation
    );
    assert_eq!(
        transplant_normal_feature(&feature, &s, 1.0, &[[0.2, 0.9]]).unwrap_err(),
        Error::ConstraintViolation
    );
    assert_eq!(s, copy);
    let mut poles = changed.poles().to_vec();
    poles[39][2] += 0.01;
    assert!(capture_normal_feature(&s, &with_poles(&changed, poles)).is_err());
    let mut poles = s.poles().to_vec();
    poles[40][0] += 0.2;
    assert!(capture_normal_feature(&s, &with_poles(&s, poles)).is_err());
    let collapsed = with_poles(&s, vec![[1.0, 2.0, 3.0]; 81]);
    assert!(signature(&collapsed).is_err());
    assert!(transplant_normal_feature(&feature, &collapsed, 1.0, &[]).is_err());
    assert!(transplant_normal_feature(&feature, &s, f64::NAN, &[]).is_err());
}

#[test]
fn signed_transfer_rotates_with_destination_and_nonadmitted_weights_refuse() {
    let donor = chart(0.04, 0.09, 4.0, 3.0, [[0.0, 1.0]; 2]);
    let f = capture_normal_feature(&donor, &center_edit(&donor, -0.4)).unwrap();
    assert!(f.normalized_amplitude() < 0.0);
    let dest = chart(-0.07, 0.13, 6.0, 3.5, [[-4.0, 3.0], [5.0, 10.0]]);
    let rotate = |p: Point| [p[2] + 9.0, p[0] - 3.0, p[1] + 5.0];
    let rotated = with_poles(&dest, dest.poles().iter().map(|&p| rotate(p)).collect());
    let planar = transplant_normal_feature(&f, &dest, 1.0, &[]).unwrap();
    let actual = transplant_normal_feature(&f, &rotated, 1.0, &[]).unwrap();
    assert_eq!(actual.normal_pairs, 5184);
    for j in 0..9 {
        for i in 0..9 {
            let u = i as f64 / 8.0;
            let v = j as f64 / 8.0;
            let a = rotate(jet(&planar.surface, u, v)[0][0]);
            let b = jet(&actual.surface, u, v)[0][0];
            for k in 0..3 {
                near(a[k], b[k], 1e-11);
            }
        }
    }
    let mut weights = vec![1.0; 81];
    weights[40] = 0.8;
    let rational = Surface::new(
        dest.axes().0.clone(),
        dest.axes().1.clone(),
        dest.poles().to_vec(),
        weights,
    )
    .unwrap();
    assert!(signature(&rational).is_ok());
    assert_eq!(
        transplant_normal_feature(&f, &rational, 1.0, &[]).unwrap_err(),
        Error::InvalidInput
    );
}
