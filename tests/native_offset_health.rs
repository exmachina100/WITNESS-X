use witness_x::{
    differential::{
        analyze,
        offset_health::{
            audit_surface_offset_health, OffsetHealthAudit, OffsetHealthError, OffsetHealthRefusal,
            OffsetHealthSpec, OffsetHealthState,
        },
        offset_sample,
    },
    nurbs::{Axis, Surface},
    Error, Point,
};

fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn norm(p: Point) -> f64 {
    dot(p, p).sqrt()
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn contains(uv: [[f64; 2]; 2], p: [f64; 2]) -> bool {
    (0..2).all(|i| uv[i][0] <= p[i] && p[i] <= uv[i][1])
}
fn area(uv: [[f64; 2]; 2]) -> f64 {
    (uv[0][1] - uv[0][0]) * (uv[1][1] - uv[1][0])
}
fn cover_area(a: &OffsetHealthAudit) {
    let all = a.certified.iter().map(|c| area(c.uv)).sum::<f64>()
        + a.unresolved.iter().map(|c| area(c.uv)).sum::<f64>();
    assert!((all - area(a.uv)).abs() <= 1e-10 * area(a.uv).max(1.));
}
fn spec(d: f64) -> OffsetHealthSpec {
    OffsetHealthSpec {
        distance_mm: d,
        uv: None,
        max_boxes: 16_384,
        max_depth: 20,
    }
}
fn cylinder() -> Surface {
    // True original two-span 180 degree rational cylinder surface.
    // Distinct positive weights are preserved, native domains deliberately
    // non-normalized, and the repeated original interior knot is retained.
    let r = 4.;
    let q = [[r, 0.], [r, r], [0., r], [-r, r], [-r, 0.]];
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for z in [1., 6.] {
        for (j, p) in q.into_iter().enumerate() {
            // Arbitrary rigid translation cannot alter the differential.
            poles.push([13. + p[0], -7. + p[1], z]);
            weights.push(if j % 2 == 0 { 1. } else { 0.5_f64.sqrt() });
        }
    }
    Surface::new(
        Axis::new(2, vec![-3., -3., -3., 1., 1., 5., 5., 5.]).unwrap(),
        Axis::new(1, vec![2., 2., 6., 6.]).unwrap(),
        poles,
        weights,
    )
    .unwrap()
}
fn paraboloid() -> Surface {
    let mut poles = Vec::new();
    for j in 0..=2 {
        for i in 0..=2 {
            // Exact Bernstein controls for z = 0.08 x² + 0.05 y²,
            // x=2s, y=3t, both native directions non-unit.
            poles.push([
                i as f64,
                1.5 * j as f64,
                if i == 2 { 0.32 } else { 0. } + if j == 2 { 0.45 } else { 0. },
            ]);
        }
    }
    Surface::new(
        Axis::new(2, vec![-2., -2., -2., 2., 2., 2.]).unwrap(),
        Axis::new(2, vec![5., 5., 5., 7., 7., 7.]).unwrap(),
        poles,
        vec![1.; 9],
    )
    .unwrap()
}
fn check_native_grid(s: &Surface, a: &OffsetHealthAudit, nu: usize, nv: usize) -> (f64, f64) {
    assert_eq!(
        a.state,
        OffsetHealthState::CertifiedCells,
        "unresolved {} checked {}",
        a.unresolved.len(),
        a.checked_boxes
    );
    assert!(a.unresolved.is_empty() && a.witness.is_none());
    cover_area(a);
    let mut min_area = f64::INFINITY;
    let mut max_curvature = 0.0_f64;
    let mut max_jet_evaluator_excursion = 0.0_f64;
    for iv in 0..nv {
        for iu in 0..nu {
            // Off-grid samples strictly inside cells (avoid derivative-side
            // ambiguity at repeated native knots).
            let uv = [
                a.uv[0][0] + (a.uv[0][1] - a.uv[0][0]) * (iu as f64 + 0.267) / nu as f64,
                a.uv[1][0] + (a.uv[1][1] - a.uv[1][0]) * (iv as f64 + 0.493) / nv as f64,
            ];
            let proof = a.certified.iter().find(|c| contains(c.uv, uv)).unwrap();
            let jet = s.jet(uv[0], uv[1]).unwrap();
            // Independently evaluate every original first/second native jet
            // component and check its containing leaf's outward enclosure,
            // allowing only floating evaluator roundoff at the station.
            for (bounds, actual) in [
                (proof.source_jets.du, jet[1][0]),
                (proof.source_jets.dv, jet[0][1]),
                (proof.source_jets.duu, jet[2][0]),
                (proof.source_jets.duv, jet[1][1]),
                (proof.source_jets.dvv, jet[0][2]),
            ] {
                for ([lo, hi], actual) in bounds.into_iter().zip(actual) {
                    let excursion = (lo - actual).max(actual - hi).max(0.);
                    max_jet_evaluator_excursion = max_jet_evaluator_excursion.max(excursion);
                    assert!(excursion <= 1e-10);
                }
            }
            let d = analyze(&jet).unwrap();
            let off = offset_sample(&jet, a.distance_mm).unwrap();
            let actual_area = norm(cross(jet[1][0], jet[0][1]));
            let e = dot(jet[1][0], jet[1][0]);
            let g = dot(jet[0][1], jet[0][1]);
            let f = dot(jet[1][0], jet[0][1]);
            let lambda_max = 0.5 * (e + g + ((e - g) * (e - g) + 4. * f * f).sqrt());
            let sigma_max = lambda_max.sqrt();
            let sigma_min = actual_area / sigma_max;
            let actual_condition = sigma_max / sigma_min;
            let actual_sine = actual_area / (e * g).sqrt();
            let factor = d
                .principal
                .map(|k| 1. - a.distance_mm * k)
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            let offset_area = norm(cross(off.du, off.dv));
            assert!(proof.source_area_lower <= actual_area + 1e-10);
            assert!(proof.source_sigma_lower <= sigma_min + 1e-10);
            assert!(proof.source_sigma_upper + 1e-10 >= sigma_max);
            assert!(proof.source_condition_upper + 1e-10 >= actual_condition);
            assert!(proof.source_normal_sine_lower <= actual_sine + 1e-10);
            for k in d.principal {
                assert!(proof.principal_bounds_per_mm[0] - 1e-10 <= k);
                assert!(proof.principal_bounds_per_mm[1] + 1e-10 >= k);
                max_curvature = max_curvature.max(k.abs());
            }
            assert!(proof.focal_factor_lower <= factor + 1e-10 && proof.focal_factor_lower > 1e-10);
            assert!(proof.offset_area_lower <= offset_area + 1e-10);
            min_area = min_area.min(actual_area);
        }
    }
    eprintln!("original native stored-interval vs numerical evaluator maximum first/second jet component excursion {:.6e}", max_jet_evaluator_excursion);
    (min_area, max_curvature)
}
fn min_factor(a: &OffsetHealthAudit) -> f64 {
    a.certified
        .iter()
        .map(|c| c.focal_factor_lower)
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn rational_multispan_native_curved_offsets_signed_focal_bounds_and_actual_jets() {
    let s = cylinder();
    let snapshot = s.clone();
    let inward = audit_surface_offset_health(&s, spec(-1.)).unwrap();
    let outward = audit_surface_offset_health(&s, spec(8.)).unwrap();
    assert_eq!(s, snapshot);
    for a in [&inward, &outward] {
        assert_eq!(a.original_cells, 2);
        assert_eq!(a.interior_knot_continuity, [Some(0), None]);
        assert!(a
            .certified
            .iter()
            .all(|c| c.uv[0][1] <= 1. || c.uv[0][0] >= 1.));
        let (min_area, curvature) = check_native_grid(&s, a, 21, 13);
        assert!((curvature - 0.25).abs() < 1e-10);
        let min_area_bound = a
            .certified
            .iter()
            .map(|c| c.source_area_lower)
            .fold(f64::INFINITY, f64::min);
        let max_condition_bound = a
            .certified
            .iter()
            .map(|c| c.source_condition_upper)
            .fold(0.0_f64, f64::max);
        eprintln!(
            "native original 2-span rational cylinder signed offset {:.2} mm: {} checked boxes {} certified leaves, 273 original differential+offset stations, min actual native area {:.6e}, whole leaf lower {:.6e}, condition upper {:.6e}, curvature {:.6e}/mm, minimum whole focal factor {:.6e}",
            a.distance_mm, a.checked_boxes, a.certified.len(), min_area, min_area_bound, max_condition_bound, curvature, min_factor(a)
        );
    }
    // Offset beyond focal radius on the inward side is refused by the
    // unchanged original native pointwise offset operator.
    let unsafe_offset = audit_surface_offset_health(&s, spec(-5.)).unwrap();
    assert_eq!(unsafe_offset.state, OffsetHealthState::WitnessRejected);
    let witness = unsafe_offset.witness.unwrap();
    assert_eq!(witness.error, Error::ConstraintViolation);
    let principal = witness.principal_per_mm.unwrap();
    assert!(principal.iter().any(|k| (k + 0.25).abs() < 1e-10));
    assert!(offset_sample(&s.jet(witness.uv[0], witness.uv[1]).unwrap(), -5.).is_err());
    cover_area(&unsafe_offset);
}

#[test]
fn polynomial_curved_face_and_restricted_native_rectangle_certify_local_conditioning() {
    let s = paraboloid();
    let snapshot = s.clone();
    let a = audit_surface_offset_health(
        &s,
        OffsetHealthSpec {
            distance_mm: 0.8,
            uv: Some([[-1.7, 1.1], [5.2, 6.8]]),
            ..spec(0.8)
        },
    )
    .unwrap();
    assert_eq!(s, snapshot);
    assert_eq!(a.original_cells, 1);
    assert_eq!(a.interior_knot_continuity, [None, None]);
    let (min_area, max_curvature) = check_native_grid(&s, &a, 17, 11);
    assert!(max_curvature > 0.05);
    eprintln!("native original polynomial paraboloid restricted UV: {} certified leaves; 187 original differential+offset checks, min actual area {:.6e}, max curvature {:.6e}/mm, whole focal lower {:.6e}", a.certified.len(), min_area, max_curvature, min_factor(&a));
}

#[test]
fn singular_original_interior_witness_unresolved_depth_and_budget_never_pass() {
    let make_fold = |a: f64| {
        // x=(u-a)^2, y=v, z=0; singular exactly at u=a.
        let q = [a * a, a * a - a, (1. - a) * (1. - a)];
        let mut poles = Vec::new();
        for v in [0., 1.] {
            for x in q {
                poles.push([x, v, 0.]);
            }
        }
        Surface::new(
            Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
            poles,
            vec![1.; 6],
        )
        .unwrap()
    };
    let fold = make_fold(0.25);
    let unresolved = audit_surface_offset_health(
        &fold,
        OffsetHealthSpec {
            max_depth: 0,
            ..spec(0.)
        },
    )
    .unwrap();
    assert_eq!(unresolved.state, OffsetHealthState::Unresolved);
    assert!(unresolved.witness.is_none() && unresolved.certified.is_empty());
    assert_eq!(
        unresolved.unresolved[0].reason,
        OffsetHealthRefusal::DepthLimit
    );
    cover_area(&unresolved);

    let rejected = audit_surface_offset_health(&make_fold(0.5), spec(0.1)).unwrap();
    assert_eq!(rejected.state, OffsetHealthState::WitnessRejected);
    let w = rejected.witness.unwrap();
    assert_eq!(w.uv, [0.5, 0.5]);
    assert_eq!(w.error, Error::Singular);
    cover_area(&rejected);

    let limited = audit_surface_offset_health(
        &cylinder(),
        OffsetHealthSpec {
            max_boxes: 1,
            ..spec(0.)
        },
    )
    .unwrap();
    assert_eq!(limited.state, OffsetHealthState::BudgetExhausted);
    assert_eq!(limited.checked_boxes, 1);
    assert!(limited
        .unresolved
        .iter()
        .any(|b| b.reason == OffsetHealthRefusal::Budget));
    cover_area(&limited);
    assert_eq!(
        audit_surface_offset_health(
            &cylinder(),
            OffsetHealthSpec {
                uv: Some([[-4., 5.], [2., 6.]]),
                ..spec(0.)
            }
        ),
        Err(OffsetHealthError::InvalidSpec)
    );
}

#[test]
fn actual_nonseparable_rational_bivariate_multispan_original_jets() {
    // Two native knot cells per axis; independent positive U/V-varying
    // weights (not a product separable chart) and a genuinely bent 3D net.
    let mut poles = Vec::new();
    for y in [0., 1., 3., 4.] {
        for x in [0., 1.25, 3.75, 5.] {
            poles.push([
                17. + x,
                -9. + y,
                3. + 0.02 * x * x + 0.01 * y * y + 0.015 * x * y,
            ]);
        }
    }
    let s = Surface::new(
        Axis::new(2, vec![-2., -2., -2., 0.5, 3., 3., 3.]).unwrap(),
        Axis::new(2, vec![4., 4., 4., 6., 8., 8., 8.]).unwrap(),
        poles,
        vec![
            1., 0.95, 1.1, 0.9, 1.05, 1.08, 0.94, 1., 0.96, 1.12, 1.02, 0.97, 1.09, 0.98, 1.06,
            1.03,
        ],
    )
    .unwrap();
    let original = s.clone();
    let a = audit_surface_offset_health(
        &s,
        OffsetHealthSpec {
            uv: Some([[-1.8, 2.8], [4.1, 7.9]]),
            distance_mm: 0.3,
            ..spec(0.3)
        },
    )
    .unwrap();
    assert_eq!(s, original);
    assert_eq!(a.original_cells, 4);
    assert_eq!(a.interior_knot_continuity, [Some(1), Some(1)]);
    assert!(a.certified.iter().all(
        |c| (c.uv[0][1] <= 0.5 || c.uv[0][0] >= 0.5) && (c.uv[1][1] <= 6. || c.uv[1][0] >= 6.)
    ));
    let (min_area, max_curvature) = check_native_grid(&s, &a, 23, 19);
    assert!(max_curvature > 0.01);
    eprintln!("actual nonseparable rational 4-cell original surface restricted UV: {} checked, {} certified leaves, 437 original first/second jet and offset stations, min actual area {:.6e}, max curvature {:.6e}/mm, global minimum local-cell focal lower {:.6e}", a.checked_boxes, a.certified.len(), min_area, max_curvature, min_factor(&a));
}
