use witness_x::{
    graph_lens::{
        sew_closed_imprint_component, ClosedImprintDocument, ClosedImprintEdit,
        ClosedImprintRecipe, EmbeddedImprintShell, GraphCircleFootprint, GraphEllipseSpec,
        GraphLensPointLocation, GraphTwoCircleSpec, ImprintClassifyError,
        ImprintProjectionLocation, ImprintRegionRole,
    },
    nurbs::{Axis, Surface},
};
fn multicell_pair(repeat: bool, replacement: Option<f64>, perturb: f64) -> (Surface, Surface) {
    let mut x = vec![-24.; 4];
    x.extend([-9., 0., replacement.unwrap_or(9.)]);
    if repeat {
        x.push(9.);
    }
    x.extend([24.; 4]);
    let y = [vec![-24.; 4], vec![-12., 0., 12.], vec![24.; 4]].concat();
    let nu = x.len() - 4;
    let nv = y.len() - 4;
    let greville = |k: &[f64], i: usize| (k[i + 1] + k[i + 2] + k[i + 3]) / 3.;
    let square = |k: &[f64], i: usize| {
        (k[i + 1] * k[i + 2] + k[i + 1] * k[i + 3] + k[i + 2] * k[i + 3]) / 64.
    };
    let make = |second: bool| {
        let mut p = Vec::new();
        for j in 0..nv {
            for i in 0..nu {
                // Genuine common non-polynomial spline height, including
                // a third-derivative change across original simple knots.
                let base = 0.125 * ((i * 7 + j * 3) % 5) as f64 + 0.0625 * (i * j) as f64;
                let diff = square(&x, i) + square(&y, j) - 10.546875;
                let z = if second {
                    base - diff + if i == 1 && j == 1 { perturb } else { 0. }
                } else {
                    base
                };
                p.push([greville(&x, i), greville(&y, j), z]);
            }
        }
        let u = if second {
            x.iter().map(|t| 100. + 0.5 * t).collect()
        } else {
            x.clone()
        };
        let v = if second {
            y.iter().map(|t| -10. + 0.25 * t).collect()
        } else {
            y.clone()
        };
        Surface::new(
            Axis::new(3, u).unwrap(),
            Axis::new(3, v).unwrap(),
            p,
            vec![1.; nu * nv],
        )
        .unwrap()
    };
    (make(false), make(true))
}
fn ellipse() -> GraphEllipseSpec {
    GraphEllipseSpec {
        center: [0., 0.],
        radii: [15., 15.],
        height_scale_mm: 10.546875,
    }
}
const RADIUS: f64 = 15. / 4.;
const SCALE: f64 = 36. / 16777216.;
fn specification(c: f64) -> GraphTwoCircleSpec {
    GraphTwoCircleSpec {
        circles: [
            GraphCircleFootprint {
                center: [-c, 0.],
                radius_mm: RADIUS,
            },
            GraphCircleFootprint {
                center: [c, 0.],
                radius_mm: RADIUS,
            },
        ],
        height_factor_per_mm3: SCALE,
    }
}
fn axis([a, b]: [f64; 2]) -> Axis {
    Axis::new(4, [vec![a; 5], vec![b; 5]].concat()).unwrap()
}
fn two_circle_pair(center: f64, perturb: f64) -> (Surface, Surface) {
    // Independent explicit power expansion: for symmetric centers,
    // product=(x²+y²+K)² - (2cx)², K=c²-r².
    // Degree-four x² coefficients multiplied by 3, and x⁴ coefficients.
    let square3 = [768., 0., -256., 0., 768.];
    let fourth = [65536., -65536., 65536., -65536., 65536.];
    let k = center * center - RADIUS * RADIUS;
    let make = |second: bool| {
        let mut p = Vec::new();
        for j in 0..5 {
            for i in 0..5 {
                let nine_product = 9. * (fourth[i] + fourth[j])
                    + 2. * square3[i] * square3[j]
                    + 3. * (2. * k - 4. * center * center) * square3[i]
                    + 6. * k * square3[j]
                    + 9. * k * k;
                let diff = nine_product * 4. / 16777216.;
                let base = 0.03125 * (i * j) as f64 + 0.0625 * ((i * 7 + j * 3) % 5) as f64;
                let z = if second {
                    base - diff + if i == 1 && j == 1 { perturb } else { 0. }
                } else {
                    base
                };
                p.push([-16. + 8. * i as f64, -16. + 8. * j as f64, z]);
            }
        }
        let (u, v) = if second {
            (axis([20., 36.]), axis([-8., 0.]))
        } else {
            (axis([-16., 16.]), axis([-16., 16.]))
        };
        Surface::new(u, v, p, vec![1.; 25]).unwrap()
    };
    (make(false), make(true))
}
fn publish(d: &mut ClosedImprintDocument, recipe: ClosedImprintRecipe) {
    let p = d
        .preview(ClosedImprintEdit {
            target: d.selected(),
            recipe,
        })
        .unwrap();
    let g = p.candidate().clone();
    assert!(d.commit(p, &g).unwrap());
}
fn shell(d: &ClosedImprintDocument, i: usize) -> EmbeddedImprintShell {
    let ids = d
        .current()
        .regions
        .values()
        .filter(|r| r.role == ImprintRegionRole::Inside(i))
        .map(|r| r.id)
        .collect::<Vec<_>>();
    sew_closed_imprint_component(d, d.selected(), d.current(), &ids).unwrap()
}
// Independent integer Bernstein reference for C16's genuinely dyadic
// original quartic source poles, at quarter-mm world XY fixtures.
// The original coefficient denominator is 2^30 and each normalized
// Bernstein parameter denominator is 128; exact tensor height denominator
// is therefore 2^86. Compare the rational numerator directly with the
// represented binary64 interval endpoints, not a rounded reference value.
fn exact_quartic_fixture_height(sf: &Surface, p: [f64; 3], height: [f64; 2]) {
    if sf.axes().0.degree() != 4 {
        return;
    }
    let x = (p[0] + 16.) * 4.;
    let y = (p[1] + 16.) * 4.;
    if x.fract() != 0. || y.fract() != 0. {
        return;
    }
    let [x, y] = [x as i128, y as i128];
    let choose = [1i128, 4, 6, 4, 1];
    let weights = |t: i128| {
        std::array::from_fn::<_, 5, _>(|i| {
            choose[i] * t.pow(i as u32) * (128 - t).pow((4 - i) as u32)
        })
    };
    let [u, v] = [weights(x), weights(y)];
    let mut numerator = 0i128;
    for (j, &vj) in v.iter().enumerate() {
        for (i, &ui) in u.iter().enumerate() {
            let z = sf.poles()[j * 5 + i][2] * 2.0_f64.powi(30);
            assert_eq!(z.fract(), 0.);
            numerator += z as i128 * ui * vj;
        }
    }
    let scaled = height.map(|h| h * 2.0_f64.powi(86));
    assert!(scaled.iter().all(|v| v.fract() == 0.));
    assert!(
        scaled[0] as i128 <= numerator && numerator <= scaled[1] as i128,
        "exact dyadic original numerator {numerator}, reported scaled bounds {scaled:?}"
    );
}
fn check(
    s: &EmbeddedImprintShell,
    p: [f64; 3],
    tol: f64,
    expected: GraphLensPointLocation,
    max_width: &mut f64,
) -> witness_x::graph_lens::ImprintProjectionLocation {
    let r = s.classify_point(p, tol).unwrap();
    assert_eq!(r.location, expected, "point {p:?}, report {r:?}");
    for e in [r.lower, r.upper].into_iter().flatten() {
        let f = s
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == e.shell_face_id)
            .unwrap();
        let sf = f.region.surface();
        assert!(s
            .sources()
            .iter()
            .any(|src| src.shell_face_id == e.shell_face_id
                && src.original_face_id == e.original_face_id));
        // Independently evaluate the actual source at the analytical
        // original affine native UV (fixture charts are known).
        let [u0, u1] = sf.axes().0.domain();
        let [v0, v1] = sf.axes().1.domain();
        let n = sf.axes().0.pole_count();
        let m = sf.axes().1.pole_count();
        let x = [sf.poles()[0][0], sf.poles()[n - 1][0]];
        let y = [sf.poles()[0][1], sf.poles()[(m - 1) * n][1]];
        let u = u0 + (u1 - u0) * (p[0] - x[0]) / (x[1] - x[0]);
        let v = v0 + (v1 - v0) * (p[1] - y[0]) / (y[1] - y[0]);
        assert!(e.native_uv[0][0] <= u && u <= e.native_uv[0][1]);
        assert!(e.native_uv[1][0] <= v && v <= e.native_uv[1][1]);
        let z = sf.jet_ordered(u, v, 0).unwrap()[0][0][2];
        // The ordinary floating NURBS evaluator may itself round outside
        // an exactly represented singleton. Preserve that observed
        // discrepancy separately; the exact source proof above verifies
        // dyadic quartic fixture points without this floating ambiguity.
        exact_quartic_fixture_height(sf, p, e.height_mm);
        let roundoff = (e.height_mm[0] - z).max(z - e.height_mm[1]).max(0.);
        assert!(
            roundoff <= 1e-14,
            "ordinary original evaluation {z}, certified interval {:?}, gap {roundoff:e}",
            e.height_mm
        );
        if roundoff > 0. {
            println!("IMPRINT CLASSIFY original float reference rounding {roundoff:e} mm at {p:?} (exact certificate unchanged)");
        }
        *max_width = max_width.max(e.height_mm[1] - e.height_mm[0]);
    }
    r.projection
}
#[test]
fn original_multicell_shell_classification_actual_knot_and_seam_evidence() {
    use GraphLensPointLocation::*;
    use ImprintProjectionLocation as P;
    let (a, b) = multicell_pair(false, None, 0.);
    let original = [a, b];
    let mut d = ClosedImprintDocument::new(original.clone(), [200, 300]).unwrap();
    publish(
        &mut d,
        ClosedImprintRecipe::MulticellEllipse {
            spec: ellipse(),
            tolerance_mm: 1e-6,
        },
    );
    let s = shell(&d, 0);
    let mut width = 0.;
    let mut count = 0;
    let height = |x, y| {
        [
            original[0].jet_ordered(x, y, 0).unwrap()[0][0][2],
            original[1]
                .jet_ordered(100. + 0.5 * x, -10. + 0.25 * y, 0)
                .unwrap()[0][0][2],
        ]
    };
    // Off-grid actual interior graph columns, exact native knots and
    // immediate neighboring floating values.
    for [x, y] in [
        [-8.35, 2.15],
        [0., 0.],
        [-9., -5.],
        [9., 5.],
        [(-9.0_f64).next_down(), 0.],
        [(9.0_f64).next_up(), 0.],
        [0., 12.],
        [0., -12.],
    ] {
        let [lo, hi] = height(x, y);
        assert!(hi > lo);
        for (z, expected) in [
            ((lo + hi) / 2., Inside),
            (lo, Boundary),
            (hi, Boundary),
            (lo - 0.1, Outside),
            (hi + 0.1, Outside),
        ] {
            assert_eq!(check(&s, [x, y, z], 1e-8, expected, &mut width), P::Inside);
            count += 1;
        }
    }
    // Actual exact world ellipse points, not rectangular projection walls.
    for [x, y] in [[15., 0.], [0., -15.], [9., 12.], [-9., -12.]] {
        let [lo, hi] = height(x, y);
        assert!((lo - hi).abs() < 1e-10);
        assert_eq!(
            check(&s, [x, y, (lo + hi) / 2.], 1e-8, Boundary, &mut width),
            P::ExactSeam
        );
        assert_eq!(
            check(&s, [x, y, lo + 0.1], 1e-8, Outside, &mut width),
            P::ExactSeam
        );
        count += 2;
    }
    for [x, y] in [[16., 0.], [12., 12.], [23., 23.], [24.1, 0.]] {
        assert_eq!(check(&s, [x, y, 0.], 1e-8, Outside, &mut width), P::Outside);
        count += 1;
    }
    let [lo, _] = height(2.31, 3.17);
    let r = s.classify_point([2.31, 3.17, lo], 0.).unwrap();
    assert_eq!(r.location, Unresolved);
    // An exact-real point just outside the conic must not be falsely
    // accepted; when cancellation prevents sign proof, report unresolved.
    let x = 9.0_f64.next_up();
    let y = 12.;
    let [lo, hi] = height(x, y);
    let r = s.classify_point([x, y, (lo + hi) / 2.], 1e-8).unwrap();
    assert_eq!(r.projection, P::Unresolved);
    assert_eq!(r.location, Unresolved);
    assert_eq!(
        s.classify_point([f64::NAN, 0., 0.], 1e-8),
        Err(ImprintClassifyError::InvalidInput)
    );
    assert_eq!(
        s.classify_point([0., 0., 0.], 0.02),
        Err(ImprintClassifyError::InvalidInput)
    );
    assert_eq!(
        s.classify_point([0., 0., 0.], -1.),
        Err(ImprintClassifyError::InvalidInput)
    );
    println!("IMPRINT CLASSIFY multicell actual independent classifications {count}, max height bracket width {width:e}, threshold ambiguity {:?}, conic ambiguity {:?}",Unresolved,r.projection);
}
#[test]
fn disjoint_disk_component_and_original_source_sign_classification() {
    use GraphLensPointLocation::*;
    use ImprintProjectionLocation as P;
    let (a, b) = two_circle_pair(8., 0.);
    let original = [a, b];
    let mut d = ClosedImprintDocument::new(original.clone(), [700, 800]).unwrap();
    publish(
        &mut d,
        ClosedImprintRecipe::TwoCircles {
            spec: specification(8.),
            tolerance_mm: 1e-5,
        },
    );
    let shells = [shell(&d, 0), shell(&d, 1)];
    let mut width = 0.;
    let mut count = 0;
    let height = |x, y| {
        [
            original[0].jet_ordered(x, y, 0).unwrap()[0][0][2],
            original[1]
                .jet_ordered(28. + 0.5 * x, -4. + 0.25 * y, 0)
                .unwrap()[0][0][2],
        ]
    };
    for (i, s) in shells.iter().enumerate() {
        let cx = if i == 0 { -8. } else { 8. };
        for [x, y] in [[cx, 0.], [cx + 0.7, 1.1], [cx - 1.2, -0.75]] {
            let [lo, hi] = height(x, y);
            assert!(hi > lo);
            for (z, expected) in [
                ((lo + hi) / 2., Inside),
                (lo, Boundary),
                (hi, Boundary),
                (lo - 0.01, Outside),
                (hi + 0.01, Outside),
            ] {
                assert_eq!(check(s, [x, y, z], 1e-8, expected, &mut width), P::Inside);
                count += 1;
            }
            assert_eq!(
                check(
                    &shells[1 - i],
                    [x, y, (lo + hi) / 2.],
                    1e-8,
                    Outside,
                    &mut width
                ),
                P::Outside
            );
            count += 1;
        }
        let x = cx + RADIUS;
        let y = 0.;
        let [lo, hi] = height(x, y);
        assert_eq!(
            check(s, [x, y, (lo + hi) / 2.], 1e-8, Boundary, &mut width),
            P::ExactSeam
        );
        count += 1;
        assert_eq!(
            check(s, [0., 0., 0.], 1e-8, Outside, &mut width),
            P::Outside
        );
        count += 1;
    }
    // Original reversed operand sign must flip native lower-face identity.
    let (a, b) = multicell_pair(false, None, 0.);
    let mut d = ClosedImprintDocument::new([b, a], [2, 1]).unwrap();
    let spec = GraphEllipseSpec {
        height_scale_mm: -ellipse().height_scale_mm,
        ..ellipse()
    };
    publish(
        &mut d,
        ClosedImprintRecipe::MulticellEllipse {
            spec,
            tolerance_mm: 1e-6,
        },
    );
    let s = shell(&d, 0);
    let lo = d.original_surfaces()[1].jet_ordered(0., 0., 0).unwrap()[0][0][2];
    let hi = d.original_surfaces()[0].jet_ordered(100., -10., 0).unwrap()[0][0][2];
    let p = [0., 0., (lo + hi) / 2.];
    let r = s.classify_point(p, 1e-8).unwrap();
    assert_eq!(r.location, Inside);
    assert_eq!(r.lower.unwrap().original_face_id, 1);
    assert_eq!(r.upper.unwrap().original_face_id, 2);
    count += 1;
    println!("IMPRINT CLASSIFY disjoint and signed source classifications {count}, max height bracket width {width:e}");
}
