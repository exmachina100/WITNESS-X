use witness_x::{
    nurbs::{Axis, Surface},
    photon::{
        audit_light_paths, certify_light_segment, evaluate_light_bar, CameraStrokeRequest,
        CameraStrokeSample, LightBar, LightPathError, LightPathVisibility,
        NativeTrimmedPhotonPanel, PinholeCalibration, PinholeCamera,
    },
    trim::{FreeTrimRegion, UvCurve},
};

fn axis(d: usize) -> Axis {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(axis(1), vec![a, b], vec![1.; 2]).unwrap()
}
fn outer() -> Vec<UvCurve> {
    let q = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    (0..4).map(|i| line(q[i], q[(i + 1) % 4])).collect()
}
fn circle(approximate: bool) -> Vec<UvCurve> {
    let p = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
    let q = |v: [f64; 2]| [0.5 + 0.25 * v[0], 0.5 + 0.25 * v[1]];
    (0..4)
        .map(|i| {
            let a = p[i];
            let b = p[(i + 1) % 4];
            UvCurve::new(
                axis(2),
                vec![q(a), q([a[0] + b[0], a[1] + b[1]]), q(b)],
                if approximate {
                    vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.]
                } else {
                    vec![0.5, 0.5, 1.]
                },
            )
            .unwrap()
        })
        .collect()
}
fn plate(
    id: &str,
    x: [f64; 2],
    y: [f64; 2],
    z: f64,
    aperture: Option<bool>,
) -> NativeTrimmedPhotonPanel {
    let points = vec![
        [x[0], y[0], z],
        [x[1], y[0], z],
        [x[0], y[1], z],
        [x[1], y[1], z],
    ];
    let s = Surface::new(axis(1), axis(1), points, vec![1.; 4]).unwrap();
    NativeTrimmedPhotonPanel {
        source_id: id.into(),
        region: FreeTrimRegion::new(s, outer(), aperture.map(circle).into_iter().collect())
            .unwrap(),
    }
}
fn mirror(z: f64) -> NativeTrimmedPhotonPanel {
    plate("mirror", [-3., 3.], [-2., 2.], z, None)
}
fn request() -> CameraStrokeRequest {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let camera = PinholeCamera::new(PinholeCalibration {
        origin_mm: [-2., 0., 2.],
        right: [r, 0., r],
        up: [0., 1., 0.],
        forward: [r, 0., -r],
        focal_px: [100., 100.],
        principal_px: [100., 100.],
        viewport_px: [200, 200],
        // Symmetric physical depth interval about the known plane hit
        // sqrt(8) mm. The existing camera bisection uses 1e-11 residual;
        // choosing this exact analytic midpoint keeps this independent
        // zero-optical-residual fixture at the intended material point.
        depth_range_mm: [2.0_f64.sqrt(), 3. * 2.0_f64.sqrt()],
    })
    .unwrap();
    CameraStrokeRequest {
        camera,
        bar: LightBar::new([2., -1., 2.], [2., 1., 2.]).unwrap(),
        gap_scale_mm: 1.,
        samples: vec![CameraStrokeSample {
            pixel: [100., 100.],
            desired_bar_fraction: 0.5,
            weight: 1.,
        }],
        max_material_drift_px: 0.001,
        min_screen_rms_reduction: 0.95,
    }
}

fn multi_axis() -> Axis {
    Axis::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap()
}

// All original coefficients exact dyadic: degree2, C1 at each .5 knot.
// W(v)=.5+.5v; H_y=(.5+.5v)*35v, so Y=35v-.5*35.
// X follows the exact degree2 Greville controls. Z is the chosen
// univariate polynomial in U; weighting only V preserves it.
fn multispan(
    id: &str,
    x: [f64; 2],
    z: [f64; 4],
    rational: bool,
    hole: bool,
) -> NativeTrimmedPhotonPanel {
    let g = [0., 0.25, 0.75, 1.];
    let y = if rational {
        [-17.5, -10.5, 7.5, 17.5]
    } else {
        [-17.5, -8.75, 8.75, 17.5]
    };
    let w = if rational {
        [0.5, 0.625, 0.875, 1.]
    } else {
        [1.; 4]
    };
    let mut poles = vec![];
    let mut weights = vec![];
    for j in 0..4 {
        for i in 0..4 {
            poles.push([x[0] + (x[1] - x[0]) * g[i], y[j], z[i]]);
            weights.push(w[j]);
        }
    }
    let s = Surface::new(multi_axis(), multi_axis(), poles, weights).unwrap();
    NativeTrimmedPhotonPanel {
        source_id: id.into(),
        region: FreeTrimRegion::new(s, outer(), if hole { vec![circle(false)] } else { vec![] })
            .unwrap(),
    }
}
fn screen(rational: bool, hole: bool) -> NativeTrimmedPhotonPanel {
    multispan(
        "screen",
        [0.5, 1.5],
        [1.0625, 1., 1., 1.0625],
        rational,
        hole,
    )
}
#[test]
fn multispan_original_curved_occluder_and_aperture_at_both_native_knots() {
    for rational in [false, true] {
        for hole in [false, true] {
            let panels = vec![mirror(0.), screen(rational, hole)];
            let before = panels[1].region.surface().clone();
            let result =
                certify_light_segment(&panels, "mirror", [0.5, 0.5], [2., 0., 2.]).unwrap();
            let hit = match result {
                LightPathVisibility::Blocked { blocker } if !hole => blocker,
                LightPathVisibility::Clear { through_apertures }
                    if hole && through_apertures.len() == 1 =>
                {
                    through_apertures[0].clone()
                }
                _ => panic!("wrong native knot-root result {result:?}"),
            };
            assert_eq!(hit.source_id, "screen");
            assert!(hit.segment_fraction[0] < 0.5 && hit.segment_fraction[1] > 0.5);
            assert!(4. * (hit.segment_fraction[1] - hit.segment_fraction[0]) <= 1e-7);
            for uv in hit.native_uv_box {
                assert!(uv[0] < 0.5 && uv[1] > 0.5);
            }
            for (r, p) in hit.world_box_mm.into_iter().zip([1., 0., 1.]) {
                assert!(r[0] <= p && p <= r[1]);
            }
            assert_eq!(panels[1].region.surface(), &before);
            let (ua, va) = before.axes();
            let knots = [
                ua.knots().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                va.knots().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            ];
            let bits = before
                .poles()
                .iter()
                .zip(before.weights())
                .map(|(p, w)| [p[0].to_bits(), p[1].to_bits(), p[2].to_bits(), w.to_bits()])
                .collect::<Vec<_>>();
            println!("[PHOTON021] {{\"rational\":{rational},\"hole\":{hole},\"knots\":{knots:?},\"poles\":{bits:?},\"segment\":{:?},\"uv\":{:?},\"world\":{:?}}}",hit.segment_fraction,hit.native_uv_box,hit.world_box_mm);
        }
    }
}
#[test]
fn exact_rational_source_origin_and_original_primary_both_light_legs() {
    let source = multispan("mirror", [-3., 3.], [0.; 4], true, false);
    let panels = vec![source, screen(true, false)];
    let audit = audit_light_paths(&panels, &request()).unwrap();
    assert_eq!(audit[0].source_id, "mirror");
    assert!(audit[0].correspondence_gap_mm < 1e-12);
    for result in [&audit[0].desired, &audit[0].correspondence] {
        assert!(
            matches!(result,LightPathVisibility::Blocked{blocker} if blocker.source_id=="screen")
        );
    }
    let exact = evaluate_light_bar(
        panels[0].region.surface(),
        [0.5, 0.5],
        [-2., 0., 2.],
        &request().bar,
    )
    .unwrap();
    assert!(exact.gap_mm < 1e-12);
}
#[test]
fn multispan_grazing_exact_boundary_nonaffine_and_source_coincidence_refuse() {
    let panels = vec![mirror(0.), screen(true, true)];
    // True curved root at (u,v)=(.75,.5), exactly on aperture boundary.
    assert!(matches!(
        certify_light_segment(&panels, "mirror", [0.5, 0.5], [2.5, 0., 2.03125]),
        Err(LightPathError::Unresolved { .. })
    ));
    for (dx, blocked) in [(-2e-10, false), (2e-10, true)] {
        let r =
            certify_light_segment(&panels, "mirror", [0.5, 0.5], [2.5 + dx, 0., 2.03125]).unwrap();
        assert_eq!(matches!(r, LightPathVisibility::Blocked { .. }), blocked);
    }
    // Z=x+.25(u-.5)^2: tangent contact, no strict sign bracket.
    let grazing = multispan(
        "grazing",
        [0.5, 1.5],
        [0.5625, 0.75, 1.25, 1.5625],
        true,
        false,
    );
    assert!(matches!(
        certify_light_segment(&[mirror(0.), grazing], "mirror", [0.5, 0.5], [2., 0., 2.]),
        Err(LightPathError::Unresolved { .. })
    ));
    let source = multispan("mirror", [-3., 3.], [0.; 4], true, false);
    assert!(matches!(
        certify_light_segment(&[source], "mirror", [0.5, 0.5], [2., 0., 0.]),
        Err(LightPathError::Unresolved { .. })
    ));
    let s = screen(true, false);
    let old = s.region.surface();
    let mut bad = old.poles().to_vec();
    // Preserve native separable monotonicity, but break true affine rational Y.
    for p in &mut bad[4..8] {
        p[1] += 0.125;
    }
    let (u, v) = old.axes();
    let s_bad = Surface::new(u.clone(), v.clone(), bad, old.weights().to_vec()).unwrap();
    let panel = NativeTrimmedPhotonPanel {
        source_id: "non-affine".into(),
        region: FreeTrimRegion::new(s_bad, outer(), vec![]).unwrap(),
    };
    assert!(matches!(
        certify_light_segment(&[mirror(0.), panel], "mirror", [0.5, 0.5], [2., 0., 2.]),
        Err(LightPathError::UnsupportedSupport { .. })
    ));
}
