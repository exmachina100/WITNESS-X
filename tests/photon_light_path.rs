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
fn blocker(aperture: Option<bool>) -> NativeTrimmedPhotonPanel {
    plate("screen", [0.5, 1.5], [-0.5, 0.5], 1., aperture)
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
#[test]
fn camera_visible_mirror_has_actual_blocked_light_leg_despite_zero_optical_residual() {
    let panels = vec![mirror(0.), blocker(None)];
    let request = request();
    let exact = evaluate_light_bar(
        panels[0].region.surface(),
        [0.5, 0.5],
        [-2., 0., 2.],
        &request.bar,
    )
    .unwrap();
    assert!(exact.gap_mm < 1e-12);
    let audit = audit_light_paths(&panels, &request).unwrap();
    assert_eq!(audit[0].source_id, "mirror");
    assert!(
        audit[0].correspondence_gap_mm < 1e-12,
        "actual mapped gap {:.17e}",
        audit[0].correspondence_gap_mm
    );
    for result in [&audit[0].desired, &audit[0].correspondence] {
        let LightPathVisibility::Blocked { blocker } = result else {
            panic!("{result:?}")
        };
        assert_eq!(blocker.source_id, "screen");
        assert!(blocker.segment_fraction[0] < 0.5 && blocker.segment_fraction[1] > 0.5);
        for uv in blocker.native_uv_box {
            assert!(uv[0] < 0.5 && uv[1] > 0.5);
        }
    }
}
#[test]
fn true_aperture_and_beyond_emitter_are_not_blockers() {
    let panels = vec![
        mirror(0.),
        blocker(Some(false)),
        plate("beyond", [2.5, 3.5], [-0.5, 0.5], 3., None),
    ];
    let audit = audit_light_paths(&panels, &request()).unwrap();
    for result in [&audit[0].desired, &audit[0].correspondence] {
        let LightPathVisibility::Clear { through_apertures } = result else {
            panic!("{result:?}")
        };
        assert_eq!(through_apertures.len(), 1);
        assert_eq!(through_apertures[0].source_id, "screen");
        assert!(
            through_apertures[0].segment_fraction[0] < 0.5
                && through_apertures[0].segment_fraction[1] > 0.5
        );
    }
}
#[test]
fn signed_near_aperture_edge_and_true_boundary_distinguish_material() {
    let p = vec![mirror(0.), blocker(Some(false))];
    let inside = certify_light_segment(&p, "mirror", [0.5, 0.5], [2.5 - 2e-10, 0., 2.]).unwrap();
    assert!(matches!(inside, LightPathVisibility::Clear { .. }));
    let outside = certify_light_segment(&p, "mirror", [0.5, 0.5], [2.5 + 2e-10, 0., 2.]).unwrap();
    assert!(matches!(outside, LightPathVisibility::Blocked { .. }));
    assert!(matches!(
        certify_light_segment(&p, "mirror", [0.5, 0.5], [2.5, 0., 2.]),
        Err(LightPathError::Unresolved { .. })
    ));
}
#[test]
fn origin_self_root_is_not_skipped_by_arbitrary_epsilon() {
    let p = vec![mirror(0.)];
    assert!(matches!(
        certify_light_segment(&p, "mirror", [0.5, 0.5], [2., 0., 2.]).unwrap(),
        LightPathVisibility::Clear { .. }
    ));
    assert!(matches!(
        certify_light_segment(&p, "mirror", [0.5, 0.5], [2., 0., 0.]),
        Err(LightPathError::Unresolved { .. })
    ));
    let p = vec![
        mirror(0.),
        plate("coincident", [-3., 3.], [-2., 2.], 0., None),
    ];
    assert!(matches!(
        certify_light_segment(&p, "mirror", [0.5, 0.5], [2., 0., 2.]),
        Err(LightPathError::Unresolved { .. })
    ));
}
#[test]
fn real_source_geometry_edit_can_change_visible_light_path() {
    let original = vec![mirror(0.), blocker(Some(false))];
    let changed = vec![mirror(0.5), blocker(Some(false))];
    assert!(matches!(
        certify_light_segment(&original, "mirror", [0.5, 0.5], [2., 0., 2.]).unwrap(),
        LightPathVisibility::Clear { .. }
    ));
    assert!(matches!(
        certify_light_segment(&changed, "mirror", [0.5, 0.5], [2., 0., 2.]).unwrap(),
        LightPathVisibility::Blocked { .. }
    ));
    assert!(matches!(
        certify_light_segment(
            &[mirror(0.), blocker(Some(true))],
            "mirror",
            [0.5, 0.5],
            [2., 0., 2.]
        ),
        Err(LightPathError::UnsupportedSupport { .. })
    ));
}

#[test]
fn certified_root_close_to_projection_edge_is_not_discarded_by_roundoff() {
    // Actual z=1 segment contact x=1, strictly within the narrow
    // right edge by 1/256 mm, while a 6.25% inward bracket probe would
    // omit it. Directed inner projection bounds must retain the root.
    let p = vec![
        mirror(0.),
        plate("near-edge", [0.5, 1. + 1. / 256.], [-0.5, 0.5], 1., None),
    ];
    let LightPathVisibility::Blocked { blocker } =
        certify_light_segment(&p, "mirror", [0.5, 0.5], [2., 0., 2.]).unwrap()
    else {
        panic!("must certify actual blocker")
    };
    assert_eq!(blocker.source_id, "near-edge");
    assert!(blocker.segment_fraction[0] < 0.5 && blocker.segment_fraction[1] > 0.5);
    assert!(blocker.native_uv_box[0][1] < 1.);
}
