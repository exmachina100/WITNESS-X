use witness_x::{
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, Surface},
    photon::{
        map_camera_stroke, map_trimmed_camera_stroke, preview_camera_stroke,
        preview_multi_view_stroke, preview_protected_trim_mode, preview_trimmed_camera_stroke,
        protected_trim_mode_coefficients, protected_trim_multi_mode_coefficients,
        stroke_samples_along_bar, CameraGraphChartKind, CameraStrokeControls, CameraStrokeError,
        CameraStrokeRequest, CameraStrokeSample, CameraStrokeView, CoupledOptions, LightBar,
        MultiViewAuditPhase, MultiViewStrokeError, NativeTrimmedPhotonPanel, PhotonNetworkDocument,
        PhotonProtectedTrimMultiModeDocument, PhotonProtectedTrimNetworkDocument,
        PhotonTrimmedNetworkDocument, PinholeCalibration, PinholeCamera, PoleVariable,
        ProtectedTrimModeError, ProtectedTrimModeOptions, TrimmedStrokeError,
    },
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
    Error,
};

fn calibration() -> PinholeCalibration {
    PinholeCalibration {
        origin_mm: [0., 1., 80.],
        right: [1., 0., 0.],
        up: [0., 1., 0.],
        forward: [0., 0., -1.],
        focal_px: [800., 800.],
        principal_px: [500., 400.],
        viewport_px: [1000, 800],
        depth_range_mm: [1., 200.],
    }
}
fn camera() -> PinholeCamera {
    PinholeCamera::new(calibration()).unwrap()
}
fn panel(p: usize, bump: f64, z: f64) -> Surface {
    // Exact affine world XY and nonunit native domains.
    let u0 = if p == 0 { -2. } else { 10. };
    let u = Axis::new(4, [vec![u0; 5], vec![u0 + 4.; 5]].concat()).unwrap();
    let v = Axis::new(2, vec![3., 3., 3., 5., 5., 5.]).unwrap();
    Surface::new(
        u,
        v,
        (0..3)
            .flat_map(|j| {
                (0..5).map(move |i| {
                    let inward = if p == 0 { 4 - i } else { i };
                    let dz = if j == 1 {
                        match inward {
                            0 | 1 => bump,
                            2 => -5. * bump / 6.,
                            _ => 0.,
                        }
                    } else {
                        0.
                    };
                    [
                        if p == 0 {
                            -8. + 2. * i as f64
                        } else {
                            2. * i as f64
                        },
                        j as f64,
                        z + dz,
                    ]
                })
            })
            .collect(),
        vec![1.; 15],
    )
    .unwrap()
}
fn original() -> Vec<Surface> {
    vec![panel(0, 0.09375, 0.), panel(1, 0.09375, 0.)]
}
fn seams() -> Vec<Seam> {
    vec![Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: false,
        order: 1,
        widths: [8., 8.],
    }]
}
fn controls() -> Vec<CameraStrokeControls> {
    (0..2)
        .map(|p| CameraStrokeControls {
            variables: (0..3)
                .map(|i| PoleVariable {
                    pole_index: 5 + if p == 0 { 4 - i } else { i },
                    axis: 2,
                    max_displacement_mm: 0.5,
                })
                .collect(),
            // Interior hardpoint has exact cancelling Bernstein coefficients
            // in the original shape, and belongs to all three edited supports.
            hardpoints: vec![[if p == 0 { 0. } else { 12. }, 4.]],
        })
        .collect()
}
fn options() -> CoupledOptions {
    CoupledOptions {
        exterior_order: 0,
        fairness_weight: 0.,
    }
}
fn request() -> CameraStrokeRequest {
    // Designer straight highlight stroke crossing the two native panels.
    // Desired geometry is flat z=0; reflected fixed studio bar at z=80,
    // y=1, x in [-20,20] intersects each desired pixel ray at x_light=2*x.
    // Construct pixels/fractions independently from the camera formulas.
    CameraStrokeRequest {
        camera: camera(),
        bar: LightBar::new([-20., 1., 80.], [20., 1., 80.]).unwrap(),
        gap_scale_mm: 4.,
        samples: {
            let pixels = [-6., -4., -2., -1., 1., 2., 4., 6.].map(|x| [500. + 10. * x, 400.]);
            let stroke = stroke_samples_along_bar(&pixels, [0.2, 0.8]).unwrap();
            for (sample, x) in stroke.iter().zip([-6., -4., -2., -1., 1., 2., 4., 6.]) {
                assert!((sample.desired_bar_fraction - (2. * x + 20.) / 40.).abs() < 1e-14);
            }
            stroke
        },
        max_material_drift_px: 0.1,
        min_screen_rms_reduction: 0.95,
    }
}
fn unit(p: [f64; 3]) -> [f64; 3] {
    let n = p[0].hypot(p[1]).hypot(p[2]);
    p.map(|x| x / n)
}
fn independent_rms(
    surfaces: &[Surface],
    hits: &[witness_x::photon::CameraPanelHit],
    req: &CameraStrokeRequest,
) -> f64 {
    let mut sum = 0.;
    for (h, s) in hits.iter().zip(&req.samples) {
        let j = surfaces[h.panel]
            .jet_ordered(h.native_uv[0], h.native_uv[1], 1)
            .unwrap();
        let p = j[0][0];
        let u = j[1][0];
        let v = j[0][1];
        let n = unit([
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]);
        let i = unit([p[0], p[1] - 1., p[2] - 80.]);
        let projection = i.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
        let d: [f64; 3] = std::array::from_fn(|k| i[k] - 2. * projection * n[k]);
        let t = -((p[1] - 1.) * d[1] + (p[2] - 80.) * d[2]) / (d[1] * d[1] + d[2] * d[2]);
        let frac = (p[0] + t * d[0] + 20.) / 40.;
        assert!(t > 0. && frac > 0. && frac < 1.);
        let gap = (p[1] + t * d[1] - 1.).hypot(p[2] + t * d[2] - 80.);
        sum += (frac - s.desired_bar_fraction).powi(2) + (gap / req.gap_scale_mm).powi(2);
    }
    (sum / hits.len() as f64).sqrt()
}
#[test]
fn calibrated_projection_maps_real_native_uv_and_selects_frontmost_or_refuses() {
    let path = [[10., 10.], [13., 14.], [13., 19.]];
    let reverse = stroke_samples_along_bar(&path, [0.8, 0.2]).unwrap();
    assert!((reverse[1].desired_bar_fraction - 0.5).abs() < 1e-14);
    assert!(stroke_samples_along_bar(&[[10., 10.], [10., 10.]], [0.2, 0.8]).is_err());
    let s = original();
    let samples = [
        (0, [-1.4, 3.7]),
        (0, [1.2, 4.4]),
        (1, [10.6, 3.6]),
        (1, [13.3, 4.5]),
    ];
    let pixels = samples.map(|(i, uv)| {
        let p = s[i].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        let pixel = [
            500. + 800. * p[0] / (80. - p[2]),
            400. - 800. * (p[1] - 1.) / (80. - p[2]),
        ];
        assert_eq!(camera().project(p).unwrap().pixel, pixel);
        pixel
    });
    let h = map_camera_stroke(&camera(), &s, &pixels).unwrap();
    for (h, (panel, uv)) in h.iter().zip(samples) {
        assert_eq!(h.panel, panel);
        assert!((h.native_uv[0] - uv[0]).hypot(h.native_uv[1] - uv[1]) < 1e-9);
        assert!(h.ray_gap_mm < 1e-9 && h.projection_gap_px < 1e-8);
    }
    // Independent oblique calibrated view, same native curved geometry.
    let mut tilted = calibration();
    tilted.origin_mm = [60., 1., 80.];
    tilted.right = [0.8, 0., -0.6];
    tilted.forward = [-0.6, 0., -0.8];
    let oblique = PinholeCamera::new(tilted).unwrap();
    let oblique_pixels = samples.map(|(panel, uv)| {
        let p = s[panel].jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        let q = [p[0] - 60., p[1] - 1., p[2] - 80.];
        let depth = -0.6 * q[0] - 0.8 * q[2];
        [
            500. + 800. * (0.8 * q[0] - 0.6 * q[2]) / depth,
            400. - 800. * q[1] / depth,
        ]
    });
    let hits = map_camera_stroke(&oblique, &s, &oblique_pixels).unwrap();
    for (h, (panel, uv)) in hits.iter().zip(samples) {
        assert_eq!(h.panel, panel);
        assert!((h.native_uv[0] - uv[0]).hypot(h.native_uv[1] - uv[1]) < 1e-9);
        assert!(h.ray_gap_mm < 1e-9 && h.projection_gap_px < 1e-8);
    }
    // Decreasing affine native U orientation remains a real chart, not
    // a sampled or manually assigned native-UV shortcut.
    let (u, v) = s[0].axes();
    let mut poles = s[0].poles().to_vec();
    for row in poles.as_chunks_mut::<5>().0 {
        row.reverse();
    }
    let reversed = Surface::new(u.clone(), v.clone(), poles, s[0].weights().to_vec()).unwrap();
    let h = map_camera_stroke(&camera(), &[reversed], &[pixels[0]]).unwrap();
    assert!((h[0].native_uv[0] + samples[0].1[0]).abs() < 1e-9);
    assert!((h[0].native_uv[1] - samples[0].1[1]).abs() < 1e-9);
    let flat = panel(0, 0., 0.);
    let front = panel(0, 0., 2.);
    let near = map_camera_stroke(&camera(), &[flat.clone(), front], &[[460., 400.]]).unwrap();
    assert_eq!(near[0].panel, 1);
    assert!(near[0].next_hit_clearance_mm.unwrap() > 2.);
    assert!(near[0].point_mm[2] > 1.99);
    assert!(matches!(
        map_camera_stroke(&camera(), &[flat.clone(), flat.clone()], &[[460., 400.]]),
        Err(CameraStrokeError::Ambiguous { .. })
    ));
    assert!(matches!(
        map_camera_stroke(&camera(), &s, &[[500., 400.]]),
        Err(CameraStrokeError::Ambiguous { .. })
    ));
    assert!(matches!(
        map_camera_stroke(&camera(), &s, &[[700., 400.]]),
        Err(CameraStrokeError::Miss { .. })
    ));
    let (u, v) = flat.axes();
    let mut poles = flat.poles().to_vec();
    poles[1][0] += 0.125;
    let unsupported = Surface::new(u.clone(), v.clone(), poles, flat.weights().to_vec()).unwrap();
    assert!(matches!(
        map_camera_stroke(&camera(), &[unsupported], &[[460., 400.]]),
        Err(CameraStrokeError::UnsupportedPanel { panel: 0 })
    ));
    let mut c = calibration();
    c.forward = [1., 0., 0.];
    assert!(matches!(
        PinholeCamera::new(c),
        Err(CameraStrokeError::InvalidCalibration)
    ));
    c.origin_mm = [-20., 1., 0.2];
    c.right = [0., -1., 0.];
    c.up = [0., 0., 1.];
    let grazing = PinholeCamera::new(c).unwrap();
    assert!(matches!(
        map_camera_stroke(&grazing, &[flat], &[[500., 400.]]),
        Err(CameraStrokeError::UnresolvedRay { .. })
    ));
}
#[test]
fn real_fixed_bar_stroke_maps_two_panels_and_coupled_inverse_preserves_constraints() {
    let s = original();
    let req = request();
    let preview = preview_camera_stroke(&s, &seams(), &req, &controls(), options()).unwrap();
    assert_eq!(preview.original_hits.len(), 8);
    assert_eq!(
        preview
            .original_hits
            .iter()
            .map(|h| h.panel)
            .collect::<Vec<_>>(),
        vec![0, 0, 0, 0, 1, 1, 1, 1]
    );
    assert!(preview.screen_rms_after <= 0.05 * preview.screen_rms_before);
    assert!(preview.max_material_drift_px <= req.max_material_drift_px);
    assert!(
        (independent_rms(&s, &preview.original_hits, &req) - preview.screen_rms_before).abs()
            < 1e-12
    );
    assert!(
        (independent_rms(&preview.coupled.surfaces, &preview.candidate_hits, &req)
            - preview.screen_rms_after)
            .abs()
            < 1e-12
    );
    assert!(preview.coupled.constraint_rank >= 4 && preview.coupled.accepted_steps > 0);
    assert!(preview.coupled.max_hardpoint_error_mm <= 1e-8);
    assert!(preview
        .coupled
        .seams_after
        .iter()
        .flatten()
        .all(|x| *x <= 1e-8));
    assert_ne!(
        preview.coupled.surfaces[0].poles()[9][2],
        s[0].poles()[9][2]
    );
    for (p, (a, b)) in s.iter().zip(&preview.coupled.surfaces).enumerate() {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        for (i, (x, y)) in a.poles().iter().zip(b.poles()).enumerate() {
            assert_eq!(x[..2], y[..2]);
            if !controls()[p].variables.iter().any(|v| v.pole_index == i) {
                assert_eq!(x, y);
            }
        }
        let uv = controls()[p].hardpoints[0];
        let x = a.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        let y = b.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        assert!((x[2] - y[2]).abs() < 1e-8);
    }
    let a = &preview.coupled.surfaces[0];
    let b = &preview.coupled.surfaces[1];
    for j in 0..=40 {
        let v = 3. + 2. * j as f64 / 40.;
        let x = a.jet_ordered(2., v, 1).unwrap();
        let y = b.jet_ordered(10., v, 1).unwrap();
        for k in 0..3 {
            assert!((x[0][0][k] - y[0][0][k]).abs() < 1e-8);
            assert!((x[1][0][k] - y[1][0][k]).abs() < 1e-8);
            assert!((x[0][1][k] - y[0][1][k]).abs() < 1e-8);
        }
    }
    eprintln!("PHOTON-007 actual screen stroke: before {:.12e}, after {:.12e}, max original material projection drift {:.12e} px, remapped ray gap {:.12e} mm, constraint rank {}, accepted steps {}",preview.screen_rms_before,preview.screen_rms_after,preview.max_material_drift_px,preview.candidate_hits.iter().map(|h|h.ray_gap_mm).fold(0.,f64::max),preview.coupled.constraint_rank,preview.coupled.accepted_steps);
}
#[test]
fn stroke_document_replays_exact_revision_and_refuses_drift_or_foreign_without_mutation() {
    let source = original();
    let mut d = PhotonNetworkDocument::new(source.clone(), seams()).unwrap();
    let mut other = PhotonNetworkDocument::new(source.clone(), seams()).unwrap();
    let r = request();
    let mut strict = r.clone();
    strict.max_material_drift_px = 1e-6;
    assert!(matches!(
        d.preview_camera_stroke(&strict, &controls(), options()),
        Err(CameraStrokeError::Drift { .. })
    ));
    assert_eq!(d.revision(), 0);
    assert_eq!(d.surfaces(), source);
    let mut bad = controls();
    bad[0].variables[0].axis = 0;
    assert!(matches!(
        d.preview_camera_stroke(&r, &bad, options()),
        Err(CameraStrokeError::InvalidStroke)
    ));
    let p = d.preview_camera_stroke(&r, &controls(), options()).unwrap();
    let stale = d.preview_camera_stroke(&r, &controls(), options()).unwrap();
    let foreign = d.preview_camera_stroke(&r, &controls(), options()).unwrap();
    assert_eq!(
        other.commit_camera_stroke(foreign),
        Err(CameraStrokeError::Kernel(Error::StaleProposal))
    );
    let candidate = p.preview().coupled.surfaces.clone();
    d.commit_camera_stroke(p).unwrap();
    assert_eq!(d.revision(), 1);
    assert_eq!(d.surfaces(), candidate);
    assert_eq!(
        d.commit_camera_stroke(stale),
        Err(CameraStrokeError::Kernel(Error::StaleProposal))
    );
    d.undo().unwrap();
    assert_eq!(d.surfaces(), source);
    d.redo().unwrap();
    assert_eq!(d.surfaces(), candidate);
    assert_eq!(other.surfaces(), source);
}

fn second_camera_request() -> CameraStrokeRequest {
    // Distinct tilted calibration + physical finite bar. Desired common
    // flat surface z=0, stroke at y=1.25. The reflected light point at
    // z=camera_z obeys x_light=2*x-camera_x, y_light=2*y-camera_y.
    let c = PinholeCalibration {
        origin_mm: [3., 5., 60.],
        right: [1., 0., 0.],
        up: [0., 0.96, -0.28],
        forward: [0., -0.28, -0.96],
        focal_px: [720., 660.],
        principal_px: [480., 410.],
        viewport_px: [1000, 800],
        depth_range_mm: [1., 180.],
    };
    let camera = PinholeCamera::new(c).unwrap();
    let desired_x = [-6., -3., -1., 1., 3., 6.];
    let depth = -0.28 * (1.25 - 5.) - 0.96 * (-60.);
    let screen_y = 410. - 660. * (0.96 * (1.25 - 5.) - 0.28 * (-60.)) / depth;
    let pixels = desired_x.map(|x| [480. + 720. * (x - 3.) / depth, screen_y]);
    let mut samples = stroke_samples_along_bar(&pixels, [9. / 42., 33. / 42.]).unwrap();
    for ((sample, x), w) in samples
        .iter_mut()
        .zip(desired_x)
        .zip([1., 2., 1., 3., 2., 1.])
    {
        let expected = (2. * x - 3. + 24.) / 42.;
        assert!((sample.desired_bar_fraction - expected).abs() < 1e-14);
        sample.weight = w;
        // Independent desired flat mirror projection; no original native UV supplied.
        assert!((camera.project([x, 1.25, 0.]).unwrap().pixel[0] - sample.pixel[0]).abs() < 1e-10);
    }
    CameraStrokeRequest {
        camera,
        bar: LightBar::new([-24., -2.5, 60.], [18., -2.5, 60.]).unwrap(),
        gap_scale_mm: 4.,
        samples,
        max_material_drift_px: 0.1,
        min_screen_rms_reduction: 0.95,
    }
}
fn views() -> Vec<CameraStrokeView> {
    vec![
        CameraStrokeView {
            view_id: "front-studio".into(),
            stroke: request(),
            view_weight: 1.,
        },
        CameraStrokeView {
            view_id: "tilted-studio".into(),
            stroke: second_camera_request(),
            view_weight: 2.,
        },
    ]
}
// Independent finite horizontal light bar correspondence from actual
// native surface jets, generalized to the two different calibrations.
fn oracle_multi_rms(
    surfaces: &[Surface],
    hits: &[witness_x::photon::CameraPanelHit],
    req: &CameraStrokeRequest,
    origin: [f64; 3],
    bar_start: [f64; 3],
    bar_length: f64,
) -> f64 {
    let mut total = 0.;
    let mut weights = 0.;
    for (h, s) in hits.iter().zip(&req.samples) {
        let j = surfaces[h.panel]
            .jet_ordered(h.native_uv[0], h.native_uv[1], 1)
            .unwrap();
        let p = j[0][0];
        let a = j[1][0];
        let b = j[0][1];
        let n = unit([
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]);
        let i = unit(std::array::from_fn(|k| p[k] - origin[k]));
        let dot = i.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
        let d: [f64; 3] = std::array::from_fn(|k| i[k] - 2. * dot * n[k]);
        let t = -((p[1] - bar_start[1]) * d[1] + (p[2] - bar_start[2]) * d[2])
            / (d[1] * d[1] + d[2] * d[2]);
        let fraction = (p[0] + t * d[0] - bar_start[0]) / bar_length;
        assert!(t > 0. && (0. ..1.).contains(&fraction));
        let gap = (p[1] + t * d[1] - bar_start[1]).hypot(p[2] + t * d[2] - bar_start[2]);
        total += s.weight
            * ((fraction - s.desired_bar_fraction).powi(2) + (gap / req.gap_scale_mm).powi(2));
        weights += s.weight;
    }
    (total / weights).sqrt()
}
#[test]
fn simultaneous_two_physical_camera_views_share_one_native_edit() {
    let original = original();
    let views = views();
    let p = preview_multi_view_stroke(&original, &seams(), &views, &controls(), options()).unwrap();
    assert_eq!(p.views.len(), 2);
    let weights = [1. / 3., 2. / 3.];
    let oracle = [
        ([0., 1., 80.], [-20., 1., 80.], 40.),
        ([3., 5., 60.], [-24., -2.5, 60.], 42.),
    ];
    for (i, (r, v)) in p.views.iter().zip(&views).enumerate() {
        assert_eq!(r.audit.view_id, v.view_id);
        assert!((r.audit.normalized_view_weight - weights[i]).abs() < 1e-15);
        assert_eq!(r.original_hits.len(), v.stroke.samples.len());
        assert!(
            r.audit.optical_accepted
                && r.audit.screen_rms_after <= 0.05 * r.audit.screen_rms_before
        );
        assert!(r.audit.max_material_drift_px <= v.stroke.max_material_drift_px);
        let (origin, bar, len) = oracle[i];
        assert!(
            (oracle_multi_rms(&original, &r.original_hits, &v.stroke, origin, bar, len)
                - r.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &p.coupled.surfaces,
                &r.candidate_hits,
                &v.stroke,
                origin,
                bar,
                len
            ) - r.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        let max_gap = r
            .candidate_hits
            .iter()
            .map(|h| h.ray_gap_mm)
            .fold(0., f64::max);
        assert!(max_gap < 1e-9);
        for (a, b) in r.original_hits.iter().zip(&r.candidate_hits) {
            assert_eq!(a.panel, b.panel);
        }
        eprintln!("PHOTON-007 multi-view {} samples {} normalized weight {:.12e} actual screen RMS {:.12e} -> {:.12e} drift {:.12e} px ray gap {:.12e} mm",v.view_id,r.original_hits.len(),r.audit.normalized_view_weight,r.audit.screen_rms_before,r.audit.screen_rms_after,r.audit.max_material_drift_px,max_gap);
    }
    let aggregate = |before: bool| {
        p.views
            .iter()
            .map(|r| {
                r.audit.normalized_view_weight
                    * if before {
                        r.audit.screen_rms_before.powi(2)
                    } else {
                        r.audit.screen_rms_after.powi(2)
                    }
            })
            .sum::<f64>()
            .sqrt()
    };
    assert!((aggregate(true) - p.weighted_screen_rms_before).abs() < 1e-14);
    assert!((aggregate(false) - p.weighted_screen_rms_after).abs() < 1e-14);
    // Joint fixed-original UV objective uses the same normalization
    // as independently audited pre-edit rays.
    assert!((p.coupled.before_rms - p.weighted_screen_rms_before).abs() < 1e-12);
    assert!(p.coupled.constraint_rank >= 4 && p.coupled.accepted_steps > 0);
    assert!(p.coupled.max_hardpoint_error_mm <= 1e-8);
    assert!(p.coupled.seams_after.iter().flatten().all(|v| *v <= 1e-8));
    for (i, (a, b)) in original.iter().zip(&p.coupled.surfaces).enumerate() {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        for (k, (x, y)) in a.poles().iter().zip(b.poles()).enumerate() {
            assert_eq!(x[..2], y[..2]);
            if !controls()[i].variables.iter().any(|v| v.pole_index == k) {
                assert_eq!(x, y);
            }
        }
        let hp = controls()[i].hardpoints[0];
        let a = a.jet_ordered(hp[0], hp[1], 0).unwrap()[0][0];
        let b = b.jet_ordered(hp[0], hp[1], 0).unwrap()[0][0];
        assert!((a[2] - b[2]).abs() < 1e-8);
    }
    let (a, b) = (&p.coupled.surfaces[0], &p.coupled.surfaces[1]);
    for j in 0..=40 {
        let v = 3. + 2. * j as f64 / 40.;
        let x = a.jet_ordered(2., v, 1).unwrap();
        let y = b.jet_ordered(10., v, 1).unwrap();
        for k in 0..3 {
            assert!((x[0][0][k] - y[0][0][k]).abs() < 1e-8);
            assert!((x[1][0][k] - y[1][0][k]).abs() < 1e-8);
            assert!((x[0][1][k] - y[0][1][k]).abs() < 1e-8);
        }
    }
    eprintln!("PHOTON-007 multi-view joint independently re-raycast RMS {:.12e} -> {:.12e}, rank {}, steps {}",p.weighted_screen_rms_before,p.weighted_screen_rms_after,p.coupled.constraint_rank,p.coupled.accepted_steps);
}
#[test]
fn conflicting_views_cannot_be_sacrificed_and_multi_view_ticket_is_atomic() {
    let original = original();
    let v = views();
    let mut d = PhotonNetworkDocument::new(original.clone(), seams()).unwrap();
    let mut other = PhotonNetworkDocument::new(original.clone(), seams()).unwrap();
    // Same physical ray/bar wants incompatible fractions. Weight one view
    // heavily to make sacrificing the other attractive to the joint
    // optimizer; strict audit must still reject and report both losses.
    let mut conflict = v[0].clone();
    conflict.view_id = "incompatible".into();
    conflict.view_weight = 1.;
    conflict
        .stroke
        .samples
        .iter_mut()
        .for_each(|s| s.desired_bar_fraction += 0.08);
    conflict.stroke.max_material_drift_px = 8.;
    let mut dominant = v[0].clone();
    dominant.view_weight = 100.;
    dominant.stroke.max_material_drift_px = 8.;
    let Err(MultiViewStrokeError::ConflictingViews { audits }) =
        d.preview_multi_view_stroke(&[dominant, conflict], &controls(), options())
    else {
        panic!("incompatible physical views must refuse with per-view optical diagnostics");
    };
    assert_eq!(audits.len(), 2);
    assert!(audits[0].optical_accepted);
    assert!(!audits[1].optical_accepted);
    assert!(audits[1].screen_rms_after > audits[1].screen_rms_before * 0.05);
    assert_eq!(d.revision(), 0);
    assert_eq!(d.surfaces(), original);
    eprintln!("PHOTON-007 multi-view conflict: {} accepted={} {:.12e}->{:.12e}; {} accepted={} {:.12e}->{:.12e}; no mutation",audits[0].view_id,audits[0].optical_accepted,audits[0].screen_rms_before,audits[0].screen_rms_after,audits[1].view_id,audits[1].optical_accepted,audits[1].screen_rms_before,audits[1].screen_rms_after);
    let mut strict = v.clone();
    strict[1].stroke.max_material_drift_px = 1e-6;
    assert!(
        matches!(d.preview_multi_view_stroke(&strict,&controls(),options()),Err(MultiViewStrokeError::ViewRefused{view_id,phase:MultiViewAuditPhase::Candidate,cause:CameraStrokeError::Drift{..}}) if view_id=="tilted-studio")
    );
    let mut missing = v.clone();
    missing[1].stroke.samples[0].pixel = [900., 400.];
    assert!(
        matches!(d.preview_multi_view_stroke(&missing,&controls(),options()),Err(MultiViewStrokeError::ViewRefused{view_id,phase:MultiViewAuditPhase::Original,..}) if view_id=="tilted-studio")
    );
    let mut invalid = v.clone();
    invalid[1].view_id = invalid[0].view_id.clone();
    assert!(matches!(
        d.preview_multi_view_stroke(&invalid, &controls(), options()),
        Err(MultiViewStrokeError::DuplicateViewId(_))
    ));
    assert_eq!(d.revision(), 0);
    assert_eq!(d.surfaces(), original);
    let p = d
        .preview_multi_view_stroke(&v, &controls(), options())
        .unwrap();
    let stale = d
        .preview_multi_view_stroke(&v, &controls(), options())
        .unwrap();
    let foreign = d
        .preview_multi_view_stroke(&v, &controls(), options())
        .unwrap();
    assert_eq!(
        other.commit_multi_view_stroke(foreign),
        Err(MultiViewStrokeError::StaleProposal)
    );
    let candidate = p.preview().coupled.surfaces.clone();
    d.commit_multi_view_stroke(p).unwrap();
    assert_eq!(d.revision(), 1);
    assert_eq!(d.surfaces(), candidate);
    assert_eq!(
        d.commit_multi_view_stroke(stale),
        Err(MultiViewStrokeError::StaleProposal)
    );
    d.undo().unwrap();
    assert_eq!(d.surfaces(), original);
    d.redo().unwrap();
    assert_eq!(d.surfaces(), candidate);
    assert_eq!(other.surfaces(), original);
}

fn rational_panel(p: usize, bump: f64, z: f64) -> Surface {
    // Two degree-four U cells at a C1 triple interior knot; two
    // degree-two V cells at a C1 single interior knot. Nonunit domains.
    // U world X coordinates are exact dyadic Greville positions;
    // V world Y is genuinely rational, weights vary only along V.
    let a = if p == 0 { -2. } else { 10. };
    let u = Axis::new(4, [vec![a; 5], vec![a + 2.; 3], vec![a + 4.; 5]].concat()).unwrap();
    let v = Axis::new(2, vec![3., 3., 3., 4., 5., 5., 5.]).unwrap();
    let x = [0., 1., 2., 3., 5., 6., 7., 8.];
    let y = [0., 0.5, 1.5, 2.];
    let w = [0.5, 1., 0.5, 1.];
    Surface::new(
        u,
        v,
        (0..4)
            .flat_map(|j| {
                (0..8).map(move |i| {
                    let inward = if p == 0 { 7 - i } else { i };
                    let dz = if j == 1 || j == 2 {
                        match inward {
                            0 | 1 => bump,
                            2 => -5. * bump / 6.,
                            _ => 0.,
                        }
                    } else {
                        0.
                    };
                    [if p == 0 { x[i] - 8. } else { x[i] }, y[j], z + dz]
                })
            })
            .collect(),
        (0..4).flat_map(|j| [w[j]; 8]).collect(),
    )
    .unwrap()
}
fn rational_original() -> Vec<Surface> {
    vec![
        rational_panel(0, 0.09375, 0.),
        rational_panel(1, 0.09375, 0.),
    ]
}
fn rational_controls() -> Vec<CameraStrokeControls> {
    (0..2)
        .map(|p| CameraStrokeControls {
            variables: [1, 2]
                .into_iter()
                .flat_map(|j| {
                    (0..3).map(move |i| PoleVariable {
                        pole_index: j * 8 + if p == 0 { 7 - i } else { i },
                        axis: 2,
                        max_displacement_mm: 0.5,
                    })
                })
                .collect(),
            // True interior hardpoints inside edited supports; cancellation
            // at local half of seam-side U cell: 6*(-5δ/6)+4δ+δ = 0.
            hardpoints: vec![[if p == 0 { 1. } else { 11. }, 4.]],
        })
        .collect()
}
#[test]
fn rational_multispan_camera_hits_use_actual_native_knot_cells_and_visible_frontmost() {
    let surfaces = rational_original();
    let mut c = calibration();
    c.origin_mm = [60., 1., 80.];
    c.right = [0.8, 0., -0.6];
    c.forward = [-0.6, 0., -0.8];
    let cam = PinholeCamera::new(c).unwrap();
    let mut inputs = Vec::new();
    let mut pixels = Vec::new();
    for (panel, s) in surfaces.iter().enumerate() {
        for u in if panel == 0 {
            [-1.5, 1.25]
        } else {
            [10.5, 13.25]
        } {
            for v in [3.35, 4.65] {
                let uv = [u, v];
                let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
                let q = [p[0] - 60., p[1] - 1., p[2] - 80.];
                let depth = -0.6 * q[0] - 0.8 * q[2];
                pixels.push([
                    500. + 800. * (0.8 * q[0] - 0.6 * q[2]) / depth,
                    400. - 800. * q[1] / depth,
                ]);
                inputs.push((panel, uv));
            }
        }
    }
    let hits = map_camera_stroke(&cam, &surfaces, &pixels).unwrap();
    let mut cells = [
        std::collections::BTreeSet::new(),
        std::collections::BTreeSet::new(),
    ];
    let mut uv_error = 0.0_f64;
    let mut ray_gap = 0.0_f64;
    for (h, (id, uv)) in hits.iter().zip(inputs) {
        assert_eq!(h.panel, id);
        assert_eq!(h.graph_chart, CameraGraphChartKind::SeparableRationalSpline);
        assert_eq!(h.proven_chart_cells, 4);
        assert!(h.ray_monotone_margin > 0.);
        assert!(h.native_knot_cell[0][0] < uv[0] && uv[0] < h.native_knot_cell[0][1]);
        assert!(h.native_knot_cell[1][0] < uv[1] && uv[1] < h.native_knot_cell[1][1]);
        let key = (
            h.native_knot_cell[0][0].to_bits(),
            h.native_knot_cell[1][0].to_bits(),
        );
        cells[id].insert(key);
        uv_error = uv_error.max((h.native_uv[0] - uv[0]).hypot(h.native_uv[1] - uv[1]));
        ray_gap = ray_gap.max(h.ray_gap_mm);
        assert!(h.projection_gap_px < 1e-8);
    }
    assert!(cells.iter().all(|v| v.len() == 4));
    assert!(uv_error < 1e-9 && ray_gap < 1e-9);
    // Original rational V is visibly nonaffine, not an affine fallback.
    let point = surfaces[0].jet_ordered(-1., 4., 0).unwrap()[0][0];
    assert!((point[1] - 1.).abs() > 0.1);
    // Actual original break intersection and decreasing rational Y.
    let at_knot = surfaces[0].jet_ordered(0., 4., 0).unwrap()[0][0];
    let pixel = [
        500. + 800. * at_knot[0] / (80. - at_knot[2]),
        400. - 800. * (at_knot[1] - 1.) / (80. - at_knot[2]),
    ];
    let hit = map_camera_stroke(&camera(), &surfaces, &[pixel]).unwrap()[0];
    assert_eq!(hit.panel, 0);
    assert!(
        hit.native_uv[0].abs() < 1e-9
            && (hit.native_uv[1] - 4.).abs() < 1e-9
            && hit.ray_gap_mm < 1e-9
    );
    let src = &surfaces[0];
    let (u, v) = src.axes();
    let poles = (0..4)
        .rev()
        .flat_map(|j| src.poles()[j * 8..(j + 1) * 8].iter().copied())
        .collect();
    let weights = (0..4)
        .rev()
        .flat_map(|j| src.weights()[j * 8..(j + 1) * 8].iter().copied())
        .collect();
    let reversed = Surface::new(u.clone(), v.clone(), poles, weights).unwrap();
    let h = map_camera_stroke(&cam, &[reversed], &[pixels[0]]).unwrap()[0];
    assert!((h.native_uv[0] + 1.5).abs() < 1e-9 && (h.native_uv[1] - 4.65).abs() < 1e-9);
    let front = rational_panel(0, 0., 2.);
    let back = rational_panel(0, 0., 0.);
    let selected = map_camera_stroke(&camera(), &[back.clone(), front], &[[460., 400.]]).unwrap();
    assert_eq!(selected[0].panel, 1);
    assert!(selected[0].next_hit_clearance_mm.unwrap() > 2.);
    assert!(matches!(
        map_camera_stroke(&camera(), &[back.clone(), back.clone()], &[[460., 400.]]),
        Err(CameraStrokeError::Ambiguous { .. })
    ));
    assert!(matches!(
        map_camera_stroke(&camera(), &surfaces, &[[700., 400.]]),
        Err(CameraStrokeError::Miss { .. })
    ));
    let mut grazing = calibration();
    grazing.origin_mm = [-20., 1., 0.2];
    grazing.forward = [1., 0., 0.];
    grazing.right = [0., -1., 0.];
    grazing.up = [0., 0., 1.];
    assert!(matches!(
        map_camera_stroke(
            &PinholeCamera::new(grazing).unwrap(),
            std::slice::from_ref(&back),
            &[[500., 400.]]
        ),
        Err(CameraStrokeError::UnresolvedRay { .. })
    ));
    let (u, v) = back.axes();
    let mut weights = back.weights().to_vec();
    weights[1] = 0.75;
    let unsupported = Surface::new(u.clone(), v.clone(), back.poles().to_vec(), weights).unwrap();
    assert!(matches!(
        map_camera_stroke(&camera(), &[unsupported], &[[460., 400.]]),
        Err(CameraStrokeError::UnsupportedPanel { .. })
    ));
    let mut bad = back.poles().to_vec();
    for row in bad.as_chunks_mut::<8>().0 {
        row[2][0] = row[1][0] - 1.;
    }
    let folded = Surface::new(u.clone(), v.clone(), bad, back.weights().to_vec()).unwrap();
    assert!(matches!(
        map_camera_stroke(&camera(), &[folded], &[[460., 400.]]),
        Err(CameraStrokeError::UnsupportedPanel { .. })
    ));
    // Valid native B-spline, but extraction coefficient is not binary
    // exact in the bounded chart proof; must fail closed, not approximate.
    let inexact_u = Axis::new(4, [vec![-2.; 5], vec![0.1; 3], vec![2.; 5]].concat()).unwrap();
    let inexact = Surface::new(
        inexact_u,
        v.clone(),
        back.poles().to_vec(),
        back.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        map_camera_stroke(&camera(), &[inexact], &[[460., 400.]]),
        Err(CameraStrokeError::UnsupportedPanel { .. })
    ));
    eprintln!("PHOTON-008 rational source mapping: 8 independently projected samples, 8 actual knot cells across two native rational surfaces, max UV {:.12e}, max actual ray gap {:.12e} mm",uv_error,ray_gap);
}
#[test]
fn rational_multispan_calibrated_two_view_inverse_preserves_native_seam_and_hardpoints() {
    let original = rational_original();
    let views = views();
    let controls = rational_controls();
    let mut document = PhotonNetworkDocument::new(original.clone(), seams()).unwrap();
    let p = document
        .preview_multi_view_stroke(&views, &controls, options())
        .unwrap();
    let preview = p.preview();
    let oracle = [
        ([0., 1., 80.], [-20., 1., 80.], 40.),
        ([3., 5., 60.], [-24., -2.5, 60.], 42.),
    ];
    for (i, (r, v)) in preview.views.iter().zip(&views).enumerate() {
        assert!(
            r.audit.optical_accepted
                && r.audit.screen_rms_after <= 0.05 * r.audit.screen_rms_before
        );
        let (camera, bar, len) = oracle[i];
        assert!(
            (oracle_multi_rms(&original, &r.original_hits, &v.stroke, camera, bar, len)
                - r.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &preview.coupled.surfaces,
                &r.candidate_hits,
                &v.stroke,
                camera,
                bar,
                len
            ) - r.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        assert!(r
            .original_hits
            .iter()
            .chain(&r.candidate_hits)
            .all(
                |h| h.graph_chart == CameraGraphChartKind::SeparableRationalSpline
                    && h.proven_chart_cells == 4
                    && h.ray_monotone_margin > 0.
                    && h.ray_gap_mm < 1e-9
            ));
        let maxgap = r
            .candidate_hits
            .iter()
            .map(|h| h.ray_gap_mm)
            .fold(0., f64::max);
        eprintln!("PHOTON-008 {} rational multispan native inverse: actual ray RMS {:.12e}->{:.12e}; drift {:.12e} px, lift {:.12e} mm",v.view_id,r.audit.screen_rms_before,r.audit.screen_rms_after,r.audit.max_material_drift_px,maxgap);
    }
    assert!(preview.coupled.max_hardpoint_error_mm <= 1e-8);
    assert!(preview
        .coupled
        .seams_after
        .iter()
        .flatten()
        .all(|v| *v <= 1e-8));
    let candidate = preview.coupled.surfaces.clone();
    for (i, (a, b)) in original.iter().zip(&candidate).enumerate() {
        assert_eq!(a.axes(), b.axes());
        assert_eq!(a.weights(), b.weights());
        for (k, (p, q)) in a.poles().iter().zip(b.poles()).enumerate() {
            assert_eq!(p[..2], q[..2]);
            if !controls[i].variables.iter().any(|v| v.pole_index == k) {
                assert_eq!(p, q);
            }
        }
        let hp = controls[i].hardpoints[0];
        let p = a.jet_ordered(hp[0], hp[1], 0).unwrap()[0][0];
        let q = b.jet_ordered(hp[0], hp[1], 0).unwrap()[0][0];
        assert!((p[2] - q[2]).abs() < 1e-8);
    }
    for j in 0..=40 {
        let v = 3. + 2. * j as f64 / 40.;
        let a = candidate[0].jet_ordered(2., v, 1).unwrap();
        let b = candidate[1].jet_ordered(10., v, 1).unwrap();
        for k in 0..3 {
            assert!((a[0][0][k] - b[0][0][k]).abs() < 1e-8);
            assert!((a[1][0][k] - b[1][0][k]).abs() < 1e-8);
            assert!((a[0][1][k] - b[0][1][k]).abs() < 1e-8);
        }
    }
    eprintln!(
        "PHOTON-008 rational multi-view joint RMS {:.12e}->{:.12e}, rank {}, steps {}",
        preview.weighted_screen_rms_before,
        preview.weighted_screen_rms_after,
        preview.coupled.constraint_rank,
        preview.coupled.accepted_steps
    );
    let stale = document
        .preview_multi_view_stroke(&views, &controls, options())
        .unwrap();
    assert_eq!(document.surfaces(), original);
    document.commit_multi_view_stroke(p).unwrap();
    assert_eq!(document.surfaces(), candidate);
    assert_eq!(
        document.commit_multi_view_stroke(stale),
        Err(MultiViewStrokeError::StaleProposal)
    );
    document.undo().unwrap();
    assert_eq!(document.surfaces(), original);
    document.redo().unwrap();
    assert_eq!(document.surfaces(), candidate);
}

fn trim_line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        vec![a, b],
        vec![1.; 2],
    )
    .unwrap()
}
fn trim_rectangle() -> Vec<UvCurve> {
    let p = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    (0..4).map(|i| trim_line(p[i], p[(i + 1) % 4])).collect()
}
fn rational_aperture() -> Vec<UvCurve> {
    let center = [0.5, 0.5];
    let radius = [0.25, 0.35];
    let p = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let q = |x: [f64; 2]| [center[0] + radius[0] * x[0], center[1] + radius[1] * x[1]];
    (0..4)
        .map(|i| {
            let a = p[i];
            let b = p[(i + 1) % 4];
            UvCurve::new(
                axis.clone(),
                vec![q(a), q([a[0] + b[0], a[1] + b[1]]), q(b)],
                vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.],
            )
            .unwrap()
        })
        .collect()
}
fn aperture_panels() -> Vec<NativeTrimmedPhotonPanel> {
    let u = Axis::new(4, [vec![0.; 5], vec![1.; 5]].concat()).unwrap();
    let v = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let graph = |front: bool| {
        Surface::new(
            u.clone(),
            v.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..5).map(move |i| {
                        let x = 2. * i as f64;
                        let z = if front {
                            x / 8.
                        } else if j == 1 {
                            match i {
                                1 | 3 => 0.09375,
                                2 => -0.125,
                                _ => 0.,
                            }
                        } else {
                            0.
                        };
                        [x, j as f64, z]
                    })
                })
                .collect(),
            vec![1.; 15],
        )
        .unwrap()
    };
    vec![
        NativeTrimmedPhotonPanel {
            source_id: "front-aperture".into(),
            region: FreeTrimRegion::new(graph(true), trim_rectangle(), vec![rational_aperture()])
                .unwrap(),
        },
        NativeTrimmedPhotonPanel {
            source_id: "rear-protected".into(),
            region: FreeTrimRegion::new(graph(false), trim_rectangle(), vec![]).unwrap(),
        },
    ]
}
fn aperture_seam() -> Vec<Seam> {
    // Two physically joined graph surfaces overlap in projected XY and
    // share x=0. The actual joined edge is G0; no fake G1 fold claim.
    vec![Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMin,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: false,
        order: 0,
        widths: [8., 8.],
    }]
}
fn aperture_controls() -> Vec<CameraStrokeControls> {
    vec![
        CameraStrokeControls {
            variables: vec![],
            hardpoints: vec![],
        },
        CameraStrokeControls {
            variables: (6..=8)
                .map(|pole_index| PoleVariable {
                    pole_index,
                    axis: 2,
                    max_displacement_mm: 0.5,
                })
                .collect(),
            // The original interior hardpoint zeroes exactly:
            // B1+B3=8/16, B2=6/16; 8*.09375-6*.125=0.
            hardpoints: vec![[0.5, 0.5]],
        },
    ]
}
fn aperture_request() -> CameraStrokeRequest {
    let samples = [
        (1., true),
        (3., false),
        (3.5, false),
        (4.5, false),
        (5., false),
        (7., true),
    ]
    .into_iter()
    .map(|(x, front)| {
        let p = [x, 1., if front { x / 8. } else { 0. }];
        let n = if front {
            unit([-0.125, 0., 1.])
        } else {
            [0., 0., 1.]
        };
        let i = unit([p[0], 0., p[2] - 80.]);
        let a = i.iter().zip(n).map(|(x, y)| x * y).sum::<f64>();
        let d: [f64; 3] = std::array::from_fn(|k| i[k] - 2. * a * n[k]);
        let t = (80. - p[2]) / d[2];
        // Fixed physical finite light bar, exact independent target
        // along its X centerline for desired front/back material.
        let frac = (p[0] + t * d[0] + 60.) / 100.;
        CameraStrokeSample {
            pixel: [500. + 800. * p[0] / (80. - p[2]), 400.],
            desired_bar_fraction: frac,
            weight: 1.,
        }
    })
    .collect();
    CameraStrokeRequest {
        camera: camera(),
        bar: LightBar::new([-60., 1., 80.], [40., 1., 80.]).unwrap(),
        gap_scale_mm: 4.,
        samples,
        max_material_drift_px: 0.1,
        min_screen_rms_reduction: 0.95,
    }
}
#[test]
fn native_trimmed_aperture_visibility_uses_actual_rational_uv_and_refuses_edges() {
    let panels = aperture_panels();
    let request = aperture_request();
    assert_eq!(panels[0].region.loops().len(), 2);
    assert!(panels[0].region.loops()[1]
        .iter()
        .all(|arc| arc.axis().degree() == 2 && arc.weights()[1] < 1.));
    let pixels = request.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
    let actual = map_trimmed_camera_stroke(&request.camera, &panels, &pixels).unwrap();
    assert_eq!(
        actual
            .iter()
            .map(|h| h.selected.source_id.as_str())
            .collect::<Vec<_>>(),
        vec![
            "front-aperture",
            "rear-protected",
            "rear-protected",
            "rear-protected",
            "rear-protected",
            "front-aperture"
        ]
    );
    let mut min_aperture_depth = f64::INFINITY;
    let mut max_lift = 0.0_f64;
    for (i, h) in actual.iter().enumerate() {
        let selected = h.selected.hit;
        assert_eq!(
            panels[selected.panel]
                .region
                .classify(selected.native_uv)
                .unwrap(),
            TrimLocation::Inside
        );
        max_lift = max_lift.max(selected.ray_gap_mm);
        assert!(selected.ray_gap_mm < 1e-9 && h.selected.trim_guard >= 1e-6);
        if (1..=4).contains(&i) {
            assert_eq!(h.skipped_foreground.len(), 1);
            let front = &h.skipped_foreground[0];
            assert_eq!(front.source_id, "front-aperture");
            assert_eq!(
                panels[0].region.classify(front.hit.native_uv).unwrap(),
                TrimLocation::Outside
            );
            assert!(front.hit.ray_distance_mm < selected.ray_distance_mm);
            min_aperture_depth =
                min_aperture_depth.min(selected.ray_distance_mm - front.hit.ray_distance_mm);
        } else {
            assert!(h.skipped_foreground.is_empty());
        }
    }
    // Same camera with untrimmed supports falsely occludes aperture;
    // new visibility must genuinely select the farther retained panel.
    let untrimmed = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let before = map_camera_stroke(&camera(), &untrimmed, &pixels).unwrap();
    assert!(before.iter().all(|h| h.panel == 0));
    // Exact hole east pole U=.75,V=.5 (front x=6,z=.75).
    let boundary_pixel = [500. + 800. * 6. / (80. - 0.75), 400.];
    assert!(
        matches!(map_trimmed_camera_stroke(&camera(),&panels,&[boundary_pixel]),Err(TrimmedStrokeError::Boundary{source_id,..}) if source_id=="front-aperture")
    );
    // Two actual retained equal-depth sheets are ambiguous.
    let mut copy = panels[1].clone();
    copy.source_id = "duplicate-rear".into();
    assert!(matches!(
        map_trimmed_camera_stroke(&camera(), &[panels[1].clone(), copy], &[[540., 400.]]),
        Err(TrimmedStrokeError::Camera(
            CameraStrokeError::Ambiguous { .. }
        ))
    ));
    let mut grazing = calibration();
    grazing.origin_mm = [-20., 1., 0.2];
    grazing.forward = [1., 0., 0.];
    grazing.right = [0., -1., 0.];
    grazing.up = [0., 0., 1.];
    assert!(matches!(
        map_trimmed_camera_stroke(
            &PinholeCamera::new(grazing).unwrap(),
            &panels,
            &[[500., 400.]]
        ),
        Err(TrimmedStrokeError::Camera(
            CameraStrokeError::UnresolvedRay { .. }
        ))
    ));
    // Combine the actual rational UV aperture with PHOTON-008's
    // genuinely rational multispan *support*, not just the affine fast path.
    let transform = |ring: Vec<UvCurve>| {
        ring.into_iter()
            .map(|a| {
                UvCurve::new(
                    a.axis().clone(),
                    a.poles()
                        .iter()
                        .map(|p| [-2. + 4. * p[0], 3. + 2. * p[1]])
                        .collect(),
                    a.weights().to_vec(),
                )
                .unwrap()
            })
            .collect::<Vec<_>>()
    };
    let rational_front = NativeTrimmedPhotonPanel {
        source_id: "rational-front-aperture".into(),
        region: FreeTrimRegion::new(
            rational_panel(0, 0., 2.),
            transform(trim_rectangle()),
            vec![transform(rational_aperture())],
        )
        .unwrap(),
    };
    let rational_back = NativeTrimmedPhotonPanel {
        source_id: "rational-back".into(),
        region: FreeTrimRegion::new(
            rational_panel(0, 0., 0.),
            transform(trim_rectangle()),
            vec![],
        )
        .unwrap(),
    };
    let edge = rational_front
        .region
        .surface()
        .jet_ordered(1., 4., 0)
        .unwrap()[0][0];
    let edge_pixel = [
        500. + 800. * edge[0] / (80. - edge[2]),
        400. - 800. * (edge[1] - 1.) / (80. - edge[2]),
    ];
    let rational_panels = [rational_front, rational_back];
    let h = map_trimmed_camera_stroke(&camera(), &rational_panels, &[[460., 400.], [430., 400.]])
        .unwrap();
    assert_eq!(h[0].selected.source_id, "rational-back");
    assert_eq!(
        h[0].skipped_foreground[0].source_id,
        "rational-front-aperture"
    );
    assert_eq!(
        h[0].selected.hit.graph_chart,
        CameraGraphChartKind::SeparableRationalSpline
    );
    assert_eq!(h[0].selected.hit.proven_chart_cells, 4);
    assert_eq!(h[1].selected.source_id, "rational-front-aperture");
    assert!(h[1].skipped_foreground.is_empty());
    assert!(
        matches!(map_trimmed_camera_stroke(&camera(),&rational_panels,&[edge_pixel]),Err(TrimmedStrokeError::Boundary{source_id,..}) if source_id=="rational-front-aperture")
    );
    eprintln!("PHOTON-009 rational aperture: six calibrated rays, four actual removed foreground support hits, minimum depth separation {:.12e} mm, max selected actual lift {:.12e} mm",min_aperture_depth,max_lift);
}
#[test]
fn native_trimmed_aperture_inverse_preserves_original_loops_physical_aperture_and_replays() {
    let panels = aperture_panels();
    let request = aperture_request();
    let controls = aperture_controls();
    let seams = aperture_seam();
    let p = preview_trimmed_camera_stroke(&panels, &seams, &request, &controls, options()).unwrap();
    assert!(p.screen_rms_after <= 0.05 * p.screen_rms_before);
    assert!(p.max_material_drift_px <= request.max_material_drift_px);
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let old_hits = p
        .original_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    let new_hits = p
        .candidate_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    assert!(
        (oracle_multi_rms(
            &original,
            &old_hits,
            &request,
            [0., 1., 80.],
            [-60., 1., 80.],
            100.
        ) - p.screen_rms_before)
            .abs()
            < 1e-12
    );
    assert!(
        (oracle_multi_rms(
            &p.coupled.surfaces,
            &new_hits,
            &request,
            [0., 1., 80.],
            [-60., 1., 80.],
            100.
        ) - p.screen_rms_after)
            .abs()
            < 1e-12
    );
    assert_eq!(p.candidate_panels[0], panels[0]);
    assert_eq!(p.candidate_panels[1].source_id, panels[1].source_id);
    assert_eq!(
        p.candidate_panels[1].region.loops(),
        panels[1].region.loops()
    );
    assert_ne!(
        p.candidate_panels[1].region.surface(),
        panels[1].region.surface()
    );
    assert!(p.coupled.seams_after.iter().flatten().all(|x| *x <= 1e-8));
    assert!(p.coupled.max_hardpoint_error_mm <= 1e-8);
    let mut max_aperture_gap = 0.0_f64;
    let mut max_rear_trim_gap = 0.0_f64;
    for (i, (old, new)) in panels.iter().zip(&p.candidate_panels).enumerate() {
        for (ring, arcs) in old.region.loops().iter().enumerate() {
            for (arc, c) in arcs.iter().enumerate() {
                let [a, b] = c.axis().domain();
                for j in 0..=16 {
                    let t = a + (b - a) * j as f64 / 16.;
                    let x = old.region.boundary_jet(ring, arc, t).unwrap()[0];
                    let y = new.region.boundary_jet(ring, arc, t).unwrap()[0];
                    let g = (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
                    if i == 0 {
                        max_aperture_gap = max_aperture_gap.max(g);
                    } else {
                        max_rear_trim_gap = max_rear_trim_gap.max(g);
                    }
                }
            }
        }
    }
    assert_eq!(max_aperture_gap, 0.);
    assert!(max_rear_trim_gap < 1e-10);
    assert_eq!(
        p.original_hits
            .iter()
            .map(|h| &h.selected.source_id)
            .collect::<Vec<_>>(),
        p.candidate_hits
            .iter()
            .map(|h| &h.selected.source_id)
            .collect::<Vec<_>>()
    );
    assert_eq!(
        p.candidate_hits
            .iter()
            .filter(|h| !h.skipped_foreground.is_empty())
            .count(),
        4
    );
    let max_lift = p
        .candidate_hits
        .iter()
        .map(|h| h.selected.hit.ray_gap_mm)
        .fold(0., f64::max);
    eprintln!("PHOTON-009 protected native aperture inverse: actual screen-ray RMS {:.12e}->{:.12e}, drift {:.12e} px, candidate lift {:.12e} mm, physical front aperture gap {:.12e}, rear trim gap {:.12e}, rank{}, steps{}",p.screen_rms_before,p.screen_rms_after,p.max_material_drift_px,max_lift,max_aperture_gap,max_rear_trim_gap,p.coupled.constraint_rank,p.coupled.accepted_steps);
    let mut doc = PhotonTrimmedNetworkDocument::new(panels.clone(), seams.clone()).unwrap();
    let mut other = PhotonTrimmedNetworkDocument::new(panels.clone(), seams).unwrap();
    let mut bad = controls.clone();
    bad[0].variables.push(PoleVariable {
        pole_index: 7,
        axis: 2,
        max_displacement_mm: 0.5,
    });
    assert!(
        matches!(doc.preview(&request,&bad,options()),Err(TrimmedStrokeError::ProtectedTrim{source_id}) if source_id=="front-aperture")
    );
    let mut boundary = controls.clone();
    boundary[1].variables.push(PoleVariable {
        pole_index: 5,
        axis: 2,
        max_displacement_mm: 0.5,
    });
    assert!(
        matches!(doc.preview(&request,&boundary,options()),Err(TrimmedStrokeError::BoundaryVariable{source_id,..}) if source_id=="rear-protected")
    );
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
    let candidate = doc.preview(&request, &controls, options()).unwrap();
    let stale = doc.preview(&request, &controls, options()).unwrap();
    let foreign = doc.preview(&request, &controls, options()).unwrap();
    assert_eq!(
        other.commit(foreign),
        Err(TrimmedStrokeError::StaleProposal)
    );
    let expected = candidate.preview().candidate_panels.clone();
    doc.commit(candidate).unwrap();
    assert_eq!(doc.revision(), 1);
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(doc.commit(stale), Err(TrimmedStrokeError::StaleProposal));
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(other.panels().unwrap(), panels);
}

fn exact_rational_circle(approximate: bool) -> Vec<UvCurve> {
    // Quarter circle rational parametrization x=(1-t²)/(1+t²),
    // y=2t/(1+t²), exact homogeneous t-Bernstein weights [.5,.5,1].
    // Cartesian quarter control positions are exact dyadic. The
    // conventional sqrt(2)/2 alternative is intentionally not exact
    // binary64 and must not earn a whole-curve polynomial certificate.
    let p = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let q = |p: [f64; 2]| [0.5 + 0.25 * p[0], 0.5 + 0.25 * p[1]];
    (0..4)
        .map(|i| {
            let a = p[i];
            let b = p[(i + 1) % 4];
            UvCurve::new(
                axis.clone(),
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
fn conic_mode_panels(initial_amp: f64, approximate: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let u = Axis::new(10, [vec![0.; 11], vec![1.; 11]].concat()).unwrap();
    let v = Axis::new(8, [vec![0.; 9], vec![1.; 9]].concat()).unwrap();
    let mode = protected_trim_mode_coefficients();
    assert_eq!(mode.len(), 99);
    let make = |front: bool| {
        let poles = (0..9)
            .flat_map(|j| {
                let mode = &mode;
                (0..11).map(move |i| {
                    [
                        i as f64,
                        j as f64 * 0.25,
                        if front {
                            i as f64 / 8. + initial_amp * mode[j * 11 + i]
                        } else {
                            0.
                        },
                    ]
                })
            })
            .collect();
        Surface::new(u.clone(), v.clone(), poles, vec![1.; 99]).unwrap()
    };
    vec![
        NativeTrimmedPhotonPanel {
            source_id: "editable-conic-front".into(),
            region: FreeTrimRegion::new(
                make(true),
                trim_rectangle(),
                vec![exact_rational_circle(approximate)],
            )
            .unwrap(),
        },
        NativeTrimmedPhotonPanel {
            source_id: "fixed-rear".into(),
            region: FreeTrimRegion::new(make(false), trim_rectangle(), vec![]).unwrap(),
        },
    ]
}
fn conic_mode_request() -> CameraStrokeRequest {
    // Independent physically feasible desired front plane z=x/8 and
    // flat rear. The initial mode changes actual source geometry, but
    // the desired calibrated camera pixels/fractions do not use UVs.
    let samples = [
        (0.9, true),
        (1.5, true),
        (2.1, true),
        (3.7, false),
        (5., false),
        (6.4, false),
        (7.9, true),
        (8.4, true),
        (9., true),
        (9.4, true),
    ]
    .into_iter()
    .map(|(x, front)| {
        let p = [x, 1., if front { x / 8. } else { 0. }];
        let n = if front {
            unit([-0.125, 0., 1.])
        } else {
            [0., 0., 1.]
        };
        let i = unit([p[0], 0., p[2] - 400.]);
        let dot = i.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
        let d: [f64; 3] = std::array::from_fn(|k| i[k] - 2. * dot * n[k]);
        let t = (400. - p[2]) / d[2];
        CameraStrokeSample {
            pixel: [500. + 4000. * p[0] / (400. - p[2]), 400.],
            desired_bar_fraction: (p[0] + t * d[0] + 200.) / 280.,
            weight: 1.,
        }
    })
    .collect();
    CameraStrokeRequest {
        camera: {
            let mut c = calibration();
            c.origin_mm = [0., 1., 400.];
            c.focal_px = [4000., 4000.];
            c.depth_range_mm = [1., 800.];
            PinholeCamera::new(c).unwrap()
        },
        bar: LightBar::new([-200., 1., 400.], [80., 1., 400.]).unwrap(),
        gap_scale_mm: 4.,
        samples,
        max_material_drift_px: 0.2,
        min_screen_rms_reduction: 0.95,
    }
}
fn conic_mode_seams() -> Vec<Seam> {
    vec![Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMin,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: false,
        order: 0,
        widths: [10., 10.],
    }]
}
fn mode_options() -> ProtectedTrimModeOptions {
    ProtectedTrimModeOptions {
        source_id: "editable-conic-front".into(),
        max_amplitude_mm: 32.,
        hardpoints: vec![[0.125, 0.5]],
    }
}
fn analytic_mode(u: f64, v: f64) -> f64 {
    (705600. / 4194304.)
        * u.powi(2)
        * (1. - u).powi(2)
        * v.powi(2)
        * (1. - v).powi(2)
        * ((4. * u - 2.).powi(2) + (4. * v - 2.).powi(2) - 1.).powi(2)
        * (8. * u - 1.).powi(2)
}
#[test]
fn exact_conic_protected_mode_edits_actual_visible_holed_panel_with_whole_trim_first_jet() {
    let panels = conic_mode_panels(16., false);
    let source = panels[0].region.surface();
    let req = conic_mode_request();
    // Independent mode polynomial vs actual native input, not test-only
    // pole snapshots. Visible regions physically move by real mm.
    for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
        for v in [0.35, 0.5, 0.7] {
            let p = source.jet_ordered(u, v, 0).unwrap()[0][0];
            assert!(((p[2] - p[0] / 8.) - 16. * analytic_mode(u, v)).abs() < 1e-11);
        }
    }
    let options = mode_options();
    let preview =
        preview_protected_trim_mode(&panels, &conic_mode_seams(), &req, &options).unwrap();
    assert_eq!(preview.proof.conic_zero_homogeneous_coefficients, 20);
    assert_eq!(preview.proof.protected_derivative_order, 1);
    assert_eq!(preview.proof.protected_iso_u, 0.125);
    assert_eq!(preview.proof.protected_hardpoint_count, 1);
    assert_eq!(
        panels[0].region.classify([0.125, 0.5]).unwrap(),
        TrimLocation::Inside
    );
    assert!(preview.proof.changed_poles > 0 && preview.proof.max_pole_displacement_mm > 1.);
    assert!(preview.screen_rms_after <= 0.05 * preview.screen_rms_before);
    assert!(preview.max_material_drift_px <= req.max_material_drift_px);
    assert!(preview.seams_after.iter().flatten().all(|x| *x <= 1e-8));
    assert!(preview.max_hardpoint_gap_mm <= 1e-8);
    let edited = preview.candidate_panels[0].region.surface();
    assert_ne!(source, edited);
    assert_eq!(preview.candidate_panels[1], panels[1]);
    assert_eq!(
        preview.candidate_panels[0].region.loops(),
        panels[0].region.loops()
    );
    assert_eq!(preview.candidate_panels[0].source_id, panels[0].source_id);
    let original = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let candidate = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let old_hits = preview
        .original_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    let new_hits = preview
        .candidate_hits
        .iter()
        .map(|h| h.selected.hit)
        .collect::<Vec<_>>();
    assert!(preview
        .original_hits
        .iter()
        .any(|h| h.selected.source_id == "editable-conic-front"));
    assert!(preview
        .original_hits
        .iter()
        .any(|h| h.selected.source_id == "fixed-rear" && !h.skipped_foreground.is_empty()));
    assert!(
        (oracle_multi_rms(
            &original,
            &old_hits,
            &req,
            [0., 1., 400.],
            [-200., 1., 400.],
            280.
        ) - preview.screen_rms_before)
            .abs()
            < 1e-12
    );
    assert!(
        (oracle_multi_rms(
            &candidate,
            &new_hits,
            &req,
            [0., 1., 400.],
            [-200., 1., 400.],
            280.
        ) - preview.screen_rms_after)
            .abs()
            < 1e-12
    );
    // The candidate is an actual changed stored control net. Independently
    // sample full first surface jets along every exact original trim arc,
    // in addition to the whole-curve coefficient proof in the result.
    let mut max_position = 0.0_f64;
    let mut max_jet = 0.0_f64;
    let mut count = 0;
    for ring in panels[0].region.loops() {
        for arc in ring {
            let [a, b] = arc.axis().domain();
            for k in 0..=32 {
                let t = a + (b - a) * k as f64 / 32.;
                let uv = arc.jet(t).unwrap()[0];
                let x = source.jet_ordered(uv[0], uv[1], 1).unwrap();
                let y = edited.jet_ordered(uv[0], uv[1], 1).unwrap();
                let gap =
                    |a: [f64; 3], b: [f64; 3]| (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]);
                max_position = max_position.max(gap(x[0][0], y[0][0]));
                max_jet = max_jet
                    .max(gap(x[1][0], y[1][0]))
                    .max(gap(x[0][1], y[0][1]));
                count += 1;
            }
        }
    }
    assert!(max_position < 1e-10 && max_jet < 1e-10);
    let visible = [0.875, 0.5];
    assert_eq!(
        panels[0].region.classify(visible).unwrap(),
        TrimLocation::Inside
    );
    let a = source.jet_ordered(visible[0], visible[1], 0).unwrap()[0][0];
    let b = edited.jet_ordered(visible[0], visible[1], 0).unwrap()[0][0];
    assert!((a[2] - b[2]).abs() > 0.05);
    assert!(
        ((b[2] - a[2]) - preview.proof.amplitude_mm * analytic_mode(visible[0], visible[1])).abs()
            < 1e-11
    );
    let gap = preview
        .candidate_hits
        .iter()
        .map(|h| h.selected.hit.ray_gap_mm)
        .fold(0., f64::max);
    eprintln!("PHOTON-010 protected conic mode actual ray RMS {:.12e}->{:.12e}, scalar amplitude {:.12e}mm, changed poles {}, actual visible point change {:.12e}mm, drift {:.12e}px, lift {:.12e}mm, {} trim jet stations position {:.12e}mm and first derivative {:.12e}mm, 20 exact conic zero coefficients, {} steps",preview.screen_rms_before,preview.screen_rms_after,preview.proof.amplitude_mm,preview.proof.changed_poles,(a[2]-b[2]).abs(),preview.max_material_drift_px,gap,count,max_position,max_jet,preview.accepted_steps);
}
#[test]
fn protected_trim_mode_refuses_nonexact_conic_unprotected_hardpoint_and_replays_atomically() {
    let panels = conic_mode_panels(16., false);
    let req = conic_mode_request();
    let opt = mode_options();
    let mut doc = PhotonProtectedTrimNetworkDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    let mut foreign = PhotonProtectedTrimNetworkDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    let approximate = conic_mode_panels(16., true);
    assert!(matches!(
        preview_protected_trim_mode(&approximate, &conic_mode_seams(), &req, &opt),
        Err(ProtectedTrimModeError::UnsupportedConic { .. })
    ));
    let mut bad = opt.clone();
    bad.hardpoints = vec![[0.9, 0.5]];
    assert!(matches!(
        doc.preview(&req, &bad),
        Err(ProtectedTrimModeError::UnprotectedHardpoint { .. })
    ));
    // The earlier near-camera view genuinely violates this chart's
    // strict conservative derivative-dominance proof; no ray fallback.
    let mut wide = req.clone();
    wide.camera = camera();
    assert!(matches!(
        doc.preview(&wide, &opt),
        Err(ProtectedTrimModeError::Trim(TrimmedStrokeError::Camera(
            CameraStrokeError::UnresolvedRay { .. }
        )))
    ));
    // An original tiny stored control value cannot receive even the
    // smallest nonzero exact dyadic mode delta without rounding away
    // that original value. Never accept such an approximate edit.
    let mut rounding = panels.clone();
    let old = rounding[0].region.surface();
    let (u, v) = old.axes();
    let mut poles = old.poles().to_vec();
    let nonzero = protected_trim_mode_coefficients()
        .iter()
        .position(|m| *m != 0.)
        .unwrap();
    poles[nonzero][2] = 1e-100;
    let changed = Surface::new(u.clone(), v.clone(), poles, old.weights().to_vec()).unwrap();
    let loops = rounding[0].region.loops();
    rounding[0].region =
        FreeTrimRegion::new(changed, loops[0].clone(), loops[1..].to_vec()).unwrap();
    assert!(
        matches!(preview_protected_trim_mode(&rounding,&conic_mode_seams(),&req,&opt),Err(ProtectedTrimModeError::InexactControlEdit{pole}) if pole==nonzero)
    );
    let mut tiny = req.clone();
    tiny.max_material_drift_px = 1e-6;
    assert!(matches!(
        doc.preview(&tiny, &opt),
        Err(ProtectedTrimModeError::Camera(
            CameraStrokeError::Drift { .. }
        ))
    ));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
    // The original locked-support API is preserved, not silently relaxed.
    let mut old_doc =
        PhotonTrimmedNetworkDocument::new(panels.clone(), conic_mode_seams()).unwrap();
    let mut old_controls = vec![
        CameraStrokeControls {
            variables: vec![],
            hardpoints: vec![]
        };
        2
    ];
    old_controls[0].variables.push(PoleVariable {
        pole_index: 38,
        axis: 2,
        max_displacement_mm: 1.,
    });
    assert!(matches!(
        old_doc.preview(&req, &old_controls, options()),
        Err(TrimmedStrokeError::ProtectedTrim { .. })
    ));
    assert!(old_doc.undo().is_err());
    let p = doc.preview(&req, &opt).unwrap();
    let stale = doc.preview(&req, &opt).unwrap();
    let cross = doc.preview(&req, &opt).unwrap();
    assert_eq!(
        foreign.commit(cross),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    let expected = p.preview().candidate_panels.clone();
    doc.commit(p).unwrap();
    assert_eq!(doc.revision(), 1);
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(foreign.panels().unwrap(), panels);
}

// Independent second physical studio view and odd/even native mode.
fn conic_multi_mode_panels() -> Vec<NativeTrimmedPhotonPanel> {
    let u = Axis::new(10, [vec![0.; 11], vec![1.; 11]].concat()).unwrap();
    let v = Axis::new(9, [vec![0.; 10], vec![1.; 10]].concat()).unwrap();
    let modes = protected_trim_multi_mode_coefficients();
    let make = |front: bool| {
        let poles = (0..10)
            .flat_map(|j| {
                let modes = &modes;
                (0..11).map(move |i| {
                    [
                        i as f64,
                        j as f64 * 0.25,
                        if front {
                            i as f64 / 8. + 12. * modes[0][j * 11 + i] + 8. * modes[1][j * 11 + i]
                        } else {
                            0.
                        },
                    ]
                })
            })
            .collect();
        Surface::new(u.clone(), v.clone(), poles, vec![1.; 110]).unwrap()
    };
    vec![
        NativeTrimmedPhotonPanel {
            source_id: "editable-conic-front".into(),
            region: FreeTrimRegion::new(
                make(true),
                trim_rectangle(),
                vec![exact_rational_circle(false)],
            )
            .unwrap(),
        },
        NativeTrimmedPhotonPanel {
            source_id: "fixed-rear".into(),
            region: FreeTrimRegion::new(make(false), trim_rectangle(), vec![]).unwrap(),
        },
    ]
}
fn conic_multi_mode_views() -> Vec<CameraStrokeView> {
    [("lower", 0.75), ("upper", 1.5)]
        .into_iter()
        .map(|(id, y)| {
            let mut stroke = conic_mode_request();
            let mut cal = calibration();
            cal.origin_mm = [0., y, 400.];
            cal.focal_px = [4000., 4000.];
            cal.depth_range_mm = [1., 800.];
            stroke.camera = PinholeCamera::new(cal).unwrap();
            stroke.bar = LightBar::new([-200., y, 400.], [80., y, 400.]).unwrap();
            // Same independently constructed target plane and x coordinates,
            // but distinct camera origins and physical studio bars.
            CameraStrokeView {
                view_id: id.into(),
                stroke,
                view_weight: 1.,
            }
        })
        .collect()
}
#[test]
fn protected_two_independent_modes_jointly_meet_two_physical_views() {
    let panels = conic_multi_mode_panels();
    let views = conic_multi_mode_views();
    let opt = mode_options();
    let mut doc = PhotonProtectedTrimMultiModeDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &opt).unwrap();
    let preview = proposal.preview();
    // Independent analytic polynomial, including the odd V factor,
    // versus the actual stored starting and edited native surfaces.
    for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
        for v in [0.2, 0.333, 0.5, 0.667, 0.8] {
            let a = panels[0].region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
            let b = preview.candidate_panels[0]
                .region
                .surface()
                .jet_ordered(u, v, 0)
                .unwrap()[0][0];
            let expected = 0.9 * analytic_mode(u, v) * (12. + 8. * (2. * v - 1.));
            assert!((a[2] - b[2] - expected).abs() < 1e-11);
        }
    }
    assert_eq!(preview.normal_matrix_rank, 2);
    assert_eq!(preview.amplitudes_mm, [-12., -8.]);
    assert_eq!(preview.conic_zero_homogeneous_coefficients, 20);
    assert!(preview.changed_poles > 0);
    assert!(preview.max_hardpoint_gap_mm < 1e-8);
    assert!(preview.seams_after.iter().flatten().all(|x| *x < 1e-8));
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    assert_eq!(panels[1], preview.candidate_panels[1]);
    assert_eq!(
        panels[0].region.loops(),
        preview.candidate_panels[0].region.loops()
    );
    for ((report, view), y) in preview.views.iter().zip(&views).zip([0.75, 1.5]) {
        assert!(report.audit.optical_accepted);
        assert!(report.audit.screen_rms_after < report.audit.screen_rms_before * 0.05);
        let old_hits = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let hits = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        assert!(report
            .original_hits
            .iter()
            .any(|h| !h.skipped_foreground.is_empty()));
        let oracle_before = oracle_multi_rms(
            &old,
            &old_hits,
            &view.stroke,
            [0., y, 400.],
            [-200., y, 400.],
            280.,
        );
        let oracle_after = oracle_multi_rms(
            &new,
            &hits,
            &view.stroke,
            [0., y, 400.],
            [-200., y, 400.],
            280.,
        );
        assert!((oracle_before - report.audit.screen_rms_before).abs() < 1e-12);
        assert!((oracle_after - report.audit.screen_rms_after).abs() < 1e-12);
        eprintln!(
            "PHOTON-011 {} physical ray RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",
            report.audit.view_id,
            report.audit.screen_rms_before,
            report.audit.screen_rms_after,
            report.audit.max_material_drift_px,
            hits.iter().map(|h| h.ray_gap_mm).fold(0., f64::max)
        );
    }
    let mut gap = 0.0_f64;
    let mut jet_gap = 0.0_f64;
    for ring in panels[0].region.loops() {
        for arc in ring {
            let [a, b] = arc.axis().domain();
            for k in 0..=32 {
                let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                let x = old[0].jet_ordered(uv[0], uv[1], 1).unwrap();
                let y = new[0].jet_ordered(uv[0], uv[1], 1).unwrap();
                let d =
                    |x: [f64; 3], y: [f64; 3]| (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
                gap = gap.max(d(x[0][0], y[0][0]));
                jet_gap = jet_gap.max(d(x[0][1], y[0][1])).max(d(x[1][0], y[1][0]));
            }
        }
    }
    assert!(gap < 1e-10 && jet_gap < 1e-10);
    let material = |v: f64| {
        old[0].jet_ordered(0.875, v, 0).unwrap()[0][0][2]
            - new[0].jet_ordered(0.875, v, 0).unwrap()[0][0][2]
    };
    assert!(material(0.333) > 0.01 && material(0.667) > 0.01);
    assert!((material(0.333) - material(0.667)).abs() > 0.01);
    eprintln!("PHOTON-011 exact amplitudes {:?}, rank {}, changed poles {}, visible material {:.12e}/{:.12e}mm, 264 trim stations gap {:.12e}mm first jet {:.12e}mm, {} steps",preview.amplitudes_mm,preview.normal_matrix_rank,preview.changed_poles,material(0.333),material(0.667),gap,jet_gap,preview.accepted_steps);
    let final_panels = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &opt).unwrap();
    let foreign = PhotonProtectedTrimMultiModeDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    assert_eq!(
        doc.commit(foreign.preview(&views, &opt).unwrap()),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    assert_eq!(doc.panels().unwrap(), panels);
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), final_panels);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), final_panels);
}
#[test]
fn protected_multi_mode_refuses_conflicting_view_atomically() {
    let panels = conic_multi_mode_panels();
    let mut views = conic_multi_mode_views();
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.9999;
    }
    let opt = mode_options();
    let mut conflict = views[0].clone();
    conflict.view_id = "incompatible lower".into();
    for s in &mut conflict.stroke.samples {
        s.desired_bar_fraction += 0.015;
    }
    views.push(conflict);
    let doc = PhotonProtectedTrimMultiModeDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    let refusal = doc.preview(&views, &opt);
    let Err(ProtectedTrimModeError::ConflictingViews { audits }) = refusal else {
        panic!("Expected strict incompatible view refusal");
    };
    assert_eq!(audits.len(), 3);
    assert!(audits.iter().any(|a| !a.optical_accepted));
    // Same calibrated pixels and bar, incompatible fractions differ by
    // 0.015; triangle inequality makes joint RMS <= sum of individual
    // required ceilings impossible.
    let ceilings = (audits[0].screen_rms_before + audits[2].screen_rms_before) * 0.0001;
    assert!(ceilings < 0.015);
    eprintln!("PHOTON-011 conflicting views: required ceilings sum {:.12e} vs mandatory residual separation 0.015, actual refused audits {:?}",ceilings,audits);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

// PHOTON-012: two actual rational apertures and intervening visible bridge.
use witness_x::photon::{
    protected_double_trim_mode_coefficients, PhotonProtectedDoubleTrimModeDocument,
};
fn double_trim_panels(approximate_right: bool, reverse: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let axis = Axis::new(12, [vec![0.; 13], vec![1.; 13]].concat()).unwrap();
    let modes = protected_double_trim_mode_coefficients();
    let make = |front: bool| {
        let poles = (0..13)
            .flat_map(|j| {
                let m = &modes;
                (0..13).map(move |i| {
                    [
                        i as f64,
                        j as f64 * 0.25,
                        if front {
                            i as f64 / 8. + 16. * m[j * 13 + i]
                        } else {
                            0.
                        },
                    ]
                })
            })
            .collect();
        Surface::new(axis.clone(), axis.clone(), poles, vec![1.; 169]).unwrap()
    };
    let circle = |center: f64, approximate: bool| {
        exact_rational_circle(approximate)
            .iter()
            .map(|a| {
                UvCurve::new(
                    a.axis().clone(),
                    a.poles()
                        .iter()
                        .map(|p| [center + (p[0] - 0.5) / 2., 0.5 + (p[1] - 0.5) / 2.])
                        .collect(),
                    a.weights().to_vec(),
                )
                .unwrap()
            })
            .collect::<Vec<_>>()
    };
    let mut holes = vec![circle(0.25, false), circle(0.75, approximate_right)];
    if reverse {
        holes.reverse();
    }
    vec![
        NativeTrimmedPhotonPanel {
            source_id: "editable-double-aperture".into(),
            region: FreeTrimRegion::new(make(true), trim_rectangle(), holes).unwrap(),
        },
        NativeTrimmedPhotonPanel {
            source_id: "fixed-rear".into(),
            region: FreeTrimRegion::new(make(false), trim_rectangle(), vec![]).unwrap(),
        },
    ]
}
fn double_trim_views() -> Vec<CameraStrokeView> {
    [("through both holes", 1.5), ("around both holes", 0.75)]
        .into_iter()
        .map(|(id, y)| {
            let mut cal = calibration();
            cal.origin_mm = [0., y, 400.];
            cal.focal_px = [4000., 4000.];
            cal.depth_range_mm = [1., 800.];
            let samples = [
                0.8, 1.2, 2.2, 3., 3.8, 4.9, 6., 7.1, 8.2, 9., 9.8, 10.8, 11.2,
            ]
            .into_iter()
            .map(|x| {
                let front = y != 1.5 || !((1.5..4.5).contains(&x) || (7.5..10.5).contains(&x));
                let p = [x, y, if front { x / 8. } else { 0. }];
                let n = if front {
                    unit([-0.125, 0., 1.])
                } else {
                    [0., 0., 1.]
                };
                let i = unit([p[0], 0., p[2] - 400.]);
                let dot = i.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
                let d: [f64; 3] = std::array::from_fn(|k| i[k] - 2. * dot * n[k]);
                let t = (400. - p[2]) / d[2];
                CameraStrokeSample {
                    pixel: [500. + 4000. * p[0] / (400. - p[2]), 400.],
                    desired_bar_fraction: (p[0] + t * d[0] + 200.) / 280.,
                    weight: 1.,
                }
            })
            .collect();
            CameraStrokeView {
                view_id: id.into(),
                view_weight: 1.,
                stroke: CameraStrokeRequest {
                    camera: PinholeCamera::new(cal).unwrap(),
                    bar: LightBar::new([-200., y, 400.], [80., y, 400.]).unwrap(),
                    gap_scale_mm: 4.,
                    samples,
                    max_material_drift_px: 0.2,
                    min_screen_rms_reduction: 0.95,
                },
            }
        })
        .collect()
}
fn double_trim_options() -> ProtectedTrimModeOptions {
    ProtectedTrimModeOptions {
        source_id: "editable-double-aperture".into(),
        max_amplitude_mm: 32.,
        hardpoints: vec![[0.125, 0.5], [0.875, 0.5], [0., 0.5]],
    }
}
fn analytic_double_mode(u: f64, v: f64) -> f64 {
    27720_f64.powi(2) / 1099511627776.
        * u.powi(2)
        * (1. - u).powi(2)
        * v.powi(2)
        * (1. - v).powi(2)
        * ((8. * u - 2.).powi(2) + (8. * v - 4.).powi(2) - 1.).powi(2)
        * ((8. * u - 6.).powi(2) + (8. * v - 4.).powi(2) - 1.).powi(2)
}
#[test]
fn double_aperture_native_optical_edit_preserves_both_whole_original_trim_first_jets() {
    let panels = double_trim_panels(false, true);
    let views = double_trim_views();
    let opt = double_trim_options();
    let mut doc = PhotonProtectedDoubleTrimModeDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &opt).unwrap();
    let preview = proposal.preview();
    assert_eq!(preview.conic_zero_homogeneous_coefficients, [20, 20]);
    assert_eq!(preview.conic_ring_indices, [2, 1]);
    assert_eq!(preview.source_id, opt.source_id);
    assert_eq!(preview.protected_derivative_order, 1);
    assert_eq!(preview.amplitude_mm, -16.);
    assert!(preview.changed_poles > 0);
    assert!(preview.max_hardpoint_gap_mm < 1e-8);
    assert!(preview.seams_after.iter().flatten().all(|x| *x < 1e-8));
    assert_eq!(preview.candidate_panels[1], panels[1]);
    assert_eq!(
        preview.candidate_panels[0].region.loops(),
        panels[0].region.loops()
    );
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    for u in [0.05, 0.125, 0.25, 0.4, 0.5, 0.6, 0.75, 0.875, 0.95] {
        for v in [0.2, 0.375, 0.5, 0.625, 0.8] {
            let a = old[0].jet_ordered(u, v, 0).unwrap()[0][0];
            let b = new[0].jet_ordered(u, v, 0).unwrap()[0][0];
            assert!((a[2] - b[2] - 16. * analytic_double_mode(u, v)).abs() < 1e-10);
        }
    }
    let through = &preview.views[0];
    for hits in [&through.original_hits, &through.candidate_hits] {
        assert_eq!(hits[3].selected.source_id, "fixed-rear");
        assert_eq!(hits[9].selected.source_id, "fixed-rear");
        assert_eq!(hits[6].selected.source_id, "editable-double-aperture");
        assert!((hits[3].skipped_foreground[0].hit.native_uv[0] - 0.25).abs() < 0.02);
        assert!((hits[9].skipped_foreground[0].hit.native_uv[0] - 0.75).abs() < 0.02);
        assert_eq!(
            hits.iter()
                .filter(|h| !h.skipped_foreground.is_empty())
                .count(),
            6
        );
    }
    for ((view, report), y) in views.iter().zip(&preview.views).zip([1.5, 0.75]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        assert!(report.audit.optical_accepted);
        assert!(report.audit.screen_rms_after < report.audit.screen_rms_before * 0.05);
        assert!(
            (oracle_multi_rms(
                &old,
                &a,
                &view.stroke,
                [0., y, 400.],
                [-200., y, 400.],
                280.
            ) - report.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &new,
                &b,
                &view.stroke,
                [0., y, 400.],
                [-200., y, 400.],
                280.
            ) - report.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        eprintln!(
            "PHOTON-012 {} ray RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",
            report.audit.view_id,
            report.audit.screen_rms_before,
            report.audit.screen_rms_after,
            report.audit.max_material_drift_px,
            b.iter().map(|h| h.ray_gap_mm).fold(0., f64::max)
        );
    }
    let mut gaps = [[0.0_f64; 2]; 3];
    for (ring, report) in panels[0].region.loops().iter().zip(&mut gaps) {
        for arc in ring {
            let [a, b] = arc.axis().domain();
            for k in 0..=32 {
                let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                let x = old[0].jet_ordered(uv[0], uv[1], 1).unwrap();
                let y = new[0].jet_ordered(uv[0], uv[1], 1).unwrap();
                let d =
                    |x: [f64; 3], y: [f64; 3]| (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
                report[0] = report[0].max(d(x[0][0], y[0][0]));
                report[1] = report[1].max(d(x[0][1], y[0][1])).max(d(x[1][0], y[1][0]));
            }
        }
    }
    assert!(gaps.iter().flatten().all(|x| *x < 1e-10));
    let material = old[0].jet_ordered(0.5, 0.25, 0).unwrap()[0][0][2]
        - new[0].jet_ordered(0.5, 0.25, 0).unwrap()[0][0][2];
    assert!(material > 0.03);
    eprintln!("PHOTON-012 exact amplitude {:.12e}mm, changed poles {}, visible bridge adjacent material {:.12e}mm, 396 trim/perimeter stations per-ring position and first-jet gaps {:?}, {} steps",preview.amplitude_mm,preview.changed_poles,material,gaps,preview.accepted_steps);
    let expected = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &opt).unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
}
#[test]
fn double_aperture_rejects_one_nonexact_hole_and_unprotected_hardpoint_atomically() {
    let opt = double_trim_options();
    let bad = double_trim_panels(true, false);
    assert!(matches!(
        PhotonProtectedDoubleTrimModeDocument::new(bad, conic_mode_seams(), opt.source_id.clone()),
        Err(ProtectedTrimModeError::UnsupportedConic { .. })
    ));
    let panels = double_trim_panels(false, false);
    let doc = PhotonProtectedDoubleTrimModeDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    let mut bad = opt.clone();
    bad.hardpoints.push([0.5, 0.5]);
    assert!(matches!(
        doc.preview(&double_trim_views(), &bad),
        Err(ProtectedTrimModeError::UnprotectedHardpoint { .. })
    ));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}
#[test]
fn double_aperture_conflicting_stroke_refuses_atomic_optical_transaction() {
    let panels = double_trim_panels(false, false);
    let opt = double_trim_options();
    let mut views = double_trim_views();
    let mut conflict = views[0].clone();
    conflict.view_id = "incompatible same two-aperture stroke".into();
    for s in &mut conflict.stroke.samples {
        s.desired_bar_fraction += 0.015;
    }
    views.push(conflict);
    let doc = PhotonProtectedDoubleTrimModeDocument::new(
        panels.clone(),
        conic_mode_seams(),
        opt.source_id.clone(),
    )
    .unwrap();
    let Err(ProtectedTrimModeError::ConflictingViews { audits }) = doc.preview(&views, &opt) else {
        panic!("Expected strict conflicting two-aperture view refusal");
    };
    assert_eq!(audits.len(), 3);
    assert!(audits.iter().any(|a| !a.optical_accepted));
    let ceilings = (audits[0].screen_rms_before + audits[2].screen_rms_before) * 0.05;
    assert!(ceilings < 0.015);
    eprintln!("PHOTON-012 incompatible two-aperture stroke: required ceilings sum {:.12e}, separation 0.015, actual refused audits {:?}",ceilings,audits);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

// PHOTON-013: actual two original conic-trimmed native panels connected
// by a shared first derivative seam; no hidden change to fixed rear.
use witness_x::photon::PhotonProtectedCrossPanelModeDocument;
fn cross_protected_panels(occluder: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let u = Axis::new(10, [vec![0.; 11], vec![1.; 11]].concat()).unwrap();
    let v = Axis::new(8, [vec![0.; 9], vec![1.; 9]].concat()).unwrap();
    let mode = protected_trim_mode_coefficients();
    let make = |panel: usize| {
        let poles = (0..9)
            .flat_map(|j| {
                let mode = &mode;
                (0..11).map(move |i| {
                    let x = if panel == 2 {
                        2. * i as f64
                    } else {
                        10. * panel as f64 + i as f64
                    };
                    let z = if panel == 2 {
                        if occluder {
                            x / 2.
                        } else {
                            0.
                        }
                    } else {
                        x / 8. + [16., -12.][panel] * mode[j * 11 + i]
                    };
                    [x, j as f64 * 0.25, z]
                })
            })
            .collect();
        Surface::new(u.clone(), v.clone(), poles, vec![1.; 99]).unwrap()
    };
    ["native-left", "native-right", "fixed-support"]
        .into_iter()
        .enumerate()
        .map(|(i, id)| NativeTrimmedPhotonPanel {
            source_id: id.into(),
            region: FreeTrimRegion::new(
                make(i),
                trim_rectangle(),
                if i < 2 {
                    vec![exact_rational_circle(false)]
                } else {
                    vec![]
                },
            )
            .unwrap(),
        })
        .collect()
}
fn cross_protected_seams() -> Vec<Seam> {
    vec![
        Seam {
            a: EdgeRef {
                patch: 0,
                edge: Edge::UMax,
            },
            b: EdgeRef {
                patch: 1,
                edge: Edge::UMin,
            },
            reverse: false,
            order: 1,
            widths: [10., 10.],
        },
        Seam {
            a: EdgeRef {
                patch: 0,
                edge: Edge::UMin,
            },
            b: EdgeRef {
                patch: 2,
                edge: Edge::UMin,
            },
            reverse: false,
            order: 0,
            widths: [10., 20.],
        },
    ]
}
fn cross_protected_options() -> [ProtectedTrimModeOptions; 2] {
    ["native-left", "native-right"].map(|id| ProtectedTrimModeOptions {
        source_id: id.into(),
        max_amplitude_mm: 32.,
        hardpoints: vec![[0.125, 0.5]],
    })
}
fn cross_protected_views() -> Vec<CameraStrokeView> {
    [
        ("through both connected panels", 1.),
        ("around both connected panels", 0.3),
    ]
    .into_iter()
    .map(|(id, y)| {
        let mut cal = calibration();
        cal.origin_mm = [0., y, 1600.];
        cal.focal_px = [8000., 8000.];
        cal.depth_range_mm = [1., 3200.];
        let samples = [
            0.9, 1.5, 2.1, 3.7, 5., 6.4, 7.9, 8.4, 9., 9.4, 10.9, 11.5, 12.1, 13.7, 15., 16.4,
            17.9, 18.4, 19., 19.4,
        ]
        .into_iter()
        .map(|x| {
            let local = if x >= 10. { x - 10. } else { x };
            let front = y != 1. || !(2.5..7.5).contains(&local);
            let p = [x, y, if front { x / 8. } else { 0. }];
            let n = if front {
                unit([-0.125, 0., 1.])
            } else {
                [0., 0., 1.]
            };
            let incident = unit([p[0], 0., p[2] - 1600.]);
            let dot = incident.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
            let d: [f64; 3] = std::array::from_fn(|k| incident[k] - 2. * dot * n[k]);
            let t = (1600. - p[2]) / d[2];
            CameraStrokeSample {
                pixel: [500. + 8000. * p[0] / (1600. - p[2]), 400.],
                desired_bar_fraction: (p[0] + t * d[0] + 10000.) / 20000.,
                weight: 1.,
            }
        })
        .collect();
        CameraStrokeView {
            view_id: id.into(),
            view_weight: 1.,
            stroke: CameraStrokeRequest {
                camera: PinholeCamera::new(cal).unwrap(),
                bar: LightBar::new([-10000., y, 1600.], [10000., y, 1600.]).unwrap(),
                gap_scale_mm: 8.,
                samples,
                max_material_drift_px: 0.2,
                min_screen_rms_reduction: 0.95,
            },
        }
    })
    .collect()
}
#[test]
fn cross_panel_protected_modes_edit_both_original_sources_and_preserve_shared_first_jet() {
    let panels = cross_protected_panels(false);
    let options = cross_protected_options();
    let ids = options.clone().map(|o| o.source_id);
    let views = cross_protected_views();
    let mut doc = PhotonProtectedCrossPanelModeDocument::new(
        panels.clone(),
        cross_protected_seams(),
        ids.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &options).unwrap();
    let preview = proposal.preview();
    assert_eq!(preview.normal_matrix_rank, 2);
    assert_eq!(preview.shared_seam_indices, [0]);
    assert_eq!(
        preview.source_proofs.clone().map(|p| p.amplitude_mm),
        [-16., 12.]
    );
    assert_eq!(preview.source_proofs.clone().map(|p| p.source_id), ids);
    assert!(preview.source_proofs.iter().all(|p| p.changed_poles > 0
        && p.conic_zero_homogeneous_coefficients == 20
        && p.protected_derivative_order == 1));
    assert_eq!(preview.candidate_panels[2], panels[2]);
    assert!(preview.max_hardpoint_gap_mm < 1e-8);
    assert!(preview.seams_after.iter().flatten().all(|x| *x < 1e-8));
    assert_eq!(preview.source_view_audits.len(), 4);
    assert!(preview
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted && a.screen_rms_after < 0.05 * a.screen_rms_before));
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let d = |x: [f64; 3], y: [f64; 3]| (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
    let mut seam = [0.0_f64; 3];
    for k in 0..=64 {
        let v = k as f64 / 64.;
        let a = old[0].jet_ordered(1., v, 1).unwrap();
        let b = old[1].jet_ordered(0., v, 1).unwrap();
        let c = new[0].jet_ordered(1., v, 1).unwrap();
        let e = new[1].jet_ordered(0., v, 1).unwrap();
        for (j, (r, s)) in [(0, 0), (1, 0), (0, 1)].into_iter().enumerate() {
            seam[j] = seam[j]
                .max(d(a[r][s], b[r][s]))
                .max(d(c[r][s], e[r][s]))
                .max(d(a[r][s], c[r][s]))
                .max(d(b[r][s], e[r][s]));
        }
    }
    assert!(seam.iter().all(|x| *x < 1e-10));
    let mut trim = [[0.0_f64; 2]; 2];
    let mut physical = [0.; 2];
    for i in 0..2 {
        assert_eq!(
            panels[i].region.loops(),
            preview.candidate_panels[i].region.loops()
        );
        for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
            for v in [0.35, 0.5, 0.7] {
                let a = old[i].jet_ordered(u, v, 0).unwrap()[0][0];
                let b = new[i].jet_ordered(u, v, 0).unwrap()[0][0];
                assert!((b[2] - a[2] - [-16., 12.][i] * analytic_mode(u, v)).abs() < 1e-10);
            }
        }
        for ring in panels[i].region.loops() {
            for arc in ring {
                let [a, b] = arc.axis().domain();
                for k in 0..=32 {
                    let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                    let x = old[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    let y = new[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    trim[i][0] = trim[i][0].max(d(x[0][0], y[0][0]));
                    trim[i][1] = trim[i][1].max(d(x[0][1], y[0][1])).max(d(x[1][0], y[1][0]));
                }
            }
        }
        physical[i] = new[i].jet_ordered(0.875, 0.5, 0).unwrap()[0][0][2]
            - old[i].jet_ordered(0.875, 0.5, 0).unwrap()[0][0][2];
        assert!(physical[i].abs() > 0.05);
    }
    assert!(physical[0] < 0. && physical[1] > 0.);
    assert!(trim.iter().flatten().all(|x| *x < 1e-10));
    for ((view, report), y) in views.iter().zip(&preview.views).zip([1., 0.3]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        assert!(report
            .original_hits
            .iter()
            .any(|h| h.selected.source_id == "native-left"));
        assert!(report
            .original_hits
            .iter()
            .any(|h| h.selected.source_id == "native-right"));
        assert!(report.audit.optical_accepted);
        assert!(
            (oracle_multi_rms(
                &old,
                &a,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &new,
                &b,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        eprintln!(
            "PHOTON-013 {} physical RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",
            report.audit.view_id,
            report.audit.screen_rms_before,
            report.audit.screen_rms_after,
            report.audit.max_material_drift_px,
            b.iter().map(|h| h.ray_gap_mm).fold(0., f64::max)
        );
    }
    assert_eq!(
        preview.views[0]
            .original_hits
            .iter()
            .filter(|h| !h.skipped_foreground.is_empty())
            .count(),
        6
    );
    eprintln!("PHOTON-013 physical source motions {:?}mm, exact source amplitudes {:?}, changed poles {:?}, rank {}, shared 65 seam stations position/partials {:?}mm, 528 trim/perimeter station position/first-jet gaps {:?}, {} steps; per-source view audits {:?}",physical,preview.source_proofs.clone().map(|p|p.amplitude_mm),preview.source_proofs.clone().map(|p|p.changed_poles),preview.normal_matrix_rank,seam,trim,preview.accepted_steps,preview.source_view_audits);
    let expected = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &options).unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
}
#[test]
fn cross_panel_protected_edit_refuses_actual_occlusion_and_conflicting_view() {
    let options = cross_protected_options();
    let ids = options.clone().map(|o| o.source_id);
    let occluded = cross_protected_panels(true);
    let mut views = cross_protected_views();
    let hits = map_trimmed_camera_stroke(
        &views[0].stroke.camera,
        &occluded,
        &views[0]
            .stroke
            .samples
            .iter()
            .map(|s| s.pixel)
            .collect::<Vec<_>>(),
    )
    .unwrap();
    assert!(hits.iter().all(|h| h.selected.source_id == "fixed-support"));
    let doc = PhotonProtectedCrossPanelModeDocument::new(
        occluded.clone(),
        cross_protected_seams(),
        ids.clone(),
    )
    .unwrap();
    assert!(
        matches!(doc.preview(&views,&options),Err(ProtectedTrimModeError::NoVisibleSource{source_id}) if source_id=="native-left")
    );
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), occluded);
    let panels = cross_protected_panels(false);
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.9999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "incompatible shared stroke".into();
    for s in &mut conflict.stroke.samples {
        s.desired_bar_fraction += 0.015;
    }
    views.push(conflict);
    let doc =
        PhotonProtectedCrossPanelModeDocument::new(panels.clone(), cross_protected_seams(), ids)
            .unwrap();
    let Err(ProtectedTrimModeError::ConflictingViews { audits }) = doc.preview(&views, &options)
    else {
        panic!("Expected incompatible global source view refusal");
    };
    assert_eq!(audits.len(), 3);
    assert!(audits.iter().any(|a| !a.optical_accepted));
    let ceiling = (audits[0].screen_rms_before + audits[2].screen_rms_before) * 0.0001;
    assert!(ceiling < 0.015);
    eprintln!("PHOTON-013 incompatible stroke ceiling sum {:.12e} vs separation .015; actual fixed foreground occluded both original sources",ceiling);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

#[test]
fn cross_panel_protected_source_cannot_be_hidden_by_dominant_other_source() {
    let panels = cross_protected_panels(false);
    let options = cross_protected_options();
    let ids = options.clone().map(|o| o.source_id);
    let mut views = cross_protected_views();
    let mut conflicting = views[0].clone();
    conflicting.view_id = "left source deliberately underweighted".into();
    // Same original calibrated ray/bar, left edited source conflict.
    // The view's global RMS still passes because the right samples
    // dominate; the separately normalized left source must refuse.
    for (i, sample) in conflicting.stroke.samples.iter_mut().enumerate().take(10) {
        sample.weight = 1e-8;
        if [0, 1, 2, 6, 7, 8, 9].contains(&i) {
            sample.desired_bar_fraction += 0.015;
        }
    }
    views.push(conflicting);
    let doc =
        PhotonProtectedCrossPanelModeDocument::new(panels.clone(), cross_protected_seams(), ids)
            .unwrap();
    let Err(ProtectedTrimModeError::ConflictingSourceViews { audits }) =
        doc.preview(&views, &options)
    else {
        panic!("Expected strict per-source conflict despite passing view totals");
    };
    assert_eq!(audits.len(), 6);
    let left = audits
        .iter()
        .find(|a| {
            a.source_id == "native-left" && a.view_id == "left source deliberately underweighted"
        })
        .unwrap();
    assert!(!left.optical_accepted);
    assert!(left.screen_rms_after > 0.014);
    let good = audits
        .iter()
        .find(|a| a.source_id == "native-left" && a.view_id == "through both connected panels")
        .unwrap();
    assert!((good.screen_rms_before + left.screen_rms_before) * 0.05 < 0.015);
    eprintln!("PHOTON-013 per-source no-sacrifice refusal: underweighted left residual {:.12e}, original {:.12e}, allowed combined ceilings {:.12e} vs .015",left.screen_rms_after,left.screen_rms_before,(good.screen_rms_before+left.screen_rms_before)*0.05);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

// PHOTON-014: shared moving seam plus two actual independent interiors.
use witness_x::photon::{moving_seam_mode_coefficients, PhotonProtectedMovingSeamModeDocument};
fn moving_seam_panels(occluder: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let axis = Axis::new(10, [vec![0.; 11], vec![1.; 11]].concat()).unwrap();
    let modes = moving_seam_mode_coefficients();
    let make = |panel: usize| {
        let poles = (0..11)
            .flat_map(|j| {
                let modes = &modes;
                (0..11).map(move |i| {
                    let x = if panel == 2 {
                        2. * i as f64
                    } else {
                        10. * panel as f64 + i as f64
                    };
                    let k = j * 11 + if panel == 1 { 10 - i } else { i };
                    let z = if panel == 2 {
                        if occluder {
                            x / 2.
                        } else {
                            0.
                        }
                    } else {
                        x / 8. + 0.5 * modes[0][k] + [3., -2.][panel] * modes[1][k]
                    };
                    [x, j as f64 * 0.25, z]
                })
            })
            .collect();
        Surface::new(axis.clone(), axis.clone(), poles, vec![1.; 121]).unwrap()
    };
    ["native-left", "native-right", "fixed-support"]
        .into_iter()
        .enumerate()
        .map(|(i, id)| NativeTrimmedPhotonPanel {
            source_id: id.into(),
            region: FreeTrimRegion::new(
                make(i),
                trim_rectangle(),
                if i < 2 {
                    vec![exact_rational_circle(false)]
                } else {
                    vec![]
                },
            )
            .unwrap(),
        })
        .collect()
}
fn moving_seam_options() -> [ProtectedTrimModeOptions; 2] {
    let mut o = cross_protected_options();
    o[1].hardpoints = vec![[0.875, 0.5]];
    o
}
fn analytic_moving_seam_mode(s: f64, v: f64) -> [f64; 2] {
    let q = (4. * s - 2.).powi(2) + (4. * v - 2.).powi(2) - 1.;
    let q0 = 3. + (4. * v - 2.).powi(2);
    let f = s.powi(2) * (8. * s - 1.).powi(2) * q.powi(2) * v.powi(2) * (1. - v).powi(2);
    [
        2520_f64.powi(2) / 137438953472. * f * (49. * q0 + (1. - s) * (210. * q0 + 1568.)),
        2520_f64.powi(2) / 33554432. * f * (1. - s).powi(2),
    ]
}
#[test]
fn moving_protected_shared_seam_and_both_interiors_jointly_edit_native_geometry() {
    let panels = moving_seam_panels(false);
    let options = moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let views = cross_protected_views();
    let mut doc = PhotonProtectedMovingSeamModeDocument::new(
        panels.clone(),
        cross_protected_seams(),
        ids.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &options, 8.).unwrap();
    let preview = proposal.preview();
    assert_eq!(preview.normal_matrix_rank, 3);
    assert_eq!(preview.shared_seam_indices, [0]);
    assert_eq!(preview.shared_amplitude_mm, -0.5);
    assert_eq!(
        preview.source_proofs.clone().map(|p| p.amplitude_mm),
        [-3., 2.]
    );
    assert!(preview.seam_center_displacement_mm > 0.08);
    assert_eq!(preview.source_proofs.clone().map(|p| p.source_id), ids);
    assert!(preview
        .source_proofs
        .iter()
        .all(|p| p.changed_poles > 0 && p.conic_zero_homogeneous_coefficients == 20));
    assert_eq!(preview.candidate_panels[2], panels[2]);
    assert!(preview.max_hardpoint_gap_mm < 1e-8);
    assert!(preview
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted));
    assert_eq!(preview.source_view_audits.len(), 4);
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    // Independent exact stored boundary/inward row deltas on BOTH
    // original source surfaces, not just numerical seam sampling.
    for j in 0..11 {
        let delta = |panel: usize, k: usize| new[panel].poles()[k][2] - old[panel].poles()[k][2];
        let z = delta(0, j * 11 + 10);
        assert_eq!(z, delta(0, j * 11 + 9));
        assert_eq!(z, delta(1, j * 11));
        assert_eq!(z, delta(1, j * 11 + 1));
    }
    let d = |x: [f64; 3], y: [f64; 3]| (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
    let mut seam = [0.0_f64; 3];
    let mut transverse = 0.0_f64;
    let mut moved = 0.0_f64;
    for j in 0..=64 {
        let v = j as f64 / 64.;
        let a = old[0].jet_ordered(1., v, 1).unwrap();
        let b = old[1].jet_ordered(0., v, 1).unwrap();
        let c = new[0].jet_ordered(1., v, 1).unwrap();
        let e = new[1].jet_ordered(0., v, 1).unwrap();
        for (k, (r, s)) in [(0, 0), (1, 0), (0, 1)].into_iter().enumerate() {
            seam[k] = seam[k].max(d(a[r][s], b[r][s])).max(d(c[r][s], e[r][s]));
        }
        transverse = transverse.max(d(a[1][0], c[1][0])).max(d(b[1][0], e[1][0]));
        moved = moved.max(d(a[0][0], c[0][0]));
        assert!(
            (c[0][0][2] - a[0][0][2] + 0.5 * analytic_moving_seam_mode(1., v)[0]).abs() < 1e-10
        );
    }
    assert!(seam.iter().all(|x| *x < 1e-10));
    assert!(transverse < 1e-10);
    assert!(moved > 0.08);
    let mut trim = [[0.0_f64; 2]; 2];
    let mut physical = [0.; 2];
    for i in 0..2 {
        assert_eq!(
            panels[i].region.loops(),
            preview.candidate_panels[i].region.loops()
        );
        for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
            for v in [0.35, 0.5, 0.7] {
                let s = if i == 0 { u } else { 1. - u };
                let m = analytic_moving_seam_mode(s, v);
                let a = old[i].jet_ordered(u, v, 0).unwrap()[0][0];
                let b = new[i].jet_ordered(u, v, 0).unwrap()[0][0];
                assert!((b[2] - a[2] + 0.5 * m[0] - [-3., 2.][i] * m[1]).abs() < 1e-10);
            }
        }
        for (ring_index, ring) in panels[i].region.loops().iter().enumerate() {
            for arc in ring {
                let shared = ring_index == 0
                    && arc
                        .poles()
                        .iter()
                        .all(|p| p[0] == if i == 0 { 1. } else { 0. });
                if shared {
                    continue;
                }
                let [a, b] = arc.axis().domain();
                for k in 0..=32 {
                    let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                    let x = old[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    let y = new[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    trim[i][0] = trim[i][0].max(d(x[0][0], y[0][0]));
                    trim[i][1] = trim[i][1].max(d(x[0][1], y[0][1])).max(d(x[1][0], y[1][0]));
                }
            }
        }
        let u = if i == 0 { 0.875 } else { 0.125 };
        physical[i] = new[i].jet_ordered(u, 0.5, 0).unwrap()[0][0][2]
            - old[i].jet_ordered(u, 0.5, 0).unwrap()[0][0][2];
        assert!(physical[i].abs() > 0.008);
    }
    assert!(trim.iter().flatten().all(|x| *x < 1e-10));
    for ((view, report), y) in views.iter().zip(&preview.views).zip([1., 0.3]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        assert!(report.audit.optical_accepted);
        assert!(
            (oracle_multi_rms(
                &old,
                &a,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &new,
                &b,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        eprintln!(
            "PHOTON-014 {} RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",
            report.audit.view_id,
            report.audit.screen_rms_before,
            report.audit.screen_rms_after,
            report.audit.max_material_drift_px,
            b.iter().map(|h| h.ray_gap_mm).fold(0., f64::max)
        );
    }
    assert_eq!(
        preview.views[0]
            .original_hits
            .iter()
            .filter(|h| !h.skipped_foreground.is_empty())
            .count(),
        6
    );
    eprintln!("PHOTON-014 actual shared seam center {:.12e}mm max {:.12e}mm, 65 original/candidate seam station gaps {:?}, preserved transverse first jet {:.12e}mm, visible source shifts {:?}, 462 other trim/perimeter stations {:?}, exact amplitudes shared {} interiors {:?}, changed poles {:?}, rank3, {} steps",preview.seam_center_displacement_mm,moved,seam,transverse,physical,trim,preview.shared_amplitude_mm,preview.source_proofs.clone().map(|p|p.amplitude_mm),preview.source_proofs.clone().map(|p|p.changed_poles),preview.accepted_steps);
    let expected = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &options, 8.).unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
}
#[test]
fn moving_shared_seam_refuses_occlusion_incompatible_view_and_locked_seam_point() {
    let options = moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let occluded = moving_seam_panels(true);
    let mut views = cross_protected_views();
    let doc = PhotonProtectedMovingSeamModeDocument::new(
        occluded.clone(),
        cross_protected_seams(),
        ids.clone(),
    )
    .unwrap();
    assert!(matches!(
        doc.preview(&views, &options, 8.),
        Err(ProtectedTrimModeError::NoVisibleSource { .. })
    ));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), occluded);
    let panels = moving_seam_panels(false);
    let doc = PhotonProtectedMovingSeamModeDocument::new(
        panels.clone(),
        cross_protected_seams(),
        ids.clone(),
    )
    .unwrap();
    let mut bad = options.clone();
    bad[0].hardpoints.push([1., 0.5]);
    assert!(matches!(
        doc.preview(&views, &bad, 8.),
        Err(ProtectedTrimModeError::UnprotectedHardpoint { .. })
    ));
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.9999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "incompatible moving seam".into();
    for sample in &mut conflict.stroke.samples {
        sample.desired_bar_fraction += 0.015;
    }
    views.push(conflict);
    let Err(ProtectedTrimModeError::ConflictingViews { audits }) =
        doc.preview(&views, &options, 8.)
    else {
        panic!("Expected incompatible moving seam view refusal");
    };
    assert_eq!(audits.len(), 3);
    assert!(audits.iter().any(|a| !a.optical_accepted));
    let ceiling = (audits[0].screen_rms_before + audits[2].screen_rms_before) * 0.0001;
    assert!(ceiling < 0.015);
    eprintln!("PHOTON-014 incompatible moving-seam stroke ceilings {:.12e} vs .015; full occlusion and locked moving seam hardpoint refused",ceiling);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

#[test]
fn moving_shared_seam_cannot_sacrifice_one_original_source_for_view_total() {
    let panels = moving_seam_panels(false);
    let options = moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let mut views = cross_protected_views();
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.99999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "underweighted conflicting moving left".into();
    for (i, sample) in conflict.stroke.samples.iter_mut().enumerate().take(10) {
        sample.weight = 1e-8;
        if [0, 1, 2, 6, 7, 8, 9].contains(&i) {
            sample.desired_bar_fraction += 0.015;
        }
    }
    views.push(conflict);
    let doc =
        PhotonProtectedMovingSeamModeDocument::new(panels.clone(), cross_protected_seams(), ids)
            .unwrap();
    let Err(ProtectedTrimModeError::ConflictingSourceViews { audits }) =
        doc.preview(&views, &options, 8.)
    else {
        panic!("Expected per-source no-sacrifice refusal for moving seam");
    };
    assert_eq!(audits.len(), 6);
    let bad = audits
        .iter()
        .find(|a| {
            a.source_id == "native-left" && a.view_id == "underweighted conflicting moving left"
        })
        .unwrap();
    let good = audits
        .iter()
        .find(|a| a.source_id == "native-left" && a.view_id == "through both connected panels")
        .unwrap();
    assert!(!bad.optical_accepted && bad.screen_rms_after > 0.014);
    let ceilings = (good.screen_rms_before + bad.screen_rms_before) * 0.00001;
    assert!(ceilings < 0.015);
    eprintln!("PHOTON-014 moving seam per-source refusal residual {:.12e}, combined allowed ceilings {:.12e} vs .015",bad.screen_rms_after,ceilings);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

fn g2_moving_seams() -> Vec<Seam> {
    let mut seam = cross_protected_seams();
    seam[0].order = 2;
    seam[0].widths = [11., 11.];
    seam[1].widths = [11., 22.];
    seam
}
fn g2_moving_views() -> Vec<CameraStrokeView> {
    [
        ("through both connected panels", 1.),
        ("around both connected panels", 0.3),
    ]
    .into_iter()
    .map(|(id, y)| {
        let mut cal = calibration();
        cal.origin_mm = [0., y, 1600.];
        cal.focal_px = [8000., 8000.];
        cal.depth_range_mm = [1., 3200.];
        let samples = [
            0.9, 1.5, 2.1, 3.7, 5., 6.4, 7.9, 8.4, 9., 9.4, 10.9, 11.5, 12.1, 13.7, 15., 16.4,
            17.9, 18.4, 19., 19.4,
        ]
        .into_iter()
        .map(|x| {
            let local = if x >= 10. { x - 10. } else { x };
            let x = x * 1.1;
            let front = y != 1. || !(2.5..7.5).contains(&local);
            let p = [x, y, if front { x / 8. } else { 0. }];
            let n = if front {
                unit([-0.125, 0., 1.])
            } else {
                [0., 0., 1.]
            };
            let incident = unit([p[0], 0., p[2] - 1600.]);
            let dot = incident.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
            let d: [f64; 3] = std::array::from_fn(|k| incident[k] - 2. * dot * n[k]);
            let t = (1600. - p[2]) / d[2];
            CameraStrokeSample {
                pixel: [500. + 8000. * p[0] / (1600. - p[2]), 400.],
                desired_bar_fraction: (p[0] + t * d[0] + 10000.) / 20000.,
                weight: 1.,
            }
        })
        .collect();
        CameraStrokeView {
            view_id: id.into(),
            view_weight: 1.,
            stroke: CameraStrokeRequest {
                camera: PinholeCamera::new(cal).unwrap(),
                bar: LightBar::new([-10000., y, 1600.], [10000., y, 1600.]).unwrap(),
                gap_scale_mm: 8.,
                samples,
                max_material_drift_px: 0.2,
                min_screen_rms_reduction: 0.95,
            },
        }
    })
    .collect()
}
// PHOTON-015: shared moving seam plus two actual independent interiors.
use witness_x::photon::{
    g2_moving_seam_mode_coefficients, PhotonProtectedG2MovingSeamModeDocument,
};
fn g2_moving_seam_panels(occluder: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let axis = Axis::new(10, [vec![0.; 11], vec![1.; 11]].concat()).unwrap();
    let uaxis = Axis::new(11, [vec![0.; 12], vec![1.; 12]].concat()).unwrap();
    let modes = g2_moving_seam_mode_coefficients();
    let make = |panel: usize| {
        let poles = (0..11)
            .flat_map(|j| {
                let modes = &modes;
                (0..12).map(move |i| {
                    let x = if panel == 2 {
                        2. * i as f64
                    } else {
                        11. * panel as f64 + i as f64
                    };
                    let k = j * 12 + if panel == 1 { 11 - i } else { i };
                    let z = if panel == 2 {
                        if occluder {
                            x / 2.
                        } else {
                            0.
                        }
                    } else {
                        x / 8. + 0.5 * modes[0][k] + [3., -2.][panel] * modes[1][k]
                    };
                    [x, j as f64 * 0.25, z]
                })
            })
            .collect();
        Surface::new(uaxis.clone(), axis.clone(), poles, vec![1.; 132]).unwrap()
    };
    ["native-left", "native-right", "fixed-support"]
        .into_iter()
        .enumerate()
        .map(|(i, id)| NativeTrimmedPhotonPanel {
            source_id: id.into(),
            region: FreeTrimRegion::new(
                make(i),
                trim_rectangle(),
                if i < 2 {
                    vec![exact_rational_circle(false)]
                } else {
                    vec![]
                },
            )
            .unwrap(),
        })
        .collect()
}
fn g2_moving_seam_options() -> [ProtectedTrimModeOptions; 2] {
    let mut o = cross_protected_options();
    o[1].hardpoints = vec![[0.875, 0.5]];
    o
}
fn analytic_g2_moving_seam_mode(s: f64, v: f64) -> [f64; 2] {
    let q = (4. * s - 2.).powi(2) + (4. * v - 2.).powi(2) - 1.;
    let q0 = 3. + (4. * v - 2.).powi(2);
    let f = s.powi(2) * (8. * s - 1.).powi(2) * q.powi(2) * v.powi(2) * (1. - v).powi(2);
    [
        2310. * 2520. / 137438953472. * f * (49. * q0 + (1. - s) * (210. * q0 + 1568.)),
        2310. * 2520. / 16777216. * f * (1. - s).powi(3),
    ]
}
#[test]
fn g2_moving_protected_shared_seam_and_both_interiors_jointly_edit_native_geometry() {
    let panels = g2_moving_seam_panels(false);
    let options = g2_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let views = g2_moving_views();
    let mut doc = PhotonProtectedG2MovingSeamModeDocument::new(
        panels.clone(),
        g2_moving_seams(),
        ids.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &options, 8.).unwrap();
    let preview = proposal.preview();
    assert_eq!(preview.normal_matrix_rank, 3);
    assert_eq!(preview.shared_seam_indices, [0]);
    assert_eq!(preview.shared_amplitude_mm, -0.5);
    assert_eq!(
        preview.source_proofs.clone().map(|p| p.amplitude_mm),
        [-3., 2.]
    );
    assert!(preview.seam_center_displacement_mm > 0.08);
    assert_eq!(preview.source_proofs.clone().map(|p| p.source_id), ids);
    assert!(preview
        .source_proofs
        .iter()
        .all(|p| p.changed_poles > 0 && p.conic_zero_homogeneous_coefficients == 20));
    assert_eq!(preview.candidate_panels[2], panels[2]);
    assert!(preview.max_hardpoint_gap_mm < 1e-8);
    assert!(preview
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted));
    assert_eq!(preview.source_view_audits.len(), 4);
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    // Independent exact stored boundary/inward row deltas on BOTH
    // original source surfaces, not just numerical seam sampling.
    for j in 0..11 {
        let delta = |panel: usize, k: usize| new[panel].poles()[k][2] - old[panel].poles()[k][2];
        let z = delta(0, j * 12 + 11);
        assert_eq!(z, delta(0, j * 12 + 10));
        assert_eq!(z, delta(1, j * 12));
        assert_eq!(z, delta(1, j * 12 + 1));
        assert_eq!(delta(0, j * 12 + 9), delta(1, j * 12 + 2));
    }
    let d = |x: [f64; 3], y: [f64; 3]| (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
    let mut seam = [0.0_f64; 6];
    let mut normal = 0.0_f64;
    let mut shape = 0.0_f64;
    let mut transverse = 0.0_f64;
    let mut moved = 0.0_f64;
    for j in 0..=64 {
        let v = j as f64 / 64.;
        let a = old[0].jet_ordered(1., v, 2).unwrap();
        let b = old[1].jet_ordered(0., v, 2).unwrap();
        let c = new[0].jet_ordered(1., v, 2).unwrap();
        let e = new[1].jet_ordered(0., v, 2).unwrap();
        for (k, (r, s)) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
            .into_iter()
            .enumerate()
        {
            seam[k] = seam[k].max(d(a[r][s], b[r][s])).max(d(c[r][s], e[r][s]));
        }
        use witness_x::differential::{compare_ordered, NormalAlignment};
        for (x, y) in [(&a, &b), (&c, &e)] {
            let r = compare_ordered(x, y, NormalAlignment::Same, 2).unwrap();
            normal = normal.max(r.normal_angle_deg.unwrap());
            shape = shape.max(r.shape_operator_gap.unwrap());
        }
        transverse = transverse.max(d(a[1][0], c[1][0])).max(d(b[1][0], e[1][0]));
        moved = moved.max(d(a[0][0], c[0][0]));
        assert!(
            (c[0][0][2] - a[0][0][2] + 0.5 * analytic_g2_moving_seam_mode(1., v)[0]).abs() < 1e-10
        );
    }
    assert!(seam.iter().all(|x| *x < 1e-10));
    assert_eq!(preview.exact_canonical_second_jet_rows, 11);
    assert!(normal < 1e-7 && shape < 1e-8);
    assert!(preview.seam_max_normal_gap_deg < 1e-7 && preview.seam_max_shape_operator_gap < 1e-8);
    let change = witness_x::differential::compare_ordered(
        &old[0].jet_ordered(1., 0.5, 2).unwrap(),
        &new[0].jet_ordered(1., 0.5, 2).unwrap(),
        witness_x::differential::NormalAlignment::Same,
        2,
    )
    .unwrap()
    .shape_operator_gap
    .unwrap();
    assert!(change > 1e-4);
    assert!((change - preview.seam_center_shape_operator_change).abs() < 1e-12);
    eprintln!("PHOTON-015 actual common seam shape-operator change {:.12e}/mm, shared normal gap {:.12e}deg and shape gap {:.12e}/mm, six canonical jet station gaps {:?}",change,normal,shape,seam);

    assert!(transverse < 1e-10);
    assert!(moved > 0.08);
    let mut trim = [[0.0_f64; 2]; 2];
    let mut physical = [0.; 2];
    for i in 0..2 {
        assert_eq!(
            panels[i].region.loops(),
            preview.candidate_panels[i].region.loops()
        );
        for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
            for v in [0.35, 0.5, 0.7] {
                let s = if i == 0 { u } else { 1. - u };
                let m = analytic_g2_moving_seam_mode(s, v);
                let a = old[i].jet_ordered(u, v, 0).unwrap()[0][0];
                let b = new[i].jet_ordered(u, v, 0).unwrap()[0][0];
                assert!((b[2] - a[2] + 0.5 * m[0] - [-3., 2.][i] * m[1]).abs() < 1e-10);
            }
        }
        for (ring_index, ring) in panels[i].region.loops().iter().enumerate() {
            for arc in ring {
                let shared = ring_index == 0
                    && arc
                        .poles()
                        .iter()
                        .all(|p| p[0] == if i == 0 { 1. } else { 0. });
                if shared {
                    continue;
                }
                let [a, b] = arc.axis().domain();
                for k in 0..=32 {
                    let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                    let x = old[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    let y = new[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    trim[i][0] = trim[i][0].max(d(x[0][0], y[0][0]));
                    trim[i][1] = trim[i][1].max(d(x[0][1], y[0][1])).max(d(x[1][0], y[1][0]));
                }
            }
        }
        let u = if i == 0 { 0.875 } else { 0.125 };
        physical[i] = new[i].jet_ordered(u, 0.5, 0).unwrap()[0][0][2]
            - old[i].jet_ordered(u, 0.5, 0).unwrap()[0][0][2];
        assert!(physical[i].abs() > 0.008);
    }
    assert!(trim.iter().flatten().all(|x| *x < 1e-10));
    for ((view, report), y) in views.iter().zip(&preview.views).zip([1., 0.3]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        assert!(report.audit.optical_accepted);
        assert!(
            (oracle_multi_rms(
                &old,
                &a,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &new,
                &b,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        eprintln!(
            "PHOTON-015 {} RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",
            report.audit.view_id,
            report.audit.screen_rms_before,
            report.audit.screen_rms_after,
            report.audit.max_material_drift_px,
            b.iter().map(|h| h.ray_gap_mm).fold(0., f64::max)
        );
    }
    assert_eq!(
        preview.views[0]
            .original_hits
            .iter()
            .filter(|h| !h.skipped_foreground.is_empty())
            .count(),
        6
    );
    eprintln!("PHOTON-015 actual shared seam center {:.12e}mm max {:.12e}mm, 65 original/candidate seam station gaps {:?}, preserved transverse first jet {:.12e}mm, visible source shifts {:?}, 462 other trim/perimeter stations {:?}, exact amplitudes shared {} interiors {:?}, changed poles {:?}, rank3, {} steps",preview.seam_center_displacement_mm,moved,seam,transverse,physical,trim,preview.shared_amplitude_mm,preview.source_proofs.clone().map(|p|p.amplitude_mm),preview.source_proofs.clone().map(|p|p.changed_poles),preview.accepted_steps);
    let expected = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &options, 8.).unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
}
#[test]
fn g2_moving_shared_seam_refuses_occlusion_incompatible_view_and_locked_seam_point() {
    let options = g2_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let occluded = g2_moving_seam_panels(true);
    let mut views = g2_moving_views();
    let doc = PhotonProtectedG2MovingSeamModeDocument::new(
        occluded.clone(),
        g2_moving_seams(),
        ids.clone(),
    )
    .unwrap();
    assert!(matches!(
        doc.preview(&views, &options, 8.),
        Err(ProtectedTrimModeError::NoVisibleSource { .. })
    ));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), occluded);
    let panels = g2_moving_seam_panels(false);
    let doc = PhotonProtectedG2MovingSeamModeDocument::new(
        panels.clone(),
        g2_moving_seams(),
        ids.clone(),
    )
    .unwrap();
    let mut wrong_seams = g2_moving_seams();
    wrong_seams[0].order = 1;
    let wrong =
        PhotonProtectedG2MovingSeamModeDocument::new(panels.clone(), wrong_seams, ids.clone())
            .unwrap();
    assert!(matches!(
        wrong.preview(&views, &options, 8.),
        Err(ProtectedTrimModeError::RequiredSharedSeam)
    ));
    let mut bad = options.clone();
    bad[0].hardpoints.push([1., 0.5]);
    assert!(matches!(
        doc.preview(&views, &bad, 8.),
        Err(ProtectedTrimModeError::UnprotectedHardpoint { .. })
    ));
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.9999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "incompatible moving seam".into();
    for sample in &mut conflict.stroke.samples {
        sample.desired_bar_fraction += 0.015;
    }
    views.push(conflict);
    let Err(ProtectedTrimModeError::ConflictingViews { audits }) =
        doc.preview(&views, &options, 8.)
    else {
        panic!("Expected incompatible moving seam view refusal");
    };
    assert_eq!(audits.len(), 3);
    assert!(audits.iter().any(|a| !a.optical_accepted));
    let ceiling = (audits[0].screen_rms_before + audits[2].screen_rms_before) * 0.0001;
    assert!(ceiling < 0.015);
    eprintln!("PHOTON-015 incompatible moving-seam stroke ceilings {:.12e} vs .015; full occlusion and locked moving seam hardpoint refused",ceiling);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

#[test]
fn g2_moving_shared_seam_cannot_sacrifice_one_original_source_for_view_total() {
    let panels = g2_moving_seam_panels(false);
    let options = g2_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let mut views = g2_moving_views();
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.99999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "underweighted conflicting moving left".into();
    for (i, sample) in conflict.stroke.samples.iter_mut().enumerate().take(10) {
        sample.weight = 1e-8;
        if [0, 1, 2, 6, 7, 8, 9].contains(&i) {
            sample.desired_bar_fraction += 0.015;
        }
    }
    views.push(conflict);
    let doc = PhotonProtectedG2MovingSeamModeDocument::new(panels.clone(), g2_moving_seams(), ids)
        .unwrap();
    let Err(ProtectedTrimModeError::ConflictingSourceViews { audits }) =
        doc.preview(&views, &options, 8.)
    else {
        panic!("Expected per-source no-sacrifice refusal for moving seam");
    };
    assert_eq!(audits.len(), 6);
    let bad = audits
        .iter()
        .find(|a| {
            a.source_id == "native-left" && a.view_id == "underweighted conflicting moving left"
        })
        .unwrap();
    let good = audits
        .iter()
        .find(|a| a.source_id == "native-left" && a.view_id == "through both connected panels")
        .unwrap();
    assert!(!bad.optical_accepted && bad.screen_rms_after > 0.014);
    let ceilings = (good.screen_rms_before + bad.screen_rms_before) * 0.00001;
    assert!(ceilings < 0.015);
    eprintln!("PHOTON-015 moving seam per-source refusal residual {:.12e}, combined allowed ceilings {:.12e} vs .015",bad.screen_rms_after,ceilings);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

// PHOTON-016: real three native panels and TWO independent moving G2 seams.
use witness_x::photon::{
    three_panel_network_mode_coefficients, PhotonProtectedThreePanelNetworkDocument,
    ProtectedThreePanelNetworkOptions,
};
fn three_panel_network(occluder: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let u = Axis::new(12, [vec![0.; 13], vec![1.; 13]].concat()).unwrap();
    let v = Axis::new(10, [vec![0.; 11], vec![1.; 11]].concat()).unwrap();
    let m = three_panel_network_mode_coefficients();
    let make = |p: usize| {
        let poles = (0..11)
            .flat_map(|j| {
                let m = &m;
                (0..13).map(move |i| {
                    let x = if p == 3 {
                        3. * i as f64
                    } else {
                        12. * p as f64 + i as f64
                    };
                    let k = j * 13 + i;
                    let rev = j * 13 + 12 - i;
                    let z = match p {
                        0 => x / 8. + 0.5 * m[0][k],
                        1 => x / 8. + 0.5 * m[0][rev] - 0.375 * m[0][k] + 2. * m[1][k],
                        2 => x / 8. - 0.375 * m[0][rev],
                        _ => {
                            if occluder {
                                x / 2.
                            } else {
                                0.
                            }
                        }
                    };
                    [x, j as f64 * 0.25, z]
                })
            })
            .collect();
        Surface::new(u.clone(), v.clone(), poles, vec![1.; 143]).unwrap()
    };
    [
        "native-left",
        "native-middle",
        "native-right",
        "fixed-support",
    ]
    .into_iter()
    .enumerate()
    .map(|(i, id)| NativeTrimmedPhotonPanel {
        source_id: id.into(),
        region: FreeTrimRegion::new(
            make(i),
            trim_rectangle(),
            if i < 3 {
                vec![exact_rational_circle(false)]
            } else {
                vec![]
            },
        )
        .unwrap(),
    })
    .collect()
}
fn three_panel_seams() -> Vec<Seam> {
    vec![
        Seam {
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
            widths: [12., 12.],
        },
        Seam {
            a: EdgeRef {
                patch: 1,
                edge: Edge::UMax,
            },
            b: EdgeRef {
                patch: 2,
                edge: Edge::UMin,
            },
            reverse: false,
            order: 2,
            widths: [12., 12.],
        },
        Seam {
            a: EdgeRef {
                patch: 0,
                edge: Edge::UMin,
            },
            b: EdgeRef {
                patch: 3,
                edge: Edge::UMin,
            },
            reverse: false,
            order: 0,
            widths: [12., 36.],
        },
    ]
}
fn three_panel_options() -> ProtectedThreePanelNetworkOptions {
    ProtectedThreePanelNetworkOptions {
        source_ids: ["native-left", "native-middle", "native-right"].map(String::from),
        max_amplitudes_mm: [8., 8., 8.],
        hardpoints: [vec![[0.125, 0.5]], vec![[0.25, 0.5]], vec![[0.875, 0.5]]],
    }
}
fn three_panel_views() -> Vec<CameraStrokeView> {
    [
        ("through three native apertures", 1.),
        ("around three native apertures", 0.3),
    ]
    .into_iter()
    .map(|(id, y)| {
        let mut cal = calibration();
        cal.origin_mm = [0., y, 1600.];
        cal.focal_px = [8000., 8000.];
        cal.depth_range_mm = [1., 3200.];
        let samples = (0..3)
            .flat_map(|p| {
                [0.9, 1.5, 2.1, 3.7, 5., 6.4, 7.9, 8.4, 9., 9.4]
                    .into_iter()
                    .map(move |local| {
                        let x = 12. * p as f64 + 1.2 * local;
                        let front = y != 1. || !(2.5..7.5).contains(&local);
                        let p = [x, y, if front { x / 8. } else { 0. }];
                        let n = if front {
                            unit([-0.125, 0., 1.])
                        } else {
                            [0., 0., 1.]
                        };
                        let incident = unit([p[0], 0., p[2] - 1600.]);
                        let dot = incident.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
                        let d: [f64; 3] = std::array::from_fn(|k| incident[k] - 2. * dot * n[k]);
                        let t = (1600. - p[2]) / d[2];
                        CameraStrokeSample {
                            pixel: [500. + 8000. * p[0] / (1600. - p[2]), 400.],
                            desired_bar_fraction: (p[0] + t * d[0] + 10000.) / 20000.,
                            weight: 1.,
                        }
                    })
            })
            .collect();
        CameraStrokeView {
            view_id: id.into(),
            view_weight: 1.,
            stroke: CameraStrokeRequest {
                camera: PinholeCamera::new(cal).unwrap(),
                bar: LightBar::new([-10000., y, 1600.], [10000., y, 1600.]).unwrap(),
                gap_scale_mm: 8.,
                samples,
                max_material_drift_px: 0.2,
                min_screen_rms_reduction: 0.95,
            },
        }
    })
    .collect()
}
fn analytic_three_basis(s: f64, v: f64) -> [f64; 2] {
    let q = (4. * s - 2.).powi(2) + (4. * v - 2.).powi(2) - 1.;
    let q0 = 3. + (4. * v - 2.).powi(2);
    let f = s.powi(3) * q.powi(2) * v.powi(2) * (1. - v).powi(2);
    [
        27720. * 2520. / 2199023255552.
            * f
            * (8. * s - 1.).powi(2)
            * (49. * q0 + (1. - s) * (259. * q0 + 1568.)),
        27720. * 2520. / 2097152. * f * (1. - s).powi(3),
    ]
}
#[test]
fn three_panel_network_two_independent_g2_seams_and_middle_interior_joint_edit() {
    let panels = three_panel_network(false);
    let opt = three_panel_options();
    let views = three_panel_views();
    let mut doc = PhotonProtectedThreePanelNetworkDocument::new(
        panels.clone(),
        three_panel_seams(),
        opt.source_ids.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &opt).unwrap();
    let preview = proposal.preview();
    assert_eq!(preview.normal_matrix_rank, 3);
    assert!(preview.initial_coupling > 1e-8);
    assert_eq!(preview.middle_amplitude_mm, -2.);
    assert_eq!(
        preview
            .seam_proofs
            .iter()
            .map(|p| p.amplitude_mm)
            .collect::<Vec<_>>(),
        [-0.5, 0.375]
    );
    for p in &preview.seam_proofs {
        assert_eq!(p.exact_canonical_second_jet_rows, 11);
        assert!(p.center_displacement_mm > 0.04 && p.center_shape_operator_change > 1e-4);
        assert!(p.max_normal_gap_deg < 1e-7 && p.max_shape_operator_gap < 1e-8);
    }
    assert_eq!(preview.source_view_audits.len(), 6);
    assert!(preview
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted));
    assert_eq!(preview.candidate_panels[3], panels[3]);
    assert!(preview
        .source_proofs
        .iter()
        .all(|p| p.changed_poles > 0 && p.conic_zero_homogeneous_coefficients == 20));
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let gap = |a: [f64; 3], b: [f64; 3]| (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]);
    let mut seam_gaps = [[0.0_f64; 6]; 2];
    let mut shape = [0.0_f64; 2];
    for j in 0..2 {
        for k in 0..11 {
            let delta = |p: usize, i: usize| new[p].poles()[i][2] - old[p].poles()[i][2];
            assert_eq!(delta(j, k * 13 + 12), delta(j + 1, k * 13));
            assert_eq!(delta(j, k * 13 + 11), delta(j + 1, k * 13 + 1));
            assert_eq!(delta(j, k * 13 + 10), delta(j + 1, k * 13 + 2));
        }
        for k in 0..=64 {
            let v = k as f64 / 64.;
            let a = old[j].jet_ordered(1., v, 2).unwrap();
            let b = old[j + 1].jet_ordered(0., v, 2).unwrap();
            let c = new[j].jet_ordered(1., v, 2).unwrap();
            let e = new[j + 1].jet_ordered(0., v, 2).unwrap();
            for (l, (r, s)) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
                .into_iter()
                .enumerate()
            {
                seam_gaps[j][l] = seam_gaps[j][l]
                    .max(gap(a[r][s], b[r][s]))
                    .max(gap(c[r][s], e[r][s]));
            }
            let r = witness_x::differential::compare_ordered(
                &c,
                &e,
                witness_x::differential::NormalAlignment::Same,
                2,
            )
            .unwrap();
            shape[j] = shape[j].max(r.shape_operator_gap.unwrap());
        }
    }
    assert!(seam_gaps.iter().flatten().all(|x| *x < 1e-10));
    assert!(shape.iter().all(|x| *x < 1e-8));
    let mut trim = [[0.0_f64; 2]; 3];
    for j in 0..3 {
        assert_eq!(
            panels[j].region.loops(),
            preview.candidate_panels[j].region.loops()
        );
        for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
            for v in [0.2, 0.35, 0.5, 0.7] {
                let a = analytic_three_basis(u, v);
                let b = analytic_three_basis(1. - u, v);
                let expected = match j {
                    0 => -0.5 * a[0],
                    1 => -0.5 * b[0] + 0.375 * a[0] - 2. * a[1],
                    _ => 0.375 * b[0],
                };
                assert!(
                    (new[j].jet_ordered(u, v, 0).unwrap()[0][0][2]
                        - old[j].jet_ordered(u, v, 0).unwrap()[0][0][2]
                        - expected)
                        .abs()
                        < 1e-10
                );
            }
        }
        for (r, ring) in panels[j].region.loops().iter().enumerate() {
            for arc in ring {
                let moving = r == 0
                    && ((j < 2 && arc.poles().iter().all(|p| p[0] == 1.))
                        || (j > 0 && arc.poles().iter().all(|p| p[0] == 0.)));
                if moving {
                    continue;
                }
                let [a, b] = arc.axis().domain();
                for k in 0..=32 {
                    let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                    let x = old[j].jet_ordered(uv[0], uv[1], 1).unwrap();
                    let y = new[j].jet_ordered(uv[0], uv[1], 1).unwrap();
                    trim[j][0] = trim[j][0].max(gap(x[0][0], y[0][0]));
                    trim[j][1] = trim[j][1]
                        .max(gap(x[1][0], y[1][0]))
                        .max(gap(x[0][1], y[0][1]));
                }
            }
        }
    }
    assert!(trim.iter().flatten().all(|x| *x < 1e-10));
    let physical = new[1].jet_ordered(0.2, 0.3, 0).unwrap()[0][0][2]
        - old[1].jet_ordered(0.2, 0.3, 0).unwrap()[0][0][2];
    assert!(physical.abs() > 0.005);
    for ((view, report), y) in views.iter().zip(&preview.views).zip([1., 0.3]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        assert!(report.audit.optical_accepted);
        assert!(
            (oracle_multi_rms(
                &old,
                &a,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &new,
                &b,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        eprintln!(
            "PHOTON-016 {} RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",
            report.audit.view_id,
            report.audit.screen_rms_before,
            report.audit.screen_rms_after,
            report.audit.max_material_drift_px,
            b.iter().map(|h| h.ray_gap_mm).fold(0., f64::max)
        );
    }
    assert_eq!(
        preview.views[0]
            .original_hits
            .iter()
            .filter(|h| !h.skipped_foreground.is_empty())
            .count(),
        9
    );
    eprintln!("PHOTON-016 two actual moving G2 seam proofs {:?}, rank3 initial normalized coupling {:.12e}, middle physical shift {:.12e}mm, middle amplitude {}, three source proofs {:?}, 130 independent seam second-jet stations {:?}, shape gaps {:?}, 660 other protected trim/edge stations {:?}, {} steps",preview.seam_proofs,preview.initial_coupling,physical,preview.middle_amplitude_mm,preview.source_proofs,seam_gaps,shape,trim,preview.accepted_steps);
    let expected = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &opt).unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
}
#[test]
fn three_panel_network_refuses_occlusion_conflict_and_source_sacrifice() {
    let opt = three_panel_options();
    let mut views = three_panel_views();
    let hidden = three_panel_network(true);
    let doc = PhotonProtectedThreePanelNetworkDocument::new(
        hidden.clone(),
        three_panel_seams(),
        opt.source_ids.clone(),
    )
    .unwrap();
    assert!(matches!(
        doc.preview(&views, &opt),
        Err(ProtectedTrimModeError::NoVisibleSource { .. })
    ));
    assert_eq!(doc.panels().unwrap(), hidden);
    assert_eq!(doc.revision(), 0);
    let panels = three_panel_network(false);
    let doc = PhotonProtectedThreePanelNetworkDocument::new(
        panels.clone(),
        three_panel_seams(),
        opt.source_ids.clone(),
    )
    .unwrap();
    let mut bad = opt.clone();
    bad.hardpoints[1].push([0.5, 0.2]);
    assert!(matches!(
        doc.preview(&views, &bad),
        Err(ProtectedTrimModeError::UnprotectedHardpoint { .. })
    ));
    for view in &mut views {
        view.stroke.min_screen_rms_reduction = 0.99999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "conflicting network stroke".into();
    for s in &mut conflict.stroke.samples {
        s.desired_bar_fraction += 0.015;
    }
    views.push(conflict);
    let Err(ProtectedTrimModeError::ConflictingViews { audits }) = doc.preview(&views, &opt) else {
        panic!("Expected strict network optical conflict");
    };
    assert!(audits.iter().any(|a| !a.optical_accepted));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
    let mut views = three_panel_views();
    for view in &mut views {
        view.stroke.min_screen_rms_reduction = 0.99999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "underweighted middle source conflict".into();
    for (i, s) in conflict
        .stroke
        .samples
        .iter_mut()
        .enumerate()
        .skip(10)
        .take(10)
    {
        s.weight = 1e-8;
        if [10, 11, 12, 16, 17, 18, 19].contains(&i) {
            s.desired_bar_fraction += 0.015;
        }
    }
    views.push(conflict);
    let Err(ProtectedTrimModeError::ConflictingSourceViews { audits }) = doc.preview(&views, &opt)
    else {
        panic!("Expected independent middle source refusal");
    };
    let bad = audits
        .iter()
        .find(|a| {
            a.source_id == "native-middle" && a.view_id == "underweighted middle source conflict"
        })
        .unwrap();
    assert!(!bad.optical_accepted && bad.screen_rms_after > 0.014);
    eprintln!("PHOTON-016 actual middle-source no-sacrifice residual {:.12e}; full occlusion and global conflict refused",bad.screen_rms_after);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

use witness_x::photon::{
    preview_protected_three_panel_network, ExactOpticalChartFrame,
    PhotonProtectedOrientedNetworkDocument,
};
fn oriented_frame() -> ExactOpticalChartFrame {
    ExactOpticalChartFrame::new([32., -16., 8.], [2, 3, 1]).unwrap()
}
fn oriented_curved_network(occluder: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let frame = oriented_frame();
    three_panel_network(occluder)
        .into_iter()
        .enumerate()
        .map(|(j, p)| {
            let source = p.region.surface();
            let poles = source
                .poles()
                .iter()
                .enumerate()
                .map(|(k, &p)| {
                    let mut point = p;
                    if j < 3 {
                        let x0 = (j * 12) as f64;
                        let i = (k % 13) as f64;
                        // Exact Bernstein quadratic coefficient for global
                        // z+=11*x²/16384 on each distinct native chart.
                        point[2] +=
                            (11. * x0 * x0 + 22. * x0 * i + 24. * i * (i - 1.) / 2.) / 16384.;
                    }
                    frame.point_to_world(point).unwrap()
                })
                .collect();
            let surf = Surface::new(
                source.axes().0.clone(),
                source.axes().1.clone(),
                poles,
                source.weights().to_vec(),
            )
            .unwrap();
            let loops = p.region.loops();
            NativeTrimmedPhotonPanel {
                source_id: p.source_id,
                region: FreeTrimRegion::new(surf, loops[0].clone(), loops[1..].to_vec()).unwrap(),
            }
        })
        .collect()
}
fn oriented_curved_views() -> Vec<CameraStrokeView> {
    let frame = oriented_frame();
    [
        ("world curved through", 1., 0.),
        ("world curved around", 0.3125, -20.),
    ]
    .into_iter()
    .map(|(id, y, origin_x)| {
        let origin = [origin_x, y, 1600.];
        let mut cal = calibration();
        cal.origin_mm = frame.point_to_world(origin).unwrap();
        cal.right = frame.vector_to_world(cal.right);
        cal.up = frame.vector_to_world(cal.up);
        cal.forward = frame.vector_to_world(cal.forward);
        cal.focal_px = [8000., 8000.];
        cal.depth_range_mm = [1., 3200.];
        let samples = (0..3)
            .flat_map(|p| {
                [0.9, 1.5, 2.1, 3.7, 5., 6.4, 7.9, 8.4, 9., 9.4]
                    .into_iter()
                    .map(move |local| {
                        let x = 12. * p as f64 + 1.2 * local;
                        let front = y != 1. || !(2.5..7.5).contains(&local);
                        let z = if front {
                            x / 8. + 11. * x * x / 16384.
                        } else {
                            0.
                        };
                        let p = [x, y, z];
                        let n = if front {
                            unit([-0.125 - 22. * x / 16384., 0., 1.])
                        } else {
                            [0., 0., 1.]
                        };
                        let incident = unit([p[0] - origin_x, 0., z - 1600.]);
                        let dot = incident.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
                        let d: [f64; 3] = std::array::from_fn(|k| incident[k] - 2. * dot * n[k]);
                        let t = (1600. - z) / d[2];
                        CameraStrokeSample {
                            pixel: [500. + 8000. * (x - origin_x) / (1600. - z), 400.],
                            desired_bar_fraction: (x + t * d[0] + 10000.) / 20000.,
                            weight: 1.,
                        }
                    })
            })
            .collect();
        CameraStrokeView {
            view_id: id.into(),
            view_weight: 1.,
            stroke: CameraStrokeRequest {
                camera: PinholeCamera::new(cal).unwrap(),
                bar: LightBar::new(
                    frame.point_to_world([-10000., y, 1600.]).unwrap(),
                    frame.point_to_world([10000., y, 1600.]).unwrap(),
                )
                .unwrap(),
                gap_scale_mm: 8.,
                samples,
                max_material_drift_px: 0.2,
                min_screen_rms_reduction: 0.95,
            },
        }
    })
    .collect()
}
fn oriented_world_oracle(
    surfaces: &[Surface],
    hits: &[witness_x::photon::CameraPanelHit],
    req: &CameraStrokeRequest,
    bar_start: [f64; 3],
    bar_axis: [f64; 3],
) -> f64 {
    let origin = req.camera.calibration().origin_mm;
    let dot = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let perp = |a: [f64; 3]| {
        let d = dot(a, bar_axis);
        std::array::from_fn(|k| a[k] - d * bar_axis[k])
    };
    let mut value = 0.;
    let mut weights = 0.;
    for (hit, sample) in hits.iter().zip(&req.samples) {
        let j = surfaces[hit.panel]
            .jet_ordered(hit.native_uv[0], hit.native_uv[1], 1)
            .unwrap();
        let p = j[0][0];
        let a = j[1][0];
        let b = j[0][1];
        let n = unit([
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]);
        let i = unit(std::array::from_fn(|k| p[k] - origin[k]));
        let dn = dot(i, n);
        let d = std::array::from_fn(|k| i[k] - 2. * dn * n[k]);
        let offset = std::array::from_fn(|k| p[k] - bar_start[k]);
        let v = perp(d);
        let w = perp(offset);
        let t = -dot(v, w) / dot(v, v);
        let q = std::array::from_fn(|k| offset[k] + t * d[k]);
        let fraction = dot(q, bar_axis) / 20000.;
        assert!(t > 0. && (0. ..1.).contains(&fraction));
        let gap = dot(perp(q), perp(q)).sqrt();
        value += sample.weight
            * ((fraction - sample.desired_bar_fraction).powi(2) + (gap / req.gap_scale_mm).powi(2));
        weights += sample.weight;
    }
    (value / weights).sqrt()
}
#[test]
fn oriented_world_chart_jointly_edits_curved_nonplanar_three_panel_network() {
    let frame = oriented_frame();
    let panels = oriented_curved_network(false);
    let opt = three_panel_options();
    let views = oriented_curved_views();
    // World X is the height direction, not the old world-Z graph chart.
    assert!(
        preview_protected_three_panel_network(&panels, &three_panel_seams(), &views, &opt).is_err()
    );
    let mut doc = PhotonProtectedOrientedNetworkDocument::new(
        panels.clone(),
        three_panel_seams(),
        opt.source_ids.clone(),
        frame.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &opt).unwrap();
    let p = proposal.preview();
    let preview = &p.network;
    assert_eq!(p.frame, frame);
    assert_eq!(preview.normal_matrix_rank, 3);
    assert_eq!(preview.middle_amplitude_mm, -2.);
    assert_eq!(
        preview
            .seam_proofs
            .iter()
            .map(|x| x.amplitude_mm)
            .collect::<Vec<_>>(),
        [-0.5, 0.375]
    );
    assert!(p.max_world_ray_gap_mm < 1e-7 && p.max_world_projection_gap_px < 1e-5);
    assert_eq!(preview.source_view_audits.len(), 6);
    assert!(preview
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted));
    assert_eq!(preview.candidate_panels[3], panels[3]);
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    // Desired physical surfaces remain curved and genuinely noncoplanar;
    // independently compare world normals at distant original supports.
    let ja = new[0].jet_ordered(0.5, 0.5, 2).unwrap();
    let jb = new[2].jet_ordered(0.5, 0.5, 2).unwrap();
    let normal_change = witness_x::differential::compare_ordered(
        &ja,
        &jb,
        witness_x::differential::NormalAlignment::Same,
        2,
    )
    .unwrap()
    .normal_angle_deg
    .unwrap();
    assert!(normal_change > 1.);
    for j in 0..3 {
        assert_eq!(
            panels[j].region.loops(),
            preview.candidate_panels[j].region.loops()
        );
        // Exact transformed original world Y/Z coefficient identity;
        // actual shape edit moves world X, not world Z.
        assert!(old[j]
            .poles()
            .iter()
            .zip(new[j].poles())
            .all(|(a, b)| a[1..] == b[1..]));
        assert!(old[j]
            .poles()
            .iter()
            .zip(new[j].poles())
            .any(|(a, b)| a[0] != b[0]));
        for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
            for v in [0.2, 0.35, 0.5, 0.7] {
                let a = analytic_three_basis(u, v);
                let b = analytic_three_basis(1. - u, v);
                let expected = match j {
                    0 => -0.5 * a[0],
                    1 => -0.5 * b[0] + 0.375 * a[0] - 2. * a[1],
                    _ => 0.375 * b[0],
                };
                assert!(
                    (new[j].jet_ordered(u, v, 0).unwrap()[0][0][0]
                        - old[j].jet_ordered(u, v, 0).unwrap()[0][0][0]
                        - expected)
                        .abs()
                        < 1e-10
                );
            }
        }
    }
    let mut world_trim = [[0.0_f64; 2]; 3];
    let gap = |a: [f64; 3], b: [f64; 3]| (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]);
    for (j, report) in world_trim.iter_mut().enumerate() {
        for (r, ring) in panels[j].region.loops().iter().enumerate() {
            for arc in ring {
                let moving = r == 0
                    && ((j < 2 && arc.poles().iter().all(|p| p[0] == 1.))
                        || (j > 0 && arc.poles().iter().all(|p| p[0] == 0.)));
                if moving {
                    continue;
                }
                let [a, b] = arc.axis().domain();
                for k in 0..=32 {
                    let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                    let x = old[j].jet_ordered(uv[0], uv[1], 1).unwrap();
                    let y = new[j].jet_ordered(uv[0], uv[1], 1).unwrap();
                    report[0] = report[0].max(gap(x[0][0], y[0][0]));
                    report[1] = report[1]
                        .max(gap(x[1][0], y[1][0]))
                        .max(gap(x[0][1], y[0][1]));
                }
            }
        }
    }
    assert!(world_trim.iter().flatten().all(|x| *x < 1e-10));
    eprintln!("PHOTON-017 independent 660 WORLD protected trim/perimeter actual position/first-jet gaps {:?}",world_trim);
    for ((view, report), y) in views.iter().zip(&preview.views).zip([1., 0.3125]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let start = frame.point_to_world([-10000., y, 1600.]).unwrap();
        let axis = frame.vector_to_world([1., 0., 0.]);
        assert!(
            (oriented_world_oracle(&old, &a, &view.stroke, start, axis)
                - report.audit.screen_rms_before)
                .abs()
                < 1e-10
        );
        assert!(
            (oriented_world_oracle(&new, &b, &view.stroke, start, axis)
                - report.audit.screen_rms_after)
                .abs()
                < 1e-10
        );
        for h in &b {
            let point = new[h.panel]
                .jet_ordered(h.native_uv[0], h.native_uv[1], 0)
                .unwrap()[0][0];
            assert_eq!(h.point_mm, point);
        }
        assert!(report.audit.optical_accepted);
        eprintln!("PHOTON-017 oriented WORLD {} ray RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",report.audit.view_id,report.audit.screen_rms_before,report.audit.screen_rms_after,report.audit.max_material_drift_px,b.iter().map(|h|h.ray_gap_mm).fold(0.,f64::max));
    }
    assert_eq!(
        preview.views[0]
            .original_hits
            .iter()
            .filter(|h| !h.skipped_foreground.is_empty())
            .count(),
        9
    );
    eprintln!("PHOTON-017 actual noncoplanar desired world supports normal difference {:.12e}deg, world ray gap {:.12e}mm projection {:.12e}px, exact differently moving world X seams {:?}, normalized coupling {:.12e}, independent source proofs {:?}",normal_change,p.max_world_ray_gap_mm,p.max_world_projection_gap_px,preview.seam_proofs,preview.initial_coupling,preview.source_proofs);
    let expected = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &opt).unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
}
#[test]
fn oriented_world_network_refuses_improper_frame_inexact_world_delta_and_actual_occlusion() {
    assert!(ExactOpticalChartFrame::new([0.; 3], [1, 2, -3]).is_err());
    let f = ExactOpticalChartFrame::new([1e6, 0., 0.], [1, 2, 3]).unwrap();
    assert!(f.point_to_world([1e-20, 0., 0.]).is_err());
    let opt = three_panel_options();
    let frame = oriented_frame();
    let views = oriented_curved_views();
    let hidden = oriented_curved_network(true);
    let doc = PhotonProtectedOrientedNetworkDocument::new(
        hidden.clone(),
        three_panel_seams(),
        opt.source_ids.clone(),
        frame.clone(),
    )
    .unwrap();
    assert!(matches!(
        doc.preview(&views, &opt),
        Err(ProtectedTrimModeError::NoVisibleSource { .. })
    ));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), hidden);
    let panels = oriented_curved_network(false);
    let doc = PhotonProtectedOrientedNetworkDocument::new(
        panels.clone(),
        three_panel_seams(),
        opt.source_ids.clone(),
        frame,
    )
    .unwrap();
    let mut views = views;
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.99999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "underweighted world middle conflict".into();
    for (i, s) in conflict
        .stroke
        .samples
        .iter_mut()
        .enumerate()
        .skip(10)
        .take(10)
    {
        s.weight = 1e-8;
        if [10, 11, 12, 16, 17, 18, 19].contains(&i) {
            s.desired_bar_fraction += 0.015;
        }
    }
    views.push(conflict);
    let Err(ProtectedTrimModeError::ConflictingSourceViews { audits }) = doc.preview(&views, &opt)
    else {
        panic!("Expected world-oriented no-sacrifice refusal");
    };
    assert!(audits.iter().any(|a| a.source_id == "native-middle"
        && !a.optical_accepted
        && a.screen_rms_after > 0.014));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

fn g3_moving_seams() -> Vec<Seam> {
    let mut seam = cross_protected_seams();
    seam[0].order = 3;
    seam[0].widths = [10., 10.];
    seam[1].widths = [10., 20.];
    seam
}
fn g3_moving_views() -> Vec<CameraStrokeView> {
    [
        ("curved G3 through both connected panels", 1.5),
        ("curved G3 around both connected panels", 0.625),
    ]
    .into_iter()
    .map(|(id, y)| {
        let mut cal = calibration();
        cal.origin_mm = [0., y, 1600.];
        cal.focal_px = [8000., 8000.];
        cal.depth_range_mm = [1., 3200.];
        let samples = [
            0.9, 1.5, 2.1, 3.7, 5., 6.4, 7.9, 8.4, 9., 9.4, 10.9, 11.5, 12.1, 13.7, 15., 16.4,
            17.9, 18.4, 19., 19.4,
        ]
        .into_iter()
        .map(|x| {
            let local = if x >= 10. { x - 10. } else { x };

            let front = y != 1.5 || !(2.5..7.5).contains(&local);
            let p = [
                x,
                y,
                if front {
                    x / 8. + 9. * x * x / 16384.
                } else {
                    0.
                },
            ];
            let n = if front {
                unit([-0.125 - 18. * x / 16384., 0., 1.])
            } else {
                [0., 0., 1.]
            };
            let incident = unit([p[0], 0., p[2] - 1600.]);
            let dot = incident.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
            let d: [f64; 3] = std::array::from_fn(|k| incident[k] - 2. * dot * n[k]);
            let t = (1600. - p[2]) / d[2];
            CameraStrokeSample {
                pixel: [500. + 8000. * p[0] / (1600. - p[2]), 400.],
                desired_bar_fraction: (p[0] + t * d[0] + 10000.) / 20000.,
                weight: 1.,
            }
        })
        .collect();
        CameraStrokeView {
            view_id: id.into(),
            view_weight: 1.,
            stroke: CameraStrokeRequest {
                camera: PinholeCamera::new(cal).unwrap(),
                bar: LightBar::new([-10000., y, 1600.], [10000., y, 1600.]).unwrap(),
                gap_scale_mm: 8.,
                samples,
                max_material_drift_px: 0.2,
                min_screen_rms_reduction: 0.95,
            },
        }
    })
    .collect()
}
// PHOTON-018: shared moving seam plus two actual independent interiors.
use witness_x::photon::{
    g3_moving_seam_mode_coefficients, PhotonProtectedG3MovingSeamModeDocument,
};
fn g3_moving_seam_panels(occluder: bool) -> Vec<NativeTrimmedPhotonPanel> {
    let axis = Axis::new(12, [vec![0.; 13], vec![1.; 13]].concat()).unwrap();
    let uaxis = Axis::new(10, [vec![0.; 11], vec![1.; 11]].concat()).unwrap();
    let modes = g3_moving_seam_mode_coefficients();
    let make = |panel: usize| {
        let poles = (0..13)
            .flat_map(|j| {
                let modes = &modes;
                (0..11).map(move |i| {
                    let x = if panel == 2 {
                        2. * i as f64
                    } else {
                        10. * panel as f64 + i as f64
                    };
                    let k = j * 11 + if panel == 1 { 10 - i } else { i };
                    let z = if panel == 2 {
                        if occluder {
                            x / 2.
                        } else {
                            0.
                        }
                    } else {
                        {
                            let x0 = 10. * panel as f64;
                            let z = (9. * x0 * x0
                                + 18. * x0 * i as f64
                                + 20. * i as f64 * (i as f64 - 1.) / 2.)
                                / 16384.;
                            x / 8. + z + modes[0][k] + [2., -1.][panel] * modes[1][k]
                        }
                    };
                    [x, j as f64 * 0.25, z]
                })
            })
            .collect();
        Surface::new(uaxis.clone(), axis.clone(), poles, vec![1.; 143]).unwrap()
    };
    ["native-left", "native-right", "fixed-support"]
        .into_iter()
        .enumerate()
        .map(|(i, id)| NativeTrimmedPhotonPanel {
            source_id: id.into(),
            region: FreeTrimRegion::new(
                make(i),
                trim_rectangle(),
                if i < 2 {
                    vec![exact_rational_circle(false)]
                } else {
                    vec![]
                },
            )
            .unwrap(),
        })
        .collect()
}
fn g3_moving_seam_options() -> [ProtectedTrimModeOptions; 2] {
    let mut o = cross_protected_options();
    o[0].hardpoints = vec![[0., 0.5], [0.25, 0.5]];
    o[1].hardpoints = vec![[1., 0.5], [0.75, 0.5]];
    o
}
fn analytic_g3_moving_seam_mode(s: f64, v: f64) -> [f64; 2] {
    let q = (4. * s - 2.).powi(2) + (4. * v - 2.).powi(2) - 1.;
    let q0 = 3. + (4. * v - 2.).powi(2);
    let t = 1. - s;
    let k = q0 * q0 + (2. * q0 * q0 + 32. * q0) * t + (q0 * q0 + 48. * q0 + 256.) * t * t
        - 512. * t * t * t;
    let f = s * s * q * q * v * v * (1. - v).powi(2);
    [
        2520. * 27720. / 4294967296. * f * k,
        2520. * 27720. / 4194304. * f * t.powi(4),
    ]
}
#[test]
fn g3_moving_protected_shared_seam_and_both_interiors_jointly_edit_native_geometry() {
    let panels = g3_moving_seam_panels(false);
    let options = g3_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let views = g3_moving_views();
    let mut doc = PhotonProtectedG3MovingSeamModeDocument::new(
        panels.clone(),
        g3_moving_seams(),
        ids.clone(),
    )
    .unwrap();
    let proposal = doc.preview(&views, &options, 8.).unwrap();
    let preview = proposal.preview();
    assert_eq!(preview.normal_matrix_rank, 3);
    assert_eq!(preview.shared_seam_indices, [0]);
    assert_eq!(preview.shared_amplitude_mm, -1.);
    assert_eq!(
        preview.source_proofs.clone().map(|p| p.amplitude_mm),
        [-2., 1.]
    );
    assert!(preview.seam_center_displacement_mm > 0.07);
    assert_eq!(preview.source_proofs.clone().map(|p| p.source_id), ids);
    assert!(preview
        .source_proofs
        .iter()
        .all(|p| p.changed_poles > 0 && p.conic_zero_homogeneous_coefficients == 20));
    assert_eq!(preview.candidate_panels[2], panels[2]);
    assert!(preview.max_hardpoint_gap_mm < 1e-8);
    assert!(preview
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted));
    assert_eq!(preview.source_view_audits.len(), 4);
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = preview
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    // Independent exact stored boundary/inward row deltas on BOTH
    // original source surfaces, not just numerical seam sampling.
    for j in 0..13 {
        let delta = |panel: usize, k: usize| new[panel].poles()[k][2] - old[panel].poles()[k][2];
        for i in 0..4 {
            assert_eq!(delta(0, j * 11 + 10 - i), delta(1, j * 11 + i));
        }
        assert_eq!(delta(0, j * 11 + 10), delta(0, j * 11 + 9));
    }
    let d = |x: [f64; 3], y: [f64; 3]| (x[0] - y[0]).hypot(x[1] - y[1]).hypot(x[2] - y[2]);
    let mut seam = [0.0_f64; 10];
    let mut gradient = 0.0_f64;
    let mut normal = 0.0_f64;
    let mut shape = 0.0_f64;
    let mut transverse = 0.0_f64;
    let mut moved = 0.0_f64;
    for j in 0..=64 {
        let v = j as f64 / 64.;
        let a = old[0].jet_ordered(1., v, 3).unwrap();
        let b = old[1].jet_ordered(0., v, 3).unwrap();
        let c = new[0].jet_ordered(1., v, 3).unwrap();
        let e = new[1].jet_ordered(0., v, 3).unwrap();
        for (k, (r, s)) in [
            (0, 0),
            (1, 0),
            (0, 1),
            (2, 0),
            (1, 1),
            (0, 2),
            (3, 0),
            (2, 1),
            (1, 2),
            (0, 3),
        ]
        .into_iter()
        .enumerate()
        {
            seam[k] = seam[k].max(d(a[r][s], b[r][s])).max(d(c[r][s], e[r][s]));
        }
        use witness_x::differential::{compare_ordered, NormalAlignment};
        for (x, y) in [(&a, &b), (&c, &e)] {
            let r = compare_ordered(x, y, NormalAlignment::Same, 3).unwrap();
            normal = normal.max(r.normal_angle_deg.unwrap());
            shape = shape.max(r.shape_operator_gap.unwrap());
            gradient = gradient.max(r.curvature_gradient_gap.unwrap());
        }
        transverse = transverse.max(d(a[1][0], c[1][0])).max(d(b[1][0], e[1][0]));
        moved = moved.max(d(a[0][0], c[0][0]));
        assert!((c[0][0][2] - a[0][0][2] + analytic_g3_moving_seam_mode(1., v)[0]).abs() < 1e-10);
    }
    assert!(seam.iter().all(|x| *x < 1e-10));
    assert_eq!(preview.exact_canonical_third_jet_rows, 13);
    assert!(normal < 1e-7 && shape < 1e-8 && gradient < 1e-8);
    assert!(preview.seam_max_normal_gap_deg < 1e-7 && preview.seam_max_shape_operator_gap < 1e-8);
    let change = witness_x::differential::compare_ordered(
        &old[0].jet_ordered(1., 0.5, 2).unwrap(),
        &new[0].jet_ordered(1., 0.5, 2).unwrap(),
        witness_x::differential::NormalAlignment::Same,
        2,
    )
    .unwrap()
    .shape_operator_gap
    .unwrap();
    assert!(change > 1e-4);
    assert!((change - preview.seam_center_shape_operator_change).abs() < 1e-12);
    let a = old[0].jet_ordered(1., 0.375, 3).unwrap();
    let b = new[0].jet_ordered(1., 0.375, 3).unwrap();
    let change3 = witness_x::differential::compare_ordered(
        &a,
        &b,
        witness_x::differential::NormalAlignment::Same,
        3,
    )
    .unwrap()
    .curvature_gradient_gap
    .unwrap();
    assert!(change3 > 1e-4);
    assert!((change3 - preview.seam_offcenter_curvature_gradient_change).abs() < 1e-12);
    assert!(preview.seam_max_curvature_gradient_gap < 1e-8);
    // Exact proper signed-axis world orientation, then independent
    // intrinsic curvature-gradient comparison on original and edited
    // rotated native supports (not merely canonical parameter equality).
    let frame = ExactOpticalChartFrame::new([0., 0., 0.], [2, 3, 1]).unwrap();
    let rotate = |s: &Surface| {
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles()
                .iter()
                .map(|p| frame.point_to_world(*p).unwrap())
                .collect(),
            s.weights().to_vec(),
        )
        .unwrap()
    };
    let ro = old.iter().map(rotate).collect::<Vec<_>>();
    let rn = new.iter().map(rotate).collect::<Vec<_>>();
    let wa = ro[0].jet_ordered(1., 0.375, 3).unwrap();
    let wb = rn[0].jet_ordered(1., 0.375, 3).unwrap();
    let rotated_change = witness_x::differential::compare_ordered(
        &wa,
        &wb,
        witness_x::differential::NormalAlignment::Same,
        3,
    )
    .unwrap()
    .curvature_gradient_gap
    .unwrap();
    let mut world_gap = 0.0_f64;
    for k in 0..=64 {
        let v = k as f64 / 64.;
        let a = rn[0].jet_ordered(1., v, 3).unwrap();
        let b = rn[1].jet_ordered(0., v, 3).unwrap();
        world_gap = world_gap.max(
            witness_x::differential::compare_ordered(
                &a,
                &b,
                witness_x::differential::NormalAlignment::Same,
                3,
            )
            .unwrap()
            .curvature_gradient_gap
            .unwrap(),
        );
    }
    assert!((rotated_change - change3).abs() < 1e-10 && world_gap < 1e-8);
    eprintln!("PHOTON-018 actual intrinsic curvature-gradient change {:.12e}/mm², common curvature-gradient gap {:.12e}/mm², rotated true WORLD change {:.12e}/mm² gap {:.12e}/mm²",change3,gradient,rotated_change,world_gap);

    eprintln!("PHOTON-018 actual common seam shape-operator change {:.12e}/mm, shared normal gap {:.12e}deg and shape gap {:.12e}/mm, six canonical jet station gaps {:?}",change,normal,shape,seam);

    assert!(transverse < 1e-10);
    assert!(moved > 0.07);
    let mut trim = [[0.0_f64; 2]; 2];
    let mut physical = [0.; 2];
    for i in 0..2 {
        assert_eq!(
            panels[i].region.loops(),
            preview.candidate_panels[i].region.loops()
        );
        for u in [0.09, 0.125, 0.19, 0.4, 0.81, 0.875, 0.94] {
            for v in [0.35, 0.5, 0.7] {
                let s = if i == 0 { u } else { 1. - u };
                let m = analytic_g3_moving_seam_mode(s, v);
                let a = old[i].jet_ordered(u, v, 0).unwrap()[0][0];
                let b = new[i].jet_ordered(u, v, 0).unwrap()[0][0];
                assert!((b[2] - a[2] + m[0] - [-2., 1.][i] * m[1]).abs() < 1e-10);
            }
        }
        for (ring_index, ring) in panels[i].region.loops().iter().enumerate() {
            for arc in ring {
                let shared = ring_index == 0
                    && arc
                        .poles()
                        .iter()
                        .all(|p| p[0] == if i == 0 { 1. } else { 0. });
                if shared {
                    continue;
                }
                let [a, b] = arc.axis().domain();
                for k in 0..=32 {
                    let uv = arc.jet(a + (b - a) * k as f64 / 32.).unwrap()[0];
                    let x = old[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    let y = new[i].jet_ordered(uv[0], uv[1], 1).unwrap();
                    trim[i][0] = trim[i][0].max(d(x[0][0], y[0][0]));
                    trim[i][1] = trim[i][1].max(d(x[0][1], y[0][1])).max(d(x[1][0], y[1][0]));
                }
            }
        }
        let u = if i == 0 { 0.875 } else { 0.125 };
        physical[i] = new[i].jet_ordered(u, 0.5, 0).unwrap()[0][0][2]
            - old[i].jet_ordered(u, 0.5, 0).unwrap()[0][0][2];
        assert!(physical[i].abs() > 0.008);
    }
    assert!(trim.iter().flatten().all(|x| *x < 1e-10));
    for ((view, report), y) in views.iter().zip(&preview.views).zip([1.5, 0.625]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        assert!(report.audit.optical_accepted);
        assert!(
            (oracle_multi_rms(
                &old,
                &a,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &new,
                &b,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
        eprintln!(
            "PHOTON-018 {} RMS {:.12e}->{:.12e}, drift {:.12e}px, lift {:.12e}mm",
            report.audit.view_id,
            report.audit.screen_rms_before,
            report.audit.screen_rms_after,
            report.audit.max_material_drift_px,
            b.iter().map(|h| h.ray_gap_mm).fold(0., f64::max)
        );
    }
    assert_eq!(
        preview.views[0]
            .original_hits
            .iter()
            .filter(|h| !h.skipped_foreground.is_empty())
            .count(),
        6
    );
    eprintln!("PHOTON-018 actual shared seam center {:.12e}mm max {:.12e}mm, 65 original/candidate seam station gaps through third jet {:?}, preserved transverse first jet {:.12e}mm, visible source shifts {:?}, 462 other trim/perimeter stations {:?}, exact amplitudes shared {} interiors {:?}, changed poles {:?}, rank3, {} steps",preview.seam_center_displacement_mm,moved,seam,transverse,physical,trim,preview.shared_amplitude_mm,preview.source_proofs.clone().map(|p|p.amplitude_mm),preview.source_proofs.clone().map(|p|p.changed_poles),preview.accepted_steps);
    let expected = preview.candidate_panels.clone();
    let stale = doc.preview(&views, &options, 8.).unwrap();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
    assert_eq!(
        doc.commit(stale),
        Err(ProtectedTrimModeError::StaleProposal)
    );
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), expected);
}
#[test]
fn g3_moving_shared_seam_refuses_occlusion_incompatible_view_and_locked_seam_point() {
    let options = g3_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let occluded = g3_moving_seam_panels(true);
    let mut views = g3_moving_views();
    let doc = PhotonProtectedG3MovingSeamModeDocument::new(
        occluded.clone(),
        g3_moving_seams(),
        ids.clone(),
    )
    .unwrap();
    assert!(matches!(
        doc.preview(&views, &options, 8.),
        Err(ProtectedTrimModeError::NoVisibleSource { .. })
    ));
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), occluded);
    let panels = g3_moving_seam_panels(false);
    let doc = PhotonProtectedG3MovingSeamModeDocument::new(
        panels.clone(),
        g3_moving_seams(),
        ids.clone(),
    )
    .unwrap();
    let mut wrong_seams = g3_moving_seams();
    wrong_seams[0].order = 2;
    let wrong =
        PhotonProtectedG3MovingSeamModeDocument::new(panels.clone(), wrong_seams, ids.clone())
            .unwrap();
    assert!(matches!(
        wrong.preview(&views, &options, 8.),
        Err(ProtectedTrimModeError::RequiredSharedSeam)
    ));
    let mut bad = options.clone();
    bad[0].hardpoints.push([1., 0.5]);
    assert!(matches!(
        doc.preview(&views, &bad, 8.),
        Err(ProtectedTrimModeError::UnprotectedHardpoint { .. })
    ));
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.9999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "incompatible moving seam".into();
    for sample in &mut conflict.stroke.samples {
        sample.desired_bar_fraction += 0.015;
    }
    views.push(conflict);
    let Err(ProtectedTrimModeError::ConflictingViews { audits }) =
        doc.preview(&views, &options, 8.)
    else {
        panic!("Expected incompatible moving seam view refusal");
    };
    assert_eq!(audits.len(), 3);
    assert!(audits.iter().any(|a| !a.optical_accepted));
    let ceiling = (audits[0].screen_rms_before + audits[2].screen_rms_before) * 0.0001;
    assert!(ceiling < 0.015);
    eprintln!("PHOTON-018 incompatible moving-seam stroke ceilings {:.12e} vs .015; full occlusion and locked moving seam hardpoint refused",ceiling);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

#[test]
fn g3_moving_shared_seam_cannot_sacrifice_one_original_source_for_view_total() {
    let panels = g3_moving_seam_panels(false);
    let options = g3_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let mut views = g3_moving_views();
    for v in &mut views {
        v.stroke.min_screen_rms_reduction = 0.99999;
    }
    let mut conflict = views[0].clone();
    conflict.view_id = "underweighted conflicting moving left".into();
    for (i, sample) in conflict.stroke.samples.iter_mut().enumerate().take(10) {
        sample.weight = 1e-14;
        if [0, 1, 2, 6, 7, 8, 9].contains(&i) {
            sample.desired_bar_fraction += 0.015;
        }
    }
    views.push(conflict);
    let doc = PhotonProtectedG3MovingSeamModeDocument::new(panels.clone(), g3_moving_seams(), ids)
        .unwrap();
    let Err(ProtectedTrimModeError::ConflictingSourceViews { audits }) =
        doc.preview(&views, &options, 8.)
    else {
        panic!("Expected per-source no-sacrifice refusal for moving seam");
    };
    assert_eq!(audits.len(), 6);
    let bad = audits
        .iter()
        .find(|a| {
            a.source_id == "native-left" && a.view_id == "underweighted conflicting moving left"
        })
        .unwrap();
    let good = audits
        .iter()
        .find(|a| {
            a.source_id == "native-left" && a.view_id == "curved G3 through both connected panels"
        })
        .unwrap();
    assert!(!bad.optical_accepted && bad.screen_rms_after > 0.014);
    let ceilings = (good.screen_rms_before + bad.screen_rms_before) * 0.00001;
    assert!(ceilings < 0.015);
    eprintln!("PHOTON-018 moving seam per-source refusal residual {:.12e}, combined allowed ceilings {:.12e} vs .015",bad.screen_rms_after,ceilings);
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

// PHOTON-020: only new tests, existing PHOTON-015–019 fixtures unchanged.
#[test]
fn shadow_safe_g2_reuses_exact_native_seam_transaction_and_separate_studio_occluder() {
    use witness_x::photon::{
        LightPathPhase, LightPathVisibility, PhotonShadowSafeG2Document, ShadowSafeG2Error,
    };
    let panels = g2_moving_seam_panels(false);
    let options = g2_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let mut views = g2_moving_views();
    // Use two physical camera positions and actual visible editable
    // material samples, excluding the previously camera-visible rear
    // support whose own light path has not been admitted by this test.
    for v in &mut views {
        let pixels = v.stroke.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&v.stroke.camera, &panels, &pixels).unwrap();
        v.stroke.samples = v
            .stroke
            .samples
            .iter()
            .zip(hits)
            .filter(|(_, h)| h.selected.source_id != "fixed-support")
            .map(|(s, _)| *s)
            .collect();
    }
    let mut doc =
        PhotonShadowSafeG2Document::new(panels.clone(), g2_moving_seams(), ids.clone(), vec![])
            .unwrap();
    let preview = doc.preview(&views, &options, 8.).unwrap();
    assert_eq!(preview.preview().normal_matrix_rank, 3);
    assert!(preview.preview().seam_center_displacement_mm > 0.08);
    assert!(preview
        .preview()
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted));
    assert!(preview
        .original_audits()
        .iter()
        .chain(preview.candidate_audits())
        .flatten()
        .all(|a| matches!(&a.desired, LightPathVisibility::Clear { .. })
            && matches!(&a.correspondence, LightPathVisibility::Clear { .. })));
    assert_eq!(doc.panels().unwrap(), panels);
    let stale = doc.preview(&views, &options, 8.).unwrap();
    let changed = preview.preview().candidate_panels.clone();
    doc.commit(preview).unwrap();
    assert_eq!(doc.panels().unwrap(), changed);
    assert!(matches!(
        doc.commit(stale),
        Err(ShadowSafeG2Error::StaleProposal)
    ));
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), changed);

    // This separate opaque plate is not a fictitious modelling panel:
    // it is off every primary camera path (positive X) but intersects
    // the negative-X reciprocal path to the studio bar at z=800.
    // Independent native segment/plane diagnostics showed all desired
    // rays intersect this actual narrow plate; one closest-bar ray
    // crosses at X=-245.013698... (4.9863 mm inside the left edge).
    // Keep the original narrow obstacle, not a widened surrogate.
    let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let s = Surface::new(
        a.clone(),
        a,
        vec![
            [-250., -1., 800.],
            [-120., -1., 800.],
            [-250., 3., 800.],
            [-120., 3., 800.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let occluder = NativeTrimmedPhotonPanel {
        source_id: "fixed studio blocker".into(),
        region: FreeTrimRegion::new(s, trim_rectangle(), vec![]).unwrap(),
    };
    let doc =
        PhotonShadowSafeG2Document::new(panels.clone(), g2_moving_seams(), ids, vec![occluder])
            .unwrap();
    let blocked = doc.preview(&views, &options, 8.);
    let Err(ShadowSafeG2Error::Blocked { phase, blocker, .. }) = blocked else {
        panic!("expected actual secondary blocker, received {blocked:?}")
    };
    assert_eq!(phase, LightPathPhase::Original);
    assert_eq!(blocker.source_id, "fixed studio blocker");
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
}

#[test]
fn shadow_safe_g2_accepts_multispan_fixed_scene_and_refuses_original_studio_blocker() {
    use witness_x::photon::{
        LightPathPhase, LightPathVisibility, PhotonShadowSafeG2Document, ShadowSafeG2Error,
    };
    let panels = g2_moving_seam_panels(false);
    let options = g2_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let mut views = g2_moving_views();
    for v in &mut views {
        let pixels = v.stroke.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&v.stroke.camera, &panels, &pixels).unwrap();
        v.stroke.samples = v
            .stroke
            .samples
            .iter()
            .zip(hits)
            .filter(|(_, h)| h.selected.source_id != "fixed-support")
            .map(|(s, _)| *s)
            .collect();
    }
    let fixed = |id: &str, x: [f64; 2]| {
        let a = Axis::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
        let g = [0., 0.25, 0.75, 1.];
        let mut p = Vec::new();
        for y in [-1., 0., 2., 3.] {
            for u in g {
                p.push([x[0] + (x[1] - x[0]) * u, y, 800.]);
            }
        }
        let s = Surface::new(a.clone(), a, p, vec![1.; 16]).unwrap();
        NativeTrimmedPhotonPanel {
            source_id: id.into(),
            region: FreeTrimRegion::new(s, trim_rectangle(), vec![]).unwrap(),
        }
    };
    let mut doc = PhotonShadowSafeG2Document::new(
        panels.clone(),
        g2_moving_seams(),
        ids.clone(),
        vec![fixed("out of scene", [10000., 10010.])],
    )
    .unwrap();
    let proposal = doc.preview(&views, &options, 8.).unwrap();
    assert_eq!(proposal.preview().normal_matrix_rank, 3);
    assert!(proposal
        .preview()
        .source_view_audits
        .iter()
        .all(|a| a.optical_accepted));
    assert!(proposal
        .original_audits()
        .iter()
        .chain(proposal.candidate_audits())
        .flatten()
        .all(|a| matches!(&a.desired, LightPathVisibility::Clear { .. })
            && matches!(&a.correspondence, LightPathVisibility::Clear { .. })));
    let stale = doc.preview(&views, &options, 8.).unwrap();
    let changed = proposal.preview().candidate_panels.clone();
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), changed);
    assert!(matches!(
        doc.commit(stale),
        Err(ShadowSafeG2Error::StaleProposal)
    ));
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), changed);
    let blocked = PhotonShadowSafeG2Document::new(
        panels.clone(),
        g2_moving_seams(),
        ids,
        vec![fixed("original studio blocker", [-250., -120.])],
    )
    .unwrap();
    let Err(ShadowSafeG2Error::Blocked { phase, blocker, .. }) =
        blocked.preview(&views, &options, 8.)
    else {
        panic!("expected real multispan studio blocker")
    };
    assert_eq!(phase, LightPathPhase::Original);
    assert_eq!(blocker.source_id, "original studio blocker");
    assert_eq!(blocked.revision(), 0);
    assert_eq!(blocked.panels().unwrap(), panels);
}

#[test]
fn shadow_safe_g3_reuses_exact_third_order_transaction_actual_scene_and_refusals() {
    use witness_x::photon::{
        audit_light_paths, certify_light_segment, evaluate_light_bar, LightPathError,
        LightPathPhase, LightPathVisibility, PhotonShadowSafeG3Document, ProtectedTrimModeError,
        ShadowSafeG3Error,
    };
    let panels = g3_moving_seam_panels(false);
    let options = g3_moving_seam_options();
    let ids = options.clone().map(|o| o.source_id);
    let mut views = g3_moving_views();
    // Same physical camera/light geometry; only original editable material
    // samples, not the dark rear support exposed by an aperture.
    for v in &mut views {
        let pixels = v.stroke.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
        let hits = map_trimmed_camera_stroke(&v.stroke.camera, &panels, &pixels).unwrap();
        v.stroke.samples = v
            .stroke
            .samples
            .iter()
            .zip(hits)
            .filter(|(_, h)| h.selected.source_id != "fixed-support")
            .map(|(s, _)| *s)
            .collect();
    }
    let fixed = |id: &str, x: [f64; 2], z: f64| {
        let a = Axis::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
        let mut p = Vec::new();
        for y in [-1., 0., 2., 3.] {
            for u in [0., 0.25, 0.75, 1.] {
                p.push([x[0] + (x[1] - x[0]) * u, y, z]);
            }
        }
        let s = Surface::new(a.clone(), a, p, vec![1.; 16]).unwrap();
        NativeTrimmedPhotonPanel {
            source_id: id.into(),
            region: FreeTrimRegion::new(s, trim_rectangle(), vec![]).unwrap(),
        }
    };
    let mut doc = PhotonShadowSafeG3Document::new(
        panels.clone(),
        g3_moving_seams(),
        ids.clone(),
        vec![fixed("outside physical studio", [20000., 20010.], 800.)],
    )
    .unwrap();
    let proposal = doc.preview(&views, &options, 8.).unwrap();
    let native = proposal.preview();
    assert_eq!(native.normal_matrix_rank, 3);
    assert_eq!(native.exact_canonical_third_jet_rows, 13);
    assert!(native.seam_center_displacement_mm > 0.07);
    assert!(native.seam_max_curvature_gradient_gap < 1e-8);
    assert!(native.seam_max_normal_gap_deg < 1e-7 && native.seam_max_shape_operator_gap < 1e-8);
    assert!(native.seam_offcenter_curvature_gradient_change > 1e-4);
    assert!(native.max_hardpoint_gap_mm < 1e-8);
    assert_eq!(native.source_view_audits.len(), 4);
    assert!(native.source_view_audits.iter().all(|a| a.optical_accepted));
    assert_eq!(native.candidate_panels[2], panels[2]);
    assert!(proposal
        .original_audits()
        .iter()
        .chain(proposal.candidate_audits())
        .flatten()
        .all(|a| matches!(&a.desired, LightPathVisibility::Clear { .. })
            && matches!(&a.correspondence, LightPathVisibility::Clear { .. })));
    assert!(!proposal.original_source_proofs().is_empty());
    for (stage, proofs) in [
        ("original", proposal.original_source_proofs()),
        ("candidate", proposal.candidate_source_proofs()),
    ] {
        for proof in proofs {
            let leaves = proof
                .leaves
                .iter()
                .map(|l| {
                    format!(
                        "[{:?},{}]",
                        l.segment_fraction,
                        l.margin_lower.map_or("null".into(), |m| m.to_string())
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            println!("[PHOTON022-DIRECTION] {{\"stage\":\"{stage}\",\"source\":\"{}\",\"uv\":{:?},\"emitter\":{:?},\"projected\":{:?},\"upward\":{},\"leaves\":[{leaves}]}}",proof.source_id,proof.native_uv.map(f64::to_bits),proof.emitter_mm.map(f64::to_bits),proof.projected_fraction,proof.upward);
        }
    }
    let old = panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    let new = native
        .candidate_panels
        .iter()
        .map(|p| p.region.surface().clone())
        .collect::<Vec<_>>();
    for ((view, report), y) in views.iter().zip(&native.views).zip([1.5, 0.625]) {
        let a = report
            .original_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        let b = report
            .candidate_hits
            .iter()
            .map(|h| h.selected.hit)
            .collect::<Vec<_>>();
        for (stage, hits, rms) in [
            ("original", &a, report.audit.screen_rms_before),
            ("candidate", &b, report.audit.screen_rms_after),
        ] {
            let samples = hits
                .iter()
                .zip(&view.stroke.samples)
                .map(|(h, s)| {
                    [
                        h.panel as u64,
                        h.native_uv[0].to_bits(),
                        h.native_uv[1].to_bits(),
                        s.desired_bar_fraction.to_bits(),
                        s.weight.to_bits(),
                    ]
                })
                .collect::<Vec<_>>();
            println!("[PHOTON022-OPTICAL] {{\"stage\":\"{stage}\",\"y\":{y},\"rms\":{rms},\"samples\":{samples:?}}}");
        }
        assert!(
            (oracle_multi_rms(
                &old,
                &a,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_before)
                .abs()
                < 1e-12
        );
        assert!(
            (oracle_multi_rms(
                &new,
                &b,
                &view.stroke,
                [0., y, 1600.],
                [-10000., y, 1600.],
                20000.
            ) - report.audit.screen_rms_after)
                .abs()
                < 1e-12
        );
    }
    for j in 0..13 {
        for i in 0..4 {
            assert_eq!(
                new[0].poles()[j * 11 + 10 - i][2] - old[0].poles()[j * 11 + 10 - i][2],
                new[1].poles()[j * 11 + i][2] - old[1].poles()[j * 11 + i][2]
            );
        }
    }
    let bits = |s: &Surface| {
        s.poles()
            .iter()
            .map(|p| p.map(f64::to_bits))
            .collect::<Vec<_>>()
    };
    for (stage, ss) in [("original", &old), ("candidate", &new)] {
        for (i, s) in ss.iter().take(2).enumerate() {
            let (u, v) = s.axes();
            let knots = [
                u.knots().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                v.knots().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            ];
            let weights = s.weights().iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            println!("[PHOTON022-SEAM] {{\"stage\":\"{stage}\",\"panel\":{i},\"poles\":{:?},\"knots\":{knots:?},\"weights\":{weights:?}}}",bits(s));
        }
    }
    let changed = native.candidate_panels.clone();
    let stale = doc.preview(&views, &options, 8.).unwrap();
    let other = PhotonShadowSafeG3Document::new(
        panels.clone(),
        g3_moving_seams(),
        ids.clone(),
        vec![fixed("outside physical studio", [20000., 20010.], 800.)],
    )
    .unwrap();
    let foreign = other.preview(&views, &options, 8.).unwrap();
    assert!(
        matches!(doc.commit(foreign),Err(ShadowSafeG3Error::Native(ref e)) if matches!(**e,ProtectedTrimModeError::StaleProposal))
    );
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panels().unwrap(), panels);
    doc.commit(proposal).unwrap();
    assert_eq!(doc.panels().unwrap(), changed);
    assert!(matches!(
        doc.commit(stale),
        Err(ShadowSafeG3Error::StaleProposal)
    ));
    doc.undo().unwrap();
    assert_eq!(doc.panels().unwrap(), panels);
    doc.redo().unwrap();
    assert_eq!(doc.panels().unwrap(), changed);

    let blocker = fixed("actual studio blocker", [-250., -120.], 800.);
    let bs = blocker.region.surface();
    let (u, v) = bs.axes();
    let knots = [
        u.knots().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
        v.knots().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
    ];
    let weights = bs.weights().iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    println!(
        "[PHOTON022-SCREEN] {{\"poles\":{:?},\"knots\":{knots:?},\"weights\":{weights:?}}}",
        bits(bs)
    );
    let blocked = PhotonShadowSafeG3Document::new(
        panels.clone(),
        g3_moving_seams(),
        ids.clone(),
        vec![blocker],
    )
    .unwrap();
    let Err(ShadowSafeG3Error::Blocked {
        view_id,
        phase,
        sample,
        desired_target,
        blocker,
    }) = blocked.preview(&views, &options, 8.)
    else {
        panic!("expected actual G3 emitter obstruction")
    };
    assert_eq!(phase, LightPathPhase::Original);
    assert_eq!(blocker.source_id, "actual studio blocker");
    let v = views.iter().find(|v| v.view_id == view_id).unwrap();
    let request = &v.stroke;
    let h = map_trimmed_camera_stroke(&request.camera, &panels, &[request.samples[sample].pixel])
        .unwrap()
        .remove(0);
    let source = panels
        .iter()
        .find(|p| p.source_id == h.selected.source_id)
        .unwrap();
    let uv = h.selected.hit.native_uv;
    let endpoint = if desired_target {
        [
            -10000. + request.samples[sample].desired_bar_fraction * 20000.,
            request.camera.calibration().origin_mm[1],
            1600.,
        ]
    } else {
        evaluate_light_bar(
            source.region.surface(),
            uv,
            request.camera.calibration().origin_mm,
            &request.bar,
        )
        .unwrap()
        .light_point_mm
    };
    println!("[PHOTON022-BLOCKER] {{\"source\":\"{}\",\"uv_bits\":{:?},\"end_bits\":{:?},\"segment\":{:?},\"native\":{:?},\"world\":{:?}}}",source.source_id,uv.map(f64::to_bits),endpoint.map(f64::to_bits),blocker.segment_fraction,blocker.native_uv_box,blocker.world_box_mm);
    assert_eq!(blocked.revision(), 0);
    assert_eq!(blocked.panels().unwrap(), panels);

    let endpoint = PhotonShadowSafeG3Document::new(
        panels.clone(),
        g3_moving_seams(),
        ids.clone(),
        vec![fixed("emitter endpoint ambiguity", [-1000., -100.], 1600.)],
    )
    .unwrap();
    assert!(matches!(
        endpoint.preview(&views, &options, 8.),
        Err(ShadowSafeG3Error::Path {
            phase: LightPathPhase::Original,
            ..
        })
    ));
    assert_eq!(endpoint.revision(), 0);
    assert_eq!(endpoint.panels().unwrap(), panels);
    // Analytic exact actual G3 left source P at (.25,.25). The independent
    // Fraction oracle verifies Pz from emitted original stored control bits.
    let z = 94986559295. / 274877906944.;
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let b = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let mut p = Vec::new();
    for y in [0.25, 1.25] {
        for (x, dz) in [(3.5, 4.0625), (4.5, 7.9375), (5.5, 12.0625)] {
            p.push([x, y, z + dz]);
        }
    }
    let grazing = NativeTrimmedPhotonPanel {
        source_id: "exact grazing".into(),
        region: FreeTrimRegion::new(
            Surface::new(a, b, p, vec![1.; 6]).unwrap(),
            trim_rectangle(),
            vec![],
        )
        .unwrap(),
    };
    println!(
        "[PHOTON022-GRAZING] {{\"poles\":{:?},\"end_bits\":{:?}}}",
        bits(grazing.region.surface()),
        [6.5_f64.to_bits(), 0.75_f64.to_bits(), (z + 16.).to_bits()]
    );
    assert!(
        matches!(certify_light_segment(&[panels[0].clone(),grazing],"native-left",[0.25,0.25],[6.5,0.75,z+16.]),Err(LightPathError::Unresolved{source_id,..}) if source_id=="exact grazing")
    );
    // Both APIs still expose the identical camera/secondary audit surfaces.
    assert!(matches!(
        audit_light_paths(&panels, &views[0].stroke),
        Err(LightPathError::Unresolved { .. })
    ));
}
