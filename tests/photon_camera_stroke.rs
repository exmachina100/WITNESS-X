use witness_x::{
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, Surface},
    photon::{
        map_camera_stroke, preview_camera_stroke, stroke_samples_along_bar, CameraStrokeControls,
        CameraStrokeError, CameraStrokeRequest, CoupledOptions, LightBar, PhotonNetworkDocument,
        PinholeCalibration, PinholeCamera, PoleVariable,
    },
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
