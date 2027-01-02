//! Test-first PHOTON-024: unmodified original mixed-world-projection scene.
use witness_x::{
    nurbs::{Axis, Surface},
    photon::{
        audit_light_paths, audit_light_paths_with_coordinate_projections, evaluate_light_bar,
        map_trimmed_camera_stroke_with_coordinate_projections, CameraStrokeError,
        CameraStrokeRequest, CameraStrokeSample, LightBar, LightPathVisibility,
        NativeTrimmedPhotonPanel, PinholeCalibration, PinholeCamera,
        SecondaryCoordinateProjection as P, TrimmedStrokeError,
    },
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(d: usize) -> Axis {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap()
}
fn outer() -> Vec<UvCurve> {
    let q = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    (0..4)
        .map(|i| UvCurve::new(axis(1), vec![q[i], q[(i + 1) % 4]], vec![1.; 2]).unwrap())
        .collect()
}
fn hole() -> Vec<UvCurve> {
    let p = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
    let q = |v: [f64; 2]| [0.5 + 0.25 * v[0], 0.5 + 0.25 * v[1]];
    (0..4)
        .map(|i| {
            let a = p[i];
            let b = p[(i + 1) % 4];
            UvCurve::new(
                axis(2),
                vec![q(a), q([a[0] + b[0], a[1] + b[1]]), q(b)],
                vec![0.5, 0.5, 1.],
            )
            .unwrap()
        })
        .collect()
}
fn axes(p: P) -> [usize; 3] {
    match p {
        P::Xy => [0, 1, 2],
        P::Xz => [0, 2, 1],
        P::Yx => [1, 0, 2],
        P::Yz => [1, 2, 0],
        P::Zx => [2, 0, 1],
        P::Zy => [2, 1, 0],
    }
}
const ALL: [P; 6] = [P::Xy, P::Xz, P::Yx, P::Yz, P::Zx, P::Zy];
fn plane(
    id: &str,
    projection: P,
    center: [f64; 3],
    extent: f64,
    aperture: bool,
) -> NativeTrimmedPhotonPanel {
    let a = axes(projection);
    let points = [[-1., -1.], [1., -1.], [-1., 1.], [1., 1.]]
        .into_iter()
        .map(|q| {
            let mut x = center;
            x[a[0]] += extent * q[0];
            x[a[1]] += extent * q[1];
            x
        })
        .collect();
    let s = Surface::new(axis(1), axis(1), points, vec![1.; 4]).unwrap();
    NativeTrimmedPhotonPanel {
        source_id: id.into(),
        region: FreeTrimRegion::new(s, outer(), if aperture { vec![hole()] } else { vec![] })
            .unwrap(),
    }
}
fn request() -> CameraStrokeRequest {
    let r = 2_f64.sqrt().recip();
    let u = 6_f64.sqrt().recip();
    let f = 3_f64.sqrt().recip();
    CameraStrokeRequest {
        camera: PinholeCamera::new(PinholeCalibration {
            origin_mm: [-2., -2., 2.],
            right: [r, -r, 0.],
            up: [u, u, 2. * u],
            forward: [f, f, -f],
            focal_px: [100., 100.],
            principal_px: [100., 100.],
            viewport_px: [200, 200],
            depth_range_mm: [3_f64.sqrt() / 2., 4. * 3_f64.sqrt()],
        })
        .unwrap(),
        bar: LightBar::new([1., 3., 2.], [3., 1., 2.]).unwrap(),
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
fn emit(
    p: P,
    aperture: bool,
    panels: &[NativeTrimmedPhotonPanel],
    world: [f64; 3],
    depth: f64,
    uv: [f64; 2],
    selected: &str,
) {
    let controls = panels
        .iter()
        .map(|p| {
            p.region
                .surface()
                .poles()
                .iter()
                .map(|q| q.map(f64::to_bits))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let weights = panels
        .iter()
        .map(|p| {
            p.region
                .surface()
                .weights()
                .iter()
                .map(|w| w.to_bits())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let rings = panels[1]
        .region
        .loops()
        .iter()
        .map(|r| {
            r.iter()
                .map(|c| {
                    c.poles()
                        .iter()
                        .zip(c.weights())
                        .map(|(p, w)| [p[0].to_bits(), p[1].to_bits(), w.to_bits()])
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    println!("[PHOTON024] {{\"projection\":{:?},\"aperture\":{aperture},\"poles\":{controls:?},\"weights\":{weights:?},\"rings\":{rings:?},\"selected\":{selected:?},\"world\":{:?},\"depth\":{},\"uv\":{:?}}}",format!("{p:?}"),world.map(f64::to_bits),depth.to_bits(),uv.map(f64::to_bits));
}
#[test]
fn all_six_original_projection_orders_choose_opaque_or_actual_aperture() {
    let req = request();
    for p in ALL {
        for aperture in [false, true] {
            let panels = [
                plane("mirror", P::Xy, [0.; 3], 3., false),
                plane("foreground", p, [-1., -1., 1.], 0.5, aperture),
            ];
            let before = panels.clone();
            let hits = map_trimmed_camera_stroke_with_coordinate_projections(
                &req.camera,
                &panels,
                &[("mirror", P::Xy), ("foreground", p)],
                &[[100., 100.]],
            )
            .unwrap();
            let h = &hits[0];
            let expected = if aperture { [0.; 3] } else { [-1., -1., 1.] };
            assert_eq!(
                h.selected.source_id,
                if aperture { "mirror" } else { "foreground" }
            );
            assert!(h
                .selected
                .hit
                .point_mm
                .into_iter()
                .zip(expected)
                .all(|(a, b)| (a - b).abs() <= 1e-7));
            assert!(h.selected.hit.ray_gap_mm <= 1e-7 && h.selected.hit.projection_gap_px <= 1e-5);
            assert_eq!(h.skipped_foreground.len(), usize::from(aperture));
            if aperture {
                assert_eq!(h.skipped_foreground[0].source_id, "foreground");
            }
            assert_eq!(panels, before);
            emit(
                p,
                aperture,
                &panels,
                h.selected.hit.point_mm,
                h.selected.hit.ray_distance_mm,
                h.selected.hit.native_uv,
                &h.selected.source_id,
            );
        }
    }
}
#[test]
fn genuinely_mixed_primary_aperture_and_both_secondary_emitter_paths() {
    let req = request();
    for p in [P::Zy, P::Yz, P::Xz, P::Zx] {
        let panels = [
            plane("mirror", P::Xy, [0.; 3], 3., false),
            plane("foreground", p, [-1., -1., 1.], 0.5, true),
            plane("studio", p, [1., 1., 1.], 0.5, false),
        ];
        let mapping = [("mirror", P::Xy), ("foreground", p), ("studio", p)];
        assert!(audit_light_paths(&panels, &req).is_err());
        let got = audit_light_paths_with_coordinate_projections(&panels, &mapping, &req).unwrap();
        assert_eq!(got[0].source_id, "mirror");
        assert!(got[0].correspondence_gap_mm <= 1e-7);
        let src = panels[0].region.surface();
        let uv = got[0].native_uv;
        let origin = src.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
        let light =
            evaluate_light_bar(src, uv, req.camera.calibration().origin_mm, &req.bar).unwrap();
        let actual_endpoints = [[2., 2., 2.], light.light_point_mm];
        let source_poles = src
            .poles()
            .iter()
            .map(|q| q.map(f64::to_bits))
            .collect::<Vec<_>>();
        let studio_poles = panels[2]
            .region
            .surface()
            .poles()
            .iter()
            .map(|q| q.map(f64::to_bits))
            .collect::<Vec<_>>();

        for (leg, hit) in [&got[0].desired, &got[0].correspondence]
            .into_iter()
            .enumerate()
        {
            match hit {
                LightPathVisibility::Blocked { blocker } => {
                    assert_eq!(blocker.source_id, "studio");
                    let endpoint = actual_endpoints[leg];
                    let h = axes(p)[2];
                    let t = (1. - origin[h]) / (endpoint[h] - origin[h]);
                    assert!((t - 0.5).abs() <= 1e-7);
                    assert!(
                        blocker.segment_fraction[0] <= t + 1e-14
                            && blocker.segment_fraction[1] >= t - 1e-14
                    );
                    assert!(
                        6. * (blocker.segment_fraction[1] - blocker.segment_fraction[0]) <= 1e-7
                    );
                    for (k, b) in blocker.world_box_mm.into_iter().enumerate() {
                        let q = origin[k] + t * (endpoint[k] - origin[k]);
                        assert!((q - 1.).abs() <= 1e-7 && b[0] <= q + 1e-14 && b[1] >= q - 1e-14);
                    }
                    println!("[PHOTON024_LEG] {{\"projection\":{:?},\"leg\":{leg},\"source\":{:?},\"source_poles\":{source_poles:?},\"studio_poles\":{studio_poles:?},\"source_uv\":{:?},\"endpoint\":{:?},\"segment\":{:?},\"uv\":{:?},\"world\":{:?}}}",format!("{p:?}"),blocker.source_id,uv.map(f64::to_bits),endpoint.map(f64::to_bits),blocker.segment_fraction.map(f64::to_bits),blocker.native_uv_box.map(|b|b.map(f64::to_bits)),blocker.world_box_mm.map(|b|b.map(f64::to_bits)));
                }
                _ => panic!("expected actual studio material blocker"),
            }
        }
    }
}
#[test]
fn exact_depth_tie_and_bad_or_missing_projection_fail_closed() {
    let req = request();
    let p = [
        plane("mirror", P::Xy, [0.; 3], 3., false),
        plane("tied", P::Zy, [0.; 3], 1., false),
    ];
    let map = [("mirror", P::Xy), ("tied", P::Zy)];
    assert!(matches!(
        map_trimmed_camera_stroke_with_coordinate_projections(
            &req.camera,
            &p,
            &map,
            &[[100., 100.]]
        ),
        Err(TrimmedStrokeError::Camera(
            CameraStrokeError::Ambiguous { .. }
        ))
    ));
    for bad in [
        vec![("mirror", P::Xy)],
        vec![("mirror", P::Xy), ("mirror", P::Zy)],
        vec![("mirror", P::Xy), ("tied", P::Xy)],
    ] {
        assert!(map_trimmed_camera_stroke_with_coordinate_projections(
            &req.camera,
            &p,
            &bad,
            &[[100., 100.]]
        )
        .is_err());
    }
}

#[test]
fn exact_primary_aperture_boundary_and_legacy_xy_unchanged() {
    let req = request();
    let plain = [plane("mirror", P::Xy, [0.; 3], 3., false)];
    assert_eq!(
        audit_light_paths_with_coordinate_projections(&plain, &[("mirror", P::Xy)], &req).unwrap(),
        audit_light_paths(&plain, &req).unwrap()
    );
    for p in ALL {
        let mut center = [-1., -1., 1.];
        center[axes(p)[0]] -= 0.25;
        let panels = [plain[0].clone(), plane("screen", p, center, 0.5, true)];
        assert!(matches!(
            map_trimmed_camera_stroke_with_coordinate_projections(
                &req.camera,
                &panels,
                &[("mirror", P::Xy), ("screen", p)],
                &[[100., 100.]]
            ),
            Err(TrimmedStrokeError::Boundary { .. })
                | Err(TrimmedStrokeError::UnresolvedTrim { .. })
        ));
    }
}
