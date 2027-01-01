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

// PHOTON-023 test-first proposal: explicit per-source ordered coordinate
// projection. These tests intentionally name the as-yet-absent new opt-in
// API; the historical single XY API remains unchanged.
use witness_x::photon::{
    certify_light_segment_with_coordinate_projections, CameraStrokeError,
    SecondaryCoordinateProjection, TrimmedStrokeError,
};
type Projection = SecondaryCoordinateProjection;

fn ordered_planes() -> [(Projection, [usize; 3]); 6] {
    [
        (Projection::Xy, [0, 1, 2]),
        (Projection::Xz, [0, 2, 1]),
        (Projection::Yx, [1, 0, 2]),
        (Projection::Yz, [1, 2, 0]),
        (Projection::Zx, [2, 0, 1]),
        (Projection::Zy, [2, 1, 0]),
    ]
}

fn to_world(p: [f64; 3], axes: [usize; 3]) -> [f64; 3] {
    let mut out = [0.; 3];
    for i in 0..3 {
        out[axes[i]] = p[i];
    }
    out
}

fn permuted_panel(old: &NativeTrimmedPhotonPanel, axes: [usize; 3]) -> NativeTrimmedPhotonPanel {
    let s = old.region.surface();
    let q = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles().iter().map(|&p| to_world(p, axes)).collect(),
        s.weights().to_vec(),
    )
    .unwrap();
    let rings = old.region.loops();
    NativeTrimmedPhotonPanel {
        source_id: old.source_id.clone(),
        region: FreeTrimRegion::new(q, rings[0].clone(), rings[1..].to_vec()).unwrap(),
    }
}

fn permuted_hit(
    result: LightPathVisibility,
    hole: bool,
) -> witness_x::photon::LightPathIntersection {
    match result {
        LightPathVisibility::Blocked { blocker } if !hole => blocker,
        LightPathVisibility::Clear { through_apertures }
            if hole && through_apertures.len() == 1 =>
        {
            through_apertures[0].clone()
        }
        x => panic!("wrong rotated original source result {x:?}"),
    }
}

fn stored_bits(panel: &NativeTrimmedPhotonPanel) -> ([Vec<u64>; 2], Vec<[u64; 4]>) {
    let s = panel.region.surface();
    let knots = [
        s.axes().0.knots().iter().map(|x| x.to_bits()).collect(),
        s.axes().1.knots().iter().map(|x| x.to_bits()).collect(),
    ];
    let poles = s
        .poles()
        .iter()
        .zip(s.weights())
        .map(|(p, w)| [p[0].to_bits(), p[1].to_bits(), p[2].to_bits(), w.to_bits()])
        .collect();
    (knots, poles)
}
fn stored_trim_bits(panel: &NativeTrimmedPhotonPanel) -> Vec<Vec<Vec<u64>>> {
    panel
        .region
        .loops()
        .iter()
        .map(|ring| {
            ring.iter()
                .map(|curve| {
                    let mut bits = vec![
                        curve.axis().degree() as u64,
                        curve.axis().knots().len() as u64,
                    ];
                    bits.extend(curve.axis().knots().iter().map(|x| x.to_bits()));
                    bits.push(curve.poles().len() as u64);
                    for (p, w) in curve.poles().iter().zip(curve.weights()) {
                        bits.extend([p[0].to_bits(), p[1].to_bits(), w.to_bits()]);
                    }
                    bits
                })
                .collect()
        })
        .collect()
}
fn emit_ordered_projection(
    source_axes: [usize; 3],
    axes: [usize; 3],
    panels: &[NativeTrimmedPhotonPanel],
    rational: bool,
    hole: bool,
    light: [f64; 3],
    hit: &witness_x::photon::LightPathIntersection,
) {
    let case = if source_axes == axes {
        "global"
    } else {
        "mixed"
    };
    let (knots, poles) = stored_bits(&panels[1]);
    let (source_knots, source_poles) = stored_bits(&panels[0]);
    let trim = stored_trim_bits(&panels[1]);
    let source_trim = stored_trim_bits(&panels[0]);
    let light = light.map(f64::to_bits);
    println!("[PHOTON023] {{\"case\":\"{case}\",\"source_axes\":{source_axes:?},\"axes\":{axes:?},\"rational\":{rational},\"hole\":{hole},\"knots\":{knots:?},\"poles\":{poles:?},\"source_knots\":{source_knots:?},\"source_poles\":{source_poles:?},\"trim\":{trim:?},\"source_trim\":{source_trim:?},\"light\":{light:?},\"segment\":{:?},\"uv\":{:?},\"world\":{:?}}}",hit.segment_fraction,hit.native_uv_box,hit.world_box_mm);
}

#[test]
fn secondary_all_six_ordered_coordinate_planes_exact_original_four_cells() {
    for (projection, axes) in ordered_planes() {
        for rational in [false, true] {
            for hole in [false, true] {
                let original = [mirror(0.), screen(rational, hole)];
                let panels = original
                    .iter()
                    .map(|p| permuted_panel(p, axes))
                    .collect::<Vec<_>>();
                let before = panels.clone();
                let hit = permuted_hit(
                    certify_light_segment_with_coordinate_projections(
                        &panels,
                        &[("mirror", projection), ("screen", projection)],
                        "mirror",
                        [0.5, 0.5],
                        to_world([2., 0., 2.], axes),
                    )
                    .unwrap(),
                    hole,
                );
                assert_eq!(hit.source_id, "screen");
                assert!(hit.segment_fraction[0] < 0.5 && hit.segment_fraction[1] > 0.5);
                assert!(4. * (hit.segment_fraction[1] - hit.segment_fraction[0]) <= 1e-7);
                for uv in hit.native_uv_box {
                    assert!(uv[0] < 0.5 && uv[1] > 0.5);
                }
                for (range, root) in hit
                    .world_box_mm
                    .into_iter()
                    .zip(to_world([1., 0., 1.], axes))
                {
                    assert!(
                        range[0] <= root && root <= range[1],
                        "world coordinate projection box not mapped back"
                    );
                }
                assert_eq!(panels, before);
                if projection == Projection::Xy {
                    let old = permuted_hit(
                        certify_light_segment(&panels, "mirror", [0.5, 0.5], [2., 0., 2.]).unwrap(),
                        hole,
                    );
                    assert_eq!(old, hit);
                }
                emit_ordered_projection(
                    axes,
                    axes,
                    &before,
                    rational,
                    hole,
                    to_world([2., 0., 2.], axes),
                    &hit,
                );
            }
        }
    }
}

#[test]
fn secondary_original_rational_selected_source_in_every_ordered_plane() {
    let source = multispan("mirror", [-3., 3.], [0.; 4], true, false);
    for (projection, axes) in ordered_planes() {
        let panels = [
            permuted_panel(&source, axes),
            permuted_panel(&screen(true, false), axes),
        ];
        let before = panels.clone();
        let end = to_world([2., 0., 2.], axes);
        let hit = permuted_hit(
            certify_light_segment_with_coordinate_projections(
                &panels,
                &[("mirror", projection), ("screen", projection)],
                "mirror",
                [0.5, 0.5],
                end,
            )
            .unwrap(),
            false,
        );
        assert!(hit.segment_fraction[0] < 0.5 && hit.segment_fraction[1] > 0.5);
        for (r, p) in hit
            .world_box_mm
            .into_iter()
            .zip(to_world([1., 0., 1.], axes))
        {
            assert!(r[0] <= p && p <= r[1]);
        }
        assert_eq!(panels, before);
        emit_ordered_projection(axes, axes, &before, true, false, end, &hit);
    }
}

#[test]
fn secondary_mixed_xy_mirror_zy_occluder_is_not_a_common_global_frame() {
    for hole in [false, true] {
        // Swapping world X/Z leaves the true root (1,0,1) and emitter
        // (2,0,2) fixed; only the actual screen's chart changes.
        let panels = [mirror(0.), permuted_panel(&screen(true, hole), [2, 1, 0])];
        assert!(matches!(
            certify_light_segment(&panels,"mirror",[0.5,0.5],[2.,0.,2.]),
            Err(LightPathError::UnsupportedSupport{source_id}) if source_id=="screen"
        ));
        let hit = permuted_hit(
            certify_light_segment_with_coordinate_projections(
                &panels,
                &[("mirror", Projection::Xy), ("screen", Projection::Zy)],
                "mirror",
                [0.5, 0.5],
                [2., 0., 2.],
            )
            .unwrap(),
            hole,
        );
        assert!(hit.segment_fraction[0] < 0.5 && hit.segment_fraction[1] > 0.5);
        for (r, p) in hit.world_box_mm.into_iter().zip([1., 0., 1.]) {
            assert!(r[0] <= p && p <= r[1]);
        }
        emit_ordered_projection(
            [0, 1, 2],
            [2, 1, 0],
            &panels,
            true,
            hole,
            [2., 0., 2.],
            &hit,
        );
        // The existing primary camera still correctly refuses the unsupported
        // rotated panel, even when it is not on the selected camera ray.
        // No old audit or G2/G3 wrapper may skip it.
        assert!(matches!(
            audit_light_paths(&panels, &request()),
            Err(LightPathError::Primary(TrimmedStrokeError::Camera(
                CameraStrokeError::UnsupportedPanel { panel: 1 }
            )))
        ));
    }
}

#[test]
fn secondary_rotated_native_boundary_grazing_and_missing_projection_refuse() {
    for (proj, axes) in ordered_planes() {
        let panels = [
            permuted_panel(&mirror(0.), axes),
            permuted_panel(&screen(true, true), axes),
        ];
        let map = [("mirror", proj), ("screen", proj)];
        let uv = [0.5, 0.5];
        let end = |p| to_world(p, axes);
        assert!(matches!(
            certify_light_segment_with_coordinate_projections(
                &panels,
                &map,
                "mirror",
                uv,
                end([2.5, 0., 2.03125])
            ),
            Err(LightPathError::Unresolved { .. })
        ));
        let light = end([2.5, 0., 2.03125]).map(f64::to_bits);
        println!("[PHOTON023-BOUNDARY] {{\"axes\":{axes:?},\"light\":{light:?},\"result\":\"unresolved\"}}");
        for (dx, blocked) in [(-2e-10, false), (2e-10, true)] {
            let r = certify_light_segment_with_coordinate_projections(
                &panels,
                &map,
                "mirror",
                uv,
                end([2.5 + dx, 0., 2.03125]),
            )
            .unwrap();
            assert_eq!(matches!(r, LightPathVisibility::Blocked { .. }), blocked);
            if !blocked {
                assert!(
                    matches!(r,LightPathVisibility::Clear{through_apertures} if through_apertures.len()==1)
                );
            }
            let light = end([2.5 + dx, 0., 2.03125]).map(f64::to_bits);
            let result = if blocked { "blocked" } else { "clear" };
            println!("[PHOTON023-BOUNDARY] {{\"axes\":{axes:?},\"light\":{light:?},\"result\":\"{result}\"}}");
        }
        let grazing = permuted_panel(
            &multispan(
                "grazing",
                [0.5, 1.5],
                [0.5625, 0.75, 1.25, 1.5625],
                true,
                false,
            ),
            axes,
        );
        let scene = [panels[0].clone(), grazing];
        let (knots, poles) = stored_bits(&scene[1]);
        let light = end([2., 0., 2.]).map(f64::to_bits);
        assert!(matches!(
            certify_light_segment_with_coordinate_projections(
                &scene,
                &[("mirror", proj), ("grazing", proj)],
                "mirror",
                uv,
                end([2., 0., 2.])
            ),
            Err(LightPathError::Unresolved { .. })
        ));
        println!("[PHOTON023-GRAZING] {{\"axes\":{axes:?},\"knots\":{knots:?},\"poles\":{poles:?},\"light\":{light:?},\"result\":\"unresolved\"}}");
        assert!(matches!(
            certify_light_segment_with_coordinate_projections(
                &panels[..1],
                &[("mirror", proj)],
                "mirror",
                uv,
                end([2., 0., 0.])
            ),
            Err(LightPathError::Unresolved { .. })
        ));
    }
    let panels = [mirror(0.), permuted_panel(&screen(true, false), [2, 1, 0])];
    for map in [
        vec![("mirror", Projection::Xy)],
        vec![("mirror", Projection::Xy), ("mirror", Projection::Zy)],
        vec![("mirror", Projection::Xy), ("unknown", Projection::Zy)],
        vec![
            ("mirror", Projection::Xy),
            ("screen", Projection::Zy),
            ("extra", Projection::Xy),
        ],
    ] {
        assert!(matches!(
            certify_light_segment_with_coordinate_projections(
                &panels,
                &map,
                "mirror",
                [0.5, 0.5],
                [2., 0., 2.]
            ),
            Err(LightPathError::InvalidRequest)
        ));
    }
    assert!(matches!(certify_light_segment_with_coordinate_projections(
        &panels,&[("mirror",Projection::Xy),("screen",Projection::Xy)],
        "mirror",[0.5,0.5],[2.,0.,2.]),Err(LightPathError::UnsupportedSupport{source_id}) if source_id=="screen"));
}

#[test]
fn secondary_admits_every_original_projection_before_early_blocker() {
    // This original third support retains separable rational monotonic
    // coordinates but violates the exact affine homogeneous identity.
    let bad = screen(true, false);
    let original = bad.region.surface();
    let mut poles = original.poles().to_vec();
    for p in &mut poles[4..8] {
        p[1] += 0.125;
    }
    let changed = Surface::new(
        original.axes().0.clone(),
        original.axes().1.clone(),
        poles,
        original.weights().to_vec(),
    )
    .unwrap();
    let nonaffine = NativeTrimmedPhotonPanel {
        source_id: "nonaffine".into(),
        region: FreeTrimRegion::new(changed, outer(), vec![]).unwrap(),
    };
    let panels = [
        mirror(0.),
        permuted_panel(&screen(true, false), [2, 1, 0]),
        permuted_panel(&nonaffine, [2, 1, 0]),
    ];
    let before = panels.clone();
    assert!(matches!(certify_light_segment_with_coordinate_projections(
        &panels,&[("mirror",Projection::Xy),("screen",Projection::Zy),("nonaffine",Projection::Zy)],
        "mirror",[0.5,0.5],[2.,0.,2.]),Err(LightPathError::UnsupportedSupport{source_id}) if source_id=="nonaffine"));
    assert_eq!(panels, before);
    assert!(matches!(
        certify_light_segment_with_coordinate_projections(
            &panels,
            &[
                ("mirror", Projection::Xy),
                ("screen", Projection::Zy),
                ("nonaffine", Projection::Zy)
            ],
            "unknown",
            [0.5, 0.5],
            [2., 0., 2.]
        ),
        Err(LightPathError::InvalidRequest)
    ));
}
