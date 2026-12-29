use witness_x::{
    boundary::{
        fit_surface_guides, BoundaryFlow, GuideFitError, GuideOptions, GuideQuality, SurfaceGuide,
    },
    nurbs::{Axis, IsoCurve, Surface},
    refine::Direction,
};

fn bezier(p: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(
        p,
        vec![lo; p + 1].into_iter().chain(vec![hi; p + 1]).collect(),
    )
    .unwrap()
}
fn norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(std::array::from_fn(|i| a[i] - b[i]))
}
fn seed(bow: f64) -> Surface {
    let u = bezier(3, -2., 2.);
    let v = bezier(3, 10., 30.);
    let poles = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                [
                    10. * i as f64 / 3.,
                    12. * j as f64 / 3.,
                    if i == 1 && j == 2 { bow } else { 0. },
                ]
            })
        })
        .collect();
    Surface::new(u, v, poles, vec![1.; 16]).unwrap()
}
fn curve(dir: Direction, full: bool, reverse: bool, height: f64) -> IsoCurve {
    let (a, b) = if full { (0., 1.) } else { (0.25, 0.75) };
    let mut ps: Vec<[f64; 3]> = [a, (a + b) * 0.5, b]
        .into_iter()
        .enumerate()
        .map(|(i, t)| {
            let z = if i == 1 {
                height
            } else if full {
                0.
            } else {
                height * 0.3
            };
            if dir == Direction::U {
                [t * 10., 6., z]
            } else {
                [5., t * 12., z]
            }
        })
        .collect();
    if reverse {
        ps.reverse();
    }
    IsoCurve::new(bezier(2, 4., 7.), ps, vec![1.; 3]).unwrap()
}
fn spec(c: &IsoCurve, dir: Direction, full: bool, reverse: bool) -> SurfaceGuide<'_> {
    SurfaceGuide {
        curve: c,
        direction: dir,
        fixed: if dir == Direction::U { 20. } else { 0. },
        span: match (dir, full) {
            (Direction::U, true) => [-2., 2.],
            (Direction::U, false) => [-1., 1.],
            (Direction::V, true) => [10., 30.],
            (Direction::V, false) => [15., 25.],
        },
        reverse,
    }
}

#[test]
fn forty_exact_guides_across_native_domains_and_floating_intervals() {
    let input = seed(0.);
    for dir in [Direction::U, Direction::V] {
        for full in [true, false] {
            for reverse in [false, true] {
                for k in 1..=5 {
                    let c = curve(dir, full, reverse, k as f64 * 0.2);
                    let g = spec(&c, dir, full, reverse);
                    let out =
                        fit_surface_guides(&input, &[g], [0., 0., 1.], GuideOptions::default())
                            .unwrap_or_else(|e| {
                                panic!("dir {dir:?} full {full} reverse {reverse} k {k}: {e:?}")
                            });
                    assert!(out.guides[0].max_distance_bound_mm < 1e-8);
                    assert!(out.guides[0].max_sample_tangent_angle_deg < 1e-7);
                    assert!(out.patch.projected_normal_lower_bound > 0.);
                    for i in 0..=40 {
                        let t = i as f64 / 40.;
                        let native = g.span[0] + t * (g.span[1] - g.span[0]);
                        let ct = if reverse { 7. - 3. * t } else { 4. + 3. * t };
                        let [u, v] = if dir == Direction::U {
                            [native, g.fixed]
                        } else {
                            [g.fixed, native]
                        };
                        assert!(
                            gap(
                                out.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0],
                                c.jet_ordered(ct, 0).unwrap()[0]
                            ) < 1e-8
                        );
                        for [u, v] in [
                            [-2., 10. + 20. * t],
                            [2., 10. + 20. * t],
                            [-2. + 4. * t, 10.],
                            [-2. + 4. * t, 30.],
                        ] {
                            assert!(
                                gap(
                                    out.patch.surface.jet_ordered(u, v, 0).unwrap()[0][0],
                                    input.jet_ordered(u, v, 0).unwrap()[0][0]
                                ) < 1e-8
                            );
                        }
                    }
                }
            }
        }
    }
    assert_eq!(input, seed(0.));
}

#[test]
fn quality_and_flatness_tension_are_functional() {
    let input = seed(3.);
    let c = curve(Direction::U, true, false, 1.);
    let g = spec(&c, Direction::U, true, false);
    let fit = |o| fit_surface_guides(&input, &[g], [0., 0., 1.], o).unwrap();
    let options = GuideOptions {
        flatness: 0.,
        tension: 0.,
        ..GuideOptions::default()
    };
    let a = fit(options);
    let b = fit(GuideOptions {
        flatness: 1.,
        ..options
    });
    let d = fit(GuideOptions {
        tension: 1.,
        ..options
    });
    assert!(
        gap(
            a.patch.surface.jet_ordered(0.4, 23., 0).unwrap()[0][0],
            b.patch.surface.jet_ordered(0.4, 23., 0).unwrap()[0][0]
        ) > 1e-5
    );
    assert!(
        gap(
            a.patch.surface.jet_ordered(0.4, 23., 0).unwrap()[0][0],
            d.patch.surface.jet_ordered(0.4, 23., 0).unwrap()[0][0]
        ) > 1e-5
    );
    for (q, p, stations) in [(GuideQuality::High, 4, 33), (GuideQuality::Max, 5, 65)] {
        let x = fit(GuideOptions {
            quality: q,
            quad_sided: true,
            ..options
        });
        assert!(x.patch.surface.axes().0.degree() >= p);
        assert_eq!(x.guides[0].stations, stations);
    }
}

#[test]
fn protects_first_and_second_native_border_jets() {
    let input = seed(0.);
    let c = curve(Direction::U, false, false, 0.5);
    let g = spec(&c, Direction::U, false, false);
    let out = fit_surface_guides(
        &input,
        &[g],
        [0., 0., 1.],
        GuideOptions {
            quality: GuideQuality::Max,
            protected_continuity: [0, 0, 2, 1],
            ..GuideOptions::default()
        },
    )
    .unwrap();
    for i in 0..=16 {
        let u = -2. + i as f64 / 4.;
        for (v, order) in [(10., 2), (30., 1)] {
            let x = input.jet_ordered(u, v, order).unwrap();
            let y = out.patch.surface.jet_ordered(u, v, order).unwrap();
            for a in 0..=order {
                for b in 0..=order - a {
                    assert!(gap(x[a][b], y[a][b]) < 1e-7);
                }
            }
        }
    }
}

#[test]
fn compatible_rational_weights_and_explicit_refusals() {
    let u = bezier(2, 0., 1.);
    let v = bezier(2, 0., 1.);
    let poles = (0..3)
        .flat_map(|j| (0..3).map(move |i| [i as f64 * 5., j as f64 * 5., 0.]))
        .collect();
    let input = Surface::new(
        u.clone(),
        v,
        poles,
        vec![1., 0.8, 1., 1., 0.8, 1., 1., 0.8, 1.],
    )
    .unwrap();
    let c = IsoCurve::new(
        u.clone(),
        vec![[0., 5., 0.], [5., 5., 1.], [10., 5., 0.]],
        vec![1., 0.8, 1.],
    )
    .unwrap();
    let g = SurfaceGuide {
        curve: &c,
        direction: Direction::U,
        fixed: 0.5,
        span: [0., 1.],
        reverse: false,
    };
    let out = fit_surface_guides(&input, &[g], [0., 0., 1.], GuideOptions::default()).unwrap();
    assert!(out.guides[0].max_distance_bound_mm < 1e-8);
    let bad = IsoCurve::new(u.clone(), c.poles().to_vec(), vec![1.; 3]).unwrap();
    assert!(
        matches!(fit_surface_guides(&input,&[SurfaceGuide{curve:&bad,..g}],[0.,0.,1.],GuideOptions::default()),Err(GuideFitError::IncompatibleWeights{max_normalized_weight_difference,..})if max_normalized_weight_difference>0.01)
    );
    let closed = IsoCurve::new(
        u,
        vec![[0., 5., 0.], [5., 5., 1.], [0., 5., 0.]],
        vec![1.; 3],
    )
    .unwrap();
    assert!(matches!(
        fit_surface_guides(
            &input,
            &[SurfaceGuide {
                curve: &closed,
                ..g
            }],
            [0., 0., 1.],
            GuideOptions::default()
        ),
        Err(GuideFitError::Unsupported { .. })
    ));
    for flow in [
        BoundaryFlow::Normal,
        BoundaryFlow::Next,
        BoundaryFlow::Adjacent,
    ] {
        assert!(matches!(
            fit_surface_guides(
                &input,
                &[g],
                [0., 0., 1.],
                GuideOptions {
                    boundary_flow: flow,
                    ..GuideOptions::default()
                }
            ),
            Err(GuideFitError::Unsupported { .. })
        ));
    }
    let bad_options = GuideOptions {
        flatness: 1.1,
        ..GuideOptions::default()
    };
    assert!(matches!(
        fit_surface_guides(&input, &[g], [0., 0., 1.], bad_options),
        Err(GuideFitError::InvalidInput { .. })
    ));
}

#[test]
fn closed_piecewise_floating_loop_and_crossing_conflict() {
    let input = seed(0.);
    let line = |p, q| IsoCurve::new(bezier(1, 0., 1.), vec![p, q], vec![1.; 2]).unwrap();
    let curves = [
        line([2.5, 3., 0.4], [7.5, 3., 0.4]),
        line([2.5, 9., 0.4], [7.5, 9., 0.4]),
        line([2.5, 3., 0.4], [2.5, 9., 0.4]),
        line([7.5, 3., 0.4], [7.5, 9., 0.4]),
    ];
    let mut guides = [
        SurfaceGuide {
            curve: &curves[0],
            direction: Direction::U,
            fixed: 15.,
            span: [-1., 1.],
            reverse: false,
        },
        SurfaceGuide {
            curve: &curves[1],
            direction: Direction::U,
            fixed: 25.,
            span: [-1., 1.],
            reverse: false,
        },
        SurfaceGuide {
            curve: &curves[2],
            direction: Direction::V,
            fixed: -1.,
            span: [15., 25.],
            reverse: false,
        },
        SurfaceGuide {
            curve: &curves[3],
            direction: Direction::V,
            fixed: 1.,
            span: [15., 25.],
            reverse: false,
        },
    ];
    let result =
        fit_surface_guides(&input, &guides, [0., 0., 1.], GuideOptions::default()).unwrap();
    assert_eq!(result.guides.len(), 4);
    assert!(result.guides.iter().all(|r| r.max_distance_bound_mm < 1e-8));
    let conflict = line([7.5, 3., 1.4], [7.5, 9., 1.4]);
    guides[3].curve = &conflict;
    assert!(
        matches!(fit_surface_guides(&input,&guides,[0.,0.,1.],GuideOptions::default()),
        Err(GuideFitError::Conflict{guide_a:3,guide_b:Some(_),max_gap_mm,..}) if (max_gap_mm-1.).abs()<1e-8)
    );
}
