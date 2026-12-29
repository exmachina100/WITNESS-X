use witness_x::{
    boundary::{
        fit_network_guides, GuideFitError, GuideOptions, NetworkGuideFitError, NetworkSurfaceGuide,
        SurfaceGuide,
    },
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, IsoCurve, Surface},
    refine::Direction,
};
fn bezier(d: usize, a: f64, b: f64) -> Axis {
    Axis::new(
        d,
        vec![a; d + 1].into_iter().chain(vec![b; d + 1]).collect(),
    )
    .unwrap()
}
fn surfaces() -> Vec<Surface> {
    let a = (0..4)
        .flat_map(|j| (0..4).map(move |i| [10. * i as f64 / 3., 10. * j as f64 / 3., 0.]))
        .collect();
    let b = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| [10. + 10. * i as f64 / 3., 10. - 10. * j as f64 / 3., 0.])
        })
        .collect();
    vec![
        Surface::new(bezier(3, -2., 2.), bezier(3, 10., 30.), a, vec![1.; 16]).unwrap(),
        Surface::new(bezier(3, 4., 8.), bezier(3, -3., 3.), b, vec![1.; 16]).unwrap(),
    ]
}
fn seam() -> Seam {
    Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: true,
        order: 2,
        widths: [10., 10.],
    }
}
fn curve(lo: f64, hi: f64, poles: Vec<[f64; 3]>) -> IsoCurve {
    IsoCurve::new(bezier(2, lo, hi), poles, vec![1.; 3]).unwrap()
}
fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn a_spec(c: &IsoCurve) -> NetworkSurfaceGuide<'_> {
    NetworkSurfaceGuide {
        patch: 0,
        guide: SurfaceGuide {
            curve: c,
            direction: Direction::U,
            fixed: 20.,
            span: [-2., 2.],
            reverse: false,
        },
    }
}
fn b_spec(c: &IsoCurve) -> NetworkSurfaceGuide<'_> {
    NetworkSurfaceGuide {
        patch: 1,
        guide: SurfaceGuide {
            curve: c,
            direction: Direction::U,
            fixed: 0.,
            span: [4., 8.],
            reverse: false,
        },
    }
}
#[test]
fn coupled_guides_move_reversed_internal_seam_while_preserving_c2_and_exterior() {
    let input = surfaces();
    let original = input.clone();
    // H=16*s*(1-s)*t*(1-t), s=x/20,t=y/10. Two U guide
    // segments meet at shared seam z=1; V guide crosses A at z=0.75.
    let a = curve(2., 5., vec![[0., 5., 0.], [5., 5., 1.], [10., 5., 1.]]);
    let b = curve(-1., 3., vec![[10., 5., 1.], [15., 5., 1.], [20., 5., 0.]]);
    let c = curve(6., 9., vec![[5., 0., 0.], [5., 5., 1.5], [5., 10., 0.]]);
    let v = NetworkSurfaceGuide {
        patch: 0,
        guide: SurfaceGuide {
            curve: &c,
            direction: Direction::V,
            fixed: 0.,
            span: [10., 30.],
            reverse: false,
        },
    };
    let guides = [a_spec(&a), b_spec(&b), v];
    let out = fit_network_guides(
        &input,
        &[seam()],
        &guides,
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions::default(),
    )
    .unwrap();
    assert_eq!(out.patches.len(), 2);
    assert_eq!(out.guides.len(), 3);
    assert_eq!(out.seams.len(), 1);
    assert_eq!(out.guides[1].guide_index, 1);
    assert_eq!(out.guides[1].patch, 1);
    assert!(out
        .guides
        .iter()
        .all(|g| g.report.max_distance_bound_mm < 1e-8));
    assert!(out.max_outer_gap_mm < 1e-8);
    assert!(out.max_protected_boundary_pole_displacement_mm < 1e-8);
    let s = &out.seams[0];
    assert_eq!(s.requested_order, 2);
    assert!(
        s.max_gap_mm < 1e-8
            && s.max_normal_angle_deg.unwrap() < 1e-7
            && s.max_shape_operator_gap.unwrap() < 1e-7
    );
    let a = &out.patches[0].surface;
    let b = &out.patches[1].surface;
    assert!((a.jet_ordered(2., 20., 0).unwrap()[0][0][2] - 1.).abs() < 1e-8);
    assert!((b.jet_ordered(4., 0., 0).unwrap()[0][0][2] - 1.).abs() < 1e-8);
    for n in 0..=64 {
        let f = n as f64 / 64.;
        let x = a.jet_ordered(2., 10. + 20. * f, 2).unwrap();
        let y = b.jet_ordered(4., 3. - 6. * f, 2).unwrap();
        assert!(gap(x[0][0], y[0][0]) < 1e-8);
        assert!(gap(x[1][0], y[1][0]) < 1e-8);
        assert!(gap(x[2][0], y[2][0]) < 1e-8);
        for [u, v] in [
            [-2., 10. + 20. * f],
            [-2. + 4. * f, 10.],
            [-2. + 4. * f, 30.],
        ] {
            assert!(
                gap(
                    a.jet_ordered(u, v, 0).unwrap()[0][0],
                    input[0].jet_ordered(u, v, 0).unwrap()[0][0]
                ) < 1e-8
            );
        }
        for [u, v] in [[8., -3. + 6. * f], [4. + 4. * f, -3.], [4. + 4. * f, 3.]] {
            assert!(
                gap(
                    b.jet_ordered(u, v, 0).unwrap()[0][0],
                    input[1].jet_ordered(u, v, 0).unwrap()[0][0]
                ) < 1e-8
            );
        }
    }
    assert!(out
        .patches
        .iter()
        .all(|p| p.projected_normal_lower_bound > 0.));
    assert_eq!(input, original);
    println!("NETWORK-GUIDES patches=2 guides=3 seam_edit_mm=1 whole_bound_mm={:.12e} seam_gap_mm={:.12e} normal_deg={:.12e} shape_gap={:.12e} exterior_gap_mm={:.12e}",
        out.guides.iter().map(|g|g.report.max_distance_bound_mm).fold(0.,f64::max),s.max_gap_mm,s.max_normal_angle_deg.unwrap(),s.max_shape_operator_gap.unwrap(),out.max_outer_gap_mm);
}
#[test]
fn incompatible_cross_seam_targets_and_fixed_exterior_refuse_numerically() {
    let input = surfaces();
    let a = curve(2., 5., vec![[0., 5., 0.], [5., 5., 1.], [10., 5., 1.]]);
    let b = curve(-1., 3., vec![[10., 5., 1.2], [15., 5., 1.], [20., 5., 0.]]);
    match fit_network_guides(
        &input,
        &[seam()],
        &[a_spec(&a), b_spec(&b)],
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions::default(),
    ) {
        Err(NetworkGuideFitError::Guide(GuideFitError::Conflict {
            guide_a,
            guide_b: Some(other),
            max_gap_mm,
            ..
        })) => {
            assert_ne!(guide_a, other);
            assert!((max_gap_mm - 0.2).abs() < 1e-8);
        }
        other => panic!("expected numeric shared seam conflict {other:?}"),
    }
    let outside = curve(2., 5., vec![[0., 5., 0.3], [5., 5., 1.], [10., 5., 1.]]);
    assert!(
        matches!(fit_network_guides(&input,&[seam()],&[a_spec(&outside)],&[[0.,0.,1.],[0.,0.,-1.]],GuideOptions::default()),
      Err(NetworkGuideFitError::Guide(GuideFitError::Conflict{guide_b:None,max_gap_mm,..}))if (max_gap_mm-0.3).abs()<1e-8)
    );
    assert_eq!(input, surfaces());
}

#[test]
fn compatible_rational_network_keeps_exterior_g1_jets_and_shared_c2() {
    // Fixed rational denominator varies only along V; reversed seam
    // supports have the same symmetric weights. The target height uses
    // only the middle V control row, retaining both exterior first jets.
    let row_weights = [1., 0.9, 0.8, 0.9, 1.];
    let mut input = Vec::new();
    for patch in 0..2 {
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for (j, &w) in row_weights.iter().enumerate() {
            for i in 0..4 {
                poles.push([
                    10. * patch as f64 + 10. * i as f64 / 3.,
                    if patch == 0 {
                        2.5 * j as f64
                    } else {
                        10. - 2.5 * j as f64
                    },
                    0.,
                ]);
                weights.push(w);
            }
        }
        input.push(
            Surface::new(
                if patch == 0 {
                    bezier(3, -2., 2.)
                } else {
                    bezier(3, 4., 8.)
                },
                if patch == 0 {
                    bezier(4, 10., 30.)
                } else {
                    bezier(4, -3., 3.)
                },
                poles,
                weights,
            )
            .unwrap(),
        );
    }
    let a = curve(2., 5., vec![[0., 5., 0.], [5., 5., 1.], [10., 5., 1.]]);
    let b = curve(-1., 3., vec![[10., 5., 1.], [15., 5., 1.], [20., 5., 0.]]);
    // W(0.5)=0.875, middle basis 0.375, middle weight0.8.
    // At x=5 the cross-guide needs z=0.75 => middle pole z=2.1875.
    let c = IsoCurve::new(
        bezier(4, 6., 9.),
        vec![
            [5., 0., 0.],
            [5., 2.5, 0.],
            [5., 5., 2.1875],
            [5., 7.5, 0.],
            [5., 10., 0.],
        ],
        row_weights.to_vec(),
    )
    .unwrap();
    let v = NetworkSurfaceGuide {
        patch: 0,
        guide: SurfaceGuide {
            curve: &c,
            direction: Direction::V,
            fixed: 0.,
            span: [10., 30.],
            reverse: false,
        },
    };
    let result = fit_network_guides(
        &input,
        &[seam()],
        &[a_spec(&a), b_spec(&b), v],
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions {
            protected_continuity: [0, 0, 1, 1],
            ..GuideOptions::default()
        },
    )
    .unwrap();
    assert!(result
        .guides
        .iter()
        .all(|r| r.report.max_distance_bound_mm < 1e-8));
    assert!(result.max_outer_jet_gap < 1e-8);
    assert!(result.seams[0].max_shape_operator_gap.unwrap() < 1e-7);
    for (i, s) in result.patches.iter().enumerate() {
        let before = &input[i];
        let [lo, hi] = before.axes().0.domain();
        for j in 0..=16 {
            let u = lo + (hi - lo) * j as f64 / 16.;
            for v in before.axes().1.domain() {
                let a = before.jet_ordered(u, v, 1).unwrap();
                let b = s.surface.jet_ordered(u, v, 1).unwrap();
                assert!(gap(a[0][0], b[0][0]) < 1e-8 && gap(a[0][1], b[0][1]) < 1e-8);
            }
        }
    }
    println!(
        "NETWORK-RATIONAL exterior_jet={:.12e} whole_bound_mm={:.12e} seam_shape={:.12e}",
        result.max_outer_jet_gap,
        result
            .guides
            .iter()
            .map(|r| r.report.max_distance_bound_mm)
            .fold(0., f64::max),
        result.seams[0].max_shape_operator_gap.unwrap()
    );
}
