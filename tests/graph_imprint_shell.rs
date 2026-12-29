use witness_x::{
    graph_lens::{
        sew_closed_imprint_component, ClosedImprintDocument, ClosedImprintEdit,
        ClosedImprintRecipe, EmbeddedImprintShell, GraphCircleFootprint, GraphEllipseSpec,
        GraphTwoCircleSpec, ImprintEdgeRole, ImprintRegionRole, ImprintShellError,
    },
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_trim_shell, NativeSewError},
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
fn selected(d: &ClosedImprintDocument, i: usize) -> Vec<u64> {
    d.current()
        .regions
        .values()
        .filter(|r| r.role == ImprintRegionRole::Inside(i))
        .map(|r| r.id)
        .collect()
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
fn verify(d: &ClosedImprintDocument, s: &EmbeddedImprintShell) -> (usize, f64) {
    let shell = s.shell();
    assert!(s.enclosure_verified());
    assert!(!shell.enclosure_verified()); // abstract topology alone is not enclosure
    assert!(!d.current().is_closed_manifold_solid());
    assert_eq!(
        (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            shell.euler_characteristic(),
            shell.genus()
        ),
        (2, 8, 8, 2, 0)
    );
    assert_eq!(s.revision(), d.selected());
    let mut gap = 0.0_f64;
    let mut count = 0;
    for f in shell.faces() {
        let src = s
            .sources()
            .iter()
            .find(|src| src.shell_face_id == f.id)
            .unwrap();
        assert_eq!(
            src.original_face_id,
            d.current().original_face_ids[src.source_side]
        );
        assert_eq!(f.region.surface(), &d.original_surfaces()[src.source_side]);
        assert_eq!(f.region, d.current().regions[&f.id].geometry);
        let lower = match d.current().recipe {
            ClosedImprintRecipe::MulticellEllipse { spec, .. } => {
                usize::from(spec.height_scale_mm < 0.)
            }
            ClosedImprintRecipe::TwoCircles { spec, .. } => {
                usize::from(spec.height_factor_per_mm3 < 0.)
            }
            ClosedImprintRecipe::Clear => panic!("no closed shell from clear"),
        };
        assert_eq!(f.reversed, src.source_side == lower);
        for (j, arc) in f.arcs.iter().enumerate() {
            let e = &d.current().edges[&arc.edge_id];
            assert_eq!(
                e.role,
                ImprintEdgeRole::PairedLoop {
                    loop_index: s.loop_index(),
                    segment: j
                }
            );
            assert_eq!(arc.vertices, e.vertices);
            assert_eq!(
                f.region.loops()[0][j],
                *e.pcurves[src.source_side].as_ref().unwrap()
            );
        }
    }
    for e in shell.edges() {
        assert_eq!(
            e.uses[0].vertices,
            [e.uses[1].vertices[1], e.uses[1].vertices[0]]
        );
        let eval = |side: usize, t: f64| {
            let u = e.uses[side];
            let f = shell.faces().iter().find(|f| f.id == u.face_id).unwrap();
            let c = &f.region.loops()[0][u.arc_index];
            let [l, h] = c.axis().domain();
            let uv = c.jet(l + (h - l) * t).unwrap()[0];
            f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
        };
        for i in 0..23 {
            let t = (i as f64 + 0.37) / 23.;
            let p = eval(0, t);
            let q = eval(1, t);
            let d = p
                .into_iter()
                .zip(q)
                .fold(0.0_f64, |m, (x, y)| m.hypot(x - y));
            assert!(d <= e.evidence.lift_gap_bound_mm);
            gap = gap.max(d);
            count += 1;
        }
    }
    let mut wrong = shell.faces().to_vec();
    wrong[0].reversed = false;
    wrong[1].reversed = false;
    assert!(matches!(
        sew_closed_native_trim_shell(&wrong, 1e-5),
        Err(NativeSewError::Orientation { .. })
    ));
    (count, gap)
}
#[test]
fn actual_multicell_curved_lens_sewing_preserves_original_pair_ids_and_volume() {
    let (a, b) = multicell_pair(false, None, 0.);
    let original = [a, b];
    let mut d = ClosedImprintDocument::new(original.clone(), [601, 702]).unwrap();
    let spec = ellipse();
    publish(
        &mut d,
        ClosedImprintRecipe::MulticellEllipse {
            spec,
            tolerance_mm: 1e-6,
        },
    );
    let ids = selected(&d, 0);
    let c = sew_closed_imprint_component(&d, d.selected(), d.current(), &ids).unwrap();
    let (count, gap) = verify(&d, &c);
    assert_eq!(count, 184);
    let analytic = std::f64::consts::PI * spec.height_scale_mm * spec.radii[0] * spec.radii[1] / 2.;
    let bounds = c.volume_bounds_mm3();
    assert!(bounds[0] <= analytic && analytic <= bounds[1]);
    let mut max_height_residual = 0.0_f64;
    for i in 0..9 {
        for j in 0..9 {
            let x = -6. + 1.5 * i as f64;
            let y = -6. + 1.5 * j as f64;
            let za = original[0].jet_ordered(x, y, 0).unwrap()[0][0][2];
            let zb = original[1]
                .jet_ordered(100. + 0.5 * x, -10. + 0.25 * y, 0)
                .unwrap()[0][0][2];
            let expected = spec.height_scale_mm * (1. - x * x / 225. - y * y / 225.);
            assert!(zb > za);
            max_height_residual = max_height_residual.max((zb - za - expected).abs());
        }
    }
    assert!(max_height_residual < 1e-10);
    assert_eq!(d.original_surfaces(), &original);
    println!("IMPRINT SHELL multicell seam {count} gap {gap:e} volume {bounds:?} independent thickness gap {max_height_residual:e}");
    // Refusals use actual published correspondence and current selected IDs.
    assert!(matches!(
        sew_closed_imprint_component(&d, d.selected(), d.current(), &ids[..1]),
        Err(ImprintShellError::OpenBoundary)
    ));
    assert!(matches!(
        sew_closed_imprint_component(&d, d.selected(), d.current(), &[ids[0], ids[0]]),
        Err(ImprintShellError::DuplicateRegion)
    ));
    let mut tamper = d.current().clone();
    let e = tamper
        .edges
        .values_mut()
        .find(|e| matches!(e.role, ImprintEdgeRole::PairedLoop { .. }))
        .unwrap();
    e.vertices.reverse();
    assert!(matches!(
        sew_closed_imprint_component(&d, d.selected(), &tamper, &ids),
        Err(ImprintShellError::ReplayMismatch)
    ));
    let old = d.selected();
    d.undo().unwrap();
    assert!(matches!(
        sew_closed_imprint_component(&d, old, d.current(), &ids),
        Err(ImprintShellError::StaleSelection)
    ));
}
#[test]
fn two_disconnected_curved_shells_sew_separately_without_false_manifold() {
    let (a, b) = two_circle_pair(8., 0.);
    let original = [a, b];
    let mut d = ClosedImprintDocument::new(original.clone(), [10, 20]).unwrap();
    let spec = specification(8.);
    publish(
        &mut d,
        ClosedImprintRecipe::TwoCircles {
            spec,
            tolerance_mm: 1e-5,
        },
    );
    let ids = [selected(&d, 0), selected(&d, 1)];
    let mut vertices = [
        std::collections::BTreeSet::new(),
        std::collections::BTreeSet::new(),
    ];
    let mut count = 0;
    let mut gap = 0.0_f64;
    for i in 0..2 {
        let s = sew_closed_imprint_component(&d, d.selected(), d.current(), &ids[i]).unwrap();
        let (n, g) = verify(&d, &s);
        count += n;
        gap = gap.max(g);
        let r = spec.circles[i].radius_mm;
        let other = spec.circles[1 - i].radius_mm;
        let analytic = spec.height_factor_per_mm3.abs()
            * std::f64::consts::PI
            * (r.powi(6) / 6. + (16.0_f64.powi(2) - other.powi(2)) * r.powi(4) / 2.);
        let bounds = s.volume_bounds_mm3();
        assert!(bounds[0] <= analytic && analytic <= bounds[1]);
        for e in s.shell().edges() {
            vertices[i].extend(e.uses[0].vertices);
        }
        println!("IMPRINT SHELL circle {i} native certified volume {bounds:?}");
    }
    assert!(vertices[0].is_disjoint(&vertices[1]));
    assert_eq!(count, 368);
    assert!(matches!(
        sew_closed_imprint_component(&d, d.selected(), d.current(), &[ids[0][0], ids[1][1]]),
        Err(ImprintShellError::NonSingleComponent)
    ));
    let all = ids.concat();
    assert!(matches!(
        sew_closed_imprint_component(&d, d.selected(), d.current(), &all),
        Err(ImprintShellError::NonSingleComponent)
    ));
    let outside = d
        .current()
        .regions
        .values()
        .filter(|r| r.role == ImprintRegionRole::Outside)
        .map(|r| r.id)
        .collect::<Vec<_>>();
    assert!(matches!(
        sew_closed_imprint_component(&d, d.selected(), d.current(), &outside),
        Err(ImprintShellError::OpenBoundary)
    ));
    let all_regions = d.current().regions.keys().copied().collect::<Vec<_>>();
    assert!(sew_closed_imprint_component(&d, d.selected(), d.current(), &all_regions).is_err());
    assert_eq!(d.original_surfaces(), &original);
    let mut max_height_residual = 0.0_f64;
    for circle in spec.circles {
        for i in 0..5 {
            for j in 0..5 {
                let x = circle.center[0] - 1. + 0.5 * i as f64;
                let y = circle.center[1] - 1. + 0.5 * j as f64;
                let za = original[0].jet_ordered(x, y, 0).unwrap()[0][0][2];
                let zb = original[1]
                    .jet_ordered(28. + 0.5 * x, -4. + 0.25 * y, 0)
                    .unwrap()[0][0][2];
                let f = |c: GraphCircleFootprint| {
                    (x - c.center[0]).powi(2) + (y - c.center[1]).powi(2) - c.radius_mm.powi(2)
                };
                let thickness =
                    -spec.height_factor_per_mm3 * f(spec.circles[0]) * f(spec.circles[1]);
                assert!(zb > za);
                max_height_residual = max_height_residual.max((zb - za - thickness).abs());
            }
        }
    }
    assert!(max_height_residual < 1e-10);
    println!("IMPRINT SHELL two disjoint components original seams {count} gap {gap:e}; independent thickness gap {max_height_residual:e}");
}

#[test]
fn swapped_original_pair_with_negative_height_has_correct_outward_shell_orientation() {
    let (a, b) = multicell_pair(false, None, 0.);
    let original = [b, a];
    let mut d = ClosedImprintDocument::new(original.clone(), [702, 601]).unwrap();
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
    let mut ids = selected(&d, 0);
    ids.reverse();
    let shell = sew_closed_imprint_component(&d, d.selected(), d.current(), &ids).unwrap();
    let (count, gap) = verify(&d, &shell);
    assert_eq!(count, 184);
    let expected =
        spec.height_scale_mm.abs() * std::f64::consts::PI * spec.radii[0] * spec.radii[1] / 2.;
    let bounds = shell.volume_bounds_mm3();
    assert!(bounds[0] <= expected && expected <= bounds[1]);
    assert_eq!(d.original_surfaces(), &original);
    println!(
        "IMPRINT SHELL swapped negative scale original seam {count} gap {gap:e} volume {bounds:?}"
    );
}
