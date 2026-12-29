use witness_x::{
    graph_lens::{
        ClosedImprintDocument, ClosedImprintEdit, ClosedImprintError, ClosedImprintGraph,
        ClosedImprintRecipe, GraphCircleFootprint, GraphEllipseSpec, GraphTwoCircleSpec,
        ImprintEdgeRole, ImprintRegionRole,
    },
    nurbs::{Axis, Surface},
    trim::{TrimLocation, UvCurve},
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
fn verify(g: &ClosedImprintGraph, source: &[Surface; 2], loops: usize) -> (usize, f64) {
    assert!(!g.is_closed_manifold_solid());
    assert_eq!(g.regions.len(), 2 + 2 * loops);
    assert_eq!(g.paired_edge_count(), 8 * loops);
    assert_eq!(g.edges.len(), 8 + 8 * loops);
    assert_eq!(g.vertices.len(), 8 + 8 * loops);
    let mut count = 0;
    let mut max_gap = 0.0_f64;
    for edge in g.edges.values() {
        if let ImprintEdgeRole::PairedLoop {
            loop_index,
            segment,
        } = edge.role
        {
            assert_eq!(edge.uses.len(), 4);
            let a = edge.pcurves[0].as_ref().unwrap();
            let b = edge.pcurves[1].as_ref().unwrap();
            assert_ne!(a.poles(), b.poles());
            assert!(a.weights().iter().any(|w| *w < 1.));
            for u in &edge.uses {
                let r = &g.regions[&u.region_id];
                assert_eq!(r.geometry.surface(), &source[r.source_side]);
                assert_eq!(r.original_face_id, g.original_face_ids[r.source_side]);
                assert_eq!(
                    &r.geometry.loops()[u.ring][u.arc],
                    edge.pcurves[r.source_side].as_ref().unwrap()
                );
                assert_eq!(u.arc, segment);
                assert_eq!(u.hole_sense, r.role == ImprintRegionRole::Outside);
                if let ImprintRegionRole::Inside(i) = r.role {
                    assert_eq!(i, loop_index);
                }
            }
            for i in 0..19 {
                let [l, h] = a.axis().domain();
                let t = l + (h - l) * (i as f64 + 0.43) / 19.;
                let p = a.jet(t).unwrap()[0];
                let q = b.jet(t).unwrap()[0];
                let x = source[0].jet_ordered(p[0], p[1], 0).unwrap()[0][0];
                let y = source[1].jet_ordered(q[0], q[1], 0).unwrap()[0][0];
                let gap = x
                    .into_iter()
                    .zip(y)
                    .fold(0.0_f64, |m, (a, b)| m.hypot(a - b));
                assert!(gap <= edge.evidence.unwrap().lift_gap_bound_mm);
                if let Some(cells) = edge.cells {
                    assert!(p
                        .into_iter()
                        .chain(q)
                        .zip(cells)
                        .all(|(x, c)| c[0] - 1e-10 <= x && x <= c[1] + 1e-10));
                }
                max_gap = max_gap.max(gap);
                count += 1;
            }
        } else {
            assert_eq!(edge.uses.len(), 1);
        }
    }
    (count, max_gap)
}
fn paired_ids(g: &ClosedImprintGraph) -> Vec<u64> {
    g.edges
        .values()
        .filter(|e| matches!(e.role, ImprintEdgeRole::PairedLoop { .. }))
        .map(|e| e.id)
        .collect()
}
#[test]
fn multicell_native_imprint_atomic_replay_exact_source_and_stable_history() {
    let (a, b) = multicell_pair(false, None, 0.);
    let original = [a, b];
    let mut d = ClosedImprintDocument::new(original.clone(), [519, 820]).unwrap();
    let base = d.current().clone();
    let selection = d.selected();
    let recipe = ClosedImprintRecipe::MulticellEllipse {
        spec: ellipse(),
        tolerance_mm: 1e-6,
    };
    let edit = ClosedImprintEdit {
        target: selection,
        recipe,
    };
    let p = d.preview(edit).unwrap();
    let candidate = p.candidate().clone();
    let (count, gap) = verify(&candidate, &original, 1);
    assert_eq!(count, 152);
    assert_eq!(
        candidate
            .edges
            .values()
            .filter(|e| e.cells.is_some())
            .count(),
        8
    );
    for r in candidate.regions.values() {
        let uv = if r.source_side == 0 {
            [0., 0.]
        } else {
            [100., -10.]
        };
        let inside = r.role == ImprintRegionRole::Inside(0);
        assert_eq!(
            r.geometry.classify(uv).unwrap(),
            if inside {
                TrimLocation::Inside
            } else {
                TrimLocation::Outside
            }
        );
    }
    let stale = d.preview(edit).unwrap();
    let mut tamper = candidate.clone();
    let id = paired_ids(&tamper)[0];
    tamper.edges.get_mut(&id).unwrap().vertices.reverse();
    let p2 = d.preview(edit).unwrap();
    assert_eq!(
        d.commit(p2, &tamper),
        Err(ClosedImprintError::ReplayMismatch)
    );
    // Actual original B pcurve control tamper with unchanged region geometry.
    let mut tamper = candidate.clone();
    let e = tamper.edges.get_mut(&id).unwrap();
    let c = e.pcurves[1].as_ref().unwrap();
    let mut poles = c.poles().to_vec();
    poles[1][0] += 2e-10;
    e.pcurves[1] = Some(UvCurve::new(c.axis().clone(), poles, c.weights().to_vec()).unwrap());
    let p2 = d.preview(edit).unwrap();
    assert_eq!(
        d.commit(p2, &tamper),
        Err(ClosedImprintError::ReplayMismatch)
    );
    assert_eq!(d.selected(), selection);
    assert_eq!(*d.current(), base);
    assert_eq!(d.undo(), Err(ClosedImprintError::NoUndo));
    assert!(d.commit(p, &candidate).unwrap());
    assert_eq!(d.original_surfaces(), &original);
    assert_eq!(
        d.commit(stale, &candidate),
        Err(ClosedImprintError::StaleProposal)
    );
    assert!(matches!(
        d.preview(edit),
        Err(ClosedImprintError::StaleReference)
    ));
    let p = d
        .preview(ClosedImprintEdit {
            target: d.selected(),
            recipe,
        })
        .unwrap();
    assert!(!d.commit(p, &candidate).unwrap());
    assert_eq!(d.selected().revision(), 1);
    d.undo().unwrap();
    assert_eq!(*d.current(), base);
    d.redo().unwrap();
    assert_eq!(*d.current(), candidate);
    let p = d
        .preview(ClosedImprintEdit {
            target: d.selected(),
            recipe: ClosedImprintRecipe::Clear,
        })
        .unwrap();
    assert!(d.commit(p, &base).unwrap());
    assert_eq!(*d.current(), base);
    d.undo().unwrap();
    assert_eq!(*d.current(), candidate);
    d.undo().unwrap();
    assert_eq!(*d.current(), base);
    let p = d
        .preview(ClosedImprintEdit {
            target: d.selected(),
            recipe,
        })
        .unwrap();
    let again = p.candidate().clone();
    assert!(paired_ids(&again)
        .iter()
        .all(|id| *id > *paired_ids(&candidate).last().unwrap()));
    assert!(d.commit(p, &again).unwrap());
    assert_eq!(d.redo(), Err(ClosedImprintError::NoRedo));
    for (id, e) in base.edges {
        assert_eq!(again.edges[&id], e);
    }
    println!(
        "CLOSED IMPRINT multicell original stations {count}, gap {gap:e} mm, revision {}",
        d.selected().revision()
    );
}
#[test]
fn two_disconnected_imprint_loops_keep_distinct_ids_and_no_false_solid() {
    let (a, b) = two_circle_pair(8., 0.);
    let original = [a, b];
    let mut d = ClosedImprintDocument::new(original.clone(), [1, 2]).unwrap();
    let other = ClosedImprintDocument::new(original.clone(), [1, 2]).unwrap();
    let recipe = ClosedImprintRecipe::TwoCircles {
        spec: specification(8.),
        tolerance_mm: 1e-5,
    };
    let p = d
        .preview(ClosedImprintEdit {
            target: d.selected(),
            recipe,
        })
        .unwrap();
    let c = p.candidate().clone();
    let (count, gap) = verify(&c, &original, 2);
    assert_eq!(count, 304);
    let mut groups = [
        std::collections::BTreeSet::new(),
        std::collections::BTreeSet::new(),
    ];
    for e in c.edges.values() {
        if let ImprintEdgeRole::PairedLoop { loop_index, .. } = e.role {
            groups[loop_index].extend(e.vertices);
        }
    }
    assert_eq!([groups[0].len(), groups[1].len()], [8, 8]);
    assert!(groups[0].is_disjoint(&groups[1]));
    for r in c.regions.values() {
        for (world, inside) in [([-8., 0.], Some(0)), ([8., 0.], Some(1)), ([0., 0.], None)] {
            let uv = if r.source_side == 0 {
                world
            } else {
                [28. + 0.5 * world[0], -4. + 0.25 * world[1]]
            };
            let expected = match r.role {
                ImprintRegionRole::Outside => inside.is_none(),
                ImprintRegionRole::Inside(i) => inside == Some(i),
            };
            assert_eq!(
                r.geometry.classify(uv).unwrap(),
                if expected {
                    TrimLocation::Inside
                } else {
                    TrimLocation::Outside
                }
            );
        }
    }
    let foreign = other
        .preview(ClosedImprintEdit {
            target: other.selected(),
            recipe,
        })
        .unwrap();
    assert_eq!(
        d.commit(foreign, &c),
        Err(ClosedImprintError::StaleProposal)
    );
    let mut bad = specification(8.);
    bad.circles[0].center[0] = 0.;
    assert!(d
        .preview(ClosedImprintEdit {
            target: d.selected(),
            recipe: ClosedImprintRecipe::TwoCircles {
                spec: bad,
                tolerance_mm: 1e-5
            }
        })
        .is_err());
    assert_eq!(d.selected().revision(), 0);
    assert!(d.commit(p, &c).unwrap());
    assert_eq!(d.original_surfaces(), &original);
    println!("CLOSED IMPRINT two-loop original stations {count}, gap {gap:e} mm, paired vertex groups 8+8");
}
