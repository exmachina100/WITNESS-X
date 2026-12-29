use witness_x::{
    graph_lens::{
        build_graph_slab, EllipseSolidDocument, EllipseSolidEdit, EllipseSolidEditError,
        GraphEllipseSpec, GraphLensBooleanOp,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
    step::StepFile,
};
fn pair(axes: [usize; 3], spec: GraphEllipseSpec, swapped: bool) -> (Surface, Surface) {
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [-2., 0., 2.];
    let xx = [4., -4., 4.];
    let qx = [
        (-2. - spec.center[0]) / spec.radii[0],
        (2. - spec.center[0]) / spec.radii[0],
    ];
    let qy = [
        (-2. - spec.center[1]) / spec.radii[1],
        (2. - spec.center[1]) / spec.radii[1],
    ];
    let qxx = [qx[0] * qx[0], qx[0] * qx[1], qx[1] * qx[1]];
    let qyy = [qy[0] * qy[0], qy[0] * qy[1], qy[1] * qy[1]];
    let make = |b: bool| {
        Surface::new(
            axis.clone(),
            axis.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = xx[i] / 8. + xx[j] / 8. + x[i] * x[j] / 16.;
                        if b {
                            p[axes[2]] -= spec.height_scale_mm * (qxx[i] + qyy[j] - 1.);
                        }
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let a = make(false);
    let b = if swapped {
        reparameterize(
            &make(true),
            &UvAffineMap::new([[0., 1.]; 2], [[2., 6.], [-4., 4.]], true, [true, false]).unwrap(),
        )
        .unwrap()
    } else {
        make(true)
    };
    (a, b)
}
fn solids(
    axes: [usize; 3],
    reverse: bool,
    sign: f64,
) -> (
    witness_x::graph_lens::EmbeddedGraphSlab,
    witness_x::graph_lens::EmbeddedGraphSlab,
    GraphEllipseSpec,
) {
    let spec = GraphEllipseSpec {
        center: [0., 0.],
        radii: [1., 0.5],
        height_scale_mm: sign * 0.125,
    };
    let (mut a, mut b) = pair(axes, spec, false);
    if reverse {
        let map =
            UvAffineMap::new([[0., 1.]; 2], [[2., 6.], [-4., 4.]], false, [true, false]).unwrap();
        a = reparameterize(&a, &map).unwrap();
        b = reparameterize(&b, &map).unwrap();
    }
    let mut poles = a.poles().to_vec();
    for p in &mut poles {
        p[axes[2]] = -8.;
    }
    let low = Surface::new(a.axes().0.clone(), a.axes().1.clone(), poles, vec![1.; 9]).unwrap();
    (
        build_graph_slab(&low, &a, axes, 1e-8).unwrap(),
        build_graph_slab(&low, &b, axes, 1e-8).unwrap(),
        spec,
    )
}
#[test]
fn actual_annular_height_and_boolean_revision_exchange() {
    let (a, b, spec) = solids([0, 1, 2], false, 1.);
    let mut doc = EllipseSolidDocument::new(
        [a.clone(), b.clone()],
        [1001, 1002],
        spec,
        GraphLensBooleanOp::Union,
    )
    .unwrap();
    let initial = doc.current().clone();
    let selection = doc.selected();
    let make = |factor, operation| EllipseSolidEdit {
        target: selection,
        height_factor: factor,
        operation,
    };
    let preview = doc.preview(make(2., GraphLensBooleanOp::Union)).unwrap();
    let stale = doc
        .preview(make(0.5, GraphLensBooleanOp::Intersection))
        .unwrap();
    let c = preview.candidate().clone();
    assert_ne!(c.solid(), initial.solid());
    assert_eq!(c.sources().iter().filter(|s| s.derived).count(), 1);
    assert_eq!(c.imported().solid, *c.solid());
    assert_eq!(
        (
            c.imported().faces.len(),
            c.imported().edges.len(),
            c.imported().vertices.len(),
            c.imported().pcurves.len()
        ),
        (7, 16, 12, 32)
    );
    let base_volume = 16. * (8. + 1. / 3.);
    let half_lens =
        std::f64::consts::PI * spec.radii[0] * spec.radii[1] * spec.height_scale_mm / 2.;
    let expected = base_volume + 2. * half_lens;
    // Valid dyadic factor, but actual edited tool crosses the immutable lower support.
    assert!(matches!(
        doc.preview(make(16., GraphLensBooleanOp::Union)),
        Err(EllipseSolidEditError::Slab(_))
    ));
    let bounds = c.solid().volume_bounds_mm3();
    assert!(
        bounds[0] <= expected && expected <= bounds[1],
        "{bounds:?} {expected}"
    );
    let bytes = c.exchange().exchange.text.clone();
    let tamper = bytes.replacen("MANIFOLD_SOLID_BREP", "OPEN_SHELL", 1);
    let p = doc.preview(make(2., GraphLensBooleanOp::Union)).unwrap();
    assert!(doc.commit(p, &tamper).is_err());
    // Actual rational XYZ edge perturbation below generic shell tolerance
    // still refuses during exact-native exchange recertification.
    let f = StepFile::parse(&bytes).unwrap();
    let line = |id: u64| {
        bytes
            .lines()
            .find(|l| l.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let edge = f.edge(c.exchange().exchange.edges[&30]).unwrap();
    let geom = line(edge.curve_id())
        .split_once('=')
        .unwrap()
        .1
        .split_once('#')
        .unwrap()
        .1
        .split(',')
        .next()
        .unwrap()
        .parse::<u64>()
        .unwrap();
    assert_eq!(f.curve(geom).unwrap().axis().degree(), 8);
    let ctrl = line(geom)
        .split_once("(#")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let point = ctrl
        .split(',')
        .nth(2)
        .unwrap()
        .trim_start_matches('#')
        .parse::<u64>()
        .unwrap();
    let line = line(point);
    let xyz = line
        .split_once("('',(")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let mut vals = xyz.split(',').map(str::to_owned).collect::<Vec<_>>();
    vals[2] = format!("{:.17E}", vals[2].parse::<f64>().unwrap() + 2e-10);
    let damaged = bytes.replace(line, &line.replace(xyz, &vals.join(",")));
    assert!(StepFile::parse(&damaged)
        .unwrap()
        .topological_shell(c.exchange().exchange.shell_id)
        .is_ok());
    let p = doc.preview(make(2., GraphLensBooleanOp::Union)).unwrap();
    assert!(matches!(
        doc.commit(p, &damaged),
        Err(EllipseSolidEditError::Exchange(_))
    ));
    assert_eq!(doc.selected(), selection);
    assert_eq!(*doc.current(), initial);
    assert!(doc.commit(preview, &bytes).unwrap());
    assert_eq!(doc.selected().revision(), 1);
    assert_eq!(*doc.current(), c);
    assert_eq!(doc.original(), &[a, b]);
    assert_eq!(
        doc.commit(stale, &bytes),
        Err(EllipseSolidEditError::StaleProposal)
    );
    assert!(matches!(
        doc.preview(make(1., GraphLensBooleanOp::Union)),
        Err(EllipseSolidEditError::StaleReference)
    ));
    let p = doc
        .preview(EllipseSolidEdit {
            target: doc.selected(),
            operation: GraphLensBooleanOp::Intersection,
            height_factor: 0.5,
        })
        .unwrap();
    let after = p.candidate().clone();
    let bytes = after.exchange().exchange.text.clone();
    assert!(doc.commit(p, &bytes).unwrap());
    assert_eq!(doc.selected().revision(), 2);
    assert_eq!(after.sources().iter().filter(|s| s.derived).count(), 5);
    let analytic = base_volume + 0.5 * spec.height_scale_mm * 16. * (1. - 4. / 3. - 16. / 3.)
        - 0.5 * half_lens;
    let v = after.solid().volume_bounds_mm3();
    assert!(v[0] <= analytic && analytic <= v[1]);
    // Independently evaluate the analytic world graph at off-grid points
    // of each actual output top support, and exact rational seam lifts.
    let mut max_gap = 0.0_f64;
    let mut count = 0;
    for state in [&c, &after] {
        let f = StepFile::parse(&state.exchange().exchange.text).unwrap();
        for src in state.sources().iter().filter(|s| s.original_face == 2) {
            let surface = f.nurbs_face(src.step_face).unwrap();
            for i in 0..7 {
                for j in 0..7 {
                    let u = (i as f64 + 0.31) / 7.;
                    let v = (j as f64 + 0.61) / 7.;
                    let [x, y, z] = surface.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                    let base = x * x / 8. + y * y / 8. + x * y / 16.;
                    let expected = if src.original_body == 1002 {
                        base - state.height_factor()
                            * spec.height_scale_mm
                            * (x * x + 4. * y * y - 1.)
                    } else {
                        base
                    };
                    max_gap = max_gap.max((z - expected).abs());
                    count += 1;
                }
            }
        }
        for (&(face, edge), &pcid) in &state.imported().pcurves {
            if !(30..=33).contains(&edge) {
                continue;
            }
            assert!([2, 7].contains(&face));
            let eid = state.imported().edges[&edge];
            let edge = f.edge(eid).unwrap();
            let pc = f.nurbs_pcurve(pcid, eid).unwrap();
            for i in 0..11 {
                let t = (i as f64 + 0.43) / 11.;
                let p = pc.jet(t, 0).unwrap()[0];
                let q = edge.jet(t, 0).unwrap()[0];
                max_gap = max_gap.max(
                    p.into_iter()
                        .zip(q)
                        .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                );
                count += 1;
            }
        }
    }
    assert!(max_gap < 1e-12);
    println!("ELLIPSE EDIT actual original/world and rational seam stations {count}; max gap {max_gap:e} mm");
    doc.undo().unwrap();
    assert_eq!(*doc.current(), c);
    doc.undo().unwrap();
    assert_eq!(*doc.current(), initial);
    doc.redo().unwrap();
    assert_eq!(*doc.current(), c);
    doc.redo().unwrap();
    assert_eq!(*doc.current(), after);
    assert_eq!(doc.selected().revision(), 6);
    let p = doc
        .preview(EllipseSolidEdit {
            target: doc.selected(),
            operation: GraphLensBooleanOp::Intersection,
            height_factor: 0.5,
        })
        .unwrap();
    assert!(!doc.commit(p, &bytes).unwrap());
    assert_eq!(doc.selected().revision(), 6);
    // Independent original conic centre and outside point classification.
    use witness_x::graph_lens::GraphLensPointLocation::*;
    assert_eq!(
        after.solid().classify_point([0., 0., 0.025], 1e-8).unwrap(),
        Outside
    );
    assert_eq!(
        after
            .solid()
            .classify_point([0., 0., -0.025], 1e-8)
            .unwrap(),
        Inside
    );
    let r = StepFile::parse(&bytes)
        .unwrap()
        .graph_ellipse_slab_boolean_solid(
            after.exchange().exchange.solid_id,
            [0, 1, 2],
            GraphLensBooleanOp::Intersection,
            after.exchange().spec,
        )
        .unwrap();
    assert_eq!(r.solid, *after.solid());
    println!(
        "ELLIPSE EDIT actual union edited volume {:?}; intersection volume {:?}; revision {}",
        bounds,
        after.solid().volume_bounds_mm3(),
        doc.selected().revision()
    );
}
#[test]
fn unsupported_and_foreign_edits_leave_revision_and_history_untouched() {
    let (a, b, spec) = solids([1, 0, 2], true, -1.);
    let mut doc = EllipseSolidDocument::new(
        [a.clone(), b.clone()],
        [10, 20],
        spec,
        GraphLensBooleanOp::Intersection,
    )
    .unwrap();
    let other = EllipseSolidDocument::new([a, b], [10, 20], spec, GraphLensBooleanOp::Intersection)
        .unwrap();
    let initial = doc.current().clone();
    let target = doc.selected();
    for factor in [0., -1., 1.1, f64::NAN, 32.] {
        assert!(matches!(
            doc.preview(EllipseSolidEdit {
                target,
                height_factor: factor,
                operation: GraphLensBooleanOp::Union
            }),
            Err(EllipseSolidEditError::InvalidInput)
        ));
    }
    assert!(doc
        .preview(EllipseSolidEdit {
            target,
            height_factor: 1.,
            operation: GraphLensBooleanOp::Difference
        })
        .is_err());
    let foreign = other
        .preview(EllipseSolidEdit {
            target: other.selected(),
            height_factor: 1.,
            operation: GraphLensBooleanOp::Union,
        })
        .unwrap();
    let artifact = foreign.candidate().exchange().exchange.text.clone();
    assert_eq!(
        doc.commit(foreign, &artifact),
        Err(EllipseSolidEditError::StaleProposal)
    );
    assert_eq!(doc.selected(), target);
    assert_eq!(*doc.current(), initial);
    assert_eq!(doc.undo(), Err(EllipseSolidEditError::NoUndo));
    assert_eq!(doc.redo(), Err(EllipseSolidEditError::NoRedo));
    let p = doc
        .preview(EllipseSolidEdit {
            target,
            height_factor: 2.,
            operation: GraphLensBooleanOp::Union,
        })
        .unwrap();
    let artifact = p.candidate().exchange().exchange.text.clone();
    // A syntactically valid but noncanonical exchange is refused.
    let p2 = doc
        .preview(EllipseSolidEdit {
            target,
            height_factor: 2.,
            operation: GraphLensBooleanOp::Union,
        })
        .unwrap();
    assert_eq!(
        doc.commit(p2, &format!("{}\n", artifact)),
        Err(EllipseSolidEditError::ReplayMismatch)
    );
    assert_eq!(*doc.current(), initial);
    assert!(doc.commit(p, &artifact).unwrap());
    doc.undo().unwrap();
    let p = doc
        .preview(EllipseSolidEdit {
            target: doc.selected(),
            height_factor: 0.5,
            operation: GraphLensBooleanOp::Union,
        })
        .unwrap();
    let artifact = p.candidate().exchange().exchange.text.clone();
    assert!(doc.commit(p, &artifact).unwrap());
    assert_eq!(doc.redo(), Err(EllipseSolidEditError::NoRedo));
}
