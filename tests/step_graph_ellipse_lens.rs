use witness_x::{
    graph_lens::{
        build_ellipse_graph_lens, build_graph_slab, graph_slab_ellipse_difference, GraphEllipseSpec,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
    step::{export_graph_ellipse_lens, StepFile},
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
#[test]
fn actual_native_rational_lens_step_roundtrip() {
    for (axes, swapped) in [([0, 1, 2], false), ([1, 0, 2], true)] {
        let spec = GraphEllipseSpec {
            center: [0., 0.],
            radii: [1., 0.5],
            height_scale_mm: 0.125,
        };
        let (a, b) = pair(axes, spec, swapped);
        let lens = build_ellipse_graph_lens(&a, &b, [101, 202], axes, spec, 1e-6).unwrap();
        let x = export_graph_ellipse_lens(&lens, spec).unwrap();
        assert_eq!(x.source_faces[0].face_id, 101);
        assert_eq!(x.source_faces[1].face_id, 202);
        let f = StepFile::parse(&x.exchange.text).unwrap();
        let r = f
            .graph_ellipse_lens_solid(x.exchange.solid_id, axes, spec)
            .unwrap();
        assert_eq!(r.solid.volume_bounds_mm3(), lens.volume_bounds_mm3());
        assert_eq!(
            (
                r.faces.len(),
                r.edges.len(),
                r.vertices.len(),
                r.pcurves.len()
            ),
            (2, 4, 4, 8)
        );
        assert!(r.solid.enclosure_verified());
        let shell = f.topological_shell(x.exchange.shell_id).unwrap();
        assert_eq!((shell.euler_characteristic(), shell.genus()), (2, 0));
        assert_eq!(shell.faces().len(), 2);
        let mut seam = 0.0_f64;
        for f0 in lens.shell().faces() {
            let n = f.nurbs_face(x.exchange.faces[&f0.id]).unwrap();
            assert_eq!(n.surface(), f0.region.surface());
            for (i, arc) in f0.arcs.iter().enumerate() {
                let edge_id = x.exchange.edges[&arc.edge_id];
                let edge = f.edge(edge_id).unwrap();
                let pc = f
                    .nurbs_pcurve(x.exchange.pcurves[&(f0.id, arc.edge_id)], edge_id)
                    .unwrap();
                assert_eq!(pc.curve(), &f0.region.loops()[0][i]);
                assert!(pc.position_bound_mm() < 1e-8);
                for j in 0..31 {
                    let t = (j as f64 + 0.37) / 31.;
                    let p = pc.jet(t, 0).unwrap()[0];
                    let q = edge.jet(t, 0).unwrap()[0];
                    seam = seam.max(
                        p.into_iter()
                            .zip(q)
                            .fold(0.0_f64, |m, (p, q)| m.hypot(p - q)),
                    );
                }
            }
        }
        assert!(seam < 1e-12);
        println!(
            "ELLIPSE STEP: 2/4/4, volume {:?}, seam {seam:e}",
            r.solid.volume_bounds_mm3()
        );
    }
}
#[test]
fn rejects_wrong_conic_and_subtolerance_rational_edge_tamper() {
    let axes = [0, 1, 2];
    let spec = GraphEllipseSpec {
        center: [0., 0.],
        radii: [1., 0.5],
        height_scale_mm: 0.125,
    };
    let (a, b) = pair(axes, spec, false);
    let lens = build_ellipse_graph_lens(&a, &b, [101, 202], axes, spec, 1e-6).unwrap();
    let x = export_graph_ellipse_lens(&lens, spec).unwrap().exchange;
    let file = StepFile::parse(&x.text).unwrap();
    assert!(file
        .graph_ellipse_lens_solid(
            x.solid_id,
            axes,
            GraphEllipseSpec {
                radii: [0.5, 0.5],
                ..spec
            }
        )
        .is_err());
    let line_of = |id: u64| {
        x.text
            .lines()
            .find(|l| l.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let edge = file.edge(x.edges[&10]).unwrap();
    let wrapper = line_of(edge.curve_id());
    let geom = wrapper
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
    let spline = file.curve(geom).unwrap();
    assert_eq!(spline.axis().degree(), 8);
    assert!(spline.weights().iter().any(|&w| w != 1.));
    let controls = line_of(geom)
        .split_once("(#")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let point = controls
        .split(',')
        .nth(2)
        .unwrap()
        .trim_start_matches('#')
        .parse::<u64>()
        .unwrap();
    let line = line_of(point);
    let xyz = line
        .split_once("('',(")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let mut coords = xyz.split(',').map(str::to_owned).collect::<Vec<_>>();
    let v = coords[2].parse::<f64>().unwrap() + 2e-10;
    coords[2] = format!("{v:.17E}");
    let damaged =
        StepFile::parse(&x.text.replace(line, &line.replace(xyz, &coords.join(",")))).unwrap();
    assert!(damaged.topological_shell(x.shell_id).is_ok());
    assert!(damaged
        .graph_ellipse_lens_solid(x.solid_id, axes, spec)
        .is_err());
    let f = line_of(x.faces[&1]);
    let flipped = if f.ends_with(".T.);") {
        f.replace(".T.);", ".F.);")
    } else {
        f.replace(".F.);", ".T.);")
    };
    let damaged = StepFile::parse(&x.text.replace(f, &flipped)).unwrap();
    assert!(damaged
        .graph_ellipse_lens_solid(x.solid_id, axes, spec)
        .is_err());
}

#[test]
fn actual_regularized_curved_slab_difference_roundtrip() {
    let axes = [0, 1, 2];
    let spec = GraphEllipseSpec {
        center: [0., 0.],
        radii: [1., 0.5],
        height_scale_mm: -0.125,
    };
    let (a, b) = pair(axes, spec, false);
    let mut poles = a.poles().to_vec();
    for p in &mut poles {
        p[2] = -8.;
    }
    let lower = Surface::new(a.axes().0.clone(), a.axes().1.clone(), poles, vec![1.; 9]).unwrap();
    let sa = build_graph_slab(&lower, &a, axes, 1e-8).unwrap();
    let sb = build_graph_slab(&lower, &b, axes, 1e-8).unwrap();
    let lens = graph_slab_ellipse_difference(&sa, &sb, spec, 1e-6).unwrap();
    let x = export_graph_ellipse_lens(&lens, spec).unwrap();
    assert_eq!(
        (x.source_faces[0].operand, x.source_faces[1].operand),
        (1, 0)
    );
    assert_eq!(
        (x.source_faces[0].face_id, x.source_faces[1].face_id),
        (2, 2)
    );
    let f = StepFile::parse(&x.exchange.text).unwrap();
    let r = f
        .graph_ellipse_lens_solid(x.exchange.solid_id, axes, spec)
        .unwrap();
    assert_eq!(r.solid.volume_bounds_mm3(), lens.volume_bounds_mm3());
    let [lo, hi] = r.solid.volume_bounds_mm3();
    let exact =
        std::f64::consts::PI * spec.radii[0] * spec.radii[1] * spec.height_scale_mm.abs() / 2.;
    assert!(lo <= exact && exact <= hi && hi - lo < 1e-12);
    assert_eq!(f.nurbs_face(x.step_faces[0]).unwrap().surface(), &b);
    assert_eq!(f.nurbs_face(x.step_faces[1]).unwrap().surface(), &a);
    let shell = f.topological_shell(x.exchange.shell_id).unwrap();
    assert_eq!(
        (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertices().len()
        ),
        (2, 4, 4)
    );
    let mut max_gap = 0.0_f64;
    let mut max_bound = 0.0_f64;
    for e in shell.edges() {
        max_bound = max_bound.max(e.position_bound_mm().unwrap());
        for j in 0..29 {
            max_gap = max_gap.max(
                shell
                    .seam_report(e.id(), (j as f64 + 0.43) / 29., 0)
                    .unwrap()
                    .jet_gaps()[0],
            );
        }
    }
    assert!(max_gap < 1e-12);
    assert!(max_bound <= 2e-8);
    println!("ELLIPSE DIFFERENCE STEP: exact volume {exact:e}, width {:e}, seam {max_gap:e}, full-span guarded bound {max_bound:e}",hi-lo);
}
