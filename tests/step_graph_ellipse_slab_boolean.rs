use witness_x::{
    graph_lens::{
        build_graph_slab, graph_slab_ellipse_boolean, GraphEllipseSpec, GraphLensBooleanOp,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
    step::{export_graph_ellipse_slab_boolean, StepFile},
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
fn actual_closed_annular_curved_boolean_step_roundtrip() {
    for (axes, reverse, sign) in [([0, 1, 2], false, 1.), ([1, 0, 2], true, -1.)] {
        let (a, b, spec) = solids(axes, reverse, sign);
        for op in [GraphLensBooleanOp::Union, GraphLensBooleanOp::Intersection] {
            let native = graph_slab_ellipse_boolean(&a, &b, op, spec, 1e-6).unwrap();
            let x = export_graph_ellipse_slab_boolean(&native, spec).unwrap();
            let f = StepFile::parse(&x.exchange.text).unwrap();
            let r = f
                .graph_ellipse_slab_boolean_solid(x.exchange.solid_id, axes, op, spec)
                .unwrap();
            assert_eq!(native, r.solid);
            assert_eq!(x.source_faces.len(), 7);
            for src in &x.source_faces {
                assert_eq!(src.source, native.source_face(src.native_id).unwrap());
                assert_eq!(src.step_id, x.exchange.faces[&src.native_id]);
            }
            assert_eq!(
                (
                    r.faces.len(),
                    r.edges.len(),
                    r.vertices.len(),
                    r.pcurves.len()
                ),
                (7, 16, 12, 32)
            );
            let shell = f.topological_shell(x.exchange.shell_id).unwrap();
            assert_eq!(
                (
                    shell.faces().len(),
                    shell.edges().len(),
                    shell.vertices().len(),
                    shell.euler_characteristic(),
                    shell.genus()
                ),
                (7, 16, 12, 2, 0)
            );
            let ann = f
                .nurbs_face(x.exchange.faces[&native.outside_face_id()])
                .unwrap();
            let inner = f
                .nurbs_face(x.exchange.faces[&native.inside_face_id()])
                .unwrap();
            assert_eq!(
                (ann.domain().holes().len(), inner.domain().holes().len()),
                (1, 0)
            );
            assert_eq!(ann.bound_ids().len(), 2);
            assert_eq!(ann.domain().holes()[0].curves().len(), 4);
            assert_eq!(inner.domain().outer().curves().len(), 4);
            let mut max_gap = 0.0_f64;
            let mut count = 0;
            for face in native.shell().faces() {
                let target = f.nurbs_face(x.exchange.faces[&face.id]).unwrap();
                assert_eq!(target.surface(), face.region.surface());
                for (index, arc) in face.arcs.iter().enumerate() {
                    let (ring, i) = native.shell().ring_arc(face.id, index).unwrap();
                    let c = &face.region.loops()[ring][i];
                    let eid = x.exchange.edges[&arc.edge_id];
                    let edge = f.edge(eid).unwrap();
                    let v = arc.vertices.map(|v| x.exchange.vertices[&v]);
                    let reverse = edge.vertices() != v;
                    let expected = if reverse {
                        c.reversed_bezier().unwrap()
                    } else {
                        c.clone()
                    };
                    let pc = f
                        .nurbs_pcurve(x.exchange.pcurves[&(face.id, arc.edge_id)], eid)
                        .unwrap();
                    assert_eq!(pc.curve(), &expected);
                    assert!(pc.position_bound_mm() <= 1e-8);
                    for j in 0..13 {
                        let t = (j as f64 + 0.43) / 13.;
                        let p = pc.jet(t, 0).unwrap()[0];
                        let q = edge.jet(t, 0).unwrap()[0];
                        max_gap = max_gap.max(
                            p.into_iter()
                                .zip(q)
                                .fold(0.0_f64, |m, (p, q)| m.hypot(p - q)),
                        );
                        count += 1;
                    }
                }
            }
            assert!(max_gap < 1e-12);
            println!("ANNULAR STEP {op:?} {axes:?} volume {:?} source-xyz stations {count} gap {max_gap:e}",native.volume_bounds_mm3());
        }
    }
}
#[test]
fn wrong_annular_bound_and_subtolerance_rational_edge_damage_refuse() {
    let axes = [0, 1, 2];
    let (a, b, spec) = solids(axes, false, 1.);
    let op = GraphLensBooleanOp::Union;
    let native = graph_slab_ellipse_boolean(&a, &b, op, spec, 1e-6).unwrap();
    let x = export_graph_ellipse_slab_boolean(&native, spec)
        .unwrap()
        .exchange;
    let f = StepFile::parse(&x.text).unwrap();
    assert!(f
        .graph_ellipse_slab_boolean_solid(x.solid_id, axes, GraphLensBooleanOp::Intersection, spec)
        .is_err());
    assert!(export_graph_ellipse_slab_boolean(
        &native,
        GraphEllipseSpec {
            height_scale_mm: -spec.height_scale_mm,
            ..spec
        }
    )
    .is_err());
    let line = |id: u64| {
        x.text
            .lines()
            .find(|l| l.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let hole = f.nurbs_face(x.faces[&2]).unwrap().bound_ids()[1];
    let s = line(hole);
    assert!(s.contains("FACE_BOUND"));
    let flipped = s.replace(".T.);", ".F.);");
    assert!(StepFile::parse(&x.text.replace(s, &flipped))
        .unwrap()
        .graph_ellipse_slab_boolean_solid(x.solid_id, axes, op, spec)
        .is_err());
    let edge = f.edge(x.edges[&30]).unwrap();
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
    let p = ctrl
        .split(',')
        .nth(2)
        .unwrap()
        .trim_start_matches('#')
        .parse::<u64>()
        .unwrap();
    let s = line(p);
    let xyz = s.split_once("('',(").unwrap().1.split(')').next().unwrap();
    let mut vals = xyz.split(',').map(str::to_owned).collect::<Vec<_>>();
    vals[2] = format!("{:.17E}", vals[2].parse::<f64>().unwrap() + 2e-10);
    let damaged = StepFile::parse(&x.text.replace(s, &s.replace(xyz, &vals.join(",")))).unwrap();
    assert!(damaged.topological_shell(x.shell_id).is_ok());
    assert!(damaged
        .graph_ellipse_slab_boolean_solid(x.solid_id, axes, op, spec)
        .is_err());
    assert!(f
        .graph_ellipse_slab_boolean_solid(
            x.solid_id,
            axes,
            op,
            GraphEllipseSpec {
                radii: [0.5, 0.5],
                ..spec
            }
        )
        .is_err());
}
