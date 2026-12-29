use witness_x::{
    graph_lens::{
        build_graph_slab, fuse_graph_slabs, graph_slab_crossing_boolean, EmbeddedGraphSlab,
        FusedGraphSlab, GraphLensBooleanOp,
    },
    nurbs::{Axis, Surface},
    step::{export_fused_graph_slab, Schema, StepFile},
};
fn pair(axis: usize, axes: [usize; 3], offset: f64) -> (EmbeddedGraphSlab, EmbeddedGraphSlab) {
    let k = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [0., 1., 2.];
    let sq = [0., 0., 4.];
    let make = |height: f64, dir: f64| {
        Surface::new(
            k.clone(),
            k.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = height
                            + sq[i] / 8.
                            + sq[j] / 16.
                            + dir * 0.5 * (if axis == 0 { x[i] } else { x[j] } - 1.)
                            + offset * dir;
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let lower = make(0., 0.);
    (
        build_graph_slab(&lower, &make(2., 1.), axes, 1e-8).unwrap(),
        build_graph_slab(&lower, &make(2., -1.), axes, 1e-8).unwrap(),
    )
}

fn plain(rect: [[f64; 2]; 2]) -> EmbeddedGraphSlab {
    let ax = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let [x0, x1] = rect[0];
    let [y0, y1] = rect[1];
    let x = [x0, (x0 + x1) / 2., x1];
    let y = [y0, (y0 + y1) / 2., y1];
    let xx = [x0 * x0, x0 * x1, x1 * x1];
    let yy = [y0 * y0, y0 * y1, y1 * y1];
    let make = |h: f64| {
        Surface::new(
            ax.clone(),
            ax.clone(),
            (0..3)
                .flat_map(|j| (0..3).map(move |i| [x[i], y[j], h + xx[i] / 8. + yy[j] / 16.]))
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    build_graph_slab(&make(0.), &make(2.), [0, 1, 2], 1e-8).unwrap()
}
fn check(s: &FusedGraphSlab, volume: f64) {
    let x = export_fused_graph_slab(s).unwrap();
    let parsed = StepFile::parse(&x.exchange.text).unwrap();
    assert_eq!(parsed.schema(), Schema::Ap242);
    assert_eq!(parsed.uncertainty_mm().unwrap(), Some(1e-8));
    let r = parsed
        .fused_graph_slab_solid(x.exchange.solid_id, s.projection_axes())
        .unwrap();
    assert!(r.solid.enclosure_verified());
    let [lo, hi] = r.solid.volume_bounds_mm3();
    assert!(lo <= volume && volume <= hi && hi - lo < 1e-8);
    let original = s.shell();
    let result = r.solid.shell();
    assert_eq!(
        (
            original.faces().len(),
            original.edges().len(),
            original.vertex_count()
        ),
        (
            result.faces().len(),
            result.edges().len(),
            result.vertex_count()
        )
    );
    assert_eq!((result.euler_characteristic(), result.genus()), (2, 0));
    assert_eq!(x.source_faces.len(), s.face_sources().len());
    for (p, m) in x.source_faces.iter().zip(s.face_sources()) {
        assert_eq!(
            (p.cell_index, p.source_id, p.step_id),
            (
                m.cell_index,
                m.source_face_id,
                x.exchange.faces[&m.output_face_id]
            )
        );
    }
    assert_eq!(x.source_edges.len(), s.edge_sources().len());
    assert_eq!(x.source_vertices.len(), s.vertex_sources().len());
    for (p, m) in x.source_edges.iter().zip(s.edge_sources()) {
        assert_eq!(
            (p.cell_index, p.source_id, p.step_id),
            (
                m.cell_index,
                m.source_edge_id,
                x.exchange.edges[&m.output_edge_id]
            )
        );
    }
    for (p, m) in x.source_vertices.iter().zip(s.vertex_sources()) {
        assert_eq!(
            (p.cell_index, p.source_id, p.step_id),
            (
                m.cell_index,
                m.source_vertex_id,
                x.exchange.vertices[&m.output_vertex_id]
            )
        );
    }
    assert_eq!(r.faces.len(), result.faces().len());
    assert_eq!(r.edges.len(), result.edges().len());
    assert_eq!(r.vertices.len(), result.vertex_count());
    let mut max_gap = 0.0_f64;
    let mut stations = 0;
    for f in original.faces() {
        let step_id = x.exchange.faces[&f.id];
        let f2 = result
            .faces()
            .iter()
            .find(|f| r.faces[&f.id] == step_id)
            .unwrap();
        assert_eq!(f.region.surface(), f2.region.surface());
        assert_eq!(f.reversed, f2.reversed);
        assert_eq!(f.region.loops(), f2.region.loops());
        let p = parsed.nurbs_face(step_id).unwrap();
        let s = f.region.surface();
        let [u0, u1] = s.axes().0.domain();
        let [v0, v1] = s.axes().1.domain();
        for i in 0..5 {
            for j in 0..5 {
                let u = u0 + (u1 - u0) * (i as f64 + 0.34) / 5.;
                let v = v0 + (v1 - v0) * (j as f64 + 0.57) / 5.;
                let a = s.jet_ordered(u, v, 0).unwrap()[0][0];
                let b = p.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                max_gap = max_gap.max(
                    a.into_iter()
                        .zip(b)
                        .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                );
                stations += 1;
            }
        }
    }
    assert_eq!(max_gap, 0.);
    let step_shell = parsed.topological_shell(x.exchange.shell_id).unwrap();
    let mut seam_gap = 0.0_f64;
    for e in step_shell.edges() {
        for k in 0..9 {
            let m = step_shell
                .seam_report(e.id(), (k as f64 + 0.31) / 9., 0)
                .unwrap();
            seam_gap = seam_gap.max(m.jet_gaps()[0]);
        }
    }
    assert!(seam_gap < 1e-8);
    for (&(f, e), pc) in &x.exchange.pcurves {
        let f2 = result
            .faces()
            .iter()
            .find(|q| r.faces[&q.id] == x.exchange.faces[&f])
            .unwrap();
        let edge2 = result
            .edges()
            .iter()
            .find(|q| r.edges[&q.id] == x.exchange.edges[&e])
            .unwrap();
        assert_eq!(r.pcurves[&(f2.id, edge2.id)], *pc);
    }
    println!("FUSED-STEP faces={} edges={} vertices={} exact_support_stations={stations} max_source_gap_mm={max_gap:.12e} seam_gap_mm={seam_gap:.12e} volume={volume} width={:.12e}",result.faces().len(),result.edges().len(),result.vertex_count(),hi-lo);
}
#[test]
fn crossing_and_l_shape_roundtrip_with_actual_native_topology() {
    let (a, b) = pair(0, [0, 1, 2], 0.);
    let crossed =
        graph_slab_crossing_boolean(&a, &b, GraphLensBooleanOp::Union, 0, 1., 1e-8).unwrap();
    check(&crossed.fused, 9.);
    let cells = [
        plain([[0., 1.], [0., 1.]]),
        plain([[1., 2.], [0., 1.]]),
        plain([[0., 1.], [1., 2.]]),
    ];
    let l = fuse_graph_slabs(&cells, 1e-8).unwrap();
    check(&l, 6.);
}
#[test]
fn damaged_step_shell_refuses() {
    let (a, b) = pair(1, [2, 0, 1], 0.);
    let crossed =
        graph_slab_crossing_boolean(&a, &b, GraphLensBooleanOp::Intersection, 1, 1., 1e-8).unwrap();
    let x = export_fused_graph_slab(&crossed.fused).unwrap();
    let wall = x.exchange.faces.values().next().unwrap();
    let line = x
        .exchange
        .text
        .lines()
        .find(|l| l.starts_with(&format!("#{wall}=")))
        .unwrap();
    let flipped = if line.ends_with(".T.);") {
        line.replace(".T.);", ".F.);")
    } else {
        line.replace(".F.);", ".T.);")
    };
    let f = StepFile::parse(&x.exchange.text.replace(line, &flipped)).unwrap();
    assert!(f
        .fused_graph_slab_solid(x.exchange.solid_id, crossed.fused.projection_axes())
        .is_err());
    // Perturb only an interior XYZ edge coefficient by much less than
    // the generic STEP pcurve tolerance. The exact-profile import must
    // not substitute its pristine reconstructed edge.
    let file = StepFile::parse(&x.exchange.text).unwrap();
    let line_of = |id: u64| {
        x.exchange
            .text
            .lines()
            .find(|l| l.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let geom = x
        .exchange
        .edges
        .values()
        .find_map(|id| {
            let wrapper = file.edge(*id).ok()?.curve_id();
            let line = line_of(wrapper);
            let rhs = line.split_once('=')?.1;
            let g = rhs
                .split_once('#')?
                .1
                .split(',')
                .next()?
                .parse::<u64>()
                .ok()?;
            (file.curve(g).ok()?.axis().degree() >= 2).then_some(g)
        })
        .unwrap();
    let controls = line_of(geom)
        .split_once("(#")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let point = controls
        .split(',')
        .nth(1)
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
    let v = coords[0].parse::<f64>().unwrap() + 2e-10;
    coords[0] = format!("{v:.17e}").replace('e', "E");
    let changed = line.replace(xyz, &coords.join(","));
    let damaged = StepFile::parse(&x.exchange.text.replace(line, &changed)).unwrap();
    assert!(damaged.topological_shell(x.exchange.shell_id).is_ok());
    assert!(damaged
        .fused_graph_slab_solid(x.exchange.solid_id, crossed.fused.projection_axes())
        .is_err());
}
