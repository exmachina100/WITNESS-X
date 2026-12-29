use witness_x::{
    graph_lens::{build_graph_slab, graph_slab_crossing_difference, EmbeddedGraphSlab},
    nurbs::{Axis, Surface},
    step::{export_crossing_difference_wedge, export_graph_wedge, Schema, StepFile},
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

#[test]
fn actual_curved_wedge_step_roundtrip_exact_native_triangles() {
    for (axis, axes) in [(0, [0, 1, 2]), (1, [2, 0, 1])] {
        let (a, b) = pair(axis, axes, 0.);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let w = graph_slab_crossing_difference(a, b, axis, 1., 1e-8).unwrap();
            let x = export_crossing_difference_wedge(&w).unwrap();
            let p = StepFile::parse(&x.exchange.text).unwrap();
            assert_eq!(p.schema(), Schema::Ap242);
            let r = p.graph_wedge_solid(x.exchange.solid_id, axes).unwrap();
            assert!(r.solid.enclosure_verified());
            assert_eq!(r.solid.volume_bounds_mm3(), w.solid.volume_bounds_mm3());
            let [lo, hi] = r.solid.volume_bounds_mm3();
            assert!(lo <= 1. && hi >= 1.);
            assert_eq!(
                (
                    r.solid.shell().faces().len(),
                    r.solid.shell().edges().len(),
                    r.solid.shell().vertex_count()
                ),
                (5, 9, 6)
            );
            assert_eq!(r.solid.shell().genus(), 0);
            assert_eq!(x.source_faces, [w.lower, w.upper]);
            assert_eq!(x.step_faces, [x.exchange.faces[&1], x.exchange.faces[&2]]);
            assert_eq!(x.footprint, w.footprint);
            let mut source_gap = 0.0_f64;
            let mut stations = 0;
            for f in w.solid.shell().faces() {
                let id = x.exchange.faces[&f.id];
                let actual = p.nurbs_face(id).unwrap();
                let q = r
                    .solid
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| r.faces[&f.id] == id)
                    .unwrap();
                assert_eq!(f.region, q.region);
                assert_eq!(f.reversed, q.reversed);
                assert_eq!(f.region.surface(), actual.surface());
                for (j, c) in f.region.loops()[0].iter().enumerate() {
                    let [lo, hi] = c.axis().domain();
                    for k in 0..9 {
                        let t = lo + (hi - lo) * (k as f64 + 0.31) / 9.;
                        let uv = c.jet(t).unwrap()[0];
                        let a = f.region.boundary_jet(0, j, t).unwrap()[0];
                        let b = actual.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                        source_gap = source_gap.max(
                            a.into_iter()
                                .zip(b)
                                .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                        );
                        stations += 1;
                    }
                }
            }
            assert!(source_gap < 1e-12);
            assert_eq!(
                r.solid
                    .shell()
                    .faces()
                    .iter()
                    .filter(|f| f.region.loops()[0].len() == 3)
                    .count(),
                2
            );
            let shell = p.topological_shell(x.exchange.shell_id).unwrap();
            let mut seam_gap = 0.0_f64;
            for e in shell.edges() {
                for k in 0..9 {
                    seam_gap = seam_gap.max(
                        shell
                            .seam_report(e.id(), (k as f64 + 0.37) / 9., 0)
                            .unwrap()
                            .jet_gaps()[0],
                    );
                }
            }
            assert!(seam_gap < 1e-8);
            println!("WEDGE-STEP axis={axis} native_side={} source_stations={stations} source_gap={source_gap:.12e} seam_stations=81 seam_gap={seam_gap:.12e} volume_width={:.12e}",r.solid.collapsed_side(),hi-lo);
        }
    }
}
#[test]
fn damaged_original_wedge_edge_or_orientation_refuses() {
    let (a, b) = pair(0, [0, 1, 2], 0.);
    let w = graph_slab_crossing_difference(&a, &b, 0, 1., 1e-8).unwrap();
    let x = export_graph_wedge(&w.solid).unwrap();
    let line_of = |id: u64| {
        x.text
            .lines()
            .find(|l| l.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let f = line_of(x.faces[&1]);
    let flipped = if f.ends_with(".T.);") {
        f.replace(".T.);", ".F.);")
    } else {
        f.replace(".F.);", ".T.);")
    };
    let p = StepFile::parse(&x.text.replace(f, &flipped)).unwrap();
    assert!(p.graph_wedge_solid(x.solid_id, [0, 1, 2]).is_err());
    let file = StepFile::parse(&x.text).unwrap();
    let geom = x
        .edges
        .values()
        .find_map(|id| {
            let wrapper = file.edge(*id).ok()?.curve_id();
            let g = line_of(wrapper)
                .split_once('=')?
                .1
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
    let damaged =
        StepFile::parse(&x.text.replace(line, &line.replace(xyz, &coords.join(",")))).unwrap();
    assert!(damaged.topological_shell(x.shell_id).is_ok());
    assert!(damaged.graph_wedge_solid(x.solid_id, [0, 1, 2]).is_err());
}
