//! Public deterministic curved solid examples for independent external STEP reads.
use std::{fmt::Write, path::Path};
use witness_x::{
    graph_lens::{
        blend_graph_slab_ridge, build_graph_slab, graph_slab_crossing_boolean, shell_graph_surface,
        EmbeddedGraphSlab, GraphLensBooleanOp, GraphOffsetMode, GraphSlabOffsetSpec,
        RidgeBlendContinuity,
    },
    nurbs::{Axis, Surface},
    sewing::NativeTrimShell,
    step::{export_fused_graph_slab, export_graph_slab},
};

fn pair(axis: usize, axes: [usize; 3]) -> (EmbeddedGraphSlab, EmbeddedGraphSlab) {
    let k = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [0., 1., 2.];
    let sq = [0., 0., 4.];
    let make = |h: f64, dir: f64| {
        Surface::new(
            k.clone(),
            k.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = h + if axis == 0 {
                            sq[j] / 8. + dir * 0.5 * (x[i] - 1.)
                        } else {
                            sq[i] / 8. + dir * 0.5 * (x[j] - 1.)
                        };
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let l = make(0., 0.);
    (
        build_graph_slab(&l, &make(2., 1.), axes, 1e-8).unwrap(),
        build_graph_slab(&l, &make(2., -1.), axes, 1e-8).unwrap(),
    )
}
fn offset_source(axes: [usize; 3]) -> Surface {
    let a = Axis::new(2, vec![-2., -2., -2., 3., 3., 3.]).unwrap();
    let b = Axis::new(2, vec![4., 4., 4., 8., 8., 8.]).unwrap();
    let x = [0., 0.75, 2.];
    let y = [0., 1.25, 2.];
    Surface::new(
        a,
        b,
        (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let mut p = [0.; 3];
                    p[axes[0]] = x[i];
                    p[axes[1]] = y[j];
                    p[axes[2]] =
                        1. + (i * i) as f64 / 8. + (j * j) as f64 / 16. + (i * j) as f64 / 32.;
                    p
                })
            })
            .collect(),
        vec![1.; 9],
    )
    .unwrap()
}
struct Manifest {
    root: std::path::PathBuf,
    cases: String,
    samples: String,
    count: usize,
}
impl Manifest {
    fn new(root: &Path) -> Self {
        Self{root:root.to_owned(),cases:"file,profile,faces,edges,vertices,volume_min_mm3,volume_max_mm3,analytic_volume_mm3\n".into(),samples:"file,face,station,x,y,z\n".into(),count:0}
    }
    fn add(
        &mut self,
        profile: &str,
        shell: &NativeTrimShell,
        step: &str,
        volume: [f64; 2],
        expected: f64,
    ) {
        assert!(volume[0] <= expected && expected <= volume[1]);
        assert_eq!((shell.euler_characteristic(), shell.genus()), (2, 0));
        let file = format!("case-{:02}.stp", self.count);
        std::fs::write(self.root.join(&file), step).unwrap();
        writeln!(
            self.cases,
            "{file},{profile},{},{},{},{:.17e},{:.17e},{:.17e}",
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count(),
            volume[0],
            volume[1],
            expected
        )
        .unwrap();
        for f in shell.faces() {
            let s = f.region.surface();
            let u = s.axes().0.domain();
            let v = s.axes().1.domain();
            // Center first, then interior and original boundary stations. These admitted
            // native fused and directional slab faces occupy their full rectangular charts.
            let stations = std::iter::once([0.5, 0.5])
                .chain((0..5).flat_map(|i| (0..5).map(move |j| [i as f64 / 4., j as f64 / 4.])));
            for (k, [a, b]) in stations.enumerate() {
                let uv = [u[0] + a * (u[1] - u[0]), v[0] + b * (v[1] - v[0])];
                let p = f.region.jet(uv).expect("actual trimmed face station")[0][0];
                writeln!(
                    self.samples,
                    "{file},{},{k},{:.17e},{:.17e},{:.17e}",
                    f.id, p[0], p[1], p[2]
                )
                .unwrap();
            }
        }
        self.count += 1;
    }
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit");
    let dir = Path::new(&args[2]);
    std::fs::create_dir_all(dir).unwrap();
    let mut m = Manifest::new(dir);
    for (axis, axes) in [(0, [0, 1, 2]), (1, [2, 0, 1])] {
        let (a, b) = pair(axis, axes);
        for (op, profile, vol) in [
            (GraphLensBooleanOp::Union, "curved_union", 9.),
            (GraphLensBooleanOp::Intersection, "curved_intersection", 7.),
        ] {
            let r = graph_slab_crossing_boolean(&a, &b, op, axis, 1., 1e-8).unwrap();
            let s = &r.fused;
            let x = export_fused_graph_slab(s).unwrap();
            m.add(
                profile,
                s.shell(),
                &x.exchange.text,
                s.volume_bounds_mm3(),
                vol,
            );
        }
        for (op, c, profile, vol) in [
            (
                GraphLensBooleanOp::Union,
                RidgeBlendContinuity::G1,
                "ridge_g1",
                9. + 1. / 12.,
            ),
            (
                GraphLensBooleanOp::Intersection,
                RidgeBlendContinuity::G2,
                "ridge_g2",
                7. - 1. / 20.,
            ),
        ] {
            let r = blend_graph_slab_ridge(&a, &b, op, axis, 1., 0.5, c, 1e-8).unwrap();
            let s = &r.fused;
            let x = export_fused_graph_slab(s).unwrap();
            m.add(
                profile,
                s.shell(),
                &x.exchange.text,
                s.volume_bounds_mm3(),
                vol,
            );
        }
        let r = shell_graph_surface(
            &offset_source(axes),
            axes,
            GraphSlabOffsetSpec {
                lower_delta_mm: -0.25,
                upper_delta_mm: 0.5,
                mode: GraphOffsetMode::ProjectionAxis,
            },
            1e-8,
        )
        .unwrap();
        let x = export_graph_slab(&r.solid).unwrap();
        m.add(
            "directional_shell",
            r.solid.shell(),
            &x.text,
            r.solid.volume_bounds_mm3(),
            3.,
        );
    }
    assert_eq!(m.count, 10);
    std::fs::write(dir.join("manifest.csv"), m.cases).unwrap();
    std::fs::write(dir.join("samples.csv"), m.samples).unwrap();
}
