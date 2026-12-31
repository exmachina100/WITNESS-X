//! Same original C36 fixture and export as the immutable frozen producer, but no caller crossing parameters.
use std::{fmt::Write, path::Path};
use witness_x::{
    graph_lens::{
        build_graph_slab, graph_slab_crossing_auto, AutoCrossingGraphSlabResult, EmbeddedGraphSlab,
        GraphLensBooleanOp,
    },
    nurbs::{Axis, Surface},
    sewing::NativeTrimShell,
    step::{export_fused_graph_slab, export_graph_slab, export_graph_wedge},
    trim::TrimLocation,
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
struct Fixture {
    manifest: String,
    stations: String,
}
impl Fixture {
    // Sample actual native trimmed faces; skip outside positions on the
    // wedge's triangular plane supports rather than extending them.
    fn record(&mut self, name: &str, shell: &NativeTrimShell, volume: [f64; 2], expected: f64) {
        assert!(volume[0] <= expected && expected <= volume[1]);
        assert_eq!((shell.euler_characteristic(), shell.genus()), (2, 0));
        for f in shell.faces() {
            let s = f.region.surface();
            let [u0, u1] = s.axes().0.domain();
            let [v0, v1] = s.axes().1.domain();
            let mut station = 0;
            for i in 0..7 {
                for j in 0..7 {
                    let uv = [
                        u0 + (u1 - u0) * (i as f64 + 0.37) / 7.,
                        v0 + (v1 - v0) * (j as f64 + 0.61) / 7.,
                    ];
                    if f.region.classify(uv).unwrap() != TrimLocation::Inside {
                        continue;
                    }
                    let p = f.region.jet(uv).unwrap()[0][0];
                    writeln!(
                        self.stations,
                        "{name},{},{station},{:.17e},{:.17e},{:.17e}",
                        f.id, p[0], p[1], p[2]
                    )
                    .unwrap();
                    station += 1;
                }
            }
            assert!(station >= 8, "too few actual native interior stations");
        }
    }
}
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    assert!(args.len() == 3 && args[1] == "--emit");
    let dir = Path::new(&args[2]);
    std::fs::create_dir_all(dir).unwrap();
    let mut m=Fixture{
        manifest:"file,operand_a,operand_b,operation,axis,world_x,world_y,world_z,native_faces,native_edges,native_vertices,volume_min_mm3,volume_max_mm3,analytic_volume_mm3\n".into(),
        stations:"file,face,station,x,y,z\n".into(),
    };
    for (axis, axes) in [(0, [0, 1, 2]), (1, [2, 0, 1])] {
        let (a, b) = pair(axis, axes);
        let af = format!("axis{axis}-a.stp");
        let bf = format!("axis{axis}-b.stp");
        std::fs::write(dir.join(&af), export_graph_slab(&a).unwrap().text).unwrap();
        std::fs::write(dir.join(&bf), export_graph_slab(&b).unwrap().text).unwrap();
        for (op, name, vol) in [
            (GraphLensBooleanOp::Union, "union", 9.),
            (GraphLensBooleanOp::Intersection, "intersection", 7.),
            (GraphLensBooleanOp::Difference, "difference", 1.),
        ] {
            let file = format!("axis{axis}-{name}.stp");
            let automatic = graph_slab_crossing_auto(&a, &b, op, 1e-8).unwrap();
            assert_eq!((automatic.projection_axis, automatic.world_cut), (axis, 1.));
            let (text, volume, inventory) = match automatic.result {
                AutoCrossingGraphSlabResult::Difference(r) => {
                    assert_eq!(name, "difference");
                    let s = &r.solid;
                    m.record(&file, s.shell(), s.volume_bounds_mm3(), vol);
                    (
                        export_graph_wedge(s).unwrap().text,
                        s.volume_bounds_mm3(),
                        [
                            s.shell().faces().len(),
                            s.shell().edges().len(),
                            s.shell().vertex_count(),
                        ],
                    )
                }
                AutoCrossingGraphSlabResult::Fused(r) => {
                    assert_ne!(name, "difference");
                    let s = &r.fused;
                    m.record(&file, s.shell(), s.volume_bounds_mm3(), vol);
                    (
                        export_fused_graph_slab(s).unwrap().exchange.text,
                        s.volume_bounds_mm3(),
                        [
                            s.shell().faces().len(),
                            s.shell().edges().len(),
                            s.shell().vertex_count(),
                        ],
                    )
                }
            };
            std::fs::write(dir.join(&file), text).unwrap();
            writeln!(
                m.manifest,
                "{file},{af},{bf},{name},{axis},{},{},{},{},{},{},{:.17e},{:.17e},{vol:.17e}",
                axes[0],
                axes[1],
                axes[2],
                inventory[0],
                inventory[1],
                inventory[2],
                volume[0],
                volume[1]
            )
            .unwrap();
        }
    }
    std::fs::write(dir.join("manifest.csv"), m.manifest).unwrap();
    std::fs::write(dir.join("native-samples.csv"), m.stations).unwrap();
    println!("Emitted 4 actual native curved operand STEP files, 6 actual native Boolean result STEP files and original trimmed result stations.");
}
