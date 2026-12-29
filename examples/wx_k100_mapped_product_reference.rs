//! Native original scoped mapped curved products for independent STEP placement readback.
use std::{fmt::Write, path::Path};
use witness_x::{
    graph_lens::{build_graph_slab, EmbeddedGraphSlab},
    nurbs::{Axis, Surface},
    step::{export_mapped_graph_products, GraphProductPlacement, MappedGraphProductSpec},
};
fn slab(h: f64) -> EmbeddedGraphSlab {
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let make = |upper: bool| {
        Surface::new(
            a.clone(),
            a.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        [
                            i as f64,
                            j as f64,
                            [0., 0., 4.][j] / 8. + if upper { h + i as f64 / 8. } else { 0. },
                        ]
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    build_graph_slab(&make(false), &make(true), [0, 1, 2], 1e-8).unwrap()
}
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    assert!(args.len() == 3 && args[1] == "--emit");
    let out = Path::new(&args[2]);
    std::fs::create_dir_all(out).unwrap();
    let a = slab(2.);
    let b = slab(3.);
    let inputs = [
        MappedGraphProductSpec {
            identifier: "BODY-A",
            name: "Panel #A's",
            revision: "R1",
            solid: &a,
            placement: GraphProductPlacement {
                translation_mm: [10., -4., 2.],
                quarter_turns: 0,
            },
        },
        MappedGraphProductSpec {
            identifier: "BODY-B",
            name: "Panel B",
            revision: "R2",
            solid: &b,
            placement: GraphProductPlacement {
                translation_mm: [-8., 7., -1.],
                quarter_turns: 1,
            },
        },
    ];
    let x = export_mapped_graph_products(&inputs).unwrap();
    std::fs::write(out.join("mapped-products.stp"), x.text).unwrap();
    let mut manifest = "product,analytic_volume_mm3\n".to_string();
    let mut samples = "product,face,station,x,y,z\n".to_string();
    for (k, input) in inputs.iter().enumerate() {
        let exact = if k == 0 { 8.5 } else { 12.5 };
        writeln!(manifest, "{},{exact}", input.identifier).unwrap();
        for f in input.solid.shell().faces() {
            let s = f.region.surface();
            let [u0, u1] = s.axes().0.domain();
            let [v0, v1] = s.axes().1.domain();
            let stations = std::iter::once([0.5, 0.5]).chain((0..5).flat_map(|i| {
                (0..5).map(move |j| [(i as f64 + 0.37) / 5., (j as f64 + 0.61) / 5.])
            }));
            for (n, [u, v]) in stations.enumerate() {
                let p = s
                    .jet_ordered(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v, 0)
                    .unwrap()[0][0];
                // Independent analytic world placement, not evaluated
                // from the actual native reimported placed result.
                let q = if k == 0 {
                    [p[0] + 10., p[1] - 4., p[2] + 2.]
                } else {
                    [-p[1] - 8., p[0] + 7., p[2] - 1.]
                };
                writeln!(
                    samples,
                    "{},{},{n},{:.17e},{:.17e},{:.17e}",
                    input.identifier, f.id, q[0], q[1], q[2]
                )
                .unwrap();
            }
        }
    }
    std::fs::write(out.join("manifest.csv"), manifest).unwrap();
    std::fs::write(out.join("samples.csv"), samples).unwrap();
    println!("Emitted one actual native AP242 exchange, 2 independently curved mapped products, 312 independently placed original source stations");
}
