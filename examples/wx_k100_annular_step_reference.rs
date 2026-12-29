//! Native annular STEP fixtures and unchanged original trimmed-face stations.
use std::{fmt::Write, path::Path};
use witness_x::{
    graph_lens::{
        build_graph_slab, graph_slab_ellipse_boolean, GraphEllipseSpec, GraphLensBooleanOp,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
    step::export_graph_ellipse_slab_boolean,
    trim::TrimLocation,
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
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    assert!(args.len() == 3 && args[1] == "--emit");
    let dir = Path::new(&args[2]);
    std::fs::create_dir_all(dir).unwrap();
    let mut manifest =
        "file,profile,axis_permutation,volume_min_mm3,volume_max_mm3,analytic_volume_mm3\n"
            .to_string();
    let mut stations = "file,face,station,x,y,z\n".to_string();
    let mut probes = "file,face,x,y,z\n".to_string();
    for (k, axes, reverse, sign) in [(0, [0, 1, 2], false, 1.), (1, [1, 0, 2], true, -1.)] {
        let (a, b, spec) = solids(axes, reverse, sign);
        for (op, name) in [
            (GraphLensBooleanOp::Union, "union"),
            (GraphLensBooleanOp::Intersection, "intersection"),
        ] {
            let r = graph_slab_ellipse_boolean(&a, &b, op, spec, 1e-6).unwrap();
            let x = export_graph_ellipse_slab_boolean(&r, spec).unwrap();
            let file = format!("axis{k}-{name}.stp");
            std::fs::write(dir.join(&file), x.exchange.text).unwrap();
            let va = 400. / 3.;
            let vb = va - 272. / 3. * spec.height_scale_mm;
            let outside = usize::from((op == GraphLensBooleanOp::Union) != (sign > 0.));
            let lens =
                std::f64::consts::PI * spec.radii[0] * spec.radii[1] * spec.height_scale_mm.abs()
                    / 2.;
            let analytic = [va, vb][outside]
                + if op == GraphLensBooleanOp::Union {
                    lens
                } else {
                    -lens
                };
            let [lo, hi] = r.volume_bounds_mm3();
            assert!(lo <= analytic && analytic <= hi);
            writeln!(
                manifest,
                "{file},{name},{k},{lo:.17e},{hi:.17e},{analytic:.17e}"
            )
            .unwrap();
            for f in r.shell().faces() {
                let s = f.region.surface();
                let [u0, u1] = s.axes().0.domain();
                let [v0, v1] = s.axes().1.domain();
                let mut actual = Vec::new();
                // Off-grid, classified strictly inside original trimmed
                // region; hole positions are excluded from the annulus.
                for i in 0..29 {
                    for j in 0..29 {
                        let uv = [
                            u0 + (u1 - u0) * (i as f64 + 0.31) / 29.,
                            v0 + (v1 - v0) * (j as f64 + 0.67) / 29.,
                        ];
                        if f.region.classify(uv).unwrap() == TrimLocation::Inside {
                            actual.push(s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]);
                        }
                    }
                }
                assert!(actual.len() >= 26);
                for n in 0..26 {
                    let p = actual[n * (actual.len() - 1) / 25];
                    writeln!(
                        stations,
                        "{file},{},{n},{:.17e},{:.17e},{:.17e}",
                        f.id, p[0], p[1], p[2]
                    )
                    .unwrap();
                }
                if f.id == 2 || f.id == 7 {
                    let uv = [(u0 + u1) * 0.5, (v0 + v1) * 0.5];
                    let want = if f.id == 2 {
                        TrimLocation::Outside
                    } else {
                        TrimLocation::Inside
                    };
                    assert_eq!(f.region.classify(uv).unwrap(), want);
                    let p = s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    writeln!(
                        probes,
                        "{file},{},{:.17e},{:.17e},{:.17e}",
                        f.id, p[0], p[1], p[2]
                    )
                    .unwrap();
                }
            }
        }
    }
    std::fs::write(dir.join("manifest.csv"), manifest).unwrap();
    std::fs::write(dir.join("samples.csv"), stations).unwrap();
    std::fs::write(dir.join("hole-probes.csv"), probes).unwrap();
    println!("Emitted four true native annular Boolean solids, 728 original trimmed-interior stations, and 8 hole/disk center probes");
}
