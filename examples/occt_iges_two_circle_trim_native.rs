use std::{env, fs, io::Write, path::Path};
use witness_x::{
    graph_lens::{partition_two_circle_graphs, GraphCircleFootprint, GraphTwoCircleSpec},
    iges::{export_iges_two_circle_trim_pair, import_iges_two_circle_trim_pair},
    nurbs::{Axis, Surface},
    trim::TrimLocation,
};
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
fn pair(center: f64, perturb: f64) -> (Surface, Surface) {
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
fn main() -> std::io::Result<()> {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit", "use --emit DIR");
    let dir = Path::new(&args[2]);
    fs::create_dir_all(dir)?;
    let (a, b) = pair(8., 0.);
    let spec = specification(8.);
    let original = partition_two_circle_graphs(&a, &b, spec, 1e-5).unwrap();
    let text =
        export_iges_two_circle_trim_pair(&a, &b, spec).expect("actual C16 native IGES trim pair");
    let imported = import_iges_two_circle_trim_pair(&text, spec).unwrap();
    assert_eq!(imported.partition, original);
    fs::write(dir.join("two-hole-native.igs"), text)?;
    let mut stations = fs::File::create(dir.join("native-stations.csv"))?;
    let mut boundary = fs::File::create(dir.join("native-boundary.csv"))?;
    writeln!(stations, "id,u,v,class,x,y,z")?;
    writeln!(boundary, "id,ring,arc,t,u,v,x,y,z")?;
    for (id, reg) in [("A", &original.a.outside), ("B", &original.b.outside)] {
        let s = reg.surface();
        let [u0, u1] = s.axes().0.domain();
        let [v0, v1] = s.axes().1.domain();
        for i in 0..19 {
            for j in 0..17 {
                let u = u0 + (u1 - u0) * (i as f64 + 0.327) / 19.;
                let v = v0 + (v1 - v0) * (j as f64 + 0.213) / 17.;
                let class = reg.classify([u, v]).unwrap();
                assert_ne!(class, TrimLocation::Boundary);
                let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
                writeln!(
                    stations,
                    "{id},{u},{v},{},{},{},{}",
                    if class == TrimLocation::Inside {
                        "inside"
                    } else {
                        "outside"
                    },
                    p[0],
                    p[1],
                    p[2]
                )?;
            }
        }
        for world in [[-8., 0.], [8., 0.], [0., 0.], [0., 12.]] {
            let [u, v] = if id == "A" {
                world
            } else {
                [28. + world[0] / 2., -4. + world[1] / 4.]
            };
            let class = reg.classify([u, v]).unwrap();
            let p = s.jet_ordered(u, v, 0).unwrap()[0][0];
            writeln!(
                stations,
                "{id},{u},{v},{},{},{},{}",
                if class == TrimLocation::Inside {
                    "inside"
                } else {
                    "outside"
                },
                p[0],
                p[1],
                p[2]
            )?;
        }
        for (ring, curves) in reg.loops().iter().enumerate() {
            for (arc, c) in curves.iter().enumerate() {
                let [lo, hi] = c.axis().domain();
                for i in 0..17 {
                    let t = match i {
                        0 => lo,
                        16 => hi,
                        _ => lo + (hi - lo) * (i as f64 - 0.193) / 16.,
                    };
                    let uv = c.jet(t).unwrap()[0];
                    let p = s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    writeln!(
                        boundary,
                        "{id},{ring},{arc},{t},{},{},{},{},{}",
                        uv[0], uv[1], p[0], p[1], p[2]
                    )?;
                }
            }
        }
    }
    Ok(())
}
