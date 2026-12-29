//! Independent OCCT input: actual WITNESS X rational ellipse lens STEP and original in-domain source samples.
use std::{fmt::Write, fs, path::Path};
use witness_x::{
    graph_lens::{
        build_ellipse_graph_lens, build_graph_slab, graph_slab_ellipse_difference, GraphEllipseSpec,
    },
    nurbs::{Axis, Surface},
    refine::{reparameterize, UvAffineMap},
    step::export_graph_ellipse_lens,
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
fn geom<T, E: std::fmt::Debug>(r: Result<T, E>) -> Result<T, Box<dyn std::error::Error>> {
    r.map_err(|e| format!("kernel refusal: {e:?}").into())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 3 || args[1] != "--emit" {
        return Err("usage: --emit DIRECTORY".into());
    }
    let out = Path::new(&args[2]);
    fs::create_dir_all(out)?;
    let mut manifest = String::from(
        "file,profile,faces,edges,vertices,volume_min_mm3,volume_max_mm3,analytic_volume_mm3\n",
    );
    let mut samples = String::from("file,face,station,x,y,z\n");
    for (profile, axes, swapped, negative) in [
        ("direct", [0, 1, 2], false, false),
        ("swapped-reversed", [1, 0, 2], true, false),
        ("actual-difference", [0, 1, 2], false, true),
    ] {
        let spec = GraphEllipseSpec {
            center: [0., 0.],
            radii: [1., 0.5],
            height_scale_mm: if negative { -0.125 } else { 0.125 },
        };
        let (a, b) = pair(axes, spec, swapped);
        let lens = if negative {
            let mut poles = a.poles().to_vec();
            for p in &mut poles {
                p[axes[2]] = -8.;
            }
            let lower = geom(Surface::new(
                a.axes().0.clone(),
                a.axes().1.clone(),
                poles,
                vec![1.; 9],
            ))?;
            let sa = geom(build_graph_slab(&lower, &a, axes, 1e-8))?;
            let sb = geom(build_graph_slab(&lower, &b, axes, 1e-8))?;
            geom(graph_slab_ellipse_difference(&sa, &sb, spec, 1e-6))?
        } else {
            geom(build_ellipse_graph_lens(
                &a,
                &b,
                [101, 202],
                axes,
                spec,
                1e-6,
            ))?
        };
        let step = geom(export_graph_ellipse_lens(&lens, spec))?;
        let file = format!("{profile}.stp");
        fs::write(out.join(&file), &step.exchange.text)?;
        let [lo, hi] = lens.volume_bounds_mm3();
        let exact =
            std::f64::consts::PI * spec.radii[0] * spec.radii[1] * spec.height_scale_mm.abs() / 2.;
        if !(0. < lo && lo <= exact && exact <= hi) {
            return Err("invalid source enclosure".into());
        }
        writeln!(
            manifest,
            "{file},{profile},2,4,4,{lo:.17e},{hi:.17e},{exact:.17e}"
        )?;
        // 49 original interior stations/face, independent of the
        // STEP pcurve, composed edge coefficients and imported features.
        // Radial samples stay well inside the actual trimmed ellipse.
        for (face, src) in step.step_faces.into_iter().zip(step.source_faces) {
            let support = [&a, &b][src.operand];
            let native = lens
                .shell()
                .faces()
                .iter()
                .find(|f| step.exchange.faces[&f.id] == face)
                .ok_or("missing source face")?;
            for station in 0..49 {
                let (r, t) = if station == 0 {
                    (0., 0.)
                } else {
                    let n = station - 1;
                    (
                        0.12 + 0.14 * (n / 8) as f64,
                        std::f64::consts::TAU * ((n % 8) as f64 + 0.37 + 0.11 * (n / 8) as f64)
                            / 8.,
                    )
                };
                let x = spec.center[0] + spec.radii[0] * r * t.cos();
                let y = spec.center[1] + spec.radii[1] * r * t.sin();
                let u = (x + 2.) / 4.;
                let v = (y + 2.) / 4.;
                let uv = if swapped && src.operand == 1 {
                    [2. + 4. * (1. - v), -4. + 8. * u]
                } else {
                    [u, v]
                };
                if geom(native.region.classify(uv))? != witness_x::trim::TrimLocation::Inside
                    || native.region.surface() != support
                {
                    return Err("station outside actual original source trim".into());
                }
                let p = geom(support.jet_ordered(uv[0], uv[1], 0))?[0][0];
                writeln!(
                    samples,
                    "{file},{face},{station},{:.17e},{:.17e},{:.17e}",
                    p[0], p[1], p[2]
                )?;
            }
        }
    }
    fs::write(out.join("manifest.csv"), manifest)?;
    fs::write(out.join("samples.csv"), samples)?;
    println!("Emitted 3 original native curved ellipse solids and 294 interior source stations");
    Ok(())
}
