use std::{env, fs, io::Write, path::Path};
use witness_x::{
    graph_lens::{
        sweep_native_rational_section, NativeRationalSweep, NativeRationalSweepSpec,
        SweepOrientation,
    },
    nurbs::{Axis, IsoCurve},
    step::{export_rational_sweep_sheet_products, Schema, StepFile, SweepSheetProductSpec},
};

fn original(reverse: bool) -> NativeRationalSweep {
    let c = IsoCurve::new(
        Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap(),
        vec![[3., 0., 2.], [3., 3., 2.], [0., 3., 2.]],
        vec![0.5, 0.5, 1.],
    )
    .unwrap();
    let mut p = vec![[1., -2., -1.], [2., 0., 0.], [5., -3., 3.], [4., 2., 5.]];
    let mut w = if reverse {
        vec![1., 0.5, 0.75, 1.]
    } else {
        vec![1.; 4]
    };
    if reverse {
        p.reverse();
        w.reverse();
    }
    let r = IsoCurve::new(
        Axis::new(3, vec![4., 4., 4., 4., 9., 9., 9., 9.]).unwrap(),
        p,
        w,
    )
    .unwrap();
    sweep_native_rational_section(
        &c,
        &r,
        NativeRationalSweepSpec {
            orientation: SweepOrientation::FixedFrameTranslation,
            rail_gauge_axis: 2,
            rail_gauge_sign: if reverse { -1 } else { 1 },
            section_projection: [-1, 1, 0],
            position_tolerance_mm: 1e-8,
            first_jet_tolerance_mm_per_native_parameter: 1e-8,
            second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        },
    )
    .unwrap()
}
fn main() -> std::io::Result<()> {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit", "use --emit DIR");
    let dir = Path::new(&args[2]);
    fs::create_dir_all(dir)?;
    let q = [original(false), original(true)];
    let specs = [
        SweepSheetProductSpec {
            identifier: "WX-SWEEP-POLY",
            sweep: &q[0],
        },
        SweepSheetProductSpec {
            identifier: "WX-SWEEP-RATIONAL",
            sweep: &q[1],
        },
    ];
    let mut manifest = fs::File::create(dir.join("manifest.csv"))?;
    let mut samples = fs::File::create(dir.join("native-source.csv"))?;
    writeln!(manifest, "file,products")?;
    writeln!(samples, "id,u,v,x,y,z,ux,uy,uz,vx,vy,vz")?;
    for (name, schema) in [
        ("sweep-ap242.stp", Schema::Ap242),
        ("sweep-ap214.stp", Schema::Ap214),
    ] {
        let ex = export_rational_sweep_sheet_products(&specs, schema)
            .expect("native exact open sheet export");
        let p = StepFile::parse(&ex.text)
            .unwrap()
            .rational_sweep_sheet_products()
            .unwrap();
        assert!(p
            .iter()
            .zip(&q)
            .all(|(a, b)| a.sweep.region.surface() == b.region.surface()
                && !a.shell.is_closed()
                && a.shell.edges().len() == 4));
        fs::write(dir.join(name), ex.text)?;
        writeln!(manifest, "{name},2")?;
    }
    for (spec, q) in specs.iter().zip(&q) {
        for i in 0..19 {
            let u = match i {
                0 => -3.,
                18 => 7.,
                _ => -3. + 10. * (i as f64 - 0.317) / 18.,
            };
            for j in 0..17 {
                let v = match j {
                    0 => 4.,
                    16 => 9.,
                    _ => 4. + 5. * (j as f64 - 0.219) / 16.,
                };
                let x = q.region.surface().jet_ordered(u, v, 1).unwrap();
                write!(samples, "{},{u},{v}", spec.identifier)?;
                for p in [x[0][0], x[1][0], x[0][1]] {
                    write!(samples, ",{},{},{}", p[0], p[1], p[2])?;
                }
                writeln!(samples)?;
            }
        }
    }
    Ok(())
}
