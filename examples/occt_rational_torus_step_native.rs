use std::{env, fs, io::Write, path::Path};
use witness_x::{
    graph_lens::{revolve_native_closed_rational_meridian, NativeRationalRevolveSpec},
    nurbs::{Axis, IsoCurve},
    step::{export_rational_torus, StepFile},
};
fn original(spec: NativeRationalRevolveSpec) -> IsoCurve {
    let q = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
        [1., 0.],
    ];
    let p = q
        .into_iter()
        .map(|xy| {
            let mut p = [0.; 3];
            p[spec.axes[0]] =
                spec.axis_center_mm[0] + spec.major_radius_mm + spec.minor_radius_mm * xy[0];
            p[spec.axes[1]] = spec.axis_center_mm[1];
            p[spec.axes[2]] =
                spec.axial_center_mm + spec.minor_radius_mm * xy[1] * f64::from(spec.meridian_sign);
            p
        })
        .collect();
    IsoCurve::new(
        Axis::new(
            2,
            vec![-3., -3., -3., 0., 0., 5., 5., 7., 7., 11., 11., 11.],
        )
        .unwrap(),
        p,
        vec![0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5],
    )
    .unwrap()
}
fn spec(axes: [usize; 3], sign: i8, major: f64, minor: f64) -> NativeRationalRevolveSpec {
    NativeRationalRevolveSpec {
        axes,
        axis_center_mm: [2., -1.],
        axial_center_mm: 3.,
        major_radius_mm: major,
        minor_radius_mm: minor,
        meridian_sign: sign,
        angular_sign: sign,
        position_tolerance_mm: 1e-6,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        normal_tolerance_deg: 1e-7,
        shape_tolerance_per_mm: 1e-7,
    }
}
fn main() -> std::io::Result<()> {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit", "use --emit DIR");
    let dir = Path::new(&args[2]);
    fs::create_dir_all(dir)?;
    let mut manifest = fs::File::create(dir.join("manifest.csv"))?;
    let mut samples = fs::File::create(dir.join("native-stations.csv"))?;
    writeln!(manifest, "file,volume_mm3,major,minor")?;
    writeln!(samples, "file,face,u,v,x,y,z,ux,uy,uz,vx,vy,vz")?;
    for (name, spec) in [
        ("torus-forward.stp", spec([0, 1, 2], 1, 5., 1.5)),
        ("torus-permuted-reversed.stp", spec([2, 1, 0], -1, 7., 2.)),
    ] {
        let c = original(spec);
        let q = revolve_native_closed_rational_meridian(&c, spec).unwrap();
        let ex = export_rational_torus(&q, spec).expect("native embedded torus export");
        let parsed = StepFile::parse(&ex.text)
            .unwrap()
            .rational_torus_solid(ex.solid_id)
            .unwrap();
        assert_eq!(q.shell, parsed.torus.shell);
        fs::write(dir.join(name), ex.text)?;
        writeln!(
            manifest,
            "{name},{},{},{}",
            parsed.analytic_volume_mm3, spec.major_radius_mm, spec.minor_radius_mm
        )?;
        for f in q.shell.faces() {
            let s = f.region.surface();
            let [u0, u1] = s.axes().0.domain();
            let [v0, v1] = s.axes().1.domain();
            for i in 0..13 {
                let u = match i {
                    0 => u0,
                    12 => u1,
                    _ => u0 + (u1 - u0) * (i as f64 - 0.347) / 12.,
                };
                for j in 0..11 {
                    let v = match j {
                        0 => v0,
                        10 => v1,
                        _ => v0 + (v1 - v0) * (j as f64 - 0.287) / 10.,
                    };
                    let d = s.jet_ordered(u, v, 1).unwrap();
                    write!(samples, "{name},{},{u},{v}", f.id)?;
                    for p in [d[0][0], d[1][0], d[0][1]] {
                        write!(samples, ",{},{},{}", p[0], p[1], p[2])?;
                    }
                    writeln!(samples)?;
                }
            }
        }
    }
    Ok(())
}
