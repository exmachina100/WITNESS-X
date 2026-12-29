use std::{env, fs, io::Write, path::Path};
use witness_x::{
    graph_lens::{
        loft_native_rational_sections, sweep_native_rational_section, NativeLoftSection,
        NativeRationalLoftSpec, NativeRationalSweepSpec, SweepOrientation,
    },
    iges::{export_iges, import_iges, IgesGeometry},
    nurbs::{Axis, IsoCurve},
    Point,
};

fn section(p: Vec<Point>) -> IsoCurve {
    IsoCurve::new(
        Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap(),
        p,
        vec![0.5, 0.5, 1.],
    )
    .unwrap()
}
fn main() -> std::io::Result<()> {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit", "use --emit DIR");
    let dir = Path::new(&args[2]);
    fs::create_dir_all(dir)?;
    let c = section(vec![[3., 0., 2.], [3., 3., 2.], [0., 3., 2.]]);
    let r = IsoCurve::new(
        Axis::new(3, vec![4., 4., 4., 4., 9., 9., 9., 9.]).unwrap(),
        vec![[4., 2., 5.], [5., -3., 3.], [2., 0., 0.], [1., -2., -1.]],
        vec![1., 0.75, 0.5, 1.],
    )
    .unwrap();
    let sweep = sweep_native_rational_section(
        &c,
        &r,
        NativeRationalSweepSpec {
            orientation: SweepOrientation::FixedFrameTranslation,
            rail_gauge_axis: 2,
            rail_gauge_sign: -1,
            section_projection: [-1, 1, 0],
            position_tolerance_mm: 1e-8,
            first_jet_tolerance_mm_per_native_parameter: 1e-8,
            second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        },
    )
    .unwrap();
    let sections = [
        NativeLoftSection {
            station: -2.,
            curve: section(vec![[3., 0., 1.], [3., 3., 1.], [0., 3., 1.]]),
        },
        NativeLoftSection {
            station: 3.,
            curve: section(vec![[4., -1., 6.], [5., 3., 6.], [1., 4., 6.]]),
        },
        NativeLoftSection {
            station: 13.,
            curve: section(vec![[2., 2., 16.], [3., 5., 16.], [-1., 5., 16.]]),
        },
    ];
    let loft = loft_native_rational_sections(
        &sections,
        NativeRationalLoftSpec {
            axial_gauge_axis: 2,
            axial_gauge_sign: 1,
            section_projection: [-1, 1, 0],
            position_tolerance_mm: 1e-8,
            first_jet_tolerance_mm_per_native_parameter: 1e-8,
            second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        },
    )
    .unwrap();
    let geometry = [
        IgesGeometry::Curve(c.clone()),
        IgesGeometry::Curve(r.clone()),
        IgesGeometry::Surface(sweep.region.surface().clone()),
        IgesGeometry::Surface(loft.region.surface().clone()),
    ];
    let text = export_iges(&geometry).expect("native IGES geometry export");
    assert_eq!(import_iges(&text).unwrap(), geometry);
    fs::write(dir.join("native-curved.igs"), text)?;
    let mut curves = fs::File::create(dir.join("curves.csv"))?;
    let mut surfaces = fs::File::create(dir.join("surfaces.csv"))?;
    writeln!(curves, "id,t,x,y,z,dx,dy,dz")?;
    writeln!(surfaces, "id,u,v,x,y,z,ux,uy,uz,vx,vy,vz")?;
    for (id, c) in [("section", c), ("rail", r)] {
        let [lo, hi] = c.axis().domain();
        for i in 0..23 {
            let t = match i {
                0 => lo,
                22 => hi,
                _ => lo + (hi - lo) * (i as f64 - 0.173) / 22.,
            };
            let j = c.jet_ordered(t, 1).unwrap();
            write!(curves, "{id},{t}")?;
            for p in [j[0], j[1]] {
                write!(curves, ",{},{},{}", p[0], p[1], p[2])?;
            }
            writeln!(curves)?;
        }
    }
    for (id, s) in [
        ("sweep", sweep.region.surface()),
        ("loft", loft.region.surface()),
    ] {
        let [u0, u1] = s.axes().0.domain();
        let [v0, v1] = s.axes().1.domain();
        let vs: Vec<_> = (0..19)
            .map(|j| match j {
                0 => v0,
                18 => v1,
                _ => v0 + (v1 - v0) * (j as f64 - 0.319) / 18.,
            })
            .chain(if id == "loft" { Some(3.) } else { None })
            .collect();
        for i in 0..21 {
            let u = match i {
                0 => u0,
                20 => u1,
                _ => u0 + (u1 - u0) * (i as f64 - 0.381) / 20.,
            };
            for &v in &vs {
                let j = s.jet_ordered(u, v, 1).unwrap();
                write!(surfaces, "{id},{u},{v}")?;
                for p in [j[0][0], j[1][0], j[0][1]] {
                    write!(surfaces, ",{},{},{}", p[0], p[1], p[2])?;
                }
                writeln!(surfaces)?;
            }
        }
    }
    Ok(())
}
