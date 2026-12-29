use std::{
    env, fs,
    io::{BufWriter, Write},
    path::Path,
};
use witness_x::{
    graph_lens::{
        sweep_native_rational_section, NativeRationalSweepError, NativeRationalSweepSpec,
        SweepOrientation,
    },
    nurbs::{Axis, IsoCurve},
    Point,
};

fn axis(degree: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(
        degree,
        [vec![lo; degree + 1], vec![hi; degree + 1]].concat(),
    )
    .unwrap()
}
fn samples(lo: f64, hi: f64, count: usize) -> Vec<f64> {
    std::iter::once(lo)
        .chain((0..count - 2).map(|i| lo + (hi - lo) * (i as f64 + 0.381) / (count - 2) as f64))
        .chain(std::iter::once(hi))
        .collect()
}
fn point(w: &mut impl Write, p: Point) -> std::io::Result<()> {
    write!(w, ",{},{},{}", p[0], p[1], p[2])
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit", "use --emit DIR");
    let dir = Path::new(&args[2]);
    fs::create_dir_all(dir)?;
    let mut cases = BufWriter::new(fs::File::create(dir.join("cases.csv"))?);
    let mut poles = BufWriter::new(fs::File::create(dir.join("source-poles.csv"))?);
    let mut source = BufWriter::new(fs::File::create(dir.join("source-stations.csv"))?);
    let mut stations = BufWriter::new(fs::File::create(dir.join("native-stations.csv"))?);
    let mut boundaries = BufWriter::new(fs::File::create(dir.join("native-boundaries.csv"))?);
    writeln!(
        cases,
        "id,native_status,reason,rail_gauge_sign,faces,arcs,area_lower"
    )?;
    writeln!(poles, "id,curve,i,x,y,z,weight")?;
    writeln!(source, "id,curve,t,x,y,z,dx,dy,dz")?;
    writeln!(stations, "id,u,v,x,y,z,ux,uy,uz,vx,vy,vz")?;
    writeln!(boundaries, "id,side,t,x,y,z")?;
    for (id, rational, reverse, folded) in [
        ("nonplanar_polynomial", false, false, false),
        ("nonplanar_rational_reversed", true, true, false),
        ("unproved_rail_control_gauge", false, false, true),
    ] {
        // The two positive fixtures use the exact original coefficients and
        // domains from C26. The third lacks its monotone-control certificate.
        let section = IsoCurve::new(
            axis(2, -3., 7.),
            vec![[3., 0., 2.], [3., 3., 2.], [0., 3., 2.]],
            vec![0.5, 0.5, 1.],
        )
        .expect("frozen native section");
        let mut rail_poles = vec![[1., -2., -1.], [2., 0., 0.], [5., -3., 3.], [4., 2., 5.]];
        if folded {
            rail_poles[1][2] = 3.;
            rail_poles[2][2] = 2.;
        }
        let mut rail_weights = if rational {
            vec![1., 0.5, 0.75, 1.]
        } else {
            vec![1.; 4]
        };
        if reverse {
            rail_poles.reverse();
            rail_weights.reverse();
        }
        let rail =
            IsoCurve::new(axis(3, 4., 9.), rail_poles, rail_weights).expect("frozen native rail");
        let originals = [section.clone(), rail.clone()];
        let us = samples(-3., 7., 23);
        let vs = samples(4., 9., 21);
        for (name, c, ts) in [("section", &section, &us), ("rail", &rail, &vs)] {
            for (i, (p, w)) in c.poles().iter().zip(c.weights()).enumerate() {
                write!(poles, "{id},{name},{i}")?;
                point(&mut poles, *p)?;
                writeln!(poles, ",{w}")?;
            }
            for &t in ts {
                let j = c.jet_ordered(t, 1).expect("original source station");
                write!(source, "{id},{name},{t}")?;
                point(&mut source, j[0])?;
                point(&mut source, j[1])?;
                writeln!(source)?;
            }
        }
        let sign = if reverse { -1 } else { 1 };
        let result = sweep_native_rational_section(
            &section,
            &rail,
            NativeRationalSweepSpec {
                orientation: SweepOrientation::FixedFrameTranslation,
                rail_gauge_axis: 2,
                rail_gauge_sign: sign,
                section_projection: [-1, 1, 0],
                position_tolerance_mm: 1e-8,
                first_jet_tolerance_mm_per_native_parameter: 1e-8,
                second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
            },
        );
        assert_eq!([section.clone(), rail.clone()], originals);
        if folded {
            assert!(matches!(
                result,
                Err(NativeRationalSweepError::UnprovedRailMonotonicity)
            ));
            writeln!(
                cases,
                "{id},unsupported,UnprovedRailMonotonicity,{sign},0,0,"
            )?;
            continue;
        }
        let q = result?;
        assert_eq!(q.source_section, section);
        assert_eq!(q.source_rail, rail);
        assert_eq!(q.region.loops().len(), 1);
        assert_eq!(q.region.loops()[0].len(), 4);
        assert!(q.certificate.injective_fixed_frame);
        assert_eq!(q.boundaries.ring_forward, [true, true, false, false]);
        writeln!(
            cases,
            "{id},accepted,,{sign},1,4,{}",
            q.certificate.jacobian_area_lower_mm2_per_native_uv
        )?;
        for &u in &us {
            for &v in &vs {
                let j = q
                    .region
                    .surface()
                    .jet_ordered(u, v, 1)
                    .expect("native output station");
                write!(stations, "{id},{u},{v}")?;
                for p in [j[0][0], j[1][0], j[0][1]] {
                    point(&mut stations, p)?;
                }
                writeln!(stations)?;
            }
        }
        for (side, c, ts) in [
            ("start", &q.boundaries.start_section, &us),
            ("end", &q.boundaries.end_section, &us),
            ("rail_start", &q.boundaries.rail_at_section_start, &vs),
            ("rail_end", &q.boundaries.rail_at_section_end, &vs),
        ] {
            for &t in ts {
                write!(boundaries, "{id},{side},{t}")?;
                point(
                    &mut boundaries,
                    c.jet_ordered(t, 0).expect("native boundary station")[0],
                )?;
                writeln!(boundaries)?;
            }
        }
    }
    Ok(())
}
