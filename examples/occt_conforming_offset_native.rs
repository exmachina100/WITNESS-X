use std::{
    env, fs,
    io::{BufWriter, Write},
    path::Path,
};
use witness_x::{
    differential::offset_health::{refit_surface_normal_offset_conforming, OffsetHealthSpec},
    nurbs::{Axis, Surface},
};
fn source() -> Surface {
    let mut poles = Vec::new();
    for y in [0., 1., 3., 4.] {
        for x in [0., 1.25, 3.75, 5.] {
            poles.push([
                17. + x,
                -9. + y,
                3. + 0.02 * x * x + 0.01 * y * y + 0.015 * x * y,
            ]);
        }
    }
    Surface::new(
        Axis::new(2, vec![-2., -2., -2., 0.5, 3., 3., 3.]).unwrap(),
        Axis::new(2, vec![4., 4., 4., 6., 8., 8., 8.]).unwrap(),
        poles,
        vec![
            1., 0.95, 1.1, 0.9, 1.05, 1.08, 0.94, 1., 0.96, 1.12, 1.02, 0.97, 1.09, 0.98, 1.06,
            1.03,
        ],
    )
    .unwrap()
}
fn spec(distance_mm: f64) -> OffsetHealthSpec {
    OffsetHealthSpec {
        distance_mm,
        uv: Some([[0.3, 0.7], [5.8, 6.2]]),
        max_boxes: 16_384,
        max_depth: 20,
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit", "use --emit DIR");
    let dir = Path::new(&args[2]);
    fs::create_dir_all(dir)?;
    let s = source();
    let mut poles = BufWriter::new(fs::File::create(dir.join("poles.csv"))?);
    writeln!(poles, "i,j,x,y,z,w")?;
    for (k, (p, w)) in s.poles().iter().zip(s.weights()).enumerate() {
        writeln!(
            poles,
            "{},{},{:.17e},{:.17e},{:.17e},{:.17e}",
            k % 4,
            k / 4,
            p[0],
            p[1],
            p[2],
            w
        )?;
    }
    let mut stations = BufWriter::new(fs::File::create(dir.join("stations.csv"))?);
    writeln!(stations, "d,face,u,v,x,y,z,bound")?;
    let mut summary = BufWriter::new(fs::File::create(dir.join("sheet.csv"))?);
    writeln!(summary, "d,V,E,F,bound,margin")?;
    for d in [-0.3, 0.3] {
        let sheet = refit_surface_normal_offset_conforming(&s, spec(d), 0.01).unwrap();
        writeln!(
            summary,
            "{d},{},{},{},{:.17e},{:.17e}",
            sheet.vertices.len(),
            sheet.edges.len(),
            sheet.faces.len(),
            sheet.max_deviation_mm,
            sheet.projected_margin_lower
        )?;
        for (face, f) in sheet.faces.iter().enumerate() {
            let [u, v] = f.tile.uv;
            for i in 0..=4 {
                for j in 0..=4 {
                    let r = |x: [f64; 2], k| {
                        if k == 4 {
                            x[1]
                        } else {
                            x[0] + (x[1] - x[0]) * f64::from(k) / 4.
                        }
                    };
                    let (u, v) = (r(u, i), r(v, j));
                    let p = f.tile.surface.jet(u, v).unwrap()[0][0];
                    writeln!(
                        stations,
                        "{d},{face},{u:.17e},{v:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                        p[0], p[1], p[2], f.tile.max_deviation_mm
                    )?;
                }
            }
        }
    }
    Ok(())
}
