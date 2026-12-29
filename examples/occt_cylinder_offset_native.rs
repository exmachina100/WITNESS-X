use witness_x::{
    graph_lens::{
        offset_circular_extrusion_normal, CylinderNormalOffsetError, CylinderNormalOffsetSpec,
    },
    nurbs::{Axis, Surface},
};
fn cylinder(
    axes: [usize; 3],
    center: [f64; 2],
    short: bool,
    reverse_u: bool,
    reverse_v: bool,
) -> Surface {
    // Exact normalized rational quarter- and shorter circle charts,
    // not rounded cosine weights or non-dyadic normalized weights.
    let (mut radial, mut w) = if short {
        ([[25., 0.], [25., 18.75], [7., 24.]], [25. / 64., 0.5, 1.])
    } else {
        ([[3., 0.], [3., 3.], [0., 3.]], [1., 1., 2.])
    };
    if reverse_u {
        radial.reverse();
        w.reverse();
    }
    let mut z = [-2., 5.];
    if reverse_v {
        z.reverse();
    }
    let mut p = vec![];
    let mut weights = vec![];
    for height in z {
        for (i, q) in radial.iter().enumerate() {
            let mut pt = [0.; 3];
            pt[axes[0]] = center[0] + q[0];
            pt[axes[1]] = center[1] + q[1];
            pt[axes[2]] = height;
            p.push(pt);
            weights.push(w[i]);
        }
    }
    Surface::new(
        Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap(),
        Axis::new(1, vec![4., 4., 9., 9.]).unwrap(),
        p,
        weights,
    )
    .unwrap()
}
fn spec(axes: [usize; 3], center: [f64; 2], radius: f64, d: f64) -> CylinderNormalOffsetSpec {
    CylinderNormalOffsetSpec {
        axes,
        center_mm: center,
        radius_mm: radius,
        distance_mm: d,
        tolerance_mm: 1e-8,
        normal_angle_tolerance_deg: 1e-7,
    }
}

use std::{
    env, fs,
    io::{BufWriter, Write},
    path::Path,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--emit", "use --emit DIR");
    let dir = Path::new(&args[2]);
    fs::create_dir_all(dir)?;
    let mut cases = BufWriter::new(fs::File::create(dir.join("cases.csv"))?);
    let mut poles = BufWriter::new(fs::File::create(dir.join("poles.csv"))?);
    let mut stations = BufWriter::new(fs::File::create(dir.join("stations.csv"))?);
    writeln!(
        cases,
        "id,axis0,axis1,axis2,center0,center1,radius,distance,expected,reason"
    )?;
    writeln!(poles, "id,u_index,v_index,x,y,z,weight")?;
    writeln!(
        stations,
        "id,u,v,sx,sy,sz,sux,suy,suz,svx,svy,svz,tx,ty,tz,tux,tuy,tuz,tvx,tvy,tvz"
    )?;
    let profiles = [
        (
            "quarter_outward",
            [0, 1, 2],
            [2., -1.],
            false,
            false,
            false,
            3.,
            0.75,
            true,
        ),
        (
            "short_inward_reverse_u",
            [2, 0, 1],
            [0.5, -0.25],
            true,
            true,
            false,
            25.,
            -12.5,
            true,
        ),
        (
            "quarter_inward_reverse_uv",
            [1, 0, 2],
            [4., -2.],
            false,
            true,
            true,
            3.,
            -1.25,
            true,
        ),
        (
            "quarter_collapse",
            [0, 1, 2],
            [2., -1.],
            false,
            false,
            false,
            3.,
            -3.,
            false,
        ),
    ];
    for (id, axes, center, short, ru, rv, radius, d, accept) in profiles {
        let s = cylinder(axes, center, short, ru, rv);
        let immutable = s.clone();
        let result = offset_circular_extrusion_normal(&s, spec(axes, center, radius, d));
        let target = if accept {
            Some(result.expect("native accepted exact profile"))
        } else {
            assert!(matches!(
                result,
                Err(CylinderNormalOffsetError::RadiusCollapse { radius_mm: 0. })
            ));
            None
        };
        assert_eq!(s, immutable);
        let expected = if accept { "accept" } else { "refuse" };
        let reason = if accept { "" } else { "RadiusCollapse" };
        writeln!(
            cases,
            "{id},{},{},{},{},{},{radius},{d},{expected},{reason}",
            axes[0], axes[1], axes[2], center[0], center[1]
        )?;
        // Actual stored native normalized weights, row-major V then U.
        for (k, (p, w)) in s.poles().iter().zip(s.weights()).enumerate() {
            writeln!(
                poles,
                "{id},{},{},{},{},{},{}",
                k % 3,
                k / 3,
                p[0],
                p[1],
                p[2],
                w
            )?;
        }
        // Independent off-grid, including both native endpoint edges.
        let us = std::iter::once(-3.)
            .chain((0..17).map(|i| -3. + 10. * (i as f64 + 0.293) / 17.))
            .chain(std::iter::once(7.));
        for u in us {
            let vs = std::iter::once(4.)
                .chain((0..7).map(|i| 4. + 5. * (i as f64 + 0.731) / 7.))
                .chain(std::iter::once(9.));
            for v in vs {
                let a = s.jet_ordered(u, v, 1).unwrap();
                write!(stations, "{id},{u},{v}")?;
                for q in [a[0][0], a[1][0], a[0][1]] {
                    write!(stations, ",{},{},{}", q[0], q[1], q[2])?;
                }
                if let Some(ref t) = target {
                    let b = t.surface().jet_ordered(u, v, 1).unwrap();
                    for q in [b[0][0], b[1][0], b[0][1]] {
                        write!(stations, ",{},{},{}", q[0], q[1], q[2])?;
                    }
                } else {
                    write!(stations, ",,,,,,,,,")?;
                }
                writeln!(stations)?;
            }
        }
    }
    Ok(())
}
