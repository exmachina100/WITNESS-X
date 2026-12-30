use witness_x::{shell_boolean::measure_shell, solid_fillet::OrthogonalBoxSolid};

#[test]
fn selected_intersecting_top_edge_chains_sew_exact_miters() {
    use std::fmt::Write;
    let min = [-1.2_f64, 0.6, -0.4];
    let max = [2.8_f64, 3.6, 1.8];
    let source = OrthogonalBoxSolid::new(min, max).unwrap();
    let snapshot = source.shell().faces().to_vec();
    let radius = 0.31_f64;
    let [a, b, h] = std::array::from_fn(|i| max[i] - min[i]);
    let pi = std::f64::consts::PI;
    let ix = radius * radius * (1. - pi / 4.);
    let ix2 = radius.powi(3) * (5. / 3. - pi / 2.);
    let mut worst = 0_f64;
    let mut radial_error = 0_f64;
    let mut miter_error = 0_f64;
    let mut evidence = String::new();
    for mask in 1..16 {
        let selected = std::array::from_fn(|k| mask & (1 << k) != 0);
        let rounded = source.fillet_top_edges(selected, radius).unwrap();
        assert!(rounded.matches_source(&source));
        assert_eq!(source.shell().faces(), snapshot);
        let shell = rounded.shell();
        let k = selected.iter().filter(|&&x| x).count();
        let affected = (0..4)
            .filter(|&j| selected[j] || selected[(j + 3) % 4])
            .count();
        assert_eq!(shell.faces().len(), 6 + k);
        assert_eq!(shell.vertex_count(), 8 + affected);
        assert_eq!(shell.edges().len(), 12 + k + affected);
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(&shell.faces()[4], &snapshot[4]);
        for (f, old) in shell.faces().iter().zip(&snapshot) {
            assert_eq!(f.id, old.id);
            assert_eq!(f.region.surface(), old.region.surface());
        }
        let nx = (usize::from(selected[1]) + usize::from(selected[3])) as f64;
        let ny = (usize::from(selected[0]) + usize::from(selected[2])) as f64;
        let volume = a * b * h - (nx * b + ny * a) * ix + nx * ny * ix2;
        let mut area = a * b + (a - nx * radius) * (b - ny * radius);
        for j in 0..4 {
            let l = if j % 2 == 0 { a } else { b };
            let count =
                (usize::from(selected[(j + 1) % 4]) + usize::from(selected[(j + 3) % 4])) as f64;
            area += if selected[j] {
                l * (h - radius) + radius * l * pi / 2. - count * radius * radius * (pi / 2. - 1.)
            } else {
                l * h - count * ix
            };
        }
        let m = measure_shell(shell).unwrap();
        assert!((m.volume_mm3 - volume).abs() < 1e-6);
        assert!((m.area_mm2 - area).abs() < 1e-6);
        for e in shell.edges() {
            assert_eq!(
                e.uses[0].vertices,
                [e.uses[1].vertices[1], e.uses[1].vertices[0]]
            );
            worst = worst.max(e.evidence.lift_gap_bound_mm);
        }
        let do_reference = matches!(mask, 1 | 3 | 5 | 7 | 15);
        if do_reference {
            writeln!(
                &mut evidence,
                "CASE {} {} {} {} {} {} {radius} {mask} {} {}",
                min[0], min[1], min[2], max[0], max[1], max[2], m.volume_mm3, m.area_mm2
            )
            .unwrap();
        }
        let zc = max[2] - radius;
        for j in 0..4 {
            if !selected[j] {
                continue;
            }
            let f = shell.faces().iter().find(|f| f.id == 7 + j as u64).unwrap();
            let l = if j % 2 == 0 { a } else { b };
            let n = 1 - j % 2;
            let center = if j < 2 {
                if j == 0 {
                    min[n] + radius
                } else {
                    max[n] - radius
                }
            } else {
                if j == 2 {
                    max[n] - radius
                } else {
                    min[n] + radius
                }
            };
            for i in 0..=8 {
                let t = i as f64 / 8.;
                let seam0 = f.region.loops()[0][3].jet(1. - t).unwrap()[0];
                let seam1 = f.region.loops()[0][1].jet(t).unwrap()[0];
                let p0 = f
                    .region
                    .surface()
                    .jet_ordered(seam0[0], seam0[1], 0)
                    .unwrap()[0][0];
                let p1 = f
                    .region
                    .surface()
                    .jet_ordered(seam1[0], seam1[1], 0)
                    .unwrap()[0][0];
                let delta = radius - (p0[n] - center).abs();
                assert!(
                    (seam0[0] - if selected[(j + 3) % 4] { delta / l } else { 0. }).abs() < 1e-12
                );
                assert!(
                    (seam1[0]
                        - if selected[(j + 1) % 4] {
                            1. - delta / l
                        } else {
                            1.
                        })
                    .abs()
                        < 1e-12
                );
                if selected[(j + 3) % 4] {
                    let n_other = 1 - n;
                    let orig = if j < 2 { min[n_other] } else { max[n_other] };
                    miter_error = miter_error.max(((p0[n_other] - orig).abs() - delta).abs());
                }
                for w in [0., 0.25, 0.5, 0.75, 1.] {
                    let u = seam0[0] + w * (seam1[0] - seam0[0]);
                    let p = f.region.surface().jet_ordered(u, t, 0).unwrap()[0][0];
                    radial_error =
                        radial_error.max(((p[n] - center).hypot(p[2] - zc) - radius).abs());
                    if do_reference {
                        writeln!(&mut evidence, "P {} {} {}", p[0], p[1], p[2]).unwrap();
                    }
                }
                assert!((p0[2] - p1[2]).abs() < 1e-12);
            }
        }
        println!(
            "top mask={mask}, volume={}, area={}, topology {}F/{}E/{}V",
            m.volume_mm3,
            m.area_mm2,
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count()
        );
    }
    assert!(worst <= 1e-7);
    assert!(radial_error < 1e-10);
    assert!(miter_error < 1e-10);
    println!("whole seam bound {worst:e}, radial residual {radial_error:e}, miter residual {miter_error:e}");
    if let Ok(path) = std::env::var("WX_TOP_CHAIN_FILLET") {
        std::fs::write(path, evidence).unwrap();
    }
}

#[test]
fn collapsed_or_invalid_top_chain_refused() {
    let source = OrthogonalBoxSolid::new([0.; 3], [2., 3., 4.]).unwrap();
    let before = source.shell().faces().to_vec();
    for (selection, radius) in [
        ([false; 4], 0.3),
        ([true; 4], 0.),
        ([true; 4], 1.),
        ([true; 4], -0.1),
        ([true; 4], f64::NAN),
        ([true; 4], f64::INFINITY),
    ] {
        assert!(source.fillet_top_edges(selection, radius).is_err());
    }
    assert_eq!(source.shell().faces(), before);
}
