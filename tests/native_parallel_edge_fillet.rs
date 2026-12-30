use witness_x::{
    shell_boolean::measure_shell, solid_fillet::OrthogonalBoxSolid, trim::TrimLocation,
};

#[test]
fn selective_unequal_parallel_edge_fillet_preserves_original_supports() {
    use std::fmt::Write;
    let min = [-1.2_f64, 0.6, -0.4];
    let max = [2.8_f64, 3.6, 1.8];
    let source = OrthogonalBoxSolid::new(min, max).unwrap();
    let original = source.shell().faces().to_vec();
    let mut evidence = String::new();
    let mut worst = 0_f64;
    let mut normal_error = 0_f64;
    // All nonempty subsets, with unequal radii by corner. Explicitly exercise
    // one, adjacent, opposite, triple and four distinct native edge selections.
    for mask in 1..16 {
        let rs = [0.31, 0.47, 0.23, 0.52];
        let selected = std::array::from_fn(|k| ((mask & (1 << k)) != 0).then_some(rs[k]));
        let rounded = source.fillet_parallel_z_edges(selected).unwrap();
        assert!(rounded.matches_source(&source));
        assert_eq!(source.shell().faces(), original);
        let shell = rounded.shell();
        let n = selected.iter().flatten().count();
        assert_eq!(shell.faces().len(), 6 + n);
        assert_eq!(shell.edges().len(), 12 + 3 * n);
        assert_eq!(shell.vertex_count(), 8 + 2 * n);
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.euler_characteristic(), 2);
        for f in &original {
            let target = &shell.faces()[(f.id - 1) as usize];
            assert_eq!(target.region.surface(), f.region.surface());
            assert_eq!(target.id, f.id);
        }
        let pi = std::f64::consts::PI;
        let width = max[0] - min[0];
        let depth = max[1] - min[1];
        let h = max[2] - min[2];
        let area2d =
            width * depth - (1. - pi / 4.) * selected.iter().flatten().map(|r| r * r).sum::<f64>();
        let perimeter =
            2. * (width + depth) - (2. - pi / 2.) * selected.iter().flatten().sum::<f64>();
        let m = measure_shell(shell).unwrap();
        assert!((m.volume_mm3 - area2d * h).abs() < 1e-6);
        assert!((m.area_mm2 - (2. * area2d + h * perimeter)).abs() < 1e-6);
        let corners = [0_u64, 1, 3, 2];
        for (k, &c) in corners.iter().enumerate() {
            let id = 1000 * (c + 1) + (c + 5);
            let retained = shell.edges().iter().any(|e| e.id == id);
            assert_eq!(retained, selected[k].is_none());
            let u = if c & 1 == 0 { 0.0001 } else { 0.9999 };
            let v = if c & 2 == 0 { 0.0001 } else { 0.9999 };
            let cap = &shell.faces()[5];
            assert_eq!(
                cap.region.classify([u, v]).unwrap(),
                if selected[k].is_some() {
                    TrimLocation::Outside
                } else {
                    TrimLocation::Inside
                }
            );
        }
        for edge in shell.edges() {
            assert_eq!(
                edge.uses[0].vertices,
                [edge.uses[1].vertices[1], edge.uses[1].vertices[0]]
            );
            worst = worst.max(edge.evidence.lift_gap_bound_mm);
        }
        let do_reference = matches!(mask, 1 | 3 | 5 | 7 | 15);
        if do_reference {
            writeln!(
                &mut evidence,
                "CASE {} {} {} {} {} {} {} {} {} {} {} {}",
                min[0],
                min[1],
                min[2],
                max[0],
                max[1],
                max[2],
                selected[0].unwrap_or(0.),
                selected[1].unwrap_or(0.),
                selected[2].unwrap_or(0.),
                selected[3].unwrap_or(0.),
                m.volume_mm3,
                m.area_mm2
            )
            .unwrap();
        }
        for (k, &c) in corners.iter().enumerate() {
            let Some(r) = selected[k] else { continue };
            let cx = if c & 1 == 0 { min[0] + r } else { max[0] - r };
            let cy = if c & 2 == 0 { min[1] + r } else { max[1] - r };
            let strip = shell.faces().iter().find(|f| f.id == 7 + k as u64).unwrap();
            for i in 0..=8 {
                for j in 0..=4 {
                    let jet = strip
                        .region
                        .surface()
                        .jet_ordered(i as f64 / 8., j as f64 / 4., 1)
                        .unwrap();
                    let p = jet[0][0];
                    assert!(((p[0] - cx).hypot(p[1] - cy) - r).abs() < 1e-10);
                    let u = jet[1][0];
                    let v = jet[0][1];
                    let nx = u[1] * v[2] - u[2] * v[1];
                    let ny = u[2] * v[0] - u[0] * v[2];
                    let cosine = (nx * (p[0] - cx) + ny * (p[1] - cy)) / (nx.hypot(ny) * r);
                    normal_error = normal_error.max((1. - cosine).abs());
                    assert!(cosine > 0.9999999999);
                    if do_reference {
                        writeln!(&mut evidence, "P {} {} {}", p[0], p[1], p[2]).unwrap();
                    }
                }
            }
        }
        println!(
            "mask={mask}, volume={}, area={}, topology {}F/{}E/{}V",
            m.volume_mm3,
            m.area_mm2,
            shell.faces().len(),
            shell.edges().len(),
            shell.vertex_count()
        );
    }
    assert!(worst <= 1e-7);
    println!("whole seam bound {worst:e}, max outward normal cosine error {normal_error:e}");
    if let Ok(path) = std::env::var("WX_PARALLEL_EDGE_FILLET") {
        std::fs::write(path, evidence).unwrap();
    }
}

#[test]
fn interfering_or_empty_selection_refuses_atomically() {
    let source = OrthogonalBoxSolid::new([0.; 3], [2., 3., 4.]).unwrap();
    let before = source.shell().faces().to_vec();
    for radii in [
        [None; 4],
        [Some(0.), None, None, None],
        [Some(-0.1), None, None, None],
        [Some(f64::NAN), None, None, None],
        [Some(1.2), Some(0.8), None, None],
        [None, Some(2.1), None, None],
        [Some(1.9), None, None, Some(1.2)],
    ] {
        assert!(source.fillet_parallel_z_edges(radii).is_err());
    }
    assert_eq!(source.shell().faces(), before);
}
