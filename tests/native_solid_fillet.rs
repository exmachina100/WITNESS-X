use witness_x::solid_fillet::CylinderRimSolid;

#[test]
fn solid_round_preserves_original_supports_and_volume() {
    let source = CylinderRimSolid::new([1.2, -0.7], -0.4, 3., 2.6, 0.23).unwrap();
    let snapshot = source.shell().faces().to_vec();
    let rounded = source.fillet_top(0.35).unwrap();
    assert_eq!(source.shell().faces(), snapshot);
    use witness_x::trim::TrimLocation;
    let side_uv = [0.5, 0.95];
    assert_eq!(
        source.shell().faces()[0].region.classify(side_uv).unwrap(),
        TrimLocation::Inside
    );
    assert_eq!(
        rounded.shell().faces()[0].region.classify(side_uv).unwrap(),
        TrimLocation::Outside
    );
    let cap_uv = [0.5 + 2.85 / 9., 0.5];
    assert_eq!(
        source.shell().faces()[5].region.classify(cap_uv).unwrap(),
        TrimLocation::Inside
    );
    assert_eq!(
        rounded.shell().faces()[5].region.classify(cap_uv).unwrap(),
        TrimLocation::Outside
    );
    let other = CylinderRimSolid::new([1.2, -0.7], -0.4, 3., 2.6, 0.24).unwrap();
    assert!(!rounded.matches_source(&other));
    assert_eq!(rounded.shell().faces().len(), 10);
    assert_eq!(rounded.shell().genus(), 0);
    assert_eq!(rounded.shell().euler_characteristic(), 2);
    assert!(rounded.matches_source(&source));
    for original in source.shell().faces() {
        let target = rounded
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == original.id)
            .unwrap();
        assert_eq!(target.region.surface(), original.region.surface());
    }
    let r = 0.35;
    let a = 3. - r;
    let h = 2.6;
    let volume = std::f64::consts::PI
        * (9. * (h - r) + a * a * r + a * std::f64::consts::PI * r * r / 2. + 2. * r * r * r / 3.);
    assert!((rounded.volume_mm3() - volume).abs() < 1e-6);
}

#[test]
fn invalid_fillet_refused() {
    let source = CylinderRimSolid::new([0., 0.], 0., 2., 3., 0.).unwrap();
    for r in [0., -1., 2., 3., f64::NAN] {
        assert!(source.fillet_top(r).is_err());
    }
}

#[test]
fn original_contacts_are_tangent_and_shell_matches_independent_area() {
    use witness_x::shell_boolean::measure_shell;
    let source = CylinderRimSolid::new([-0.5, 1.7], 2., 2.2, 3.7, -0.71).unwrap();
    let r = 0.24;
    let a = 2.2 - r;
    let rounded = source.fillet_top(r).unwrap();
    let shell = rounded.shell();
    let expected = std::f64::consts::PI
        * (2. * 2.2 * (3.7 - r)
            + 2.2 * 2.2
            + a * a
            + 2. * r * (a * std::f64::consts::FRAC_PI_2 + r));
    let actual = measure_shell(shell).unwrap();
    assert!((actual.area_mm2 - expected).abs() < 1e-6);
    let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let mut max_gap = 0_f64;
    let mut max_radius = 0_f64;
    let top_source = source.shell().faces()[5].region.surface();
    let mut max_normal = 0_f64;
    for k in 0..4 {
        let original = source.shell().faces()[k].region.surface();
        let fillet = shell.faces()[k + 6].region.surface();
        for i in 0..=40 {
            let t = i as f64 / 40.;
            let j = original.jet_ordered(t, (3.7 - r) / 3.7, 1).unwrap();
            let f = fillet.jet_ordered(t, 0., 1).unwrap();
            let gap = std::array::from_fn(|n| j[0][0][n] - f[0][0][n]);
            max_gap = max_gap.max(dot(gap, gap).sqrt());
            let n = cross(j[1][0], j[0][1]);
            let m = cross(f[1][0], f[0][1]);
            let diff = cross(n, m);
            max_normal = max_normal.max(dot(diff, diff).sqrt() / (dot(n, n) * dot(m, m)).sqrt());
            let top = fillet.jet_ordered(t, 1., 1).unwrap();
            let n = cross(top[1][0], top[0][1]);
            assert!(n[2] > 0.);
            assert!(n[0].hypot(n[1]) / n[2] < 1e-12);
            assert!((top[0][0][2] - 5.7).abs() < 1e-12);
            let p = top[0][0];
            let native = top_source
                .jet_ordered(
                    0.5 + (p[0] + 0.5) / (3. * 2.2),
                    0.5 + (p[1] - 1.7) / (3. * 2.2),
                    1,
                )
                .unwrap();
            let delta = std::array::from_fn(|n| p[n] - native[0][0][n]);
            max_gap = max_gap.max(dot(delta, delta).sqrt());
            for l in 0..=16 {
                let p = fillet.jet_ordered(t, l as f64 / 16., 1).unwrap()[0][0];
                let rho = (p[0] + 0.5).hypot(p[1] - 1.7);
                max_radius = max_radius.max(((rho - a).hypot(p[2] - (5.7 - r)) - r).abs());
            }
        }
    }
    let worst = shell
        .edges()
        .iter()
        .map(|e| {
            assert_eq!(
                e.uses[0].vertices,
                [e.uses[1].vertices[1], e.uses[1].vertices[0]]
            );
            e.evidence.lift_gap_bound_mm
        })
        .fold(0_f64, f64::max);
    assert!(worst < 1e-7);
    println!("whole_seam_bound={worst:e}");
    let ses = shell.edges().len();
    assert_eq!(ses, 20);
    assert_eq!(shell.vertex_count(), 12);
    println!(
        "volume={} area={} reference={} max_gap={} max_normal_sin={}",
        actual.volume_mm3, actual.area_mm2, expected, max_gap, max_normal
    );
    assert!(max_gap < 1e-10);
    assert!(max_normal < 1e-10);
    println!("max_section_radius_error={max_radius:e}");
    assert!(max_radius < 1e-10);
    assert!(shell.edges().iter().all(|edge| !(5..=8).contains(&edge.id)));
}
