use witness_x::{
    intersection::PcurveError,
    sewing::NativeSewError,
    solid_fillet::{OrthogonalBoxSolid, SolidFilletError},
};
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn norm(v: [f64; 3]) -> f64 {
    dot(v, v).sqrt()
}
#[test]
fn exact_nonlinear_true_rolling_envelope_matches_original_contacts_and_generic_sewing_refuses() {
    let s = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let before = s.shell().clone();
    let top = &s.shell().faces()[5];
    let selected = top.arcs[0].edge_id;
    let lambda = 0.25_f64;
    let k = 40. / (1. - lambda * lambda / 30.);
    let result = s
        .build_nonlinear_rational_rolling_south_top_envelope(selected, 1., lambda)
        .unwrap();
    assert!(result.matches_source(&s));
    assert_eq!(s.shell(), &before);
    let faces = result.faces();
    assert_eq!(faces.len(), 7);
    assert!(matches!(
        result.verify_sewing(),
        Err(NativeSewError::Seam {
            edge_id: 100101,
            source: PcurveError::UnsupportedDegree
        })
    ));
    let closed = s
        .fillet_nonlinear_rational_rolling_south_top_edge(selected, 1., lambda)
        .unwrap();
    assert_eq!(closed.shell().genus(), 0);
    let planned_ids: std::collections::BTreeSet<_> = faces
        .iter()
        .flat_map(|f| f.arcs.iter().map(|a| a.edge_id))
        .collect();
    assert_eq!(
        before
            .edges()
            .iter()
            .filter(|e| planned_ids.contains(&e.id))
            .count(),
        7
    );
    for f in before.faces() {
        let o = faces.iter().find(|o| o.id == f.id).unwrap();
        assert_eq!(o.region.surface(), f.region.surface());
        if [4, 5].contains(&f.id) {
            assert_eq!(o, f);
        }
    }
    let band = faces.iter().find(|f| f.id == 7).unwrap();
    assert_eq!(band.region.surface().axes().0.degree(), 9);
    let mut radius = 0_f64;
    let mut envelope = 0_f64;
    let mut normal = 0_f64;
    let mut contact = 0_f64;
    let mut end = 0_f64;
    let mut dx = f64::INFINITY;
    for i in 0..=24 {
        let t = i as f64 / 24.;
        let q = lambda * t * (1. - t);
        let slope = 2. * q / (1. - q * q);
        let xc = k * (t - lambda * lambda * (t.powi(3) / 3. - t.powi(4) / 2. + t.powi(5) / 5.));
        let r = 1. + k * lambda * (t * t - 2. * t.powi(3) / 3.);
        let c = [xc, r, 20. - r];
        for j in 0..=24 {
            let v = j as f64 / 24.;
            let jet = band.region.surface().jet_ordered(t, v, 1).unwrap();
            let p = jet[0][0];
            let delta = std::array::from_fn(|n| p[n] - c[n]);
            radius = radius.max((norm(delta) - r).abs());
            envelope = envelope.max((dot(delta, [1., slope, -slope]) + r * slope).abs());
            let n = cross(jet[1][0], jet[0][1]);
            normal = normal.max(norm(cross(n, delta)) / (norm(n) * norm(delta)));
            dx = dx.min(jet[1][0][0]);
            if j == 0 || j == 24 {
                let face = if j == 0 { 3 } else { 6 };
                let uv = if j == 0 {
                    [(20. - r) / 20., xc / 40.]
                } else {
                    [xc / 40., r / 30.]
                };
                let o = faces
                    .iter()
                    .find(|f| f.id == face)
                    .unwrap()
                    .region
                    .surface()
                    .jet_ordered(uv[0], uv[1], 0)
                    .unwrap()[0][0];
                contact = contact.max(norm(std::array::from_fn(|n| p[n] - o[n])));
            }
            if i == 0 || i == 24 {
                end = end.max((p[0] - if i == 0 { 0. } else { 40. }).abs());
            }
        }
    }
    // Actual candidate surface integration; no sewn-shell mass is reported.
    fn simpson(f: impl Fn(f64) -> f64) -> f64 {
        (0..=200)
            .map(|i| {
                f(i as f64 / 200.)
                    * if i == 0 || i == 200 {
                        1.
                    } else if i % 2 == 0 {
                        2.
                    } else {
                        4.
                    }
            })
            .sum::<f64>()
            / 600.
    }
    let surf = band.region.surface();
    let loss = simpson(|t| {
        simpson(|v| {
            let j = surf.jet_ordered(t, v, 1).unwrap();
            (20. - j[0][0][2]) * (j[1][0][0] * j[0][1][1] - j[0][1][0] * j[1][0][1])
        })
    });
    let band_area = simpson(|t| {
        simpson(|v| {
            let j = surf.jet_ordered(t, v, 1).unwrap();
            norm(cross(j[1][0], j[0][1]))
        })
    });
    let cap = faces.iter().find(|f| f.id == 6).unwrap();
    let strip = simpson(|t| {
        let j = cap.region.loops()[0][0].jet(t).unwrap();
        30. * j[0][1] * 40. * j[1][0]
    });
    let r_end = surf.jet_ordered(1., 1., 0).unwrap()[0][0][1];
    let volume = 24000. - loss;
    let area =
        5200. - 2. * strip - (1. - std::f64::consts::PI / 4.) * (1. + r_end * r_end) + band_area;
    assert!((volume - 23927.34233330008).abs() < 1e-6);
    assert!((area - 5150.027658713595).abs() < 1e-5);
    assert!((result.analytic_volume_mm3() - volume).abs() < 1e-6);
    assert!((result.analytic_area_mm2() - area).abs() < 1e-5);
    println!("NATIVE_NONLINEAR_CANDIDATE {:.17} {:.17}", volume, area);
    eprintln!("nonlinear preview r_end={r_end:.12}, radius {radius:.3e}, envelope {envelope:.3e}, normal {normal:.3e}, contact {contact:.3e}, end-plane {end:.3e}, min X derivative {dx:.9}, analytic lower bound {:.9}, actual degree sewing refusal",result.world_x_derivative_lower_bound_mm());
    assert!(
        radius < 1e-11
            && envelope < 1e-11
            && normal < 1e-11
            && contact < 1e-11
            && end < 1e-11
            && dx >= result.world_x_derivative_lower_bound_mm()
            && result.world_x_derivative_lower_bound_mm() > 0.
    );
    assert!(matches!(
        s.fillet_nonlinear_rational_rolling_south_top_edge(selected, 1., 1.),
        Err(SolidFilletError::InvalidInput)
    ));
    assert!(matches!(
        s.fillet_nonlinear_rational_rolling_south_top_edge(top.arcs[1].edge_id, 1., lambda),
        Err(SolidFilletError::InvalidInput)
    ));
}
