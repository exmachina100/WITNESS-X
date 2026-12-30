use witness_x::{
    differential::{
        offset_health::{
            audit_surface_offset_global, audit_surface_offset_health, OffsetGlobalSpec,
            OffsetGlobalState, OffsetHealthSpec, OffsetHealthState,
        },
        offset_sample,
    },
    nurbs::{Axis, Surface},
};

fn health(distance_mm: f64) -> OffsetHealthSpec {
    OffsetHealthSpec {
        distance_mm,
        uv: None,
        max_boxes: 16_384,
        max_depth: 20,
    }
}

fn spec(d: f64) -> OffsetGlobalSpec {
    OffsetGlobalSpec {
        local: health(d),
        max_pair_checks: 16_384,
        max_pair_depth: 20,
    }
}

fn rational_graph() -> Surface {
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

// Independent explicit basis for the original clamped quadratic knot
// vector [0,0,0,1/2,1,1,1], not a refitted surface or kernel jet.
fn basis(t: f64) -> ([f64; 4], [f64; 4]) {
    let q = if t <= 0.5 { t } else { 1. - t };
    let mut b = [(1. - 2. * q).powi(2), 4. * q - 6. * q * q, 2. * q * q, 0.];
    let mut d = [-4. + 8. * q, 4. - 12. * q, 4. * q, 0.];
    if t > 0.5 {
        b.reverse();
        d.reverse();
        d.iter_mut().for_each(|x| *x = -*x);
    }
    (b, d)
}
fn independent_offset(s: &Surface, u: f64, v: f64, d: f64) -> [f64; 3] {
    let (bu, du) = basis((u + 2.) / 5.);
    let (bv, dv) = basis((v - 4.) / 4.);
    let mut h = [[0.; 4]; 3];
    for j in 0..4 {
        for i in 0..4 {
            let w = s.weights()[4 * j + i];
            let p = s.poles()[4 * j + i];
            let g = [bu[i] * bv[j], du[i] * bv[j] / 5., bu[i] * dv[j] / 4.];
            for a in 0..3 {
                for (k, value) in p.iter().chain(std::iter::once(&1.)).enumerate() {
                    h[a][k] += g[a] * w * value;
                }
            }
        }
    }
    let p: [f64; 3] = std::array::from_fn(|k| h[0][k] / h[0][3]);
    let u: [f64; 3] = std::array::from_fn(|k| (h[1][k] - p[k] * h[1][3]) / h[0][3]);
    let v: [f64; 3] = std::array::from_fn(|k| (h[2][k] - p[k] * h[2][3]) / h[0][3]);
    let n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    let l = n.iter().map(|x| x * x).sum::<f64>().sqrt();
    std::array::from_fn(|k| p[k] + d * n[k] / l)
}

#[test]
fn global_signed_offset_on_original_rational_four_cell_graph() {
    let s = rational_graph();
    let old = s.clone();
    for d in [-0.3, 0.3] {
        let r = audit_surface_offset_global(&s, spec(d)).unwrap();
        assert_eq!(r.state, OffsetGlobalState::CertifiedRectangle, "{r:?}");
        assert_eq!(s, old);
        assert!(r.checked_pairs > 0);
        assert!(r.monotone_pairs + r.separated_pairs > 0);
        assert!(r.unresolved.is_none() && r.witness.is_none());
        let mut max_gap = 0.0_f64;
        for i in 0..23 {
            for j in 0..19 {
                let u = -2. + 5. * (f64::from(i) + 0.267) / 23.;
                let v = 4. + 4. * (f64::from(j) + 0.493) / 19.;
                let actual = offset_sample(&s.jet(u, v).unwrap(), d).unwrap().point;
                let independent = independent_offset(&s, u, v, d);
                let gap = actual
                    .iter()
                    .zip(independent)
                    .map(|(a, b)| (a - b).powi(2))
                    .sum::<f64>()
                    .sqrt();
                max_gap = max_gap.max(gap);
            }
        }
        assert!(max_gap < 1e-11);
        eprintln!("437 independent original rational offset stations: maximum difference {max_gap:.9e} mm");
        eprintln!(
            "signed {d}: global true rational offset, {} checked pairs, {} monotone, {} separated",
            r.checked_pairs, r.monotone_pairs, r.separated_pairs
        );
    }
}

fn hairpin() -> Surface {
    hairpin_with(0.99)
}
fn hairpin_with(k: f64) -> Surface {
    // Analytic original polynomial (x,y,z) = (t²,t(1-k*t²),v), -1..1.
    // Injective: x equality gives t'=±t, and y has the same sign as t
    // for nonzero t because k<1. Native cubic Bernstein controls over t.
    let xs = [1., -1. / 3., -1. / 3., 1.];
    let ys = [
        -1. + k,
        -1. + k + (1. - 3. * k) * 2. / 3.,
        1. - k - (1. - 3. * k) * 2. / 3.,
        1. - k,
    ];
    let mut poles = Vec::new();
    for v in [0., 2.] {
        for i in 0..4 {
            poles.push([xs[i], ys[i], v]);
        }
    }
    Surface::new(
        Axis::new(3, vec![-1., -1., -1., -1., 1., 1., 1., 1.]).unwrap(),
        Axis::new(1, vec![0., 0., 2., 2.]).unwrap(),
        poles,
        vec![1.; 8],
    )
    .unwrap()
}
#[test]
fn locally_regular_true_offset_has_nonlocal_contact_from_embedded_hairpin() {
    let s = hairpin();
    let snapshot = s.clone();
    let a = 31. / 32.;
    let k = 0.99;
    let d = (1. - k * a * a) * f64::hypot(2. * a, 1. - 3. * k * a * a) / 2.;
    let r = audit_surface_offset_health(&s, health(d)).unwrap();
    assert_eq!(
        r.state,
        OffsetHealthState::CertifiedCells,
        "local audit {r:?}"
    );
    // Independent analytic contact at distinct interior stations.
    let left = offset_sample(&s.jet(-a, 1.).unwrap(), d).unwrap().point;
    let right = offset_sample(&s.jet(a, 1.).unwrap(), d).unwrap().point;
    assert!((left[0] - right[0]).abs() < 1e-12 && left[1].abs() < 1e-12 && right[1].abs() < 1e-12);
    let out = audit_surface_offset_global(&s, spec(d)).unwrap();
    assert_eq!(
        out.state,
        OffsetGlobalState::NonlocalContactWitness,
        "{out:?}"
    );
    assert_eq!(s, snapshot);
    let w = out.witness.unwrap();
    assert!(w.distance_upper_mm <= 1e-8 && (w.uv_a[0] - w.uv_b[0]).abs() > 1.);
    eprintln!("locally regular offset d={d:.15}, nonlocal witness {:?} {:?}, interval distance upper {:.9e} mm",w.uv_a,w.uv_b,w.distance_upper_mm);
}

#[test]
fn insufficient_pair_budget_and_discontinuous_normal_never_certify() {
    let mut x = spec(0.);
    x.max_pair_checks = 1;
    x.max_pair_depth = 0;
    let out = audit_surface_offset_global(&hairpin(), x).unwrap();
    assert_eq!(out.state, OffsetGlobalState::Unresolved);
    assert!(out.unresolved.is_some() && out.pending_pairs > 0);
    x.max_pair_depth = 20;
    let out = audit_surface_offset_global(&hairpin(), x).unwrap();
    assert_eq!(out.state, OffsetGlobalState::BudgetExhausted);
    assert_eq!(out.checked_pairs, 1);
    assert!(out.unresolved.is_some() && out.pending_pairs > 0);
    let focal = audit_surface_offset_global(&hairpin(), spec(0.5)).unwrap();
    assert_eq!(
        focal.state,
        OffsetGlobalState::LocalHealth(OffsetHealthState::WitnessRejected)
    );
    let s = Surface::new(
        Axis::new(1, vec![0., 0., 1., 2., 2.]).unwrap(),
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [2., 0., 1.],
            [0., 1., 0.],
            [1., 1., 0.],
            [2., 1., 1.],
        ],
        vec![1.; 6],
    )
    .unwrap();
    assert_eq!(
        audit_surface_offset_global(&s, spec(0.1)).unwrap().state,
        OffsetGlobalState::DiscontinuousNormal
    );
}

#[test]
fn nonprojectable_hairpin_certifies_by_local_and_disjoint_pair_regions() {
    // The source derivative reverses in both x/y, invalidating a single
    // projection monotonicity argument. Require actual cross-pair
    // separation and no adjacency skip for outward and zero offsets.
    for (k, d) in [(0.6, -0.02), (0.99, 0.)] {
        let s = hairpin_with(k);
        let r = audit_surface_offset_global(&s, spec(d)).unwrap();
        assert_eq!(r.state, OffsetGlobalState::CertifiedRectangle, "{r:?}");
        assert!(r.monotone_pairs > 1 && r.separated_pairs > 0, "{r:?}");
        let mut max_gap = 0.0_f64;
        for i in 0..65 {
            let u = -1. + 2. * f64::from(i) / 64.;
            let v = 0.73;
            let x = u * u;
            let y = u * (1. - k * u * u);
            let n = [1. - 3. * k * u * u, -2. * u];
            let l = f64::hypot(n[0], n[1]);
            let expected = [x + d * n[0] / l, y + d * n[1] / l, v];
            let actual = offset_sample(&s.jet(u, v).unwrap(), d).unwrap().point;
            let gap = actual
                .iter()
                .zip(expected)
                .map(|(a, b)| (a - b).powi(2))
                .sum::<f64>()
                .sqrt();
            max_gap = max_gap.max(gap);
        }
        assert!(max_gap < 1e-11);
        eprintln!("nonprojectable k={k} d={d}: {} checked pairs, {} monotone, {} disjoint, {} interval boxes, 65 analytic stations max gap {max_gap:.9e} mm",r.checked_pairs,r.monotone_pairs,r.separated_pairs,r.checked_interval_boxes);
    }
}

#[test]
fn containing_native_trim_rectangle_can_exclude_crossing_arm() {
    let source = hairpin();
    let a = 31. / 32.;
    let k = 0.99;
    let d = (1. - k * a * a) * f64::hypot(2. * a, 1. - 3. * k * a * a) / 2.;
    let mut request = spec(d);
    request.local.uv = Some([[-1., -0.5], [0.2, 1.8]]);
    let result = audit_surface_offset_global(&source, request).unwrap();
    assert_eq!(
        result.state,
        OffsetGlobalState::CertifiedRectangle,
        "{result:?}"
    );
    assert_eq!(result.uv, request.local.uv.unwrap());
    assert!(result.monotone_pairs > 0 && result.witness.is_none());
    eprintln!("same crossing-capable source: admitted original containing rectangle {:?}, {} checked pairs",result.uv,result.checked_pairs);
}
