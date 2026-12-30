//! J01: exact rational knot cells, conservative bounds, full pair coverage.
use witness_x::{
    enclosure::{BoundsRelation, SurfaceBounds},
    intersection::{
        native_knot_cells, screen_knot_cell_pairs, CellPairDisposition, CellPairScreenOptions,
        CellPairScreenState,
    },
    nurbs::{Axis, Surface},
};

/// Weighted, non-unit domains, repeated U knot, three U spans and two V spans.
fn source(offset: [f64; 3]) -> Surface {
    let u = Axis::new(2, vec![-3., -3., -3., -1., 0.5, 0.5, 4., 4., 4.]).unwrap();
    let v = Axis::new(2, vec![10., 10., 10., 13., 20., 20., 20.]).unwrap();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let mut p = vec![];
    let mut w = vec![];
    for j in 0..nv {
        for i in 0..nu {
            let (x, y) = (i as f64, j as f64);
            p.push([
                offset[0] + 10. * x,
                offset[1] + 8. * y,
                offset[2] + 0.7 * (x - 2.).powi(2) - 0.4 * x * y,
            ]);
            w.push(1. + 0.25 * ((i + 2 * j) % 3) as f64);
        }
    }
    Surface::new(u, v, p, w).unwrap()
}

#[test]
fn cells_keep_original_chart_and_jets_and_stay_inside_their_bounds() {
    let s = source([5., -7., 100.]);
    let cells = native_knot_cells(&s).unwrap();
    // The repeated knot at 0.5 must not create a zero-width cell.
    assert_eq!(cells.len(), 6);
    let us = [[-3., -1.], [-1., 0.5], [0.5, 4.]];
    let vs = [[10., 13.], [13., 20.]];
    for (k, c) in cells.iter().enumerate() {
        assert_eq!((c.id.u, c.id.v), (k % 3, k / 3));
        assert_eq!(c.native_uv, [us[k % 3], vs[k / 3]]);
        assert_eq!(c.surface.axes().0.pole_count(), 3);
        for a in 0..=8 {
            for b in 0..=8 {
                let f = |r: [f64; 2], t: i32| r[0] + (r[1] - r[0]) * f64::from(t) / 8.;
                let (x, y) = (f(c.native_uv[0], a), f(c.native_uv[1], b));
                assert!(c.bounds.contains(s.jet_ordered(x, y, 0).unwrap()[0][0]));
                // Derivatives in original native units, away from knots.
                if (1..8).contains(&a) && (1..8).contains(&b) {
                    let p = s.jet_ordered(x, y, 2).unwrap();
                    let q = c.surface.jet_ordered(x, y, 2).unwrap();
                    for i in 0..=2 {
                        for j in 0..=2 - i {
                            for m in 0..3 {
                                assert!((p[i][j][m] - q[i][j][m]).abs() < 1e-10);
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn every_pair_has_one_disposition_and_known_contact_is_never_pruned() {
    let a = source([0.; 3]);
    let b = Surface::new(
        Axis::new(1, vec![2., 2., 5., 9., 9.]).unwrap(),
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        // Vertical plane x=17 cutting through A.
        vec![
            [17., -5., -50.],
            [17., 10., -50.],
            [17., 40., -50.],
            [17., -5., 50.],
            [17., 10., 50.],
            [17., 40., 50.],
        ],
        vec![1.; 6],
    )
    .unwrap();
    let opts = CellPairScreenOptions::default();
    let r = screen_knot_cell_pairs(&a, &b, opts).unwrap();
    assert_eq!(r, screen_knot_cell_pairs(&a, &b, opts).unwrap());
    assert_eq!(r.state, CellPairScreenState::Unresolved);
    assert_eq!(r.records.len(), 12);
    let mut hits = 0;
    // Independent stations: roots of x_A(u,v)=17 by bisection on A alone.
    for k in 1..64 {
        let v = 10. + 10. * f64::from(k) / 64.;
        let x = |u: f64| a.jet_ordered(u, v, 0).unwrap()[0][0][0];
        let (mut l, mut h) = (-3., 4.);
        for _ in 0..80 {
            let m = 0.5 * (l + h);
            if x(m) < 17. {
                l = m
            } else {
                h = m
            }
        }
        let u = 0.5 * (l + h);
        let y = a.jet_ordered(u, v, 0).unwrap()[0][0][1];
        let bu = if y <= 10. {
            2. + 3. * (y + 5.) / 15.
        } else {
            5. + 4. * (y - 10.) / 30.
        };
        let kept = r.records.iter().any(|rec| {
            let CellPairDisposition::Unresolved { boxes, .. } = &rec.disposition else {
                return false;
            };
            boxes.iter().any(|c| {
                c.a_uv[0][0] - 1e-9 <= u
                    && u <= c.a_uv[0][1] + 1e-9
                    && c.a_uv[1][0] <= v
                    && v <= c.a_uv[1][1]
                    && c.b_uv[0][0] - 1e-9 <= bu
                    && bu <= c.b_uv[0][1] + 1e-9
            })
        });
        assert!(kept, "lost root u={u} v={v}");
        hits += 1;
    }
    assert_eq!(hits, 63);
    assert!(r.records.iter().any(|x| matches!(
        x.disposition,
        CellPairDisposition::SeparatedHull | CellPairDisposition::SeparatedSubdivided { .. }
    )));
}

#[test]
fn disjoint_supports_have_complete_certified_coverage() {
    let a = source([0.; 3]);
    // Same shape lifted: global hulls overlap, true gap is 6 mm in Z.
    let b = source([0., 0., 6.]);
    let global = |s: &Surface| SurfaceBounds::from_surface(s).unwrap();
    assert_eq!(
        global(&a).relation(&global(&b), 0.).unwrap(),
        BoundsRelation::Candidate
    );
    let opts = CellPairScreenOptions {
        node_budget: 65536,
        max_depth: 12,
        ..CellPairScreenOptions::default()
    };
    // At 0.02 mm the depth cap is too coarse: also disjoint, but not proven,
    // so it has to stay unresolved instead of being reported apart.
    let close = screen_knot_cell_pairs(&a, &source([0., 0., 0.02]), opts).unwrap();
    assert_eq!(close.state, CellPairScreenState::Unresolved);
    let r = screen_knot_cell_pairs(&a, &b, opts).unwrap();
    assert_eq!(r.state, CellPairScreenState::Separated);
    assert!(r.records.iter().all(|x| matches!(
        x.disposition,
        CellPairDisposition::SeparatedHull | CellPairDisposition::SeparatedSubdivided { .. }
    )));
}

#[test]
fn exhausted_budget_is_recorded_and_never_called_separation() {
    let a = source([0.; 3]);
    let b = source([0., 0., 0.5]);
    let r = screen_knot_cell_pairs(
        &a,
        &b,
        CellPairScreenOptions {
            node_budget: 9,
            ..CellPairScreenOptions::default()
        },
    )
    .unwrap();
    assert_eq!(r.state, CellPairScreenState::BudgetExhausted);
    assert_eq!(r.checked_nodes, 9);
    assert_eq!(r.records.len(), 36);
    assert!(r
        .records
        .iter()
        .any(|x| matches!(x.disposition, CellPairDisposition::BudgetExhausted { .. })));
    for bad in [
        CellPairScreenOptions {
            node_budget: 0,
            ..Default::default()
        },
        CellPairScreenOptions {
            max_depth: 13,
            ..Default::default()
        },
        CellPairScreenOptions {
            tolerance_mm: f64::NAN,
            ..Default::default()
        },
    ] {
        assert!(screen_knot_cell_pairs(&a, &b, bad).is_err());
    }
}

#[test]
fn bounds_cover_insertion_rounding_at_source_scale_near_the_origin() {
    // A long panel whose cells near x=0 have tiny local coordinates but
    // inherit rounding from distant poles. The local-size margin alone is
    // not evidence there; the pad must scale with the original support.
    let u = Axis::new(3, vec![0., 0., 0., 0., 0.3, 0.7, 1., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let poles = (0..2)
        .flat_map(|j| [-9e5, 3e5, 1e-3, 2e5, -7e5, 8e5].map(|x| [x, 10. * f64::from(j), 1e-6 * x]))
        .collect();
    let s = Surface::new(u, v, poles, vec![1.; 12]).unwrap();
    for c in native_knot_cells(&s).unwrap() {
        let hull: f64 = c
            .surface
            .poles()
            .iter()
            .map(|p| p[0])
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(c.bounds.max()[0] - hull >= 64. * f64::EPSILON * 9e5);
        assert_eq!(
            c.bounds.relation(&c.bounds, 0.).unwrap(),
            BoundsRelation::Candidate
        );
    }
}
