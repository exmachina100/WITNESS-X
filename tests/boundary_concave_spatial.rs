use witness_x::{
    boundary::{
        fill_concave_spatial_boundary_curves, fill_concave_spatial_closed_curve,
        ConcaveSpatialClosure, ConcaveSpatialFillError, PlaneFrame, SpatialRegionEdge,
    },
    nurbs::{Axis, IsoCurve},
};
fn frame(turned: bool) -> PlaneFrame {
    if turned {
        PlaneFrame {
            origin_mm: [-2., 5., 8.],
            u_direction: [0., 1., 0.],
            v_direction: [0., 0., 1.],
        }
    } else {
        PlaneFrame {
            origin_mm: [2., 1., -3.],
            u_direction: [1., 0., 0.],
            v_direction: [0., 1., 0.],
        }
    }
}
fn fixture(k: usize, closed: bool) -> (Vec<IsoCurve>, PlaneFrame) {
    // U-shaped endpoint projection has no star center; both sides of
    // the inward notch must remain distinct. Bow all original edges
    // inward, not merely out of the projection plane.
    let f = frame(k % 4 >= 2);
    let size = 1. + 0.02 * k as f64;
    let mut v: Vec<[f64; 2]> = vec![
        [0., 0.],
        [8., 0.],
        [8., 7.],
        [5., 7.],
        [5., 3.],
        [3., 3.],
        [3., 7.],
        [0., 7.],
    ];
    if k % 2 == 1 {
        v.reverse();
    }
    let sign = if k % 2 == 1 { -1. } else { 1. };
    let n = if k % 4 >= 2 {
        [1., 0., 0.]
    } else {
        [0., 0., 1.]
    };
    let world = |p: [f64; 2], z: f64| {
        std::array::from_fn(|d| {
            f.origin_mm[d]
                + size * p[0] * f.u_direction[d]
                + size * p[1] * f.v_direction[d]
                + z * n[d]
        })
    };
    let ends: Vec<_> = v
        .iter()
        .copied()
        .enumerate()
        .map(|(i, p)| world(p, 0.07 * (i as f64).sin() + 0.02 * k as f64))
        .collect();
    let mut p = Vec::new();
    let mut w = Vec::new();
    let mut out = Vec::new();
    for i in 0..v.len() {
        let j = (i + 1) % v.len();
        let a = v[i];
        let b = v[j];
        let d = [b[0] - a[0], b[1] - a[1]];
        let len = d[0].hypot(d[1]);
        let mid = [
            (a[0] + b[0]) * 0.5 - sign * d[1] / len * 0.04,
            (a[1] + b[1]) * 0.5 + sign * d[0] / len * 0.04,
        ];
        let poles = vec![ends[i], world(mid, 0.3 + 0.02 * i as f64), ends[j]];
        let weights = vec![1., 0.65 + 0.015 * (k % 10) as f64, 1.];
        if closed {
            p.extend(&poles[..2]);
            w.extend(&weights[..2]);
        } else {
            let a = -2. + i as f64;
            let b = a + 1.5 + 0.1 * i as f64;
            out.push(
                IsoCurve::new(
                    Axis::new(2, vec![a, a, a, b, b, b]).unwrap(),
                    poles,
                    weights,
                )
                .unwrap(),
            );
        }
    }
    if closed {
        p.push(ends[0]);
        w.push(1.);
        let mut knots = vec![-2.; 3];
        for i in 1..8 {
            knots.extend([-2. + i as f64 * 1.5; 2]);
        }
        knots.extend([10.; 3]);
        out.push(IsoCurve::new(Axis::new(2, knots).unwrap(), p, w).unwrap());
    }
    (out, f)
}
fn check(fill: &ConcaveSpatialClosure, source: &[IsoCurve]) {
    assert_eq!(fill.regions.len(), 6);
    assert_eq!(fill.diagonals.len(), 5);
    assert!(fill.max_boundary_gap_mm <= 1e-8);
    assert!(fill.max_diagonal_gap_mm <= 1e-8);
    for d in &fill.diagonals {
        assert_eq!(d.stations, 33);
        for [region, edge] in d.sides {
            let r = &fill.regions[region];
            let SpatialRegionEdge::Diagonal { vertices: [a, b] } = r.edges[edge] else {
                panic!("invalid diagonal mapping")
            };
            assert_eq!([a.min(b), a.max(b)], d.vertices);
            for i in 0..=16 {
                let t = i as f64 / 16.;
                let patch = r
                    .closure
                    .ring
                    .iter()
                    .find(|p| {
                        p.source_curve_index == edge
                            && (p.source_range[0]..=p.source_range[1]).contains(&t)
                    })
                    .unwrap();
                let p = patch.patch.surface.jet_ordered(t, 0., 0).unwrap()[0][0];
                let expected: [f64; 3] = std::array::from_fn(|k| {
                    (1. - t) * fill.arc_vertices_mm[a][k] + t * fill.arc_vertices_mm[b][k]
                });
                assert!(p
                    .into_iter()
                    .zip(expected)
                    .all(|(x, y)| (x - y).abs() <= 1e-8));
            }
        }
    }
    let mut ranges = vec![Vec::new(); source.len()];
    for region in &fill.regions {
        for ring in &region.closure.ring {
            assert!(ring.patch.projected_normal_lower_bound > 0.);
            let SpatialRegionEdge::Boundary { source_curve, .. } =
                region.edges[ring.source_curve_index]
            else {
                continue;
            };
            ranges[source_curve].push(ring.source_range);
            let [a, b] = ring.source_range;
            for j in 0..=8 {
                let t = if j == 8 {
                    b
                } else {
                    a + (b - a) * j as f64 / 8.
                };
                let p = ring.patch.surface.jet_ordered(t, 0., 0).unwrap()[0][0];
                let q = source[source_curve].jet_ordered(t, 0).unwrap()[0];
                assert!(p.iter().zip(q).all(|(x, y)| (x - y).abs() <= 1e-8));
            }
        }
    }
    for (ranges, c) in ranges.iter_mut().zip(source) {
        ranges.sort_by(|a, b| a[0].total_cmp(&b[0]));
        assert_eq!(ranges.first().unwrap()[0], c.axis().domain()[0]);
        assert_eq!(ranges.last().unwrap()[1], c.axis().domain()[1]);
        for w in ranges.windows(2) {
            assert_eq!(w[0][1], w[1][0]);
        }
    }
}
#[test]
fn forty_nonstar_spatial_curved_loops_exact_boundaries_and_topology() {
    for i in 0..40 {
        let closed = i % 3 == 0;
        let (c, f) = fixture(i, closed);
        let snapshot = c.clone();
        let s = if closed {
            fill_concave_spatial_closed_curve(&c[0], f, 0.4)
        } else {
            fill_concave_spatial_boundary_curves(&c, f, 0.4)
        }
        .unwrap_or_else(|e| panic!("case {i}: {e:?}"));
        assert_eq!(c, snapshot);
        check(&s, &c);
    }
}
#[test]
fn refuses_open_and_unresolved_overlapping_region_hulls() {
    let (mut c, f) = fixture(0, false);
    let mut p = c[0].poles().to_vec();
    p[1][1] += 6.; // control hull reaches across other ear regions
    c[0] = IsoCurve::new(c[0].axis().clone(), p, c[0].weights().to_vec()).unwrap();
    assert!(matches!(
        fill_concave_spatial_boundary_curves(&c, f, 0.4),
        Err(ConcaveSpatialFillError::RegionHullUnresolved { .. })
    ));
    let (mut c, f) = fixture(0, false);
    let mut p = c[0].poles().to_vec();
    p[0][0] += 0.2;
    c[0] = IsoCurve::new(c[0].axis().clone(), p, c[0].weights().to_vec()).unwrap();
    assert!(
        matches!(fill_concave_spatial_boundary_curves(&c,f,0.4),Err(ConcaveSpatialFillError::OpenLoop{gap_mm,..}) if gap_mm>0.19)
    );
    let (c, f) = fixture(0, false);
    assert!(fill_concave_spatial_boundary_curves(&c, f, 1.).is_err());
}

#[test]
fn crossing_endpoint_polygon_is_refused_before_region_construction() {
    let f = frame(false);
    let p = [
        [0., 0., 1.],
        [6., 6., 2.],
        [0., 6., 3.],
        [6., 0., 4.],
        [0., 0., 1.],
    ];
    let c = IsoCurve::new(
        Axis::new(1, vec![0., 0., 1., 2., 3., 4., 4.]).unwrap(),
        p.to_vec(),
        vec![1.; 5],
    )
    .unwrap();
    assert!(matches!(
        fill_concave_spatial_closed_curve(&c, f, 0.4),
        Err(ConcaveSpatialFillError::ProjectionNotSimple { .. })
    ));
}

// Flip the projected midpoint bow while keeping the actual spatial
// height and source parameterization intact.
fn outward(c: &IsoCurve, frame: PlaneFrame, mixed: bool) -> IsoCurve {
    let mut poles = c.poles().to_vec();
    for i in (1..poles.len() - 1).step_by(2) {
        if mixed && (i / 2) % 2 == 1 {
            continue;
        }
        let delta: [f64; 3] =
            std::array::from_fn(|k| poles[i][k] - (poles[i - 1][k] + poles[i + 1][k]) * 0.5);
        let du = delta
            .into_iter()
            .zip(frame.u_direction)
            .map(|(a, b)| a * b)
            .sum::<f64>();
        let dv = delta
            .into_iter()
            .zip(frame.v_direction)
            .map(|(a, b)| a * b)
            .sum::<f64>();
        for (k, p) in poles[i].iter_mut().enumerate() {
            *p -= 2. * (du * frame.u_direction[k] + dv * frame.v_direction[k]);
        }
    }
    IsoCurve::new(c.axis().clone(), poles, c.weights().to_vec()).unwrap()
}

#[test]
fn outward_bowed_nonstar_spatial_outlines_preserve_exact_curves() {
    let mut min_margin = f64::INFINITY;
    let mut max_gap = 0.0_f64;
    let mut max_diagonal = 0.0_f64;
    for k in [0, 1, 2, 3] {
        let closed = k % 2 == 0;
        let (old, f) = fixture(k, closed);
        let c: Vec<_> = old
            .iter()
            .enumerate()
            .map(|(i, x)| {
                if k == 3 && i % 2 == 1 {
                    x.clone()
                } else {
                    outward(x, f, k >= 2)
                }
            })
            .collect();
        let fill = if closed {
            fill_concave_spatial_closed_curve(&c[0], f, 0.4)
        } else {
            fill_concave_spatial_boundary_curves(&c, f, 0.4)
        }
        .unwrap_or_else(|e| panic!("outward case {k}: {e:?}"));
        assert!(fill
            .minimum_hull_margin_normalized
            .is_some_and(|x| x > 1e-10));
        min_margin = min_margin.min(fill.minimum_hull_margin_normalized.unwrap());
        max_gap = max_gap.max(fill.max_boundary_gap_mm);
        max_diagonal = max_diagonal.max(fill.max_diagonal_gap_mm);
        check(&fill, &c);
    }
    println!("OUTWARD-CS native_loops=4 min_normalized_hull_margin={min_margin:.12e} max_boundary_gap_mm={max_gap:.12e} max_diagonal_gap_mm={max_diagonal:.12e}");
}
