#[path = "support/graph_slab.rs"]
mod fixture;
use fixture::{fixture, point, quadrature, side_uv};
use witness_x::{
    graph_lens::{build_graph_slab, GraphSlabError},
    nurbs::Surface,
    Point,
};
fn gap(a: Point, b: Point) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[test]
fn forty_six_face_curved_graph_slabs_are_certified_and_match_quadrature() {
    for case in 0..40 {
        let (lower, upper, axes) = fixture(case);
        let solid = build_graph_slab(&lower, &upper, axes, 0.001)
            .unwrap_or_else(|e| panic!("case {case}: {e:?}"));
        assert!(solid.enclosure_verified());
        let shell = solid.shell();
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.genus()
            ),
            (6, 12, 8, 0)
        );
        assert_eq!(shell.euler_characteristic(), 2);
        let l = shell
            .faces()
            .iter()
            .find(|f| f.id == solid.lower_face_id())
            .unwrap();
        let u = shell
            .faces()
            .iter()
            .find(|f| f.id == solid.upper_face_id())
            .unwrap();
        assert_eq!(l.region.surface(), &lower);
        assert_eq!(u.region.surface(), &upper);
        let [lo, hi] = solid.volume_bounds_mm3();
        let reference = quadrature(&lower, &upper, axes);
        assert!(lo <= reference + 1e-10 && hi >= reference - 1e-10);
        assert!((hi - lo) / reference < 1e-12);
        let center = point(&lower, 0.5, 0.5);
        use witness_x::graph_lens::GraphLensPointLocation::*;
        let top = point(&upper, 0.5, 0.5);
        let mut query = center;
        query[axes[2]] = 0.5 * (center[axes[2]] + top[axes[2]]);
        assert_eq!(solid.classify_point(query, 1e-6).unwrap().location, Inside);
        query[axes[2]] = top[axes[2]] + 1.;
        assert_eq!(solid.classify_point(query, 1e-6).unwrap().location, Outside);
        for k in 0..4 {
            let [a, b] = side_uv(k, 0.5);
            let l = point(&lower, a, b);
            let h = point(&upper, a, b);
            let mut wall = l;
            wall[axes[2]] = 0.5 * (l[axes[2]] + h[axes[2]]);
            let nu = lower.axes().0.pole_count();
            let nv = lower.axes().1.pole_count();
            let fixed = match k {
                0 => (axes[1], 0),
                1 => (axes[0], nu - 1),
                2 => (axes[1], (nv - 1) * nu),
                _ => (axes[0], 0),
            };
            wall[fixed.0] = lower.poles()[fixed.1][fixed.0];
            assert_eq!(solid.classify_point(wall, 1e-6).unwrap().location, Boundary);
        }

        for (k, id) in solid.side_face_ids().into_iter().enumerate() {
            let f = shell.faces().iter().find(|f| f.id == id).unwrap();
            let s = f.region.surface();
            for i in 0..=8 {
                for j in 0..=8 {
                    let t = i as f64 / 8.;
                    let w = j as f64 / 8.;
                    let [a, b] = side_uv(k, t);
                    let bottom = point(&lower, a, b);
                    let top = point(&upper, a, b);
                    let expected = std::array::from_fn(|z| bottom[z] + w * (top[z] - bottom[z]));
                    let jet = s.jet_ordered(t, w, 1).unwrap();
                    assert!(gap(expected, jet[0][0]) < 1e-10);
                    if i == 4 && j == 4 {
                        let normal =
                            cross(jet[1][0], jet[0][1]).map(|x| if f.reversed { -x } else { x });
                        let outward: [f64; 3] = std::array::from_fn(|d| {
                            if d == axes[2] {
                                0.
                            } else {
                                jet[0][0][d] - center[d]
                            }
                        });
                        assert!(normal.iter().zip(outward).map(|(a, b)| a * b).sum::<f64>() > 0.);
                    }
                }
            }
        }
        for (f, upper) in [(l, false), (u, true)] {
            let s = f.region.surface();
            let [a, b] = fixture::uv(s, 0.5, 0.5);
            let j = s.jet_ordered(a, b, 1).unwrap();
            let z = cross(j[1][0], j[0][1])[axes[2]] * if f.reversed { -1. } else { 1. };
            assert_eq!(z > 0., upper);
        }
    }
}
#[test]
fn invalid_projection_crossing_touching_and_invalid_input_refuse() {
    let (l, u, axes) = fixture(0);
    assert!(matches!(
        build_graph_slab(&u, &l, axes, 0.001),
        Err(GraphSlabError::HeightSeparation)
    ));
    assert!(matches!(
        build_graph_slab(&l, &l, axes, 0.001),
        Err(GraphSlabError::HeightSeparation)
    ));
    let mut poles = u.poles().to_vec();
    poles[0][axes[0]] += 0.125;
    let mismatched = Surface::new(
        u.axes().0.clone(),
        u.axes().1.clone(),
        poles,
        u.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        build_graph_slab(&l, &mismatched, axes, 0.001),
        Err(GraphSlabError::Projection)
    ));
    let mut poles = u.poles().to_vec();
    poles[0][axes[2]] = l.poles()[0][axes[2]];
    let touching = Surface::new(
        u.axes().0.clone(),
        u.axes().1.clone(),
        poles,
        u.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        build_graph_slab(&l, &touching, axes, 0.001),
        Err(GraphSlabError::HeightSeparation)
    ));
    assert!(build_graph_slab(&l, &u, [0, 0, 1], 0.001).is_err());
    assert!(build_graph_slab(&l, &u, axes, f64::NAN).is_err());
}

#[test]
fn mixed_height_order_rational_and_nonmonotone_support_refuse() {
    let (l, u, axes) = fixture(4);
    let mut p = u.poles().to_vec();
    let i = u.axes().0.pole_count() + 1;
    p[i][axes[2]] = l.poles()[i][axes[2]] - 1.;
    let crossed = Surface::new(
        u.axes().0.clone(),
        u.axes().1.clone(),
        p,
        u.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        build_graph_slab(&l, &crossed, axes, 0.001),
        Err(GraphSlabError::HeightSeparation)
    ));
    let mut weights = u.weights().to_vec();
    weights[0] = 0.5;
    let rational = Surface::new(
        u.axes().0.clone(),
        u.axes().1.clone(),
        u.poles().to_vec(),
        weights,
    )
    .unwrap();
    assert!(matches!(
        build_graph_slab(&l, &rational, axes, 0.001),
        Err(GraphSlabError::UnsupportedSupport)
    ));
    let mut p = l.poles().to_vec();
    let n = l.axes().0.pole_count();
    for row in p.chunks_exact_mut(n) {
        row[1][axes[0]] = row[0][axes[0]];
    }
    let collapsed = Surface::new(
        l.axes().0.clone(),
        l.axes().1.clone(),
        p,
        l.weights().to_vec(),
    )
    .unwrap();
    assert!(matches!(
        build_graph_slab(&collapsed, &u, axes, 0.001),
        Err(GraphSlabError::Projection)
    ));
}
