//! Recovered red fixture for native heterogeneous top perimeter.
use witness_x::{
    sewing::{NativeHoledTrimShell, NativeSewUse},
    shell_boolean::measure_shell,
    solid_fillet::OrthogonalBoxSolid,
};

fn length(a: [f64; 3]) -> f64 {
    a.into_iter().fold(0., f64::hypot)
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn point_normal(shell: &NativeHoledTrimShell, use_: NativeSewUse, f: f64) -> ([f64; 3], [f64; 3]) {
    let face = shell.faces().iter().find(|x| x.id == use_.face_id).unwrap();
    let (ring, index) = shell.ring_arc(use_.face_id, use_.arc_index).unwrap();
    let c = &face.region.loops()[ring][index];
    let [lo, hi] = c.axis().domain();
    let fraction = if face.arcs[use_.arc_index].vertices == use_.vertices {
        f
    } else {
        1. - f
    };
    let uv = c.jet(lo + (hi - lo) * fraction).unwrap()[0];
    let j = face.region.surface().jet_ordered(uv[0], uv[1], 1).unwrap();
    (
        j[0][0],
        cross(j[1][0], j[0][1]).map(|x| if face.reversed { -x } else { x }),
    )
}

// Geometric distance to exact quarter-cylinder; avoids inverse horizontal
// inset singularity at top. Wrong quadrant also rejected at physical tolerance.
fn boundary(side: usize, radii: [f64; 4], p: [f64; 3]) -> f64 {
    let r = radii[side];
    let d = match side {
        0 => p[1],
        1 => 40. - p[0],
        2 => 30. - p[1],
        _ => p[0],
    };
    let a = d - r;
    let b = p[2] - 20. + r;
    (a.hypot(b) - r).abs().max(a.max(0.)).max((-b).max(0.))
}
#[test]
fn all_four_distinct_and_three_selected_edges_preserve_material_and_source() {
    for (case, (offset, r, v, a)) in [
        (
            [0.; 3],
            [2., 3., 4., 1.],
            23770.10819487721,
            5039.691343712345,
        ),
        (
            [17.25, -11.5, 5.75],
            [4., 1., 3., 2.],
            23757.64160208639,
            5034.632231205913,
        ),
        (
            [0.; 3],
            [2., 3., 4., 0.],
            23775.688071807954,
            5051.133819005337,
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let source = OrthogonalBoxSolid::new(
            offset,
            std::array::from_fn(|i| offset[i] + [40., 30., 20.][i]),
        )
        .unwrap();
        let old = source.shell().faces().to_vec();
        let result = source
            .fillet_top_edges_heterogeneous(r.map(|x| (x > 0.).then_some(x)))
            .unwrap();
        let shell = result.shell();
        assert!(result.matches_source(&source));
        assert_eq!(source.shell().faces(), old);
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(
            shell.faces().len(),
            6 + 2 * r.iter().filter(|&&x| x > 0.).count()
        );
        for f in &old {
            let g = shell.faces().iter().find(|g| g.id == f.id).unwrap();
            assert_eq!(f.region.surface(), g.region.surface());
            assert_eq!(f.reversed, g.reversed);
        }
        assert_eq!(*shell.faces().iter().find(|f| f.id == 5).unwrap(), old[4]);
        for (k, radius) in r.iter().enumerate() {
            if *radius > 0. {
                let l = shell.faces().iter().find(|f| f.id == 7 + k as u64).unwrap();
                let u = shell
                    .faces()
                    .iter()
                    .find(|f| f.id == 11 + k as u64)
                    .unwrap();
                assert_eq!(l.region.surface(), u.region.surface());
            }
        }
        let m = measure_shell(shell).unwrap();
        assert!((m.volume_mm3 - v).abs() < 1e-6, "{m:?}");
        assert!((m.area_mm2 - a).abs() < 1e-6, "{m:?}");
        let mut corners = [false; 4];
        let mut top_tangent = [false; 4];
        let mut side_tangent = [false; 4];
        let mut internal = [0; 4];
        let mut points: [Vec<[f64; 3]>; 4] = std::array::from_fn(|_| vec![]);
        let mut worst = 0.0_f64;
        let mut whole = 0.0_f64;
        let mut normal = 0.0_f64;
        for edge in shell.edges() {
            assert_eq!(
                edge.uses[0].vertices,
                [edge.uses[1].vertices[1], edge.uses[1].vertices[0]]
            );
            assert!(edge.evidence.lift_gap_bound_mm <= 1e-7);
            whole = whole.max(edge.evidence.lift_gap_bound_mm);
            let ids = [edge.uses[0].face_id, edge.uses[1].face_id];
            for k in 0..4 {
                let side = [3, 2, 4, 1][k];
                let band = 7 + k as u64;
                let right_band = 11 + k as u64;
                if !ids.contains(&band) && !ids.contains(&right_band) {
                    continue;
                }
                let next = (k + 1) % 4;
                let is_miter = ids.contains(&right_band) && ids.contains(&(7 + next as u64));
                let is_internal = ids.contains(&band) && ids.contains(&right_band);
                if is_internal {
                    internal[k] += 1;
                }
                let is_top = ids.contains(&6);
                let is_side = ids.contains(&side);
                corners[k] |= is_miter;
                top_tangent[k] |= is_top;
                side_tangent[k] |= is_side;
                for i in 0..=32 {
                    let f = i as f64 / 32.;
                    let (p, n) = point_normal(shell, edge.uses[0], f);
                    let (q, o) = point_normal(shell, edge.uses[1], 1. - f);
                    assert!(length(sub(p, q)) <= 1e-7);
                    let world = p;
                    let p = sub(p, offset);
                    worst = worst.max(boundary(k, r, p));
                    assert!(boundary(k, r, p) < 1e-7);
                    if is_miter {
                        if i == 16 {
                            points[k].push(world);
                        }
                        assert!(boundary(next, r, p) < 1e-7);
                        assert!(p[2] >= 20. - r[k].min(r[next]) - 1e-7);
                    }
                    if is_top || is_side || is_internal {
                        let dot: f64 = n.into_iter().zip(o).map(|(a, b)| a * b).sum();
                        assert!(dot > 0.);
                        let sine = length(cross(n, o)) / (length(n) * length(o));
                        normal = normal.max(sine);
                        assert!(sine <= 0.1_f64.to_radians().sin());
                    }
                }
            }
        }
        println!("PERIMETER_CASE {case} volume={} area={} faces={} edges={} vertices={} whole={} radial={} signed_normal={}",m.volume_mm3,m.area_mm2,shell.faces().len(),shell.edges().len(),shell.edges().iter().flat_map(|e|e.uses[0].vertices).collect::<std::collections::BTreeSet<_>>().len(),whole,worst,normal);
        for k in 0..4 {
            assert_eq!(corners[k], r[k] > 0. && r[(k + 1) % 4] > 0.);
            assert_eq!(top_tangent[k], r[k] > 0.);
            assert_eq!(side_tangent[k], r[k] > 0.);
            assert_eq!(internal[k], usize::from(r[k] > 0.));
            points[k].sort_by(|p, q| p[2].total_cmp(&q[2]));
            if !points[k].is_empty() {
                for i in 0..17 {
                    let p = points[k][i * (points[k].len() - 1) / 16];
                    println!(
                        "PERIMETER_POINT {case} {:.17} {:.17} {:.17}",
                        p[0], p[1], p[2]
                    );
                }
            }
        }
    }
}
#[test]
fn equal_and_two_edge_lanes_preserved_and_invalid_atomic_refusal() {
    let source = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let old = source.shell().faces().to_vec();
    for (r, v, a) in [
        ([Some(2.); 4], 23882.890822378468, 5077.557489045134),
        (
            [Some(2.), Some(3.), None, None],
            23909.096690012116,
            5123.201574177981,
        ),
    ] {
        let out = source.fillet_top_edges_heterogeneous(r).unwrap();
        let m = measure_shell(out.shell()).unwrap();
        assert!((m.volume_mm3 - v).abs() < 1e-6);
        assert!((m.area_mm2 - a).abs() < 1e-6);
    }
    for r in [
        [Some(0.), Some(2.), None, None],
        [Some(f64::NAN), Some(2.), None, None],
        [Some(16.), Some(3.), Some(15.), None],
        [Some(20.), None, None, None],
        [None; 4],
    ] {
        assert!(source.fillet_top_edges_heterogeneous(r).is_err());
        assert_eq!(source.shell().faces(), old);
    }
}
