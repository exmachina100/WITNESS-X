//! RED-PENDING: bounded two selected adjacent top edges, independently
//! specified radii, exact original supports. No smooth inter-band corner.
use witness_x::{
    sewing::{NativeHoledTrimShell, NativeSewUse},
    shell_boolean::measure_shell,
    solid_fillet::OrthogonalBoxSolid,
    trim::TrimLocation,
};

fn inset(r: f64, z: f64) -> f64 {
    if z <= 20. - r {
        0.
    } else {
        let t = z - 20. + r;
        // Stable equivalent to r - sqrt(r*r-t*t).
        t * t / (r + (r * r - t * t).max(0.).sqrt())
    }
}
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
    (j[0][0], cross(j[1][0], j[0][1]))
}

/// Independent section model, calculated with 65 decimal digits by
/// tools/wk99_02_top_miter_reference.py. Test the actual material and trims;
/// no reliance on a successful return or equality of cached expected data.
#[test]
fn heterogeneous_corner_preserves_supports_and_physical_section_law() {
    for (offset, rs, re, v, a) in [
        ([0., 0., 0.], 2., 3., 23909.096690012116, 5123.201574177981),
        ([0., 0., 0.], 3., 2., 23898.36659818199, 5118.90953744593),
        (
            [17.25, -11.5, 5.75],
            2.,
            3.,
            23909.096690012116,
            5123.201574177981,
        ),
    ] {
        let max = std::array::from_fn(|i| offset[i] + [40., 30., 20.][i]);
        let source = OrthogonalBoxSolid::new(offset, max).unwrap();
        let saved = source.shell().faces().to_vec();
        // Additive native method; absent at the recorded exact red parent.
        let result = source.fillet_south_east_top_edges_unequal(rs, re).unwrap();
        assert!(result.matches_source(&source));
        assert_eq!(source.shell().faces(), saved);
        let shell = result.shell();
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.euler_characteristic(), 2);
        assert_eq!(shell.faces().len(), 8);
        for old in &saved {
            let new = shell.faces().iter().find(|f| f.id == old.id).unwrap();
            assert_eq!(new.region.surface(), old.region.surface());
            assert_eq!(new.reversed, old.reversed);
        }
        let bottom = shell.faces().iter().find(|f| f.id == 5).unwrap();
        assert_eq!(*bottom, saved[4]);
        for arc in &bottom.arcs {
            assert!(shell.edges().iter().any(|e| e.id == arc.edge_id));
        }
        let m = measure_shell(shell).unwrap();
        assert!((m.volume_mm3 - v).abs() < 1e-6, "volume={m:?}");
        assert!((m.area_mm2 - a).abs() < 1e-6, "area={m:?}");

        let top = shell.faces().iter().find(|f| f.id == 6).unwrap();
        for (uv, expected) in [
            ([0.5, 0.5], TrimLocation::Inside),
            ([1. - re / 80., 0.5], TrimLocation::Outside),
            ([0.5, rs / 60.], TrimLocation::Outside),
            ([1. - 1.5 * re / 40., 1.5 * rs / 30.], TrimLocation::Inside),
        ] {
            assert_eq!(top.region.classify(uv).unwrap(), expected);
        }
        let mut seam_lo = f64::INFINITY;
        let mut seam_hi = f64::NEG_INFINITY;
        let mut seam_count = 0;
        let mut tangent_pairs = [false; 4];
        let mut worst_lift = 0.0_f64;
        let mut worst_gap = 0.0_f64;
        let mut worst_station = 0.0_f64;
        let mut worst_normal = 0.0_f64;
        for edge in shell.edges() {
            assert_eq!(
                edge.uses[0].vertices,
                [edge.uses[1].vertices[1], edge.uses[1].vertices[0]]
            );
            assert!(edge.evidence.lift_gap_bound_mm <= 1e-7);
            worst_lift = worst_lift.max(edge.evidence.lift_gap_bound_mm);
            let ids = [edge.uses[0].face_id, edge.uses[1].face_id];
            let is_miter = ids.contains(&7) && ids.contains(&8);
            let tangent = [[3, 7], [6, 7], [2, 8], [6, 8]]
                .iter()
                .position(|p| ids.contains(&p[0]) && ids.contains(&p[1]));
            if !is_miter && tangent.is_none() {
                continue;
            }
            if is_miter {
                seam_count += 1;
            }
            if let Some(i) = tangent {
                tangent_pairs[i] = true;
            }
            for i in 0..=64 {
                let f = i as f64 / 64.;
                let (p, n) = point_normal(shell, edge.uses[0], f);
                let (q, o) = point_normal(shell, edge.uses[1], 1. - f);
                let gap = length(sub(p, q));
                assert!(gap <= 1e-7);
                worst_gap = worst_gap.max(gap);
                assert!(length(n) > 0. && length(o) > 0.);
                if is_miter {
                    let p = sub(p, offset);
                    seam_lo = seam_lo.min(p[2]);
                    seam_hi = seam_hi.max(p[2]);
                    let residual = (p[0] - (40. - inset(re, p[2])))
                        .abs()
                        .max((p[1] - inset(rs, p[2])).abs());
                    assert!(residual < 1e-7);
                    worst_station = worst_station.max(residual);
                } else {
                    let sine = length(cross(n, o)) / (length(n) * length(o));
                    assert!(sine <= 0.1_f64.to_radians().sin());
                    worst_normal = worst_normal.max(sine.asin().to_degrees());
                }
            }
        }
        assert!(seam_count > 0);
        assert_eq!(tangent_pairs, [true; 4]);
        assert!((seam_lo - (20. - rs.min(re))).abs() < 1e-7);
        assert!((seam_hi - 20.).abs() < 1e-7);
        println!("Miter rs={rs} re={re} origin={offset:?}: {}F/{}E/{}V, {seam_count} miter arcs, lift={worst_lift:e} mm, station gap={worst_gap:e} mm, analytic station residual={worst_station:e} mm, plane G1 angle={worst_normal:e} deg, V={:.15} residual={:e}, A={:.15} residual={:e}", shell.faces().len(),shell.edges().len(),shell.vertex_count(),m.volume_mm3,(m.volume_mm3-v).abs(),m.area_mm2,(m.area_mm2-a).abs());
    }
}

#[test]
fn equal_radius_retains_the_existing_exact_route_and_invalid_requests_are_atomic() {
    let source = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let saved = source.shell().faces().to_vec();
    let expected = source
        .fillet_top_edges([true, true, false, false], 2.)
        .unwrap();
    let result = source.fillet_south_east_top_edges_unequal(2., 2.).unwrap();
    assert_eq!(result.shell(), expected.shell());
    for (south, east) in [
        (0., 2.),
        (2., -1.),
        (f64::NAN, 2.),
        (2., f64::INFINITY),
        (20., 2.),
        (2., 20.),
        (20.1, 2.),
    ] {
        assert!(source
            .fillet_south_east_top_edges_unequal(south, east)
            .is_err());
        assert_eq!(source.shell().faces(), saved);
    }
}
